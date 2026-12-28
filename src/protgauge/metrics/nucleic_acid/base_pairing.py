"""Nucleic acid base pairing evaluation metric.

Detects standard Watson-Crick base pairs (A-T/U, G-C) using inter-base
hydrogen-bond atoms (<= 3.5 Å) when present, or base-ring centroid distance
(2.0-7.5 Å; canonical WC base-center separation is ~5.5-6.5 Å).

Ported from: PXMeter (Apache-2.0).
License: Apache-2.0 (PXMeter); see THIRD_PARTY_NOTICES.md.
"""

from __future__ import annotations

import numpy as np

from protgauge.core import EvaluationContext, MetricSpec, register_metric
from protgauge.core.exceptions import MissingInputError

_DNA_RESIDUES = frozenset("DA DC DG DT".split())
_RNA_RESIDUES = frozenset("A C G U".split())
_NA_RESIDUES = _DNA_RESIDUES | _RNA_RESIDUES
_WC_PAIRS = {("A", "T"), ("T", "A"), ("A", "U"), ("U", "A"), ("G", "C"), ("C", "G")}
_HBOND_ATOMS = ("N1", "N2", "N3", "N4", "N6", "O2", "O4", "O6")


def _get_base_center(residue) -> np.ndarray | None:
    """Get approximate center of nitrogenous base."""
    base_atoms = ["N1", "N9", "C4", "C6", "C8"]
    coords = []
    for atom_name in base_atoms:
        if atom_name in residue:
            coords.append(np.asarray(residue[atom_name].coord, dtype=float))
    if coords:
        return np.mean(coords, axis=0)
    return None


def _is_wc_name_pair(res1_name: str, res2_name: str) -> bool:
    r1 = res1_name.upper().lstrip("D")
    r2 = res2_name.upper().lstrip("D")
    return (r1, r2) in _WC_PAIRS


def _is_wc_pair(
    res1_name: str,
    res2_name: str,
    dist: float,
    min_dist: float = 2.0,
    max_dist: float = 7.5,
) -> bool:
    """Check if two residues form a Watson-Crick pair by base-center distance."""
    if not (min_dist <= dist <= max_dist):
        return False
    return _is_wc_name_pair(res1_name, res2_name)


def _min_hbond_dist(res1, res2) -> float | None:
    c1 = [np.asarray(res1[a].coord, dtype=float) for a in _HBOND_ATOMS if a in res1]
    c2 = [np.asarray(res2[a].coord, dtype=float) for a in _HBOND_ATOMS if a in res2]
    if not c1 or not c2:
        return None
    a1 = np.asarray(c1)
    a2 = np.asarray(c2)
    diff = a1[:, None, :] - a2[None, :, :]
    return float(np.sqrt((diff**2).sum(axis=-1)).min())


def _get_na_chains(structure) -> list:
    """Get chains that are predominantly nucleic acid."""
    chains = []
    models = list(structure.get_models()) if hasattr(structure, "get_models") else [structure]
    if not models:
        return chains
    for chain in models[0].get_chains():
        resnames = [r.resname.strip().upper() for r in chain]
        if not resnames:
            continue
        na_count = sum(1 for r in resnames if r in _NA_RESIDUES)
        if na_count / len(resnames) >= 0.8:
            chains.append(chain)
    return chains


@register_metric(
    MetricSpec(
        name="nucleic_acid.base_pairing_fraction",
        category="nucleic_acid",
        description=(
            "Fraction of standard Watson-Crick base pairs "
            "(A-T/U, G-C) in double-stranded nucleic acid"
        ),
        version="2.0.0",
        unit="fraction",
        direction="higher_better",
        requires=("structure",),
        scope="sample",
        source="PXMeter (Apache-2.0) / Base pairing",
        tags=("nucleic_acid", "structure"),
    )
)
def base_pairing_fraction(ctx: EvaluationContext) -> float:
    """Fraction of nucleic acid residues participating in unique Watson-Crick pairs."""
    if ctx.structure is None:
        raise MissingInputError("structure")

    chains = _get_na_chains(ctx.structure)
    if len(chains) < 2:
        return 0.0

    chain_residues = []
    for chain in chains:
        residues = []
        for res in chain.get_residues():
            if res.id[0] != " ":
                continue
            rname = res.resname.strip().upper()
            if rname not in _NA_RESIDUES:
                continue
            center = _get_base_center(res)
            if center is not None:
                residues.append((chain.id, res, rname, center))
        if residues:
            chain_residues.append(residues)

    if len(chain_residues) < 2:
        return 0.0

    # Collect candidate WC pairs across distinct chains, sorted by distance (greedy 1-to-1)
    candidates: list[tuple[float, tuple[str, tuple], tuple[str, tuple]]] = []
    for i in range(len(chain_residues)):
        for j in range(i + 1, len(chain_residues)):
            for c1, res1, name1, center1 in chain_residues[i]:
                for c2, res2, name2, center2 in chain_residues[j]:
                    if not _is_wc_name_pair(name1, name2):
                        continue
                    dist = float(np.linalg.norm(center1 - center2))
                    if dist > 8.5:
                        continue
                    hb_d = _min_hbond_dist(res1, res2)
                    if hb_d is not None and hb_d <= 3.5:
                        candidates.append((hb_d, (c1, res1.id), (c2, res2.id)))
                    elif _is_wc_pair(name1, name2, dist):
                        candidates.append((dist, (c1, res1.id), (c2, res2.id)))

    candidates.sort(key=lambda x: x[0])
    used: set[tuple[str, tuple]] = set()
    n_pairs = 0
    for _d, k1, k2 in candidates:
        if k1 in used or k2 in used:
            continue
        used.add(k1)
        used.add(k2)
        n_pairs += 1

    total = sum(len(residues) for residues in chain_residues)
    if total == 0:
        return 0.0
    return float(min(1.0, (2 * n_pairs) / total))
