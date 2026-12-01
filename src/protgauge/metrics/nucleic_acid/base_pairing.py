"""Nucleic acid base pairing evaluation metric.

Detects standard Watson-Crick base pairs (A-T, G-C).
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


def _get_base_center(residue) -> np.ndarray | None:
    """Get approximate center of nitrogenous base."""
    base_atoms = ["N1", "N9", "C4", "C6", "C8"]
    coords = []
    
    for atom_name in base_atoms:
        if atom_name in residue:
            coords.append(residue[atom_name].get_vector().get_array())
    
    if coords:
        return np.mean(coords, axis=0)
    return None


def _is_wc_pair(res1_name: str, res2_name: str, dist: float, threshold: float = 3.5) -> bool:
    """Check if two residues form Watson-Crick base pair.
    
    Args:
        res1_name: residue name (e.g., "DA", "A")
        res2_name: residue name
        dist: distance between base centers (Å)
        threshold: max distance for pair (default 3.5 Å)
    
    Returns:
        True if dist < threshold and pairing is Watson-Crick.
    """
    if dist > threshold:
        return False
    
    # Normalize residue names (remove D prefix for DNA)
    r1 = res1_name.upper().lstrip("D")
    r2 = res2_name.upper().lstrip("D")
    
    # Watson-Crick pairs
    wc_pairs = {("A", "T"), ("T", "A"), ("A", "U"), ("U", "A"),
                ("G", "C"), ("C", "G")}
    
    return (r1, r2) in wc_pairs


def _get_na_chains(structure) -> list:
    """Get chains that are predominantly nucleic acid."""
    chains = []
    
    for model in structure:
        for chain in model:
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
        version="1.0.0",
        unit="",
        direction="higher_better",
        requires=("structure",),
        scope="sample",
        source="PXMeter (Apache-2.0) / Base pairing",
        tags=("nucleic_acid", "structure"),
    )
)
def base_pairing_fraction(ctx: EvaluationContext) -> float:
    """Fraction of residues in standard base pairs.
    
    Returns 0-1 where 1.0 = all residues in Watson-Crick pairs.
    """
    if ctx.structure is None:
        raise MissingInputError("structure")
    
    chains = _get_na_chains(ctx.structure)
    
    if len(chains) < 2:
        return 0.0  # Need at least 2 chains for base pairing
    
    # Collect residues and their base centers from each chain
    chain_residues = []
    for chain in chains:
        residues = []
        for res in chain:
            if res.id[0] != " ":
                continue
            rname = res.resname.strip().upper()
            if rname not in _NA_RESIDUES:
                continue
            
            center = _get_base_center(res)
            if center is not None:
                residues.append((res, rname, center))
        
        if residues:
            chain_residues.append(residues)
    
    if len(chain_residues) < 2:
        return 0.0
    
    # Count base pairs between chains
    paired_residues = set()
    
    for i in range(len(chain_residues)):
        for j in range(i + 1, len(chain_residues)):
            for res1, name1, center1 in chain_residues[i]:
                for res2, name2, center2 in chain_residues[j]:
                    dist = np.linalg.norm(center1 - center2)
                    if _is_wc_pair(name1, name2, dist):
                        paired_residues.add((res1.id, res2.id))
    
    # Total residues
    total = sum(len(residues) for residues in chain_residues)
    paired_count = len(paired_residues) * 2  # Each pair involves 2 residues
    
    if total == 0:
        return 0.0
    
    return float(min(1.0, paired_count / total))
