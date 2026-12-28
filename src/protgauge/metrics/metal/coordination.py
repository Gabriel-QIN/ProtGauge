"""Metal coordination geometry metrics.

Ported from: FoldMetrics / RFdiffusion2 functional-atom analysis.
License: BSD-3-Clause (FoldMetrics); see THIRD_PARTY_NOTICES.md.
"""

from __future__ import annotations

import numpy as np

from protgauge.core import EvaluationContext, MetricSpec, register_metric
from protgauge.core.exceptions import MissingInputError

# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------

_METAL_ELEMENTS = frozenset("ZN MG CA FE MN CO CU NI MO W".split())

_COORDINATION_DISTANCES: dict[str, float] = {
    "ZN": 2.3,
    "MG": 2.4,
    "CA": 2.8,
    "FE": 2.4,
    "MN": 2.4,
    "CO": 2.3,
    "CU": 2.3,
    "NI": 2.3,
    "MO": 2.5,
    "W": 2.5,
}
_DEFAULT_COORD_DIST = 2.5


def _get_metal_atoms(structure) -> list:
    """Return all HETATM metal atoms from a Bio.PDB structure."""
    metals = []
    for model in structure:
        for chain in model:
            for residue in chain:
                if residue.id[0].startswith("H_"):
                    for atom in residue:
                        if atom.element and atom.element.upper() in _METAL_ELEMENTS:
                            metals.append(atom)
    return metals


def _coordinating_atoms(structure, metal_atom, cutoff: float) -> list:
    """Return protein atoms within *cutoff* Å of *metal_atom*."""
    metal_coord = metal_atom.get_vector().get_array()
    coordinating = []
    for model in structure:
        for chain in model:
            for residue in chain:
                if residue.id[0] != " ":
                    continue  # skip HETATM
                for atom in residue:
                    if atom.element and atom.element.upper() in ("H",):
                        continue
                    d = float(np.linalg.norm(atom.get_vector().get_array() - metal_coord))
                    if d <= cutoff:
                        coordinating.append((atom, d))
    return coordinating


# ---------------------------------------------------------------------------
# metrics
# ---------------------------------------------------------------------------


@register_metric(
    MetricSpec(
        name="metal.coordination_number",
        category="metal",
        description="Number of protein atoms within coordination distance of each metal ion",
        version="1.0.0",
        unit="count",
        direction="none",
        requires=("structure",),
        scope="residue",
        source="FoldMetrics / RFdiffusion2 functional-atom analysis",
    )
)
def coordination_number(ctx: EvaluationContext) -> dict[str, float]:
    """Return {metal_id: coordination_count} for every metal in the structure."""
    if ctx.structure is None:
        raise MissingInputError("structure")

    metals = _get_metal_atoms(ctx.structure)
    if not metals:
        return {}

    result: dict[str, float] = {}
    for atom in metals:
        elem = (atom.element or "").upper()
        cutoff = _COORDINATION_DISTANCES.get(elem, _DEFAULT_COORD_DIST)
        partners = _coordinating_atoms(ctx.structure, atom, cutoff)
        res = atom.get_parent()
        chain = res.get_parent().id
        key = f"{chain}/{res.resname}{res.id[1]}"
        result[key] = float(len(partners))
    return result


@register_metric(
    MetricSpec(
        name="metal.coordination_rmsd",
        category="metal",
        description="RMSD of metal coordination shell vs reference structure",
        version="1.0.0",
        unit="Å",
        direction="lower_better",
        requires=("structure", "reference"),
        scope="residue",
        source="FoldMetrics / RFdiffusion2 functional-atom analysis",
    )
)
def coordination_rmsd(ctx: EvaluationContext) -> dict[str, float]:
    """Per-metal RMSD between predicted and reference coordination shells."""
    if ctx.structure is None:
        raise MissingInputError("structure")
    if ctx.reference is None:
        raise MissingInputError("reference")

    pred_metals = _get_metal_atoms(ctx.structure)
    ref_metals = _get_metal_atoms(ctx.reference)

    if not pred_metals or not ref_metals:
        return {}

    result: dict[str, float] = {}
    for pred_atom in pred_metals:
        elem = (pred_atom.element or "").upper()
        cutoff = _COORDINATION_DISTANCES.get(elem, _DEFAULT_COORD_DIST)

        # match by element + residue name heuristic
        ref_match = next(
            (a for a in ref_metals if (a.element or "").upper() == elem),
            None,
        )
        if ref_match is None:
            continue

        pred_partners = [a for a, _ in _coordinating_atoms(ctx.structure, pred_atom, cutoff)]
        ref_partners = [a for a, _ in _coordinating_atoms(ctx.reference, ref_match, cutoff)]

        # Align by atom name within common residue names
        common_names = {a.name for a in pred_partners} & {a.name for a in ref_partners}
        if not common_names:
            continue

        pred_coords = np.array(
            [a.get_vector().get_array() for a in pred_partners if a.name in common_names]
        )
        ref_coords = np.array(
            [a.get_vector().get_array() for a in ref_partners if a.name in common_names]
        )

        n = min(len(pred_coords), len(ref_coords))
        if n == 0:
            continue

        rmsd = float(np.sqrt(np.mean(np.sum((pred_coords[:n] - ref_coords[:n]) ** 2, axis=1))))

        res = pred_atom.get_parent()
        chain = res.get_parent().id
        key = f"{chain}/{res.resname}{res.id[1]}"
        result[key] = rmsd

    return result
