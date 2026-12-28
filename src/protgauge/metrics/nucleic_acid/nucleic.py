"""Nucleic-acid structure evaluation metrics.

Approach ported from: PXMeter (Apache-2.0) nucleic-acid chain handling.
See THIRD_PARTY_NOTICES.md.
"""

from __future__ import annotations

import numpy as np

from protgauge.core import EvaluationContext, MetricSpec, register_metric
from protgauge.core.exceptions import MissingInputError

_RNA_BACKBONE = ("P", "O5'", "C5'", "C4'", "C3'", "O3'")
_DNA_RESIDUES = frozenset("DA DC DG DT A C G".split())
_RNA_RESIDUES = frozenset("A C G U".split())


def _nucleic_chains(structure) -> list[str]:
    """Return chain IDs whose residues are predominantly nucleic acid."""
    chain_ids = []
    for model in structure:
        for chain in model:
            resnames = [r.resname.strip().upper() for r in chain]
            if not resnames:
                continue
            na = sum(1 for r in resnames if r in _DNA_RESIDUES or r in _RNA_RESIDUES)
            if na / len(resnames) >= 0.8:
                chain_ids.append(chain.id)
    return chain_ids


def _phosphate_atoms(structure) -> np.ndarray:
    """Collect P-atom coordinates from all nucleic-acid residues."""
    pts: list[np.ndarray] = []
    for model in structure:
        for chain in model:
            for residue in chain:
                if residue.id[0] != " ":
                    continue
                rn = residue.resname.strip().upper()
                if rn in _DNA_RESIDUES or rn in _RNA_RESIDUES:
                    if "P" in residue:
                        pts.append(residue["P"].get_vector().get_array())
    return np.array(pts) if pts else np.empty((0, 3))


@register_metric(
    MetricSpec(
        name="nucleic_acid.has_nucleic_chains",
        category="nucleic_acid",
        description="Whether the structure contains nucleic-acid chains (>= 80% NA residues)",
        version="1.0.0",
        unit="bool",
        direction="none",
        requires=("structure",),
        scope="sample",
        source="PXMeter (Apache-2.0)",
    )
)
def has_nucleic_chains(ctx: EvaluationContext) -> float:
    """1.0 if nucleic-acid chains detected, else 0.0."""
    if ctx.structure is None:
        raise MissingInputError("structure")
    return 1.0 if _nucleic_chains(ctx.structure) else 0.0


@register_metric(
    MetricSpec(
        name="nucleic_acid.backbone_rmsd",
        category="nucleic_acid",
        description="Phosphate-backbone RMSD of nucleic-acid chains vs reference",
        version="1.0.0",
        unit="Å",
        direction="lower_better",
        requires=("structure", "reference"),
        scope="sample",
        source="PXMeter (Apache-2.0)",
    )
)
def na_backbone_rmsd(ctx: EvaluationContext) -> float:
    """RMSD over P atoms of nucleic acids between predicted and reference."""
    if ctx.structure is None:
        raise MissingInputError("structure")
    if ctx.reference is None:
        raise MissingInputError("reference")

    pred = _phosphate_atoms(ctx.structure)
    ref = _phosphate_atoms(ctx.reference)

    if len(pred) == 0 or len(ref) == 0:
        raise MissingInputError("no nucleic-acid phosphate atoms found")

    n = min(len(pred), len(ref))
    if n < 2:
        return 0.0 if n else float("nan")

    from protgauge.geometry.alignment import rmsd_after_superpose

    return float(rmsd_after_superpose(pred[:n], ref[:n]))
