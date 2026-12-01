"""Motif scaffolding evaluation metrics.

Ported from: Scaffold-Lab (MIT) and MotifBench.
License: MIT (Scaffold-Lab); see THIRD_PARTY_NOTICES.md.
"""
from __future__ import annotations

import numpy as np

from protgauge.core import EvaluationContext, MetricSpec, register_metric
from protgauge.core.exceptions import MissingInputError


def _backbone_atoms(residue):
    """Yield (N, CA, C, O) coordinates for a residue, skipping missing atoms."""
    coords = []
    for name in ("N", "CA", "C", "O"):
        if name in residue:
            coords.append(residue[name].get_vector().get_array())
    return coords


def _motif_coords(structure, residue_ids, backbone_only: bool = True):
    """Return stacked coordinates for motif residues."""
    coords: list[np.ndarray] = []
    for model in structure:
        for chain in model:
            for residue in chain:
                if (chain.id, residue.id[1]) not in residue_ids:
                    continue
                if backbone_only:
                    coords.extend(_backbone_atoms(residue))
                else:
                    for atom in residue:
                        if atom.element and atom.element.upper() != "H":
                            coords.append(atom.get_vector().get_array())
    return np.array(coords) if coords else np.empty((0, 3))


@register_metric(
    MetricSpec(
        name="motif.rmsd",
        category="motif",
        description=(
            "Backbone RMSD of scaffolded motif residues vs reference motif. "
            "Requires ctx.motif.residue_ids as list of (chain, resseq) tuples."
        ),
        version="1.0.0",
        unit="Å",
        direction="lower_better",
        requires=("structure", "reference", "motif"),
        scope="sample",
        source="Scaffold-Lab (MIT) / MotifBench",
    )
)
def motif_rmsd(ctx: EvaluationContext) -> float:
    """Backbone RMSD over motif residues between scaffold and reference."""
    if ctx.structure is None:
        raise MissingInputError("structure")
    if ctx.reference is None:
        raise MissingInputError("reference")
    if ctx.motif is None:
        raise MissingInputError("motif")

    residue_ids = getattr(ctx.motif, "residue_ids", None)
    if not residue_ids:
        raise MissingInputError("motif.residue_ids")

    pred = _motif_coords(ctx.structure, residue_ids, backbone_only=True)
    ref  = _motif_coords(ctx.reference,  residue_ids, backbone_only=True)

    if len(pred) == 0 or len(ref) == 0:
        raise MissingInputError("no motif backbone atoms found")

    n = min(len(pred), len(ref))
    return float(np.sqrt(np.mean(np.sum((pred[:n] - ref[:n]) ** 2, axis=1))))


@register_metric(
    MetricSpec(
        name="motif.success_rate",
        category="motif",
        description="Fraction of samples with motif RMSD below threshold (default 1.0 Å)",
        version="1.0.0",
        unit="",
        direction="higher_better",
        requires=("structure", "reference", "motif"),
        scope="sample",
        source="Scaffold-Lab (MIT)",
        tags=("design",),
    )
)
def motif_success_rate(ctx: EvaluationContext) -> float:
    """Return 1.0 if motif RMSD < threshold, else 0.0."""
    threshold: float = ctx.properties.get("motif.rmsd_threshold", 1.0)
    rmsd = motif_rmsd(ctx)
    return 1.0 if rmsd < threshold else 0.0


@register_metric(
    MetricSpec(
        name="motif.heavyatom_rmsd",
        category="motif",
        description="All-heavy-atom RMSD of motif residues vs reference",
        version="1.0.0",
        unit="Å",
        direction="lower_better",
        requires=("structure", "reference", "motif"),
        scope="sample",
        source="Scaffold-Lab (MIT)",
    )
)
def motif_heavyatom_rmsd(ctx: EvaluationContext) -> float:
    """All-heavy-atom RMSD over motif residues."""
    if ctx.structure is None:
        raise MissingInputError("structure")
    if ctx.reference is None:
        raise MissingInputError("reference")
    if ctx.motif is None:
        raise MissingInputError("motif")

    residue_ids = getattr(ctx.motif, "residue_ids", None)
    if not residue_ids:
        raise MissingInputError("motif.residue_ids")

    pred = _motif_coords(ctx.structure, residue_ids, backbone_only=False)
    ref  = _motif_coords(ctx.reference,  residue_ids, backbone_only=False)

    if len(pred) == 0 or len(ref) == 0:
        raise MissingInputError("no motif heavy atoms found")

    n = min(len(pred), len(ref))
    return float(np.sqrt(np.mean(np.sum((pred[:n] - ref[:n]) ** 2, axis=1))))
