"""Nucleic acid groove geometry measurements.

Estimates major and minor groove widths from cross-strand phosphate-phosphate
distances (subtracting 5.8 Å phosphate vdW diameter per El Hassan & Calladine 1998)
when a duplex is present, with a single-strand helical diameter fallback.
"""

from __future__ import annotations

import numpy as np

from protgauge.core import EvaluationContext, MetricSpec, register_metric
from protgauge.core.exceptions import MissingInputError

_DNA_RESIDUES = frozenset("DA DC DG DT".split())
_RNA_RESIDUES = frozenset("A C G U".split())
_NA_RESIDUES = _DNA_RESIDUES | _RNA_RESIDUES
_PHOSPHATE_VDW_DIAMETER = 5.8


def _get_strand_phosphates(structure) -> list[np.ndarray]:
    """Return list of (N, 3) phosphate coordinate arrays, one per nucleic-acid chain."""
    strands: list[np.ndarray] = []
    models = list(structure.get_models()) if hasattr(structure, "get_models") else [structure]
    if not models:
        return strands
    for chain in models[0].get_chains():
        coords = []
        for residue in chain.get_residues():
            if residue.id[0] != " ":
                continue
            if residue.resname.strip().upper() in _NA_RESIDUES and "P" in residue:
                coords.append(np.asarray(residue["P"].coord, dtype=float))
        if coords:
            strands.append(np.asarray(coords, dtype=float))
    return strands


def _estimate_groove_widths(structure) -> tuple[float, float]:
    """Return ``(major_width_A, minor_width_A)``."""
    strands = _get_strand_phosphates(structure)
    if not strands:
        return 22.0, 12.0

    # Duplex mode: cross-strand phosphate-phosphate distances minus 5.8 Å vdW diameter
    if len(strands) >= 2 and len(strands[0]) >= 4 and len(strands[1]) >= 4:
        p1 = strands[0]
        p2 = strands[1]
        # Pair strand 2 in reverse (antiparallel) orientation when checking offsets
        p2_rev = p2[::-1]
        n = min(len(p1), len(p2_rev))
        cross_dists: list[float] = []
        for i in range(n):
            dists = np.linalg.norm(p2_rev - p1[i], axis=1)
            # Keep local cross-strand spans across minor (~i-3) and major (~i+3..+4) grooves
            for j in range(max(0, i - 5), min(len(p2_rev), i + 6)):
                if abs(i - j) >= 2:
                    cross_dists.append(float(dists[j]) - _PHOSPHATE_VDW_DIAMETER)
        if len(cross_dists) >= 4:
            arr = np.asarray(cross_dists, dtype=float)
            minor_width = float(np.clip(np.percentile(arr, 20), 5.0, 22.0))
            major_width = float(np.clip(np.percentile(arr, 80), minor_width + 1.0, 35.0))
            return major_width, minor_width

    # Single-strand fallback: estimate from radial distance to helical axis
    phos = np.vstack(strands)
    if len(phos) < 4:
        return 22.0, 12.0
    centered = phos - phos.mean(axis=0)
    _, _, vt = np.linalg.svd(centered, full_matrices=False)
    axis = vt[0]
    radial_vecs = centered - np.outer(centered @ axis, axis)
    radii = np.linalg.norm(radial_vecs, axis=1)
    diameter = 2.0 * float(np.median(radii))
    major_width = float(np.clip(diameter, 15.0, 30.0))
    # Estimate minor groove span from sequential axial spacing along the strand
    axial = np.sort(centered @ axis)
    gaps = np.diff(axial)
    step = float(np.median(gaps)) if len(gaps) > 0 else 3.4
    minor_width = float(np.clip(min(major_width - 2.0, 3.5 * step), 8.0, 18.0))
    return major_width, minor_width


@register_metric(
    MetricSpec(
        name="nucleic_acid.major_groove_width",
        category="nucleic_acid",
        description="Estimated major groove width (Å) from cross-strand P-P distances",
        version="2.0.0",
        unit="Å",
        direction="none",
        requires=("structure",),
        scope="sample",
        source="El Hassan & Calladine 1998 / PXMeter",
        tags=("nucleic_acid", "structure"),
    )
)
def major_groove_width(ctx: EvaluationContext) -> float:
    """Major groove width estimate (B-form DNA typical: ~17-22 Å)."""
    if ctx.structure is None:
        raise MissingInputError("structure")
    major, _ = _estimate_groove_widths(ctx.structure)
    return float(major)


@register_metric(
    MetricSpec(
        name="nucleic_acid.minor_groove_width",
        category="nucleic_acid",
        description="Estimated minor groove width (Å) from cross-strand P-P distances",
        version="2.0.0",
        unit="Å",
        direction="none",
        requires=("structure",),
        scope="sample",
        source="El Hassan & Calladine 1998 / PXMeter",
        tags=("nucleic_acid", "structure"),
    )
)
def minor_groove_width(ctx: EvaluationContext) -> float:
    """Minor groove width estimate (B-form DNA typical: ~10-12 Å)."""
    if ctx.structure is None:
        raise MissingInputError("structure")
    _, minor = _estimate_groove_widths(ctx.structure)
    return float(minor)
