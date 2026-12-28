"""Nucleic acid helical parameters: twist, rise, slide.

Calculates standard DNA/RNA helical parameters from 3D base-center and
phosphate geometry relative to each chain's helical axis.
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


def _get_phosphate_coords(structure) -> list[np.ndarray]:
    """Extract P-atom coordinates from nucleic acid chain."""
    coords = []
    for model in structure:
        for chain in model:
            for residue in chain:
                if residue.id[0] != " ":
                    continue
                rname = residue.resname.strip().upper()
                if rname not in _NA_RESIDUES:
                    continue
                if "P" in residue:
                    coords.append(np.asarray(residue["P"].coord, dtype=float))
    return coords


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


def _estimate_helix_axis(centers: np.ndarray) -> np.ndarray:
    """Estimate unit helical axis from ordered base centers."""
    end_to_end = centers[-1] - centers[0]
    if len(centers) >= 3:
        centered = centers - centers.mean(axis=0)
        _, _, vt = np.linalg.svd(centered, full_matrices=False)
        axis = vt[0]
        if float(np.dot(axis, end_to_end)) < 0.0:
            axis = -axis
    else:
        axis = end_to_end
    norm = float(np.linalg.norm(axis))
    if norm < 1e-8:
        return np.array([0.0, 0.0, 1.0], dtype=float)
    return axis / norm


def _get_base_pair_parameters(structure) -> dict[str, float]:
    """Calculate helical parameters (twist, rise, slide) from 3D geometry.

    For each nucleic-acid chain with at least 2 ordered nucleotides having a
    base center and anchor atom (``P`` or ``C1'``):
    - Estimates the unit helical axis via PCA of base centers (or end-to-end
      vector for 2 residues).
    - ``rise``: axial displacement ``|dot(delta, axis)|`` in Å.
    - ``slide``: lateral displacement ``||delta - dot(delta, axis) * axis||`` in Å.
    - ``twist``: unsigned rotation angle (degrees) between consecutive
      base-center → anchor vectors projected perpendicular to the helix axis.
    """
    twists: list[float] = []
    rises: list[float] = []
    slides: list[float] = []

    models = list(structure.get_models()) if hasattr(structure, "get_models") else [structure]
    if not models:
        return {"twist": 0.0, "rise": 0.0, "slide": 0.0}
    model = models[0]

    for chain in model.get_chains():
        residues_data = []
        for residue in chain.get_residues():
            if residue.id[0] != " ":
                continue
            rname = residue.resname.strip().upper()
            if rname not in _NA_RESIDUES:
                continue
            center = _get_base_center(residue)
            anchor = None
            if "P" in residue:
                anchor = np.asarray(residue["P"].coord, dtype=float)
            elif "C1'" in residue:
                anchor = np.asarray(residue["C1'"].coord, dtype=float)
            if center is not None and anchor is not None:
                residues_data.append({"base_center": center, "anchor": anchor})

        if len(residues_data) < 2:
            continue

        centers = np.asarray([d["base_center"] for d in residues_data], dtype=float)
        z_axis = _estimate_helix_axis(centers)

        for i in range(len(residues_data) - 1):
            curr = residues_data[i]
            nxt = residues_data[i + 1]

            delta = nxt["base_center"] - curr["base_center"]
            proj = float(np.dot(delta, z_axis))
            rises.append(abs(proj))
            slides.append(float(np.linalg.norm(delta - proj * z_axis)))

            r1 = curr["anchor"] - curr["base_center"]
            r2 = nxt["anchor"] - nxt["base_center"]
            r1_p = r1 - float(np.dot(r1, z_axis)) * z_axis
            r2_p = r2 - float(np.dot(r2, z_axis)) * z_axis
            n1 = float(np.linalg.norm(r1_p))
            n2 = float(np.linalg.norm(r2_p))
            if n1 > 1e-6 and n2 > 1e-6:
                cos_ang = float(np.clip(np.dot(r1_p, r2_p) / (n1 * n2), -1.0, 1.0))
                twists.append(float(np.degrees(np.arccos(cos_ang))))

    return {
        "twist": float(np.mean(twists)) if twists else 0.0,
        "rise": float(np.mean(rises)) if rises else 0.0,
        "slide": float(np.mean(slides)) if slides else 0.0,
    }


@register_metric(
    MetricSpec(
        name="nucleic_acid.twist",
        category="nucleic_acid",
        description="Helical twist angle (degrees per base pair)",
        version="2.0.0",
        unit="°",
        direction="none",
        requires=("structure",),
        scope="sample",
        source="PXMeter (Apache-2.0) / 3D helical geometry",
        tags=("nucleic_acid", "structure"),
    )
)
def twist(ctx: EvaluationContext) -> float:
    """Helical twist angle per base pair (B-form DNA ~36°/bp, A-form ~32.7°/bp)."""
    if ctx.missing("structure"):
        raise MissingInputError("structure")
    return _get_base_pair_parameters(ctx.structure)["twist"]


@register_metric(
    MetricSpec(
        name="nucleic_acid.rise",
        category="nucleic_acid",
        description="Helical rise per base pair step (Å)",
        version="2.0.0",
        unit="Å",
        direction="none",
        requires=("structure",),
        scope="sample",
        source="PXMeter (Apache-2.0) / 3D helical geometry",
        tags=("nucleic_acid", "structure"),
    )
)
def rise(ctx: EvaluationContext) -> float:
    """Helical rise per base pair (B-form DNA ~3.4 Å/bp, A-form ~2.56 Å/bp)."""
    if ctx.missing("structure"):
        raise MissingInputError("structure")
    return _get_base_pair_parameters(ctx.structure)["rise"]


@register_metric(
    MetricSpec(
        name="nucleic_acid.slide",
        category="nucleic_acid",
        description="Lateral base step slide displacement perpendicular to helix axis (Å)",
        version="2.0.0",
        unit="Å",
        direction="lower_better",
        requires=("structure",),
        scope="sample",
        source="PXMeter (Apache-2.0) / 3D helical geometry",
        tags=("nucleic_acid", "structure"),
    )
)
def slide(ctx: EvaluationContext) -> float:
    """Mean lateral slide displacement perpendicular to the helical axis in Å."""
    if ctx.missing("structure"):
        raise MissingInputError("structure")
    return _get_base_pair_parameters(ctx.structure)["slide"]
