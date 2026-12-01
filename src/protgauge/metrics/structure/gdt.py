"""
GDT (Global Distance Test) metrics: GDT-TS and GDT-HA.

GDT measures the percentage of correctly modeled residues under distance thresholds.
- GDT-TS (Total Score): average over 1, 2, 4, 8 Å thresholds
- GDT-HA (High Accuracy): average over 0.5, 1, 2, 4 Å thresholds

Ported from PXMeter and CASP evaluation protocols.
License: Adapter code MIT; upstream PXMeter Apache-2.0.
"""
from __future__ import annotations

import numpy as np

from protgauge.core.context import EvaluationContext
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric
from protgauge.geometry.alignment import superpose


def _paired_ca_coords(ctx: EvaluationContext) -> tuple[np.ndarray, np.ndarray]:
    """Extract paired Cα coordinates using chain mapping."""
    from protgauge.geometry.mapping import chain_mapping
    
    mapping = chain_mapping(ctx.structure, ctx.reference)
    mob_coords, ref_coords = [], []
    
    for chain_m in ctx.structure.get_chains():
        chain_r_id = mapping.get(chain_m.id)
        if chain_r_id is None:
            continue
        try:
            chain_r = ctx.reference[0][chain_r_id]
        except (KeyError, TypeError):
            continue
        
        res_m = {r.id[1]: r for r in chain_m.get_residues() if r.id[0] == " "}
        res_r = {r.id[1]: r for r in chain_r.get_residues() if r.id[0] == " "}
        
        for seqnum in sorted(set(res_m) & set(res_r)):
            if "CA" in res_m[seqnum] and "CA" in res_r[seqnum]:
                mob_coords.append(res_m[seqnum]["CA"].coord)
                ref_coords.append(res_r[seqnum]["CA"].coord)
    
    if not mob_coords:
        raise ValueError("No paired Cα atoms found between structure and reference")
    
    return np.asarray(mob_coords, dtype=float), np.asarray(ref_coords, dtype=float)


def _gdt_score(coords_pred: np.ndarray, coords_ref: np.ndarray, thresholds: list[float]) -> float:
    """
    Compute GDT score for given thresholds.
    
    Parameters
    ----------
    coords_pred, coords_ref : ndarray, shape (N, 3)
        Paired Cα coordinates
    thresholds : list[float]
        Distance cutoffs in Angstroms
    
    Returns
    -------
    float : GDT score (0-100)
    """
    if coords_pred.shape != coords_ref.shape or len(coords_pred) == 0:
        raise ValueError("Coordinate arrays must have matching non-zero length")
    
    # Superpose
    R, t, _ = superpose(coords_pred, coords_ref)
    rotated = coords_pred @ R.T + (coords_ref.mean(0) - coords_pred.mean(0) @ R.T)
    
    # Compute distances after superposition
    distances = np.sqrt(((rotated - coords_ref) ** 2).sum(axis=1))
    
    # Count residues within each threshold
    n_total = len(distances)
    percentages = []
    for cutoff in thresholds:
        n_within = (distances <= cutoff).sum()
        percentages.append(100.0 * n_within / n_total)
    
    # GDT is the average percentage
    return float(np.mean(percentages))


@register_metric(
    MetricSpec(
        name="structure.gdt_ts",
        category="structure",
        description="GDT-TS: Global Distance Test Total Score (avg over 1,2,4,8Å)",
        version="1.0.0",
        unit="%",
        direction="higher_better",
        requires=("structure", "reference"),
        scope="sample",
        source="PXMeter / CASP evaluation (Zemla 2003, 10.1093/nar/gkg571)",
        tags=("structure", "quality"),
    )
)
def gdt_ts(ctx: EvaluationContext) -> float:
    """
    GDT-TS (Total Score): average percentage of Cα within 1, 2, 4, 8 Å.
    
    Range: 0-100, higher is better.
    GDT_TS > 50 indicates good model quality.
    """
    mob, ref = _paired_ca_coords(ctx)
    return _gdt_score(mob, ref, thresholds=[1.0, 2.0, 4.0, 8.0])


@register_metric(
    MetricSpec(
        name="structure.gdt_ha",
        category="structure",
        description="GDT-HA: Global Distance Test High Accuracy (avg over 0.5,1,2,4Å)",
        version="1.0.0",
        unit="%",
        direction="higher_better",
        requires=("structure", "reference"),
        scope="sample",
        source="PXMeter / CASP evaluation",
        tags=("structure", "quality", "high-accuracy"),
    )
)
def gdt_ha(ctx: EvaluationContext) -> float:
    """
    GDT-HA (High Accuracy): average percentage of Cα within 0.5, 1, 2, 4 Å.
    
    Range: 0-100, higher is better.
    More stringent than GDT-TS; used for high-accuracy assessment.
    """
    mob, ref = _paired_ca_coords(ctx)
    return _gdt_score(mob, ref, thresholds=[0.5, 1.0, 2.0, 4.0])


@register_metric(
    MetricSpec(
        name="structure.gdt_1a",
        category="structure",
        description="Percentage of Cα atoms within 1Å of reference",
        version="1.0.0",
        unit="%",
        direction="higher_better",
        requires=("structure", "reference"),
        scope="sample",
        source="PXMeter / CASP evaluation",
        tags=("structure", "quality"),
    )
)
def gdt_1a(ctx: EvaluationContext) -> float:
    """Percentage of residues with Cα within 1Å after superposition."""
    mob, ref = _paired_ca_coords(ctx)
    R, t, _ = superpose(mob, ref)
    rotated = mob @ R.T + (ref.mean(0) - mob.mean(0) @ R.T)
    distances = np.sqrt(((rotated - ref) ** 2).sum(axis=1))
    return float(100.0 * (distances <= 1.0).sum() / len(distances))
