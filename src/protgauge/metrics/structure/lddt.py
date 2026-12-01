"""
lDDT (local distance difference test), ported from PXMeter / OpenStructure.

Uses thresholds [0.5, 1, 2, 4] Å.  Returns per-residue and global values.
"""
from __future__ import annotations

import numpy as np

from protgauge.core.context import EvaluationContext
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric
from protgauge.geometry.mapping import chain_mapping, atom_mapping

_THRESHOLDS = (0.5, 1.0, 2.0, 4.0)
_INCLUSION_RADIUS = 15.0


def _compute_lddt(mob_coords: np.ndarray, ref_coords: np.ndarray) -> tuple[float, np.ndarray]:
    """Return (global_lddt, per_residue_lddt) arrays."""
    # We work at atom level and treat each atom as its own entity
    n = ref_coords.shape[0]
    # Pairwise ref distances
    diff_r = ref_coords[:, None, :] - ref_coords[None, :, :]
    dist_r = np.sqrt((diff_r ** 2).sum(axis=-1))

    diff_m = mob_coords[:, None, :] - mob_coords[None, :, :]
    dist_m = np.sqrt((diff_m ** 2).sum(axis=-1))

    delta = np.abs(dist_r - dist_m)
    # Mask: only pairs within inclusion radius in reference, not same atom
    mask = (dist_r <= _INCLUSION_RADIUS) & ~np.eye(n, dtype=bool)

    scores = np.zeros(n, dtype=float)
    counts = mask.sum(axis=1).astype(float)
    for t in _THRESHOLDS:
        scores += ((delta < t) & mask).sum(axis=1)
    # Normalize
    with np.errstate(invalid="ignore"):
        per_atom = np.where(counts > 0, scores / (counts * len(_THRESHOLDS)), 0.0)

    global_lddt = float(per_atom[counts > 0].mean()) if (counts > 0).any() else 0.0
    return global_lddt, per_atom


def _paired_ca(ctx):
    mapping = chain_mapping(ctx.structure, ctx.reference)
    mob, ref = [], []
    for chain_m in ctx.structure.get_chains():
        chain_r_id = mapping.get(chain_m.id)
        if chain_r_id is None:
            continue
        try:
            chain_r = ctx.reference[0][chain_r_id]
        except (KeyError, TypeError):
            continue
        res_m = {r.id[1]: r for r in chain_m.get_residues() if r.id[0] == " " and "CA" in r}
        res_r = {r.id[1]: r for r in chain_r.get_residues() if r.id[0] == " " and "CA" in r}
        for seqnum in sorted(set(res_m) & set(res_r)):
            mob.append(res_m[seqnum]["CA"].coord)
            ref.append(res_r[seqnum]["CA"].coord)
    if not mob:
        raise ValueError("No matched Cα atoms for lDDT")
    return np.asarray(mob, dtype=float), np.asarray(ref, dtype=float)


@register_metric(
    MetricSpec(
        name="structure.lddt",
        category="structure",
        description="Global lDDT (Cα) vs reference",
        version="1.0.0",
        unit="",
        direction="higher_better",
        requires=("structure", "reference"),
        scope="sample",
        source="PXMeter / OpenStructure (Mariani et al. 2013)",
    )
)
def lddt(ctx: EvaluationContext) -> float:
    mob, ref = _paired_ca(ctx)
    g, _ = _compute_lddt(mob, ref)
    return g


@register_metric(
    MetricSpec(
        name="structure.lddt_per_residue",
        category="structure",
        description="Per-residue lDDT (Cα) vs reference",
        version="1.0.0",
        unit="",
        direction="higher_better",
        requires=("structure", "reference"),
        scope="residue",
        source="PXMeter / OpenStructure (Mariani et al. 2013)",
    )
)
def lddt_per_residue(ctx: EvaluationContext) -> list[float]:
    mob, ref = _paired_ca(ctx)
    _, per_res = _compute_lddt(mob, ref)
    return [float(v) for v in per_res]
