"""
Self-consistency RMSD (scRMSD) and scTM metrics.

The design pipeline is:
  1. Take a designed sequence.
  2. Predict its structure with ESMFold / AF2 (the prediction is provided by
     the user as ``context.structure``).
  3. Compare to the design backbone (``context.reference``).

Ported from PXDesignBench / Scaffold-Lab (Apache-2.0 / MIT).
"""
from __future__ import annotations

import numpy as np

from protgauge.core.context import EvaluationContext
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric
from protgauge.geometry.alignment import rmsd_after_superpose, tm_score as _tm
from protgauge.geometry.mapping import chain_mapping, atom_mapping


def _ca_pairs(ctx: EvaluationContext):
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
        raise ValueError("No shared Cα positions for scRMSD")
    return np.asarray(mob, dtype=float), np.asarray(ref, dtype=float)


@register_metric(
    MetricSpec(
        name="designability.scrmsd",
        category="designability",
        description="Self-consistency RMSD (predicted vs design backbone)",
        version="1.0.0",
        unit="A",
        direction="lower_better",
        requires=("structure", "reference"),
        scope="sample",
        source="PXDesignBench / Scaffold-Lab",
        tags=("designability",),
    )
)
def scrmsd(ctx: EvaluationContext) -> float:
    mob, ref = _ca_pairs(ctx)
    return rmsd_after_superpose(mob, ref)


@register_metric(
    MetricSpec(
        name="designability.sc_tm",
        category="designability",
        description="Self-consistency TM-score (predicted vs design backbone)",
        version="1.0.0",
        unit="",
        direction="higher_better",
        requires=("structure", "reference"),
        scope="sample",
        source="PXDesignBench / Scaffold-Lab",
        tags=("designability",),
    )
)
def sc_tm(ctx: EvaluationContext) -> float:
    mob, ref = _ca_pairs(ctx)
    ref_len = sum(
        1 for r in ctx.reference.get_residues() if r.id[0] == " " and "CA" in r
    )
    return _tm(mob, ref, length=ref_len)
