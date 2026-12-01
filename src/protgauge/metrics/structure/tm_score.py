"""
TM-score metric (structure vs reference).
"""
from __future__ import annotations

import numpy as np

from protgauge.core.context import EvaluationContext
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric
from protgauge.geometry.alignment import tm_score as _tm_score
from protgauge.geometry.mapping import chain_mapping, atom_mapping


def _paired_ca(ctx: EvaluationContext):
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
        raise ValueError("No matched Cα atoms for TM-score")
    return np.asarray(mob, dtype=float), np.asarray(ref, dtype=float)


@register_metric(
    MetricSpec(
        name="structure.tm_score",
        category="structure",
        description="TM-score of predicted model vs reference",
        version="1.0.0",
        unit="",
        direction="higher_better",
        requires=("structure", "reference"),
        scope="sample",
        source="PXMeter / Zhang & Skolnick 2004",
    )
)
def tm_score(ctx: EvaluationContext) -> float:
    mob, ref = _paired_ca(ctx)
    ref_len = sum(
        1 for r in ctx.reference.get_residues() if r.id[0] == " " and "CA" in r
    )
    return _tm_score(mob, ref, length=ref_len)
