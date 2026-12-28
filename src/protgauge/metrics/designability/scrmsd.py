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
from protgauge.core.exceptions import MissingInputError
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric
from protgauge.geometry.alignment import rmsd_after_superpose
from protgauge.geometry.alignment import tm_score as _tm
from protgauge.geometry.mapping import chain_mapping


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
    ref_len = sum(1 for r in ctx.reference.get_residues() if r.id[0] == " " and "CA" in r)
    return _tm(mob, ref, length=ref_len)


def _mean_plddt_100(confidence) -> float | None:
    plddt = getattr(confidence, "plddt", None)
    if plddt is None:
        return None
    arr = np.asarray(plddt, dtype=float)
    if arr.size == 0:
        return None
    mean_val = float(np.nanmean(arr))
    if mean_val <= 1.0 and float(np.nanmax(arr)) <= 1.0:
        mean_val *= 100.0
    return mean_val


@register_metric(
    MetricSpec(
        name="designability.sc_plddt",
        category="designability",
        description="Mean self-consistency pLDDT of the refolded structure (0-100 scale)",
        version="1.0.0",
        unit="pLDDT",
        direction="higher_better",
        requires=("confidence",),
        scope="sample",
        source="ProtGauge / RFdiffusion",
        tags=("designability", "confidence"),
    )
)
def sc_plddt(ctx: EvaluationContext) -> float:
    mean_val = _mean_plddt_100(ctx.confidence)
    if mean_val is None:
        raise MissingInputError("confidence.plddt")
    return mean_val


@register_metric(
    MetricSpec(
        name="designability.sc_pae",
        category="designability",
        description="Mean self-consistency PAE of the refolded structure",
        version="1.0.0",
        unit="A",
        direction="lower_better",
        requires=("confidence",),
        scope="sample",
        source="ProtGauge / RFdiffusion",
        tags=("designability", "confidence"),
    )
)
def sc_pae(ctx: EvaluationContext) -> float:
    pae = getattr(ctx.confidence, "pae", None)
    if pae is None:
        raise MissingInputError("confidence.pae")
    arr = np.asarray(pae, dtype=float)
    if arr.size == 0:
        raise MissingInputError("confidence.pae")
    return float(np.nanmean(arr))


@register_metric(
    MetricSpec(
        name="designability.designable",
        category="designability",
        description=(
            "Binary designability flag: 1.0 if scRMSD <= threshold (default 2.0 A) "
            "and (if confidence provided) mean pLDDT >= 70.0, else 0.0"
        ),
        version="1.0.0",
        unit="bool",
        direction="higher_better",
        requires=("structure", "reference"),
        scope="sample",
        source="RFdiffusion / PXDesignBench",
        tags=("designability",),
    )
)
def designable(
    ctx: EvaluationContext,
    rmsd_threshold: float | None = None,
    plddt_threshold: float | None = None,
) -> float:
    if rmsd_threshold is None:
        rmsd_threshold = float(ctx.properties.get("designability.rmsd_threshold", 2.0))
    if plddt_threshold is None:
        plddt_threshold = float(ctx.properties.get("designability.plddt_threshold", 70.0))

    val_rmsd = scrmsd(ctx)
    if val_rmsd > rmsd_threshold:
        return 0.0
    if ctx.confidence is not None:
        mean_plddt = _mean_plddt_100(ctx.confidence)
        if mean_plddt is not None and mean_plddt < plddt_threshold:
            return 0.0
    return 1.0
