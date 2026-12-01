"""Multi-model consensus metrics.

Measures agreement across multiple structure predictions for the same sample.
Ported from: FoldMetrics multi-model analysis (BSD-3-Clause).
See THIRD_PARTY_NOTICES.md.
"""
from __future__ import annotations

import numpy as np

from protgauge.core import EvaluationContext, MetricSpec, register_metric
from protgauge.core.exceptions import MissingInputError


def _pae_matrix(confidence) -> np.ndarray | None:
    return getattr(confidence, "pae", None)


@register_metric(
    MetricSpec(
        name="consensus.pae_agreement",
        category="consensus",
        description=(
            "Mean absolute difference in PAE matrices across multiple model predictions. "
            "Requires ctx.properties['consensus.confidence_records'] as list of ConfidenceRecord."
        ),
        version="1.0.0",
        unit="Å",
        direction="lower_better",
        requires=("confidence",),
        scope="sample",
        source="FoldMetrics (BSD-3-Clause)",
        tags=("multi-model",),
    )
)
def pae_agreement(ctx: EvaluationContext) -> float:
    """Mean |PAE_i - PAE_j| averaged over all pairs of models and all positions."""
    records = ctx.properties.get("consensus.confidence_records")
    if not records or len(records) < 2:
        raise MissingInputError(
            "consensus.confidence_records (list of >=2 ConfidenceRecord objects)"
        )

    matrices = [_pae_matrix(r) for r in records]
    matrices = [m for m in matrices if m is not None]
    if len(matrices) < 2:
        raise MissingInputError("PAE matrices in confidence_records")

    n = len(matrices)
    diffs = []
    for i in range(n):
        for j in range(i + 1, n):
            m1, m2 = matrices[i], matrices[j]
            s = min(m1.shape[0], m2.shape[0])
            diffs.append(float(np.mean(np.abs(m1[:s, :s] - m2[:s, :s]))))

    return float(np.mean(diffs))


@register_metric(
    MetricSpec(
        name="consensus.plddt_std",
        category="consensus",
        description=(
            "Mean per-residue standard deviation of pLDDT across multiple model predictions. "
            "Requires ctx.properties['consensus.confidence_records'] as list of ConfidenceRecord."
        ),
        version="1.0.0",
        unit="",
        direction="lower_better",
        requires=("confidence",),
        scope="sample",
        source="FoldMetrics (BSD-3-Clause)",
        tags=("multi-model",),
    )
)
def plddt_std(ctx: EvaluationContext) -> float:
    """Mean per-residue pLDDT std across ensemble."""
    records = ctx.properties.get("consensus.confidence_records")
    if not records or len(records) < 2:
        raise MissingInputError("consensus.confidence_records")

    plddt_arrs = [
        getattr(r, "plddt", None) for r in records
    ]
    plddt_arrs = [a for a in plddt_arrs if a is not None]
    if len(plddt_arrs) < 2:
        raise MissingInputError("pLDDT arrays in confidence_records")

    min_len = min(len(a) for a in plddt_arrs)
    stacked = np.stack([a[:min_len] for a in plddt_arrs], axis=0)
    return float(np.mean(np.std(stacked, axis=0)))


@register_metric(
    MetricSpec(
        name="consensus.calpha_rmsd_spread",
        category="consensus",
        description=(
            "Mean pairwise Cα RMSD across multiple structure predictions of same sample. "
            "Requires ctx.properties['consensus.structures'] as list of Bio.PDB structures."
        ),
        version="1.0.0",
        unit="Å",
        direction="lower_better",
        requires=("structure",),
        scope="sample",
        source="FoldMetrics (BSD-3-Clause)",
        tags=("multi-model",),
    )
)
def calpha_rmsd_spread(ctx: EvaluationContext) -> float:
    """Mean pairwise Cα RMSD across model ensemble."""
    structures = ctx.properties.get("consensus.structures")
    if not structures or len(structures) < 2:
        raise MissingInputError("consensus.structures (list of >=2 structures)")

    def _ca_coords(struct) -> np.ndarray:
        pts = []
        for model in struct:
            for chain in model:
                for residue in chain:
                    if residue.id[0] != " ":
                        continue
                    if "CA" in residue:
                        pts.append(residue["CA"].get_vector().get_array())
        return np.array(pts)

    from protgauge.geometry.alignment import rmsd_after_superpose

    n = len(structures)
    rmsds = []
    for i in range(n):
        for j in range(i + 1, n):
            ca_i = _ca_coords(structures[i])
            ca_j = _ca_coords(structures[j])
            k = min(len(ca_i), len(ca_j))
            if k < 2:
                continue
            rmsds.append(rmsd_after_superpose(ca_i[:k], ca_j[:k]))

    return float(np.mean(rmsds)) if rmsds else 0.0
