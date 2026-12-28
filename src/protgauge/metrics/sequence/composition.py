"""
Sequence composition and physicochemical metrics (Biopython ProtParam).

Ported in spirit from PXDesignBench / Scaffold-Lab sequence QC checks.
"""

from __future__ import annotations

from protgauge.core.context import EvaluationContext
from protgauge.core.exceptions import DependencyNotInstalledError
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric


def _analysis(ctx: EvaluationContext):
    try:
        from Bio.SeqUtils.ProtParam import ProteinAnalysis
    except ImportError as exc:
        raise DependencyNotInstalledError("biopython", "bio") from exc
    return ProteinAnalysis(ctx.sequence)


@register_metric(
    MetricSpec(
        name="sequence.length",
        category="sequence",
        description="Number of residues in the input sequence",
        version="1.0.0",
        unit="count",
        direction="none",
        requires=("sequence",),
        scope="sample",
        source="ProtGauge",
    )
)
def length(ctx: EvaluationContext) -> float:
    from protgauge.core.exceptions import MissingInputError

    if not ctx.sequence:
        raise MissingInputError("sequence")
    return float(len(ctx.sequence))


@register_metric(
    MetricSpec(
        name="sequence.molecular_weight",
        category="sequence",
        description="Protein molecular weight",
        version="1.0.0",
        unit="Da",
        direction="none",
        requires=("sequence",),
        scope="sample",
        source="Biopython",
    )
)
def molecular_weight(ctx: EvaluationContext) -> float:
    return float(_analysis(ctx).molecular_weight())


@register_metric(
    MetricSpec(
        name="sequence.isoelectric_point",
        category="sequence",
        description="Isoelectric point (pI)",
        version="1.0.0",
        unit="pH",
        direction="none",
        requires=("sequence",),
        scope="sample",
        source="Biopython",
    )
)
def isoelectric_point(ctx: EvaluationContext) -> float:
    return float(_analysis(ctx).isoelectric_point())


@register_metric(
    MetricSpec(
        name="sequence.instability_index",
        category="sequence",
        description="Guruprasad instability index (stability predictor)",
        version="1.0.0",
        unit="",
        direction="lower_better",
        requires=("sequence",),
        scope="sample",
        source="Biopython (Guruprasad et al. 1990)",
    )
)
def instability_index(ctx: EvaluationContext) -> float:
    return float(_analysis(ctx).instability_index())


@register_metric(
    MetricSpec(
        name="sequence.gravy",
        category="sequence",
        description="Grand average of hydropathicity (GRAVY)",
        version="1.0.0",
        unit="",
        direction="none",
        requires=("sequence",),
        scope="sample",
        source="Biopython (Kyte & Doolittle 1982)",
    )
)
def gravy(ctx: EvaluationContext) -> float:
    return float(_analysis(ctx).gravy())


@register_metric(
    MetricSpec(
        name="sequence.aromaticity",
        category="sequence",
        description="Fraction of aromatic residues (F, W, Y)",
        version="1.0.0",
        unit="fraction",
        direction="none",
        requires=("sequence",),
        scope="sample",
        source="Biopython",
    )
)
def aromaticity(ctx: EvaluationContext) -> float:
    return float(_analysis(ctx).aromaticity())


@register_metric(
    MetricSpec(
        name="sequence.molar_extinction_coefficient",
        category="sequence",
        description="Molar extinction coefficient (reduced, 280 nm)",
        version="1.0.0",
        unit="M-1 cm-1",
        direction="none",
        requires=("sequence",),
        scope="sample",
        source="Biopython",
    )
)
def extinction(ctx: EvaluationContext) -> float:
    return float(_analysis(ctx).molar_extinction_coefficient()[0])
