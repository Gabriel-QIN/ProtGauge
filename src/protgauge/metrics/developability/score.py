"""Developability metrics: charge, hydrophobicity, solubility proxies.

Ported from: PXDesignBench (Apache-2.0) and FoldMetrics.
See THIRD_PARTY_NOTICES.md.
"""

from __future__ import annotations

from protgauge.core import EvaluationContext, MetricSpec, register_metric
from protgauge.core.exceptions import MissingInputError

# Biopython ProtParam does the heavy lifting here
_ACIDIC = ("D", "E")
_BASIC = ("K", "R", "H")


def _get_sequence(ctx: EvaluationContext) -> str:
    if ctx.sequence:
        return ctx.sequence
    raise MissingInputError("sequence")


@register_metric(
    MetricSpec(
        name="developability.net_charge",
        category="developability",
        description="Estimated net charge at pH 7 (D/E = -1, K/r = +1, H = +0.1)",
        version="1.0.0",
        unit="e",
        direction="none",
        requires=("sequence",),
        scope="sample",
        source="PXDesignBench (Apache-2.0)",
    )
)
def net_charge(ctx: EvaluationContext) -> float:
    """Simple pH-7 net charge estimate."""
    seq = _get_sequence(ctx).upper()
    charge = 0.0
    for aa in seq:
        if aa in _ACIDIC:
            charge -= 1.0
        elif aa in ("K", "R"):
            charge += 1.0
        elif aa == "H":
            charge += 0.1
    # N-/C-termini
    if len(seq) > 0:
        charge += 0.5 - 0.5  # termini approximately cancel
    return charge


@register_metric(
    MetricSpec(
        name="developability.fraction_negative",
        category="developability",
        description="Fraction of acidic residues (D, E)",
        version="1.0.0",
        unit="",
        direction="none",
        requires=("sequence",),
        scope="sample",
        source="PXDesignBench (Apache-2.0)",
    )
)
def fraction_negative(ctx: EvaluationContext) -> float:
    seq = _get_sequence(ctx).upper()
    if not seq:
        return 0.0
    return sum(1 for a in seq if a in _ACIDIC) / len(seq)


@register_metric(
    MetricSpec(
        name="developability.fraction_positive",
        category="developability",
        description="Fraction of basic residues (K, R)",
        version="1.0.0",
        unit="",
        direction="none",
        requires=("sequence",),
        scope="sample",
        source="PXDesignBench (Apache-2.0)",
    )
)
def fraction_positive(ctx: EvaluationContext) -> float:
    seq = _get_sequence(ctx).upper()
    if not seq:
        return 0.0
    return sum(1 for a in seq if a in ("K", "R")) / len(seq)


@register_metric(
    MetricSpec(
        name="developability.gravy",
        category="developability",
        description="GRAVY hydrophobicity score (Kyte & Doolittle)",
        version="1.0.0",
        unit="",
        direction="lower_better",
        requires=("sequence",),
        scope="sample",
        source="Biopython ProtParam / FoldMetrics",
    )
)
def developability_gravy(ctx: EvaluationContext) -> float:
    from Bio.SeqUtils.ProtParam import ProteinAnalysis

    seq = _get_sequence(ctx)
    return float(ProteinAnalysis(seq).gravy())


@register_metric(
    MetricSpec(
        name="developability.molar_extinction",
        category="developability",
        description="Molar extinction coefficient at 280 nm (reduced cysteines)",
        version="1.0.0",
        unit="M^-1 cm^-1",
        direction="none",
        requires=("sequence",),
        scope="sample",
        source="Biopython ProtParam / PXDesignBench",
    )
)
def molar_extinction(ctx: EvaluationContext) -> float:
    from Bio.SeqUtils.ProtParam import ProteinAnalysis

    seq = _get_sequence(ctx)
    return float(ProteinAnalysis(seq).molar_extinction_coefficient()[0])
