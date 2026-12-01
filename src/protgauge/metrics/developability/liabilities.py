"""
Sequence-level developability liabilities (D06, sequence half).

No structure required. Pure regex / position-scan motif detectors over the
amino-acid sequence. Every motif rule is documented explicitly; nothing is
invented silently.

Motif definitions
------------------
- N-glycosylation sequon: N-X-[S/T], X != P. Standard Asn-linked
  glycosylation consensus motif (Gavel & von Heijne 1990, Protein Eng
  3:433-442).
- Oxidation-susceptible residues: M (methionine) and W (tryptophan) — the
  two residues most commonly oxidized under typical storage/formulation
  stress (well-established in biopharmaceutical developability QC
  literature, e.g. Manning et al. 2010 Pharm Res 27:544-575). Reported as
  positions/counts only, not a severity prediction.
- Deamidation motif: N-G and N-S (asparagine followed by Gly or Ser) —
  the two classic deamidation-prone dipeptide motifs documented in
  Robinson & Robinson (2001) PNAS 98:4367-4372 and widely used in
  antibody developability screening. Reported as positions/counts only.
No clipping motif is implemented: the handoff instructs "only if explicitly
defined somewhere — otherwise skip rather than invent", and no single
established universal clipping consensus motif exists in the literature
(clipping susceptibility is structure/context dependent); this is therefore
intentionally omitted rather than fabricated.
"""
from __future__ import annotations

import re

from protgauge.core.context import EvaluationContext
from protgauge.core.exceptions import MissingInputError
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric

_NGLYC_PATTERN = re.compile(r"N[^P][ST]")
_DEAMIDATION_PATTERN = re.compile(r"N[GS]")


def _get_sequence(ctx: EvaluationContext) -> str:
    if ctx.sequence:
        return ctx.sequence.upper()
    raise MissingInputError("sequence")


@register_metric(
    MetricSpec(
        name="developability.cysteine_count",
        category="developability",
        description="Number of cysteine residues in the sequence",
        version="1.0.0",
        unit="count",
        direction="none",
        requires=("sequence",),
        scope="sample",
        source="ProtGauge",
    )
)
def cysteine_count(ctx: EvaluationContext) -> float:
    seq = _get_sequence(ctx)
    return float(seq.count("C"))


@register_metric(
    MetricSpec(
        name="developability.n_glycosylation_site_count",
        category="developability",
        description=(
            "Count of N-X-[S/T] (X != P) N-linked glycosylation sequons"
        ),
        version="1.0.0",
        unit="count",
        direction="none",
        requires=("sequence",),
        scope="sample",
        source="Gavel & von Heijne (1990), Protein Eng 3:433-442",
    )
)
def n_glycosylation_site_count(ctx: EvaluationContext) -> float:
    seq = _get_sequence(ctx)
    return float(len(_NGLYC_PATTERN.findall(seq)))


@register_metric(
    MetricSpec(
        name="developability.oxidation_prone_residue_count",
        category="developability",
        description="Count of methionine (M) and tryptophan (W) residues (oxidation-susceptible)",
        version="1.0.0",
        unit="count",
        direction="lower_better",
        requires=("sequence",),
        scope="sample",
        source="Manning et al. (2010), Pharm Res 27:544-575",
    )
)
def oxidation_prone_residue_count(ctx: EvaluationContext) -> float:
    seq = _get_sequence(ctx)
    return float(seq.count("M") + seq.count("W"))


@register_metric(
    MetricSpec(
        name="developability.deamidation_motif_count",
        category="developability",
        description="Count of N-G / N-S deamidation-prone dipeptide motifs",
        version="1.0.0",
        unit="count",
        direction="lower_better",
        requires=("sequence",),
        scope="sample",
        source="Robinson & Robinson (2001), PNAS 98:4367-4372",
    )
)
def deamidation_motif_count(ctx: EvaluationContext) -> float:
    seq = _get_sequence(ctx)
    return float(len(_DEAMIDATION_PATTERN.findall(seq)))
