"""
Sequence identity vs. reference (Biopython pairwise2).
"""

from __future__ import annotations

from protgauge.core.context import EvaluationContext
from protgauge.core.exceptions import DependencyNotInstalledError
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric


@register_metric(
    MetricSpec(
        name="sequence.identity_to_reference",
        category="sequence",
        description="Global sequence identity to reference (pairwise, unweighted)",
        version="1.0.0",
        unit="fraction",
        direction="higher_better",
        requires=("sequence", "reference"),
        scope="sample",
        source="Biopython",
        tags=("recovery",),
    )
)
def identity_to_reference(ctx: EvaluationContext) -> float:
    try:
        from Bio import pairwise2
    except ImportError as exc:
        raise DependencyNotInstalledError("biopython", "bio") from exc

    ref_seq = ctx.metadata.get("reference_sequence")
    if not ref_seq:
        # Try extracting from reference structure
        ref_seq = _reference_sequence(ctx.reference)
    if not ref_seq:
        raise ValueError(
            "reference_sequence not set in metadata and reference structure "
            "has no protein sequence"
        )

    aln = pairwise2.align.globalxx(ctx.sequence, ref_seq)
    if not aln:
        raise ValueError("Alignment failed")
    best = max(aln, key=lambda a: a.score)
    matches = sum(a == b for a, b in zip(best.seqA, best.seqB) if a == b and a != "-")
    return float(matches) / max(len(ctx.sequence), len(ref_seq))


def _reference_sequence(reference) -> str | None:
    if reference is None:
        return None
    try:
        from Bio.PDB import PPBuilder

        ppb = PPBuilder()
        seqs = [
            str(p.get_sequence()) for c in reference.get_chains() for p in ppb.build_peptides(c)
        ]
        return "".join(seqs) if seqs else None
    except Exception:
        return None
