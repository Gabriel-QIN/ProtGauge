"""
Novelty metrics: sequence and structure novelty assessment.

Measures how different a design is from known proteins.
Useful for assessing de novo design originality.

License: Adapter code MIT.
"""
from __future__ import annotations

import numpy as np

from protgauge.core.context import EvaluationContext
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric


@register_metric(
    MetricSpec(
        name="novelty.sequence_novelty",
        category="novelty",
        description="Sequence novelty: 1 - max BLAST identity to known proteins",
        version="1.0.0",
        unit="",
        direction="higher_better",
        requires=("sequence",),
        scope="sample",
        source="ProtGauge / BLAST-based novelty",
        tags=("novelty", "sequence"),
    )
)
def sequence_novelty(ctx: EvaluationContext) -> float:
    """
    Sequence novelty score.
    
    Requires ctx.metadata['blast_max_identity'] (0-1) from BLAST search.
    Returns 1 - max_identity.
    
    High novelty (>0.5) indicates <50% identity to any known protein.
    """
    max_identity = ctx.metadata.get("blast_max_identity")
    
    if max_identity is None:
        raise ValueError(
            "novelty.sequence_novelty requires metadata['blast_max_identity'] "
            "(run BLAST first and store max identity as 0-1 fraction)"
        )
    
    novelty = 1.0 - float(max_identity)
    return max(0.0, min(1.0, novelty))


@register_metric(
    MetricSpec(
        name="novelty.structure_novelty",
        category="novelty",
        description="Structure novelty: 1 - max TM-score to PDB structures",
        version="1.0.0",
        unit="",
        direction="higher_better",
        requires=("structure",),
        scope="sample",
        source="ProtGauge / TM-align based novelty",
        tags=("novelty", "structure"),
    )
)
def structure_novelty(ctx: EvaluationContext) -> float:
    """
    Structural novelty score.
    
    Requires ctx.metadata['pdb_max_tmscore'] (0-1) from structural search.
    Returns 1 - max_tmscore.
    
    High novelty (>0.5) indicates TM-score <0.5 to any known fold.
    """
    max_tmscore = ctx.metadata.get("pdb_max_tmscore")
    
    if max_tmscore is None:
        raise ValueError(
            "novelty.structure_novelty requires metadata['pdb_max_tmscore'] "
            "(run TM-align/Foldseek search and store max TM-score)"
        )
    
    novelty = 1.0 - float(max_tmscore)
    return max(0.0, min(1.0, novelty))


@register_metric(
    MetricSpec(
        name="novelty.combined_novelty",
        category="novelty",
        description="Combined sequence and structure novelty (geometric mean)",
        version="1.0.0",
        unit="",
        direction="higher_better",
        requires=("sequence", "structure"),
        scope="sample",
        source="ProtGauge / Combined novelty assessment",
        tags=("novelty",),
    )
)
def combined_novelty(ctx: EvaluationContext) -> float:
    """
    Combined novelty: geometric mean of sequence and structure novelty.
    
    Requires both blast_max_identity and pdb_max_tmscore in metadata.
    Returns sqrt(seq_novelty * struct_novelty).
    """
    seq_nov = sequence_novelty(ctx)
    struct_nov = structure_novelty(ctx)
    
    return float(np.sqrt(seq_nov * struct_nov))
