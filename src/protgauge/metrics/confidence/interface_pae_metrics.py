"""
Interface PAE metrics: predicted alignment error metrics for interface regions.

- confidence.interface_pae_matrix: Cross-chain PAE matrix for interface
"""

from __future__ import annotations

import numpy as np

from protgauge.core.context import EvaluationContext
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric


@register_metric(
    MetricSpec(
        name="confidence.interface_pae_matrix",
        category="confidence",
        description="Cross-chain PAE matrix (binder vs target)",
        version="1.0.0",
        unit="A",
        direction="lower_better",
        requires=("confidence", "binder_chains", "target_chains"),
        scope="interface",
        source="ProtGauge / AlphaFold2",
        tags=("interface", "confidence", "pae"),
    )
)
def interface_pae_matrix(ctx: EvaluationContext) -> list[list[float]]:
    """
    Extract the cross-chain PAE matrix for interface.

    Parameters
    ----------
    ctx : EvaluationContext
        Evaluation context with confidence data.

    Returns
    -------
    list[list[float]]
        2D matrix of PAE values, with rows indexed by binder residues and
        columns indexed by target residues.

    Raises
    ------
    ValueError
        If PAE matrix or chain indices are missing.
    """
    pae = np.asarray(ctx.confidence.pae, dtype=float)
    c2r = getattr(ctx.confidence, "chain_to_residue_indices", None)
    if c2r is None:
        raise ValueError("chain_to_residue_indices missing")

    # Collect binder and target residue indices
    binder_idx: list[int] = []
    for ch in ctx.binder_chains:
        residue_indices = c2r.get(ch, [])
        if isinstance(residue_indices, (list, tuple)):
            binder_idx.extend(residue_indices)
        else:
            binder_idx.extend(range(residue_indices[0], residue_indices[1]))

    target_idx: list[int] = []
    for ch in ctx.target_chains:
        residue_indices = c2r.get(ch, [])
        if isinstance(residue_indices, (list, tuple)):
            target_idx.extend(residue_indices)
        else:
            target_idx.extend(range(residue_indices[0], residue_indices[1]))

    if not binder_idx or not target_idx:
        raise ValueError("Missing binder or target residues")

    # Extract cross-chain block
    block = pae[np.ix_(binder_idx, target_idx)]

    # Convert to list of lists for JSON serialization
    return [[float(v) for v in row] for row in block]
