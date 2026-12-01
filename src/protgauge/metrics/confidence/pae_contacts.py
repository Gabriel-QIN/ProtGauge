"""
PAE-based contact prediction and interface PAE min/max metrics.

Metrics:
- pae_contacts: Number of residue pairs with PAE < threshold
- interface_pae_min: Minimum PAE in interface block (best predicted contact)
- interface_pae_max: Maximum PAE in interface block (worst predicted contact)

License: Adapter code MIT; upstream AlphaFold Apache-2.0.
"""
from __future__ import annotations

import numpy as np

from protgauge.core.context import EvaluationContext
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric


def _pae_matrix(ctx: EvaluationContext) -> np.ndarray:
    pae = getattr(ctx.confidence, "pae", None)
    if pae is None:
        raise ValueError("ConfidenceRecord has no pae matrix")
    return np.asarray(pae, dtype=float)


def _interface_indices(ctx: EvaluationContext) -> tuple[list[int], list[int]]:
    c2r = getattr(ctx.confidence, "chain_to_residue_indices", None) or {}
    if not c2r:
        raise ValueError("chain_to_residue_indices missing on ConfidenceRecord")
    if not ctx.binder_chains or not ctx.target_chains:
        raise ValueError("binder_chains and target_chains must be set")

    binder_idx: list[int] = []
    for ch in ctx.binder_chains:
        binder_idx.extend(c2r.get(ch, []))
    target_idx: list[int] = []
    for ch in ctx.target_chains:
        target_idx.extend(c2r.get(ch, []))
    
    if not binder_idx or not target_idx:
        raise ValueError("empty binder or target residue index list")
    
    return binder_idx, target_idx


@register_metric(
    MetricSpec(
        name="confidence.pae_contacts",
        category="confidence",
        description="Number of predicted interface contacts (PAE < 5Å)",
        version="1.0.0",
        unit="count",
        direction="higher_better",
        requires=("confidence", "binder_chains", "target_chains"),
        scope="interface",
        source="FoldMetrics / AlphaFold2",
        tags=("interface", "confidence", "contacts"),
    )
)
def pae_contacts(ctx: EvaluationContext, threshold: float = 5.0) -> float:
    """
    Count residue pairs with PAE below threshold in the interface block.
    
    Parameters
    ----------
    threshold : float
        PAE cutoff in Angstroms (default: 5.0)
    """
    pae = _pae_matrix(ctx)
    binder_idx, target_idx = _interface_indices(ctx)
    block = pae[np.ix_(binder_idx, target_idx)]
    n_contacts = int((block < threshold).sum())
    return float(n_contacts)


@register_metric(
    MetricSpec(
        name="confidence.interface_pae_min",
        category="confidence",
        description="Minimum PAE in interface block (best predicted contact)",
        version="1.0.0",
        unit="A",
        direction="lower_better",
        requires=("confidence", "binder_chains", "target_chains"),
        scope="interface",
        source="FoldMetrics / AlphaFold2",
        tags=("interface", "confidence"),
    )
)
def interface_pae_min(ctx: EvaluationContext) -> float:
    """Minimum PAE value in the binder-target interface block."""
    pae = _pae_matrix(ctx)
    binder_idx, target_idx = _interface_indices(ctx)
    block = pae[np.ix_(binder_idx, target_idx)]
    return float(block.min())


@register_metric(
    MetricSpec(
        name="confidence.interface_pae_max",
        category="confidence",
        description="Maximum PAE in interface block (worst predicted contact)",
        version="1.0.0",
        unit="A",
        direction="lower_better",
        requires=("confidence", "binder_chains", "target_chains"),
        scope="interface",
        source="FoldMetrics / AlphaFold2",
        tags=("interface", "confidence"),
    )
)
def interface_pae_max(ctx: EvaluationContext) -> float:
    """Maximum PAE value in the binder-target interface block."""
    pae = _pae_matrix(ctx)
    binder_idx, target_idx = _interface_indices(ctx)
    block = pae[np.ix_(binder_idx, target_idx)]
    return float(block.max())


@register_metric(
    MetricSpec(
        name="confidence.pae_symmetrized",
        category="confidence",
        description="Mean of PAE(i,j) and PAE(j,i) for all pairs",
        version="1.0.0",
        unit="A",
        direction="lower_better",
        requires=("confidence",),
        scope="sample",
        source="FoldMetrics / AlphaFold2",
        tags=("confidence",),
    )
)
def pae_symmetrized(ctx: EvaluationContext) -> float:
    """
    Symmetrized PAE: mean of (PAE + PAE.T) / 2.
    
    Useful when directionality of PAE doesn't matter.
    """
    pae = _pae_matrix(ctx)
    sym = (pae + pae.T) / 2.0
    return float(sym.mean())
