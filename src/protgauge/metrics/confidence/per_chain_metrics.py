"""
Per-chain pLDDT metrics: confidence broken down by individual chains.

- confidence.chain_plddt: Average pLDDT per chain
- confidence.binder_plddt: Average pLDDT over all binder chains
- confidence.target_plddt: Average pLDDT over all target chains
- confidence.plddt_variance_per_chain: Variance of pLDDT within each chain
"""

from __future__ import annotations

import numpy as np

from protgauge.core.context import EvaluationContext
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric


@register_metric(
    MetricSpec(
        name="confidence.chain_plddt",
        category="confidence",
        description="Mean pLDDT per chain",
        version="1.0.0",
        unit="",
        direction="higher_better",
        requires=("confidence",),
        scope="chain",
        source="ProtGauge",
        tags=("confidence", "chain"),
    )
)
def chain_plddt(ctx: EvaluationContext) -> dict[str, float]:
    """
    Compute mean pLDDT for each chain.

    Returns
    -------
    dict[str, float]
        Mapping of chain ID to mean pLDDT value.
    """
    plddt = np.asarray(ctx.confidence.plddt, dtype=float)
    c2r = getattr(ctx.confidence, "chain_to_residue_indices", None)
    if c2r is None:
        raise ValueError("chain_to_residue_indices missing")

    result = {}
    for chain_id, residue_indices in c2r.items():
        if isinstance(residue_indices, (list, tuple)):
            idx = residue_indices
        else:
            # Handle (start, end) format
            idx = list(range(residue_indices[0], residue_indices[1]))
        result[chain_id] = float(plddt[idx].mean())

    return result


@register_metric(
    MetricSpec(
        name="confidence.binder_plddt",
        category="confidence",
        description="Mean pLDDT over all binder chains",
        version="1.0.0",
        unit="",
        direction="higher_better",
        requires=("confidence", "binder_chains"),
        scope="sample",
        source="ProtGauge",
        tags=("confidence",),
    )
)
def binder_plddt(ctx: EvaluationContext) -> float:
    """
    Compute mean pLDDT over all binder chain residues.

    Returns
    -------
    float
        Mean pLDDT for binder chains.
    """
    plddt = np.asarray(ctx.confidence.plddt, dtype=float)
    c2r = getattr(ctx.confidence, "chain_to_residue_indices", None)
    if c2r is None:
        raise ValueError("chain_to_residue_indices missing")

    binder_indices: list[int] = []
    for ch in ctx.binder_chains:
        residue_indices = c2r.get(ch, [])
        if isinstance(residue_indices, (list, tuple)):
            binder_indices.extend(residue_indices)
        else:
            binder_indices.extend(range(residue_indices[0], residue_indices[1]))

    if not binder_indices:
        raise ValueError("No residues found for binder chains")

    return float(plddt[binder_indices].mean())


@register_metric(
    MetricSpec(
        name="confidence.target_plddt",
        category="confidence",
        description="Mean pLDDT over all target chains",
        version="1.0.0",
        unit="",
        direction="higher_better",
        requires=("confidence", "target_chains"),
        scope="sample",
        source="ProtGauge",
        tags=("confidence",),
    )
)
def target_plddt(ctx: EvaluationContext) -> float:
    """
    Compute mean pLDDT over all target chain residues.

    Returns
    -------
    float
        Mean pLDDT for target chains.
    """
    plddt = np.asarray(ctx.confidence.plddt, dtype=float)
    c2r = getattr(ctx.confidence, "chain_to_residue_indices", None)
    if c2r is None:
        raise ValueError("chain_to_residue_indices missing")

    target_indices: list[int] = []
    for ch in ctx.target_chains:
        residue_indices = c2r.get(ch, [])
        if isinstance(residue_indices, (list, tuple)):
            target_indices.extend(residue_indices)
        else:
            target_indices.extend(range(residue_indices[0], residue_indices[1]))

    if not target_indices:
        raise ValueError("No residues found for target chains")

    return float(plddt[target_indices].mean())


@register_metric(
    MetricSpec(
        name="confidence.plddt_variance_per_chain",
        category="confidence",
        description="Variance of pLDDT within each chain",
        version="1.0.0",
        unit="",
        direction="none",
        requires=("confidence",),
        scope="chain",
        source="ProtGauge",
        tags=("confidence", "chain"),
    )
)
def plddt_variance_per_chain(ctx: EvaluationContext) -> dict[str, float]:
    """
    Compute pLDDT variance for each chain.

    Returns
    -------
    dict[str, float]
        Mapping of chain ID to pLDDT variance.
    """
    plddt = np.asarray(ctx.confidence.plddt, dtype=float)
    c2r = getattr(ctx.confidence, "chain_to_residue_indices", None)
    if c2r is None:
        raise ValueError("chain_to_residue_indices missing")

    result = {}
    for chain_id, residue_indices in c2r.items():
        if isinstance(residue_indices, (list, tuple)):
            idx = residue_indices
        else:
            idx = list(range(residue_indices[0], residue_indices[1]))
        result[chain_id] = float(plddt[idx].var())

    return result
