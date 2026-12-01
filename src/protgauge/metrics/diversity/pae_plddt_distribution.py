"""Distribution statistics for PAE and pLDDT scores.

Computes mean, std, percentiles for confidence score distributions.
License: MIT (ProtGauge).
"""
from __future__ import annotations

import numpy as np

from protgauge.core import EvaluationContext, MetricSpec, register_metric
from protgauge.core.exceptions import MissingInputError


@register_metric(
    MetricSpec(
        name="diversity.pae_distribution",
        category="diversity",
        description=(
            "PAE value distribution statistics: mean, std, percentiles, min, max"
        ),
        version="1.0.0",
        unit="",
        direction="none",
        requires=("confidence",),
        scope="sample",
        source="ProtGauge / Confidence distribution",
        tags=("diversity", "confidence"),
    )
)
def pae_distribution(ctx: EvaluationContext) -> dict:
    """PAE distribution statistics.
    
    Returns dict with keys:
    - mean: mean PAE
    - std: standard deviation
    - min, max: range
    - q25, q50, q75: 25th, 50th, 75th percentiles
    """
    if ctx.confidence is None:
        raise MissingInputError("confidence")
    
    pae = getattr(ctx.confidence, "pae", None)
    if pae is None:
        raise MissingInputError("confidence.pae (PAE matrix)")
    
    pae_array = np.asarray(pae, dtype=float)
    
    # Only consider off-diagonal elements (inter-residue PAE)
    flat_pae = pae_array[~np.eye(pae_array.shape[0], dtype=bool)]
    
    if len(flat_pae) == 0:
        return {
            "mean": 0.0,
            "std": 0.0,
            "min": 0.0,
            "max": 0.0,
            "q25": 0.0,
            "q50": 0.0,
            "q75": 0.0,
        }
    
    return {
        "mean": float(np.mean(flat_pae)),
        "std": float(np.std(flat_pae)),
        "min": float(np.min(flat_pae)),
        "max": float(np.max(flat_pae)),
        "q25": float(np.percentile(flat_pae, 25)),
        "q50": float(np.percentile(flat_pae, 50)),
        "q75": float(np.percentile(flat_pae, 75)),
    }


@register_metric(
    MetricSpec(
        name="diversity.plddt_distribution",
        category="diversity",
        description=(
            "pLDDT value distribution statistics and high-confidence fraction (>70)"
        ),
        version="1.0.0",
        unit="",
        direction="none",
        requires=("confidence",),
        scope="sample",
        source="ProtGauge / Confidence distribution",
        tags=("diversity", "confidence"),
    )
)
def plddt_distribution(ctx: EvaluationContext) -> dict:
    """pLDDT distribution statistics.
    
    Returns dict with keys:
    - mean, std, min, max: basic statistics
    - q25, q50, q75: percentiles
    - high_confidence_fraction: fraction with pLDDT > 70
    """
    if ctx.confidence is None:
        raise MissingInputError("confidence")
    
    plddt = getattr(ctx.confidence, "plddt", None)
    if plddt is None:
        raise MissingInputError("confidence.plddt")
    
    plddt_array = np.asarray(plddt, dtype=float)
    
    if len(plddt_array) == 0:
        return {
            "mean": 0.0,
            "std": 0.0,
            "min": 0.0,
            "max": 0.0,
            "q25": 0.0,
            "q50": 0.0,
            "q75": 0.0,
            "high_confidence_fraction": 0.0,
        }
    
    high_conf = np.sum(plddt_array > 70) / len(plddt_array)
    
    return {
        "mean": float(np.mean(plddt_array)),
        "std": float(np.std(plddt_array)),
        "min": float(np.min(plddt_array)),
        "max": float(np.max(plddt_array)),
        "q25": float(np.percentile(plddt_array, 25)),
        "q50": float(np.percentile(plddt_array, 50)),
        "q75": float(np.percentile(plddt_array, 75)),
        "high_confidence_fraction": float(high_conf),
    }
