"""
Directional interface metrics: asymmetric confidence scores for interface pairs.

- confidence.ipsae_asymmetric: Bidirectional ipSAE scores (binder→target, target→binder)
- confidence.chain_pair_iptm: Per-chain-pair ipTM scores
- confidence.native_ranking_score: Native ranking confidence score
"""

from __future__ import annotations

import numpy as np

from protgauge.core.context import EvaluationContext
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric


def _protein_d0(n_qualifying: int, protein_min_d0: float = 2.0) -> float:
    """TM-score-style d0 for a reference frame, per DunbrackLab/IPSAE2."""
    n = max(int(n_qualifying), 1)
    return max(float(protein_min_d0), 1.24 * float(np.cbrt(float(n) - 15.0)) - 1.8)


def _score_direction(
    pae_block: np.ndarray, pae_cutoff: float, protein_min_d0: float = 2.0
) -> float:
    """
    Compute directional ipSAE score using PAE TM-score-like metric.

    Port of DunbrackLab/IPSAE2 score_direction: for each row i (reference frame),
    restrict to columns j with PAE[i, j] <= pae_cutoff, compute a per-row d0 from
    the count of such columns, average the TM-score-like term 1/(1+(PAE/d0)^2) over
    them, and report the maximum row average across all reference frames.
    """
    if pae_block.size == 0:
        return 0.0
    best = 0.0
    found_any = False
    for row in pae_block:
        mask = np.isfinite(row) & (row <= pae_cutoff)
        n = int(mask.sum())
        if n == 0:
            continue
        found_any = True
        d0 = _protein_d0(n, protein_min_d0)
        vals = row[mask]
        mean_term = float(np.mean(1.0 / (1.0 + (vals / d0) ** 2)))
        if mean_term > best:
            best = mean_term
    return best if found_any else 0.0


@register_metric(
    MetricSpec(
        name="confidence.ipsae_asymmetric",
        category="confidence",
        description="Bidirectional ipSAE scores (binder→target, target→binder)",
        version="1.0.0",
        unit="",
        direction="higher_better",
        requires=("confidence", "binder_chains", "target_chains"),
        scope="interface",
        source="DunbrackLab/IPSAE2",
        tags=("interface", "confidence", "directional"),
    )
)
def ipsae_asymmetric(
    ctx: EvaluationContext, pae_cutoff: float = 10.0, protein_min_d0: float = 2.0
) -> dict[str, float]:
    """
    Compute bidirectional ipSAE scores for each direction.

    Parameters
    ----------
    ctx : EvaluationContext
        Evaluation context with confidence data.
    pae_cutoff : float
        PAE cutoff threshold (default 10.0 Å).
    protein_min_d0 : float
        Minimum d0 for protein-protein interfaces (default 2.0).

    Returns
    -------
    dict[str, float]
        Dictionary with keys "binder_to_target" and "target_to_binder", each
        mapping to a float score (0-1, higher is better).
    """
    pae = np.asarray(ctx.confidence.pae, dtype=float)
    c2r = getattr(ctx.confidence, "chain_to_residue_indices", None) or {}
    if not c2r or not ctx.binder_chains or not ctx.target_chains:
        raise ValueError(
            "ipsae_asymmetric requires chain_to_residue_indices, binder_chains, "
            "and target_chains"
        )

    binder_idx: list[int] = []
    for ch in ctx.binder_chains:
        binder_idx.extend(c2r.get(ch, []))
    target_idx: list[int] = []
    for ch in ctx.target_chains:
        target_idx.extend(c2r.get(ch, []))

    if not binder_idx or not target_idx:
        raise ValueError("ipsae_asymmetric found no residues for binder/target chains")

    # Binder → Target direction
    ab_block = pae[np.ix_(binder_idx, target_idx)]
    score_ab = _score_direction(ab_block, pae_cutoff, protein_min_d0)

    # Target → Binder direction
    ba_block = pae[np.ix_(target_idx, binder_idx)]
    score_ba = _score_direction(ba_block, pae_cutoff, protein_min_d0)

    return {
        "binder_to_target": float(score_ab),
        "target_to_binder": float(score_ba),
    }


@register_metric(
    MetricSpec(
        name="confidence.chain_pair_iptm",
        category="confidence",
        description="Per-chain-pair ipTM scores (if available)",
        version="1.0.0",
        unit="",
        direction="higher_better",
        requires=("confidence",),
        scope="interface",
        source="ProtGauge",
        tags=("interface", "confidence"),
    )
)
def chain_pair_iptm(ctx: EvaluationContext) -> dict[tuple[str, str], float] | float:
    """
    Retrieve per-chain-pair ipTM scores if available.

    Falls back to scalar ipTM if per-chain data not present.

    Returns
    -------
    dict[tuple[str, str], float] | float
        Per-chain-pair ipTM mapping, or scalar ipTM as fallback.

    Raises
    ------
    ValueError
        If neither iptm_per_chain nor iptm is present in confidence.
    """
    # Try per-chain ipTM first
    iptm_per_chain = getattr(ctx.confidence, "iptm_per_chain", None)
    if iptm_per_chain is not None:
        # Convert to dict of tuple -> float
        result = {}
        if isinstance(iptm_per_chain, dict):
            for key, val in iptm_per_chain.items():
                if isinstance(key, (tuple, list)) and len(key) == 2:
                    result[tuple(key)] = float(val)
                else:
                    result[key] = float(val)
        return result if result else float(getattr(ctx.confidence, "iptm", 0.0))

    # Fall back to scalar ipTM
    iptm = getattr(ctx.confidence, "iptm", None)
    if iptm is not None:
        return float(iptm)

    raise ValueError("Neither iptm_per_chain nor iptm found in confidence")


@register_metric(
    MetricSpec(
        name="confidence.native_ranking_score",
        category="confidence",
        description="Native ranking confidence (native_ranking_score or 0.8*ipTM + 0.2*pTM)",
        version="1.0.0",
        unit="",
        direction="higher_better",
        requires=("confidence",),
        scope="sample",
        source="ProtGauge / AlphaFold2",
        tags=("confidence", "ranking"),
    )
)
def native_ranking_score(ctx: EvaluationContext) -> float:
    """
    Extract or compute native ranking score.

    If native_ranking_score attribute is present, use it directly.
    Otherwise, fall back to 0.8*ipTM + 0.2*pTM.

    Returns
    -------
    float
        Native ranking confidence score.

    Raises
    ------
    ValueError
        If neither native_ranking_score nor (iptm, ptm) are available.
    """
    # Try direct attribute
    nrs = getattr(ctx.confidence, "native_ranking_score", None)
    if nrs is not None:
        return float(nrs)

    # Fall back to formula
    iptm = getattr(ctx.confidence, "iptm", None)
    ptm = getattr(ctx.confidence, "ptm", None)

    if iptm is not None and ptm is not None:
        return float(0.8 * iptm + 0.2 * ptm)
    elif iptm is not None:
        return float(iptm)
    elif ptm is not None:
        return float(ptm)

    raise ValueError(
        "native_ranking_score requires either native_ranking_score attribute "
        "or (iptm, ptm) values in confidence"
    )
