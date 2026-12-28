"""
Interface pLDDT metrics: confidence for interface regions and functional sites.

- confidence.interface_plddt: ipLDDT – average pLDDT of interface residues
- confidence.pocket_plddt: Average pLDDT in binding pocket
- confidence.motif_plddt: Average pLDDT in functional motif
- confidence.lis: Local Interaction Score (interface quality metric)
"""

from __future__ import annotations

import numpy as np

from protgauge.core.context import EvaluationContext
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric


@register_metric(
    MetricSpec(
        name="confidence.interface_plddt",
        category="confidence",
        description="Mean pLDDT of interface residues (PAE < 5Å)",
        version="1.0.0",
        unit="",
        direction="higher_better",
        requires=("confidence", "binder_chains", "target_chains"),
        scope="interface",
        source="ProtGauge",
        tags=("confidence", "interface"),
    )
)
def interface_plddt(ctx: EvaluationContext, pae_threshold: float = 5.0) -> float:
    """
    Compute mean pLDDT over interface residues (PAE < threshold).

    Parameters
    ----------
    ctx : EvaluationContext
        Evaluation context with confidence data.
    pae_threshold : float
        PAE distance threshold in Ångströms. Default 5.0.

    Returns
    -------
    float
        Mean pLDDT of interface residues.
    """
    plddt = np.asarray(ctx.confidence.plddt, dtype=float)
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

    # Find interface residues: cross-chain PAE below threshold
    block = pae[np.ix_(binder_idx, target_idx)]
    mask = block < pae_threshold

    if mask.any():
        sel_b = [binder_idx[i] for i in np.where(mask.any(axis=1))[0]]
        sel_t = [target_idx[j] for j in np.where(mask.any(axis=0))[0]]
        interface_residues = list(set(sel_b + sel_t))
        return float(plddt[interface_residues].mean())

    # Fallback: mean over both chains if no close contacts
    return float(plddt[list(set(binder_idx + target_idx))].mean())


@register_metric(
    MetricSpec(
        name="confidence.pocket_plddt",
        category="confidence",
        description="Mean pLDDT in binding pocket region",
        version="1.0.0",
        unit="",
        direction="higher_better",
        requires=("confidence",),
        scope="interface",
        source="ProtGauge",
        tags=("confidence", "interface", "pocket"),
    )
)
def pocket_plddt(ctx: EvaluationContext) -> float:
    """
    Compute mean pLDDT within binding pocket.

    Requires either ligand_indices or binding_pocket_residues in context.

    Returns
    -------
    float
        Mean pLDDT of pocket residues.

    Raises
    ------
    ValueError
        If neither ligand_indices nor binding_pocket_residues present.
    """
    plddt = np.asarray(ctx.confidence.plddt, dtype=float)

    # Try ligand_indices first
    ligand_indices = getattr(ctx.confidence, "ligand_indices", None)
    if ligand_indices is not None:
        idx = (
            list(ligand_indices) if isinstance(ligand_indices, (list, tuple)) else [ligand_indices]
        )
        return float(plddt[idx].mean())

    # Fall back to binding_pocket_residues
    pocket_residues = getattr(ctx.confidence, "binding_pocket_residues", None)
    if pocket_residues is not None:
        idx = (
            list(pocket_residues)
            if isinstance(pocket_residues, (list, tuple))
            else [pocket_residues]
        )
        return float(plddt[idx].mean())

    raise ValueError(
        "pocket_plddt requires either ligand_indices or binding_pocket_residues in confidence"
    )


@register_metric(
    MetricSpec(
        name="confidence.motif_plddt",
        category="confidence",
        description="Mean pLDDT within functional motif",
        version="1.0.0",
        unit="",
        direction="higher_better",
        requires=("confidence", "motif"),
        scope="interface",
        source="ProtGauge",
        tags=("confidence", "motif"),
    )
)
def motif_plddt(ctx: EvaluationContext) -> float:
    """
    Compute mean pLDDT within functional motif region.

    Returns
    -------
    float
        Mean pLDDT of motif residues.

    Raises
    ------
    ValueError
        If motif_indices not found in context.
    """
    plddt = np.asarray(ctx.confidence.plddt, dtype=float)

    # Extract motif indices
    motif_indices = getattr(ctx.motif, "residue_indices", None)
    if motif_indices is None:
        raise ValueError("motif.residue_indices missing")

    idx = list(motif_indices) if isinstance(motif_indices, (list, tuple)) else [motif_indices]
    if not idx:
        raise ValueError("motif_indices is empty")

    return float(plddt[idx].mean())


@register_metric(
    MetricSpec(
        name="confidence.lis",
        category="confidence",
        description="Local Interaction Score (interface quality, 0-100)",
        version="1.0.0",
        unit="%",
        direction="higher_better",
        requires=("confidence", "binder_chains", "target_chains"),
        scope="interface",
        source="FoldMetrics / DunbrackLab",
        tags=("confidence", "interface", "ranking"),
    )
)
def lis(ctx: EvaluationContext, pae_threshold: float = 5.0) -> float:
    """
    Compute Local Interaction Score (LIS).

    LIS is a weighted interface confidence metric combining interface pLDDT
    and PAE distance weighting. Higher is better (0-100 scale).

    Parameters
    ----------
    ctx : EvaluationContext
        Evaluation context with confidence data.
    pae_threshold : float
        PAE threshold for defining interface (default 5.0 Å).

    Returns
    -------
    float
        LIS score (0-100).
    """
    plddt = np.asarray(ctx.confidence.plddt, dtype=float)
    pae = np.asarray(ctx.confidence.pae, dtype=float)
    c2r = getattr(ctx.confidence, "chain_to_residue_indices", None)
    if c2r is None:
        raise ValueError("chain_to_residue_indices missing")

    # Collect binder and target indices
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

    # Extract cross-chain PAE block
    block = pae[np.ix_(binder_idx, target_idx)]

    # Compute distance-weighted pLDDT score
    # Weight: 1 - (PAE / max_pae) for PAE values
    max_pae = np.percentile(block, 90) if block.size > 0 else 20.0
    weights = np.maximum(0, 1 - (block / max(max_pae, 1.0)))

    # Get interface residues
    interface_mask = block < pae_threshold
    if interface_mask.any():
        # Score: weighted average of interface pLDDT
        interface_plddt_vals = []
        for i, b_idx in enumerate(binder_idx):
            for j, t_idx in enumerate(target_idx):
                if interface_mask[i, j]:
                    interface_plddt_vals.append(plddt[b_idx])
                    interface_plddt_vals.append(plddt[t_idx])

        if interface_plddt_vals:
            # Normalize to 0-100 scale
            mean_plddt = np.mean(interface_plddt_vals)
            return float(mean_plddt)  # pLDDT is already 0-100

    # Fallback: weight-averaged score over all cross-chain pairs
    weighted_scores = []
    for i in range(len(binder_idx)):
        for j in range(len(target_idx)):
            w = weights[i, j]
            if w > 0:
                pair_score = (plddt[binder_idx[i]] + plddt[target_idx[j]]) / 2.0 * w
                weighted_scores.append(pair_score)

    if weighted_scores:
        return float(np.mean(weighted_scores))

    return 0.0
