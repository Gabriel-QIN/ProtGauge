"""
Interface-specific DockQ component metrics: iRMSD, LRMSD, Fnat.

Reuses the compute_dockq function from structure.dockq and applies interface
residue filtering. Caches intermediate results to avoid recomputation.
"""
from __future__ import annotations

import numpy as np

from protgauge.core.context import EvaluationContext
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric
from protgauge.metrics.structure.dockq import compute_dockq, _interface_contacts


def _get_dockq_intermediates(ctx: EvaluationContext) -> dict[str, float]:
    """
    Compute DockQ intermediates (fnat, irmsd, lrmsd) and cache them.
    
    Uses ctx.properties to cache results so multiple interface metrics
    don't recompute.
    """
    cache_key = "dockq_intermediates"
    if cache_key in ctx.properties:
        return ctx.properties[cache_key]
    
    result = compute_dockq(
        ctx.structure,
        ctx.reference,
        ctx.binder_chains,
        ctx.target_chains,
    )
    ctx.properties[cache_key] = result
    return result


def _get_interface_residues_indices(
    structure,
    chains_a: tuple[str, ...],
    chains_b: tuple[str, ...],
    distance_cutoff: float = 10.0,
) -> tuple[set[int], set[int]]:
    """
    Return sets of residue indices (by CA) that are in the interface.
    
    Parameters
    ----------
    structure : Bio.PDB.Structure
    chains_a, chains_b : tuple[str, ...]
        Chain IDs for each side of interface
    distance_cutoff : float
        Cα–Cα distance threshold (default 10 Å)
    
    Returns
    -------
    int_indices_a, int_indices_b : set[int], set[int]
        Residue indices (by CA order) in the interface
    """
    res_a = []
    res_b = []
    
    for chain in structure.get_chains():
        if chain.id in chains_a:
            for r in chain.get_residues():
                if r.id[0] == " " and "CA" in r:
                    res_a.append(r)
        elif chain.id in chains_b:
            for r in chain.get_residues():
                if r.id[0] == " " and "CA" in r:
                    res_b.append(r)
    
    coords_a = np.array([r["CA"].coord for r in res_a])
    coords_b = np.array([r["CA"].coord for r in res_b])
    
    if len(coords_a) == 0 or len(coords_b) == 0:
        return set(), set()
    
    from scipy.spatial.distance import cdist
    distances = cdist(coords_a, coords_b)
    
    int_indices_a = set(np.where((distances <= distance_cutoff).any(axis=1))[0])
    int_indices_b = set(np.where((distances <= distance_cutoff).any(axis=0))[0])
    
    return int_indices_a, int_indices_b


@register_metric(
    MetricSpec(
        name="interface.irmsd",
        category="interface",
        description="Interface RMSD: Cα RMSD of interface residues only",
        version="1.0.0",
        unit="Å",
        direction="lower_better",
        requires=("structure", "reference", "binder_chains", "target_chains"),
        scope="interface",
        source="ProtGauge (adapted from structure.dockq)",
        tags=("interface", "rmsd", "quality"),
    )
)
def interface_irmsd(ctx: EvaluationContext) -> float:
    """
    Interface RMSD: RMSD of Cα atoms in interface residues.
    
    Only residues within 10 Å (Cα–Cα) of the other chain are included.
    Returns RMSD in Ångströms; lower is better.
    """
    result = _get_dockq_intermediates(ctx)
    return result["irmsd"]


@register_metric(
    MetricSpec(
        name="interface.lrmsd",
        category="interface",
        description="Ligand RMSD: Cα RMSD of target/ligand chain after alignment",
        version="1.0.0",
        unit="Å",
        direction="lower_better",
        requires=("structure", "reference", "target_chains"),
        scope="interface",
        source="ProtGauge (adapted from structure.dockq)",
        tags=("interface", "rmsd", "quality"),
    )
)
def interface_lrmsd(ctx: EvaluationContext) -> float:
    """
    Ligand RMSD: RMSD of target/receptor chain after superposition.
    
    Returns RMSD in Ångströms; lower is better.
    """
    result = _get_dockq_intermediates(ctx)
    return result["lrmsd"]


@register_metric(
    MetricSpec(
        name="interface.fnat",
        category="interface",
        description="Fraction of native interface contacts preserved",
        version="1.0.0",
        unit="fraction",
        direction="higher_better",
        requires=("structure", "reference", "binder_chains", "target_chains"),
        scope="interface",
        source="ProtGauge (adapted from structure.dockq)",
        tags=("interface", "contact", "quality"),
    )
)
def interface_fnat(ctx: EvaluationContext) -> float:
    """
    Fraction of native contacts: (preserved native contacts) / (total native).
    
    Contact defined as any atom pair distance ≤ 5.0 Å.
    Returns value in [0, 1]; higher is better (more native contacts preserved).
    """
    result = _get_dockq_intermediates(ctx)
    return result["fnat"]
