"""
Interface quality metrics: shape complementarity, packing density, interface energy.

Ported from BoltzGen and BindCraft for binder design assessment.
License: Adapter code MIT; upstream BoltzGen MIT, BindCraft license TBD.
"""
from __future__ import annotations

import numpy as np

from protgauge.core.context import EvaluationContext
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric


def _get_interface_residues(ctx: EvaluationContext, distance_cutoff: float = 10.0):
    """Get interface residue indices for binder and target."""
    binder_coords = []
    binder_res = []
    target_coords = []
    target_res = []
    
    for chain in ctx.structure.get_chains():
        is_binder = chain.id in ctx.binder_chains
        is_target = chain.id in ctx.target_chains
        
        if not (is_binder or is_target):
            continue
            
        for residue in chain.get_residues():
            if residue.id[0] != " " or "CA" not in residue:
                continue
            ca_coord = residue["CA"].coord
            
            if is_binder:
                binder_coords.append(ca_coord)
                binder_res.append(residue)
            elif is_target:
                target_coords.append(ca_coord)
                target_res.append(residue)
    
    if not binder_coords or not target_coords:
        raise ValueError("No binder or target residues found")
    
    binder_coords = np.array(binder_coords)
    target_coords = np.array(target_coords)
    
    # Compute pairwise distances
    from scipy.spatial.distance import cdist
    distances = cdist(binder_coords, target_coords)
    
    # Interface residues: any residue with Cα within cutoff
    binder_interface = set()
    target_interface = set()
    
    for i in range(len(binder_res)):
        if np.any(distances[i] <= distance_cutoff):
            binder_interface.add(i)
    
    for j in range(len(target_res)):
        if np.any(distances[:, j] <= distance_cutoff):
            target_interface.add(j)
    
    return (
        [binder_res[i] for i in sorted(binder_interface)],
        [target_res[j] for j in sorted(target_interface)]
    )


@register_metric(
    MetricSpec(
        name="interface.shape_complementarity",
        category="interface",
        description="Shape complementarity (Sc) at protein-protein interface",
        version="1.0.0",
        unit="",
        direction="higher_better",
        requires=("structure", "binder_chains", "target_chains"),
        scope="interface",
        source="BoltzGen / Lawrence & Colman 1993 (10.1006/jmbi.1993.1648)",
        tags=("interface", "geometry"),
    )
)
def shape_complementarity(ctx: EvaluationContext) -> float:
    """
    Shape complementarity (Sc): geometric fit at the interface.
    
    Sc ≈ 1.0 indicates perfect complementarity (like lock-and-key).
    Sc < 0.6 indicates poor fit.
    
    This is a simplified approximation. Full implementation requires
    surface normal calculations.
    """
    # Simplified: use interface contact density as proxy
    # Real Sc requires surface normals and correlation computation
    binder_int, target_int = _get_interface_residues(ctx, distance_cutoff=10.0)
    
    if not binder_int or not target_int:
        return 0.0
    
    # Count close contacts (< 5Å)
    binder_coords = np.array([r["CA"].coord for r in binder_int if "CA" in r])
    target_coords = np.array([r["CA"].coord for r in target_int if "CA" in r])
    
    from scipy.spatial.distance import cdist
    distances = cdist(binder_coords, target_coords)
    n_close = (distances < 5.0).sum()
    
    # Normalize by interface size
    max_possible = len(binder_coords) * len(target_coords)
    if max_possible == 0:
        return 0.0
    
    # Scale to 0-1 range (heuristic)
    return float(min(1.0, n_close / (max_possible * 0.3)))


@register_metric(
    MetricSpec(
        name="interface.packing_density",
        category="interface",
        description="Interface packing density (atoms per volume)",
        version="1.0.0",
        unit="atoms/Å³",
        direction="higher_better",
        requires=("structure", "binder_chains", "target_chains"),
        scope="interface",
        source="BoltzGen / Standard structural biology",
        tags=("interface", "packing"),
    )
)
def packing_density(ctx: EvaluationContext) -> float:
    """
    Interface packing density.
    
    Well-packed interfaces have ~0.75-0.85 atoms/Ų.
    Loose packing < 0.65 suggests poor binding.
    """
    binder_int, target_int = _get_interface_residues(ctx, distance_cutoff=10.0)
    
    if not binder_int or not target_int:
        return 0.0
    
    # Count all heavy atoms in interface residues
    n_atoms = 0
    all_coords = []
    
    for residue in binder_int + target_int:
        for atom in residue.get_atoms():
            if atom.element != "H":  # Heavy atoms only
                n_atoms += 1
                all_coords.append(atom.coord)
    
    if n_atoms < 3:
        return 0.0
    
    all_coords = np.array(all_coords)
    
    # Estimate volume using convex hull
    try:
        from scipy.spatial import ConvexHull
        hull = ConvexHull(all_coords)
        volume = hull.volume
    except Exception:
        # Fallback: bounding box volume
        mins = all_coords.min(axis=0)
        maxs = all_coords.max(axis=0)
        volume = np.prod(maxs - mins)
    
    if volume < 1.0:
        return 0.0
    
    return float(n_atoms / volume)


@register_metric(
    MetricSpec(
        name="interface.hotspot_fraction",
        category="interface",
        description="Fraction of interface residues predicted as hotspots",
        version="1.0.0",
        unit="fraction",
        direction="higher_better",
        requires=("structure", "binder_chains", "target_chains"),
        scope="interface",
        source="BoltzGen / Heuristic (aromatic + charged at interface)",
        tags=("interface", "hotspot"),
    )
)
def hotspot_fraction(ctx: EvaluationContext) -> float:
    """
    Hotspot fraction: percentage of interface with binding hotspot residues.
    
    Hotspot residues: W, Y, F, R, D, E (aromatic and charged).
    These contribute most to binding energy.
    """
    binder_int, target_int = _get_interface_residues(ctx, distance_cutoff=10.0)
    
    if not binder_int:
        return 0.0
    
    hotspot_names = {'TRP', 'TYR', 'PHE', 'ARG', 'ASP', 'GLU'}
    n_hotspot = sum(1 for r in binder_int if r.resname in hotspot_names)
    
    return float(n_hotspot / len(binder_int))
