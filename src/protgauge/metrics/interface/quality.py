"""
Interface quality metrics: shape complementarity, packing density, hotspot fraction.

Ported from BoltzGen and BindCraft for binder design assessment.
Shape complementarity uses a Lawrence & Colman (1993)-style dot-surface
normal correlation computed with NumPy and ``scipy.spatial.cKDTree``.
"""

from __future__ import annotations

import numpy as np
from scipy.spatial import cKDTree, distance

from protgauge.core.context import EvaluationContext
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric

_VDW_RADII: dict[str, float] = {
    "H": 1.20,
    "C": 1.70,
    "N": 1.55,
    "O": 1.52,
    "S": 1.80,
    "P": 1.80,
    "SE": 1.90,
}


def _fibonacci_sphere(n_points: int = 32) -> np.ndarray:
    """Return approximately uniform unit vectors on a sphere."""
    idx = np.arange(n_points, dtype=float)
    phi = np.arccos(1.0 - 2.0 * (idx + 0.5) / n_points)
    theta = np.pi * (1.0 + 5.0**0.5) * idx
    return np.column_stack(
        [np.sin(phi) * np.cos(theta), np.sin(phi) * np.sin(theta), np.cos(phi)]
    )


_UNIT_DOTS = _fibonacci_sphere(32)


def _exposed_surface_dots(residues) -> tuple[np.ndarray, np.ndarray]:
    """Generate exposed dot-surface points and outward unit normals for residues."""
    coords_list: list[np.ndarray] = []
    radii_list: list[float] = []
    for res in residues:
        for atom in res.get_atoms():
            elem = (getattr(atom, "element", "") or "").strip().upper()
            if elem == "H":
                continue
            r = _VDW_RADII.get(elem, 1.70)
            coords_list.append(np.asarray(atom.coord, dtype=float))
            radii_list.append(r)

    if not coords_list:
        return np.empty((0, 3), dtype=float), np.empty((0, 3), dtype=float)

    atom_coords = np.asarray(coords_list, dtype=float)
    atom_radii = np.asarray(radii_list, dtype=float)
    # Build all dots: shape (M * D, 3)
    pts = (atom_coords[:, None, :] + atom_radii[:, None, None] * _UNIT_DOTS[None, :, :]).reshape(
        -1, 3
    )
    norms = np.broadcast_to(_UNIT_DOTS[None, :, :], (len(atom_coords), len(_UNIT_DOTS), 3)).reshape(
        -1, 3
    )
    owner = np.repeat(np.arange(len(atom_coords)), len(_UNIT_DOTS))

    # Discard dots buried inside any other atom's vdW sphere of the same partner
    tree = cKDTree(atom_coords)
    max_r = float(atom_radii.max())
    keep = np.ones(len(pts), dtype=bool)
    neighbors = tree.query_ball_point(pts, r=max_r)
    for i, nbrs in enumerate(neighbors):
        own = owner[i]
        pi = pts[i]
        for j in nbrs:
            if j == own:
                continue
            rj = atom_radii[j] - 0.05
            diff = pi - atom_coords[j]
            if float(np.dot(diff, diff)) < rj * rj:
                keep[i] = False
                break

    return pts[keep], norms[keep]


def _get_interface_residues(ctx: EvaluationContext, distance_cutoff: float = 10.0):
    """Get interface residue lists for binder and target chains."""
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

    distances = distance.cdist(np.asarray(binder_coords), np.asarray(target_coords))
    binder_idx = np.where((distances <= distance_cutoff).any(axis=1))[0]
    target_idx = np.where((distances <= distance_cutoff).any(axis=0))[0]
    return [binder_res[i] for i in binder_idx], [target_res[j] for j in target_idx]


@register_metric(
    MetricSpec(
        name="interface.shape_complementarity",
        category="interface",
        description="Shape complementarity (Sc) at protein-protein interface via surface normals",
        version="2.0.0",
        unit="",
        direction="higher_better",
        requires=("structure", "binder_chains", "target_chains"),
        scope="interface",
        source="BoltzGen / Lawrence & Colman 1993 (10.1006/jmbi.1993.1648)",
        tags=("interface", "geometry"),
    )
)
def shape_complementarity(ctx: EvaluationContext, interface_cutoff: float = 1.5) -> float:
    """Compute Lawrence & Colman (1993)-style shape complementarity Sc in [0, 1]."""
    binder_int, target_int = _get_interface_residues(ctx, distance_cutoff=10.0)
    if not binder_int or not target_int:
        return 0.0

    pts_a, norms_a = _exposed_surface_dots(binder_int)
    pts_b, norms_b = _exposed_surface_dots(target_int)
    if len(pts_a) == 0 or len(pts_b) == 0:
        return 0.0

    tree_a = cKDTree(pts_a)
    tree_b = cKDTree(pts_b)

    dists_ab, idx_ab = tree_b.query(pts_a, distance_upper_bound=interface_cutoff)
    mask_ab = np.isfinite(dists_ab)
    dists_ba, idx_ba = tree_a.query(pts_b, distance_upper_bound=interface_cutoff)
    mask_ba = np.isfinite(dists_ba)

    if not np.any(mask_ab) or not np.any(mask_ba):
        return 0.0

    dots_ab = np.einsum("ij,ij->i", norms_a[mask_ab], -norms_b[idx_ab[mask_ab]])
    s_ab = dots_ab * np.exp(-0.5 * dists_ab[mask_ab] ** 2)

    dots_ba = np.einsum("ij,ij->i", norms_b[mask_ba], -norms_a[idx_ba[mask_ba]])
    s_ba = dots_ba * np.exp(-0.5 * dists_ba[mask_ba] ** 2)

    sc = 0.5 * (float(np.median(s_ab)) + float(np.median(s_ba)))
    return float(np.clip(sc, 0.0, 1.0))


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
    """Interface packing density (heavy atoms / convex hull volume)."""
    binder_int, target_int = _get_interface_residues(ctx, distance_cutoff=10.0)
    if not binder_int or not target_int:
        return 0.0

    n_atoms = 0
    all_coords = []
    for residue in binder_int + target_int:
        for atom in residue.get_atoms():
            if atom.element != "H":
                n_atoms += 1
                all_coords.append(atom.coord)

    if n_atoms < 3:
        return 0.0

    coords = np.asarray(all_coords, dtype=float)
    try:
        from scipy.spatial import ConvexHull

        volume = float(ConvexHull(coords).volume)
    except Exception:
        mins = coords.min(axis=0)
        maxs = coords.max(axis=0)
        volume = float(np.prod(maxs - mins))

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
    """Fraction of binder interface residues that are aromatic or charged (W,Y,F,R,D,E)."""
    binder_int, _target_int = _get_interface_residues(ctx, distance_cutoff=10.0)
    if not binder_int:
        return 0.0
    hotspot_names = {"TRP", "TYR", "PHE", "ARG", "ASP", "GLU"}
    n_hotspot = sum(1 for r in binder_int if r.resname in hotspot_names)
    return float(n_hotspot / len(binder_int))
