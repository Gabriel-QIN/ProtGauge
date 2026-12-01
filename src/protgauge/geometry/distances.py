"""
Pairwise distance utilities (numpy only).
"""
from __future__ import annotations

import numpy as np


def pairwise_distances(coords: np.ndarray) -> np.ndarray:
    """Return (N, N) Euclidean distance matrix for *coords* shape (N, 3)."""
    diff = coords[:, None, :] - coords[None, :, :]  # (N, N, 3)
    return np.sqrt((diff ** 2).sum(axis=-1))


def min_heavy_atom_distance(res_a_coords: np.ndarray, res_b_coords: np.ndarray) -> float:
    """Minimum distance (Å) between any heavy-atom pair from two residues."""
    diff = res_a_coords[:, None, :] - res_b_coords[None, :, :]
    return float(np.sqrt((diff ** 2).sum(axis=-1)).min())
