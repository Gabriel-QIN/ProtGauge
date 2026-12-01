"""
Contact-map utilities.  Works on (N,3) Cα coordinate arrays.
"""
from __future__ import annotations

import numpy as np


def contact_map(coords: np.ndarray, threshold: float = 8.0) -> np.ndarray:
    """Boolean (N, N) contact map.  True where distance ≤ *threshold* Å."""
    diff = coords[:, None, :] - coords[None, :, :]
    dist = np.sqrt((diff ** 2).sum(axis=-1))
    return dist <= threshold


def interface_contacts(
    coords_a: np.ndarray,
    coords_b: np.ndarray,
    threshold: float = 8.0,
) -> np.ndarray:
    """Boolean (Na, Nb) cross-chain contact map between chain A and chain B."""
    diff = coords_a[:, None, :] - coords_b[None, :, :]
    dist = np.sqrt((diff ** 2).sum(axis=-1))
    return dist <= threshold
