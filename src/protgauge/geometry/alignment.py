"""
Superposition and scoring via the Kabsch algorithm (numpy only).
"""
from __future__ import annotations

import numpy as np
from protgauge.core.exceptions import GeometryError


def _centroid(coords: np.ndarray) -> np.ndarray:
    return coords.mean(axis=0)


def superpose(
    coords_mob: np.ndarray,
    coords_ref: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, float]:
    """Kabsch superposition of *coords_mob* onto *coords_ref*.

    Parameters
    ----------
    coords_mob, coords_ref : ndarray, shape (N, 3)

    Returns
    -------
    R : (3, 3) rotation matrix
    t : (3,) translation vector  (apply as: rotated = coords_mob @ R.T + t)
    rmsd : float, Å
    """
    if coords_mob.shape != coords_ref.shape or coords_mob.ndim != 2 or coords_mob.shape[1] != 3:
        raise GeometryError(
            f"Shape mismatch: mobile {coords_mob.shape} vs ref {coords_ref.shape}"
        )
    n = coords_mob.shape[0]
    if n < 3:
        raise GeometryError("Need ≥ 3 atoms for superposition")

    c_mob = _centroid(coords_mob)
    c_ref = _centroid(coords_ref)
    mob = coords_mob - c_mob
    ref = coords_ref - c_ref

    H = mob.T @ ref
    U, S, Vt = np.linalg.svd(H)
    det = np.linalg.det(Vt.T @ U.T)
    D = np.diag([1.0, 1.0, det])
    R = Vt.T @ D @ U.T

    rotated = mob @ R.T
    diff = rotated - ref
    rmsd = float(np.sqrt((diff ** 2).sum() / n))
    t = c_ref - c_mob @ R.T
    return R, t, rmsd


def rmsd_after_superpose(
    coords_mob: np.ndarray,
    coords_ref: np.ndarray,
) -> float:
    """Return RMSD after optimal superposition."""
    _, _, rmsd = superpose(coords_mob, coords_ref)
    return rmsd


def tm_score(
    coords_pred: np.ndarray,
    coords_ref: np.ndarray,
    length: int | None = None,
) -> float:
    """TM-score after optimal superposition.

    Uses the TM-score formula with d0 derived from *length* (or len of ref).
    """
    _, _, _ = superpose(coords_pred, coords_ref)  # validate shapes

    n = coords_ref.shape[0]
    l = length if length is not None else n
    # d0: scale parameter, minimum 0.5 Å
    d0 = max(1.24 * (l - 15) ** (1.0 / 3.0) - 1.8, 0.5)

    # Rotate mobile onto ref
    R, t, _ = superpose(coords_pred, coords_ref)
    rotated = coords_pred @ R.T + (coords_ref.mean(0) - coords_pred.mean(0) @ R.T)

    d_i = np.sqrt(((rotated - coords_ref) ** 2).sum(axis=1))
    score = float((1.0 / (1.0 + (d_i / d0) ** 2)).sum() / l)
    return score
