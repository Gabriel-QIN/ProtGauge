"""
Superposition and scoring via the Kabsch algorithm and iterative TM-score (numpy only).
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
        raise GeometryError(f"Shape mismatch: mobile {coords_mob.shape} vs ref {coords_ref.shape}")
    n = coords_mob.shape[0]
    if n < 3:
        raise GeometryError("Need ≥ 3 atoms for superposition")

    c_mob = _centroid(coords_mob)
    c_ref = _centroid(coords_ref)
    mob = coords_mob - c_mob
    ref = coords_ref - c_ref

    H = mob.T @ ref
    U, _S, Vt = np.linalg.svd(H)
    det = np.linalg.det(Vt.T @ U.T)
    D = np.diag([1.0, 1.0, det])
    R = Vt.T @ D @ U.T

    rotated = mob @ R.T
    diff = rotated - ref
    rmsd = float(np.sqrt((diff**2).sum() / n))
    t = c_ref - c_mob @ R.T
    return R, t, rmsd


def rmsd_after_superpose(
    coords_mob: np.ndarray,
    coords_ref: np.ndarray,
) -> float:
    """Return RMSD after optimal superposition."""
    _, _, rmsd = superpose(coords_mob, coords_ref)
    return rmsd


def _tm_value(d_sq: np.ndarray, d0_sq: float, norm_len: int) -> float:
    return float((1.0 / (1.0 + d_sq / d0_sq)).sum() / norm_len)


def _seed_windows(n: int) -> list[tuple[int, int]]:
    """Generate Zhang–Skolnick-style multi-scale fragment windows."""
    windows: list[tuple[int, int]] = [(0, n)]
    seen = {(0, n)}
    for frac_len in (max(4, n // 2), max(4, n // 4)):
        if frac_len >= n or frac_len < 3:
            continue
        max_start = n - frac_len
        step = max(1, max_start // 6)
        starts = list(range(0, max_start + 1, step))
        if starts[-1] != max_start:
            starts.append(max_start)
        for s in starts:
            win = (s, s + frac_len)
            if win not in seen:
                seen.add(win)
                windows.append(win)
    return windows


def tm_score(
    coords_pred: np.ndarray,
    coords_ref: np.ndarray,
    length: int | None = None,
) -> float:
    """TM-score using Zhang–Skolnick (2004) iterative fragment superposition.

    Guards ``norm_len <= 15`` so ``d0`` is always a real number >= 0.5 Å.
    """
    _, _, _ = superpose(coords_pred, coords_ref)  # validate shapes

    n = coords_ref.shape[0]
    norm_len = length if length is not None else n
    # Guard norm_len <= 15 to avoid complex roots of negative numbers
    d0 = max(1.24 * (max(norm_len, 16) - 15) ** (1.0 / 3.0) - 1.8, 0.5)
    d0_sq = d0 * d0
    base_cut = max(d0, 1.5)

    best_score = 0.0
    for s, e in _seed_windows(n):
        mask = np.zeros(n, dtype=bool)
        mask[s:e] = True
        for _ in range(6):
            if int(mask.sum()) < 3:
                break
            R, t, _ = superpose(coords_pred[mask], coords_ref[mask])
            rotated = coords_pred @ R.T + t
            d_sq = ((rotated - coords_ref) ** 2).sum(axis=1)
            score = _tm_value(d_sq, d0_sq, norm_len)
            if score > best_score:
                best_score = score
            d_cut = base_cut
            new_mask = d_sq <= (d_cut * d_cut)
            while int(new_mask.sum()) < 3 and d_cut < 50.0:
                d_cut += 1.0
                new_mask = d_sq <= (d_cut * d_cut)
            if np.array_equal(new_mask, mask):
                break
            mask = new_mask

    return float(best_score)
