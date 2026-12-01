"""
ipSAE metrics.

`confidence.ipsae` is a simplified, project-local approximation: average pAE
over residue pairs that are spatially close (Cα pairs within 12 Å) but in
different chains. Lower is better. It predates verification against the
upstream algorithm and is kept for backward compatibility.

`confidence.ipsae2` is a faithful port of the real algorithm from
DunbrackLab/IPSAE2 (https://github.com/DunbrackLab/IPSAE2,
src/ipsae/scores.py), fetched and verified directly from the upstream
repository on 2026-12-01. It returns the proper TM-score-like, unitless,
higher-is-better ipSAE score.
"""
from __future__ import annotations

import numpy as np

from protgauge.core.context import EvaluationContext
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric


@register_metric(
    MetricSpec(
        name="confidence.ipsae",
        category="confidence",
        description="[DEPRECATED] Interface pAE averaged over spatially-close cross-chain pairs (Cα ≤12Å). Simplified non-standard approximation; prefer confidence.ipsae2.",
        version="1.0.0",
        unit="Å",
        direction="lower_better",
        requires=("confidence", "structure", "binder_chains", "target_chains"),
        scope="interface",
        source="DunbrackLab/IPSAE (simplified local approximation, not official IPSAE2)",
        tags=("interface", "confidence", "deprecated"),
    )
)
def ipsae(ctx: EvaluationContext, distance_threshold: float = 12.0) -> float:
    pae = np.asarray(ctx.confidence.pae, dtype=float)
    c2r = getattr(ctx.confidence, "chain_to_residue_indices", None) or {}
    if not c2r:
        raise ValueError("chain_to_residue_indices missing")

    # Extract Cα coordinates per chain from structure
    coords, chain_of_residue = _chain_ca(ctx)
    if coords is None or len(coords) == 0:
        raise ValueError("No Cα atoms found in structure")

    binder_idx: list[int] = []
    for ch in ctx.binder_chains:
        binder_idx.extend(c2r.get(ch, []))
    target_idx: list[int] = []
    for ch in ctx.target_chains:
        target_idx.extend(c2r.get(ch, []))

    # Build map: global residue serial (structure order) → PAE index
    # We use chain_to_residue_indices as (start, end) or list; assume list of indices
    # and coordinates indexed the same way as pldddt/PAE ordering.
    from protgauge.geometry.contacts import interface_contacts as _ifc

    # Collect ca coords for binder and target by PAE index
    binder_ca = _ca_by_index(ctx, c2r, ctx.binder_chains)
    target_ca = _ca_by_index(ctx, c2r, ctx.target_chains)

    cross = np.array([[np.linalg.norm(b - t) for t in target_ca] for b in binder_ca])
    mask = cross <= distance_threshold
    if not mask.any():
        return float(pae[np.ix_(binder_idx, target_idx)].mean())

    sel_b = [binder_idx[i] for i in np.where(mask.any(axis=1))[0]]
    sel_t = [target_idx[j] for j in np.where(mask.any(axis=0))[0]]
    vals = pae[np.ix_(sel_b, sel_t)]
    # Average only over close pairs
    sub_mask = mask[np.ix_(np.where(mask.any(axis=1))[0], np.where(mask.any(axis=0))[0])]
    return float((vals * sub_mask).sum() / sub_mask.sum())


def _chain_ca(ctx):
    try:
        ca = [
            r["CA"].coord
            for r in ctx.structure.get_residues()
            if r.get_resname() != "HOH" and "CA" in r
        ]
        return np.asarray(ca), None
    except Exception:
        return None, None


def _ca_by_index(ctx, c2r, chains) -> np.ndarray:
    idx: list[int] = []
    for ch in chains:
        idx.extend(c2r.get(ch, []))
    ca = _chain_ca(ctx)[0]
    if ca is None or len(ca) <= max(idx, default=-1):
        raise ValueError("structure Cα count does not match confidence indices")
    return ca[idx]


def _protein_d0(n_qualifying: int, protein_min_d0: float = 2.0) -> float:
    """TM-score-style d0 for a reference frame, per DunbrackLab/IPSAE2
    (src/ipsae/scores.py::protein_d0): d0 = max(protein_min_d0,
    1.24*(n-15)^(1/3) - 1.8), where n is the number of scored-chain residues
    that pass the PAE cutoff *for this specific reference residue* (dynamic
    per-residue d0, not a fixed chain-length constant).
    """
    n = max(int(n_qualifying), 1)
    # Use np.cbrt, not **(1/3): a fractional power of a negative base (n<15)
    # returns a complex number in plain Python, whereas np.cbrt handles the
    # real cube root correctly, matching upstream's use of np.cbrt.
    return max(float(protein_min_d0), 1.24 * float(np.cbrt(float(n) - 15.0)) - 1.8)


def _score_direction(
    pae_block: np.ndarray, pae_cutoff: float, protein_min_d0: float = 2.0
) -> float:
    """Port of DunbrackLab/IPSAE2 score_direction (src/ipsae/scores.py):
    for each row i (reference frame), restrict to columns j with
    PAE[i, j] <= pae_cutoff, compute a per-row d0 from the count of such
    columns, average the TM-score-like term 1/(1+(PAE/d0)^2) over them, and
    report the maximum row average across all reference frames. Rows with no
    qualifying column are skipped (mirrors upstream, which only considers
    "valid reference frames").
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
        name="confidence.ipsae2",
        category="confidence",
        description=(
            "ipSAE2: directional PAE-based interface confidence, faithfully "
            "ported from DunbrackLab/IPSAE2 (the rewritten ipsae2 tool). For "
            "each reference residue, qualifying cross-chain residues (PAE <= "
            "cutoff, default 10 A) set a dynamic TM-score-style d0, and the "
            "mean 1/(1+(PAE/d0)^2) is taken; the max over reference residues "
            "in each direction is computed, and the larger of the two "
            "directional scores (binder->target, target->binder) is reported. "
            "Unitless 0-1 score, higher is better, directly comparable to ipTM."
        ),
        version="2.0.0",
        unit="",
        direction="higher_better",
        requires=("confidence", "binder_chains", "target_chains"),
        scope="interface",
        source=(
            "DunbrackLab/IPSAE2 (https://github.com/DunbrackLab/IPSAE2), "
            "src/ipsae/scores.py::score_direction / protein_d0, verified "
            "against upstream source on 2026-12-01"
        ),
        tags=("interface", "confidence"),
    )
)
def ipsae2(ctx: EvaluationContext, pae_cutoff: float = 10.0, protein_min_d0: float = 2.0) -> float:
    """ipSAE2, ported from DunbrackLab/IPSAE2 src/ipsae/scores.py.

    Verified against the upstream source (fetched 2026-12-01) rather than
    reconstructed from memory. Differences from this project's simplified
    `confidence.ipsae` (which just averages raw PAE over spatially-close
    contacts within 12 A and returns an Å-valued, lower-is-better number):

    - ipsae2 uses a PAE cutoff (default 10 A, matching upstream's default)
      directly on the PAE matrix, not a Cα distance cutoff on the structure,
      so it does not require 3D coordinates.
    - d0 is computed per reference residue from the count of qualifying
      cross-chain partners (`protein_d0`), not from total chain length.
    - The score is unitless, 0-1, higher is better (TM-score-like), directly
      comparable to ipTM — matching the real upstream `ipsae` column.
    - The reported score is max(binder->target, target->binder), matching
      upstream's same-type-pair convention (`calculate_scores`, type1==type2).

    Known simplification vs. upstream: IPSAE2 restricts d0's residue count to
    protein-type scored units specifically and supports nucleic acid/ligand/
    ion molecule types with different d0 rules (nucleic acids: PAE cutoff
    applies, d0 fixed at 2 A; ligands/ions: no PAE cutoff, d0 fixed at 2 A).
    This port assumes both binder and target are protein chains (the common
    binder/target case in ProtGauge); for nucleic-acid or ligand/ion binders,
    the protein_min_d0 default of 2.0 is used uniformly rather than switching
    to the fixed-d0=2.0-with-no-cutoff rule upstream applies to those types.
    """
    pae = np.asarray(ctx.confidence.pae, dtype=float)
    c2r = getattr(ctx.confidence, "chain_to_residue_indices", None) or {}
    if not c2r or not ctx.binder_chains or not ctx.target_chains:
        raise ValueError(
            "confidence.ipsae2 requires chain_to_residue_indices, binder_chains "
            "and target_chains"
        )

    binder_idx: list[int] = []
    for ch in ctx.binder_chains:
        binder_idx.extend(c2r.get(ch, []))
    target_idx: list[int] = []
    for ch in ctx.target_chains:
        target_idx.extend(c2r.get(ch, []))
    if not binder_idx or not target_idx:
        raise ValueError("confidence.ipsae2 found no residues for binder/target chains")

    # A -> B direction: binder residues are reference frames, target residues are scored
    ab_block = pae[np.ix_(binder_idx, target_idx)]
    score_ab = _score_direction(ab_block, pae_cutoff, protein_min_d0)

    # B -> A direction: target residues are reference frames, binder residues are scored
    ba_block = pae[np.ix_(target_idx, binder_idx)]
    score_ba = _score_direction(ba_block, pae_cutoff, protein_min_d0)

    # Same-type (protein-protein) pairs report the maximum valid direction,
    # per DunbrackLab/IPSAE2 calculate_scores().
    return float(max(score_ab, score_ba))
