"""
Structure-level disulfide-bond detection (D06, structure half).

Method
------
For every pair of cysteine residues with a resolved SG atom, compute the
SG-SG Euclidean distance. Candidate pairs within ``bond_distance`` (default
2.5 A, covers the typical 2.05 A S-S covalent bond length plus coordinate
and refinement tolerance) are one-to-one matched via
``scipy.optimize.linear_sum_assignment`` on the distance matrix, so no
cysteine SG is double-counted into two bonds.

Missing-SG handling
--------------------
A cysteine residue with no resolved SG atom (missing coordinate in the
input structure — common in low-resolution or partially modeled structures)
is tracked separately as "missing_sg" and explicitly excluded from the
unpaired-cysteine count: it is neither "paired" nor "definitely unpaired",
since its bonding state is simply unknown from this structure. This
distinction is required by the handoff ("must distinguish predicted-
disulfide vs missing-SG-atom; don't count missing-coordinate cysteine as
definitely unpaired").
"""
from __future__ import annotations

import numpy as np

from protgauge.core.context import EvaluationContext
from protgauge.core.exceptions import MissingInputError
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric

_BOND_DISTANCE = 2.5  # Angstrom; typical S-S covalent bond ~2.05 A + tolerance


def _require_structure(ctx: EvaluationContext):
    if ctx.structure is None:
        raise MissingInputError("structure")
    return ctx.structure


def _cysteine_sg_atoms(structure):
    """Return (list_with_sg, list_missing_sg): each item is (chain_id, res_id, atom_or_None)."""
    with_sg = []
    missing_sg = []
    for chain in structure.get_chains():
        for res in chain.get_residues():
            if res.id[0] != " " or res.resname != "CYS":
                continue
            if "SG" in res:
                with_sg.append((chain.id, res.id[1], res["SG"]))
            else:
                missing_sg.append((chain.id, res.id[1]))
    return with_sg, missing_sg


def _match_disulfides(ctx: EvaluationContext, bond_distance: float = _BOND_DISTANCE):
    def _compute():
        structure = _require_structure(ctx)
        with_sg, missing_sg = _cysteine_sg_atoms(structure)

        n = len(with_sg)
        pairs = []
        unpaired_idx = set(range(n))

        if n >= 2:
            coords = np.array([a.coord for _, _, a in with_sg], dtype=float)
            diff = coords[:, None, :] - coords[None, :, :]
            dist = np.sqrt((diff ** 2).sum(axis=-1))
            np.fill_diagonal(dist, np.inf)

            # Candidate cost matrix: only pairs within bond_distance are
            # eligible; everything else gets a large penalty so the
            # assignment algorithm never matches them.
            cost = np.where(dist <= bond_distance, dist, 1e6)

            from scipy.optimize import linear_sum_assignment

            row_ind, col_ind = linear_sum_assignment(cost)
            seen = set()
            for i, j in zip(row_ind, col_ind):
                if i == j or (i, j) in seen or (j, i) in seen:
                    continue
                if cost[i, j] >= 1e6:
                    continue
                pairs.append((with_sg[i][:2], with_sg[j][:2], float(dist[i, j])))
                seen.add((i, j))
                unpaired_idx.discard(i)
                unpaired_idx.discard(j)

        unpaired = [with_sg[i][:2] for i in sorted(unpaired_idx)]
        return {
            "pairs": pairs,
            "unpaired": unpaired,
            "missing_sg": missing_sg,
        }

    return ctx.cache_get_or_compute("developability_disulfide_match", _compute)


@register_metric(
    MetricSpec(
        name="developability.disulfide_count",
        category="developability",
        description=(
            "Number of disulfide bonds detected via SG-SG distance "
            "(<= 2.5 A) with one-to-one assignment"
        ),
        version="1.0.0",
        unit="count",
        direction="none",
        requires=("structure",),
        scope="sample",
        source="ProtGauge (distance-based matching, scipy.optimize.linear_sum_assignment)",
    )
)
def disulfide_count(ctx: EvaluationContext) -> float:
    result = _match_disulfides(ctx)
    return float(len(result["pairs"]))


@register_metric(
    MetricSpec(
        name="developability.unpaired_cysteine_count",
        category="developability",
        description=(
            "Number of cysteines with a resolved SG atom that are NOT "
            "matched into a disulfide bond. Excludes cysteines with a "
            "missing SG atom (unknown bonding state, tracked separately)."
        ),
        version="1.0.0",
        unit="count",
        direction="none",
        requires=("structure",),
        scope="sample",
        source="ProtGauge (distance-based matching, scipy.optimize.linear_sum_assignment)",
    )
)
def unpaired_cysteine_count(ctx: EvaluationContext) -> float:
    result = _match_disulfides(ctx)
    return float(len(result["unpaired"]))


@register_metric(
    MetricSpec(
        name="developability.cysteine_missing_sg_count",
        category="developability",
        description=(
            "Number of cysteine residues with no resolved SG atom in the "
            "input structure (bonding state unknown, not counted as "
            "unpaired)"
        ),
        version="1.0.0",
        unit="count",
        direction="none",
        requires=("structure",),
        scope="sample",
        source="ProtGauge",
    )
)
def cysteine_missing_sg_count(ctx: EvaluationContext) -> float:
    result = _match_disulfides(ctx)
    return float(len(result["missing_sg"]))
