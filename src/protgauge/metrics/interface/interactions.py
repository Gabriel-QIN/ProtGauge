"""
Additional protein-protein interface interaction metrics.

Provides salt bridge count and hydrophobic contact count between binder
and target chains using ``scipy.spatial.cKDTree`` for speed.
"""

from __future__ import annotations

import numpy as np
from scipy.spatial import cKDTree

from protgauge.core.context import EvaluationContext
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric

_NEGATIVE_ATOMS: dict[str, set[str]] = {
    "ASP": {"OD1", "OD2"},
    "GLU": {"OE1", "OE2"},
}

_POSITIVE_ATOMS: dict[str, set[str]] = {
    "LYS": {"NZ"},
    "ARG": {"NH1", "NH2", "NE"},
    "HIS": {"ND1", "NE2"},
}

_HYDROPHOBIC_RESIDUES = {"ALA", "VAL", "ILE", "LEU", "MET", "PHE", "TRP", "PRO", "TYR"}


def _first_model(structure):
    if hasattr(structure, "get_models"):
        return next(structure.get_models(), None)
    return structure


def _residue_key(chain_id: str, res) -> tuple[str, int, str]:
    return (chain_id, int(res.id[1]), str(res.id[2]).strip())


def _collect_charged_atoms(model, chains: tuple[str, ...]):
    neg_coords, neg_keys = [], []
    pos_coords, pos_keys = [], []
    for chain in model.get_chains():
        if chain.id not in chains:
            continue
        for res in chain.get_residues():
            if res.id[0] != " ":
                continue
            rname = res.get_resname().strip().upper()
            rkey = _residue_key(chain.id, res)
            neg_set = _NEGATIVE_ATOMS.get(rname)
            pos_set = _POSITIVE_ATOMS.get(rname)
            if neg_set:
                for aname in neg_set:
                    if aname in res:
                        neg_coords.append(res[aname].coord)
                        neg_keys.append(rkey)
            if pos_set:
                for aname in pos_set:
                    if aname in res:
                        pos_coords.append(res[aname].coord)
                        pos_keys.append(rkey)
    return (
        np.asarray(neg_coords, dtype=float) if neg_coords else np.empty((0, 3)),
        neg_keys,
        np.asarray(pos_coords, dtype=float) if pos_coords else np.empty((0, 3)),
        pos_keys,
    )


def _count_cross_pairs(
    coords_a: np.ndarray,
    keys_a: list[tuple[str, int, str]],
    coords_b: np.ndarray,
    keys_b: list[tuple[str, int, str]],
    cutoff: float,
) -> set[tuple[tuple[str, int, str], tuple[str, int, str]]]:
    if len(coords_a) == 0 or len(coords_b) == 0:
        return set()
    tree_a = cKDTree(coords_a)
    tree_b = cKDTree(coords_b)
    hits = tree_a.query_ball_tree(tree_b, r=cutoff)
    pairs: set[tuple[tuple[str, int, str], tuple[str, int, str]]] = set()
    for i, js in enumerate(hits):
        ka = keys_a[i]
        for j in js:
            kb = keys_b[j]
            pairs.add((ka, kb) if ka <= kb else (kb, ka))
    return pairs


@register_metric(
    MetricSpec(
        name="interface.salt_bridge_count",
        category="interface",
        description="Number of inter-chain salt bridges (charged sidechain pairs <= 4.0 A)",
        version="1.0.0",
        unit="count",
        direction="higher_better",
        requires=("structure", "binder_chains", "target_chains"),
        scope="interface",
        source="ProtGauge / Barlow & Thornton 1983 (JMB 168:867-885)",
        tags=("interface", "interactions"),
    )
)
def salt_bridge_count(ctx: EvaluationContext, distance_cutoff: float = 4.0) -> float:
    """Count unique residue-pair salt bridges between binder and target chains."""
    model = _first_model(ctx.structure)
    if model is None:
        return 0.0

    b_neg, b_neg_k, b_pos, b_pos_k = _collect_charged_atoms(model, ctx.binder_chains)
    t_neg, t_neg_k, t_pos, t_pos_k = _collect_charged_atoms(model, ctx.target_chains)

    pairs = _count_cross_pairs(b_neg, b_neg_k, t_pos, t_pos_k, distance_cutoff)
    pairs |= _count_cross_pairs(b_pos, b_pos_k, t_neg, t_neg_k, distance_cutoff)
    return float(len(pairs))


def _collect_hydrophobic_carbons(model, chains: tuple[str, ...]):
    coords, keys = [], []
    for chain in model.get_chains():
        if chain.id not in chains:
            continue
        for res in chain.get_residues():
            if res.id[0] != " ":
                continue
            rname = res.get_resname().strip().upper()
            if rname not in _HYDROPHOBIC_RESIDUES:
                continue
            rkey = _residue_key(chain.id, res)
            for atom in res.get_atoms():
                elem = (getattr(atom, "element", "") or "").strip().upper()
                if elem == "C" or (not elem and atom.name.strip().startswith("C")):
                    coords.append(atom.coord)
                    keys.append(rkey)
    return (np.asarray(coords, dtype=float) if coords else np.empty((0, 3)), keys)


@register_metric(
    MetricSpec(
        name="interface.hydrophobic_contact_count",
        category="interface",
        description="Number of inter-chain hydrophobic residue-pair C-C contacts (<= 4.5 A)",
        version="1.0.0",
        unit="count",
        direction="higher_better",
        requires=("structure", "binder_chains", "target_chains"),
        scope="interface",
        source="ProtGauge / Standard structural biology",
        tags=("interface", "interactions"),
    )
)
def hydrophobic_contact_count(ctx: EvaluationContext, distance_cutoff: float = 4.5) -> float:
    """Count unique hydrophobic residue pairs with C-C distance <= ``distance_cutoff`` Å."""
    model = _first_model(ctx.structure)
    if model is None:
        return 0.0

    b_coords, b_keys = _collect_hydrophobic_carbons(model, ctx.binder_chains)
    t_coords, t_keys = _collect_hydrophobic_carbons(model, ctx.target_chains)
    pairs = _count_cross_pairs(b_coords, b_keys, t_coords, t_keys, distance_cutoff)
    return float(len(pairs))
