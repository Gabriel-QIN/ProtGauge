"""
DockQ metric (Bjerrum & Bhardwaj 2017; Olofsson et al. 2023 v2).

Fnat + iRMSD + LRMSD combined score, ported from PXMeter (Apache-2.0).
Standard DockQ LRMSD superposes the receptor (target) chains and measures the
backbone RMSD of the ligand (binder) chains under that transform.
"""

from __future__ import annotations

import numpy as np

from protgauge.core.context import EvaluationContext
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric
from protgauge.geometry.alignment import rmsd_after_superpose, superpose
from protgauge.geometry.mapping import chain_mapping


def _get_chain_ca(structure, chain_ids: tuple[str, ...]) -> np.ndarray:
    coords = []
    for chain in structure.get_chains():
        if chain.id in chain_ids:
            for r in chain.get_residues():
                if r.id[0] == " " and "CA" in r:
                    coords.append(r["CA"].coord)
    return np.asarray(coords, dtype=float) if coords else np.empty((0, 3), dtype=float)


def _get_chain_ca_map(
    structure, chain_ids: tuple[str, ...]
) -> dict[tuple[str, int, str], np.ndarray]:
    ca_map: dict[tuple[str, int, str], np.ndarray] = {}
    for chain in structure.get_chains():
        if chain.id in chain_ids:
            for r in chain.get_residues():
                if r.id[0] == " " and "CA" in r:
                    ca_map[(chain.id, int(r.id[1]), str(r.id[2]).strip())] = np.asarray(
                        r["CA"].coord, dtype=float
                    )
    return ca_map


def _paired_ca_coords(
    model,
    reference,
    mod_chains: tuple[str, ...],
    ref_chains: tuple[str, ...],
    rev_mapping: dict[str, str],
) -> tuple[np.ndarray, np.ndarray]:
    """Return paired Cα coordinate arrays ordered by (ref_chain, resseq, icode)."""
    ref_map = _get_chain_ca_map(reference, ref_chains)
    mod_map = _get_chain_ca_map(model, mod_chains)
    mob_coords: list[np.ndarray] = []
    ref_coords: list[np.ndarray] = []
    for key in sorted(ref_map):
        rc, resnum, icode = key
        mc = rev_mapping.get(rc, rc)
        mkey = (mc, resnum, icode)
        if mkey in mod_map:
            mob_coords.append(mod_map[mkey])
            ref_coords.append(ref_map[key])
    if not mob_coords:
        return np.empty((0, 3), dtype=float), np.empty((0, 3), dtype=float)
    return np.asarray(mob_coords, dtype=float), np.asarray(ref_coords, dtype=float)


def _interface_contacts(
    structure,
    chains_a: tuple[str, ...],
    chains_b: tuple[str, ...],
    threshold: float = 5.0,
) -> set[tuple[tuple[str, int], tuple[str, int]]]:
    """Return set of ((chain_a, resnum_a), (chain_b, resnum_b)) contact pairs."""
    contacts: set[tuple[tuple[str, int], tuple[str, int]]] = set()
    res_a = [
        (c.id, int(r.id[1]), r)
        for c in structure.get_chains()
        if c.id in chains_a
        for r in c.get_residues()
        if r.id[0] == " "
    ]
    res_b = [
        (c.id, int(r.id[1]), r)
        for c in structure.get_chains()
        if c.id in chains_b
        for r in c.get_residues()
        if r.id[0] == " "
    ]
    for ca_id, ca_num, ra in res_a:
        for cb_id, cb_num, rb in res_b:
            for atom_a in ra.get_atoms():
                for atom_b in rb.get_atoms():
                    if np.linalg.norm(atom_a.coord - atom_b.coord) <= threshold:
                        contacts.add(((ca_id, ca_num), (cb_id, cb_num)))
                        break
                else:
                    continue
                break
    return contacts


def compute_dockq(
    model,
    reference,
    binder_chains: tuple[str, ...],
    target_chains: tuple[str, ...],
) -> dict[str, float]:
    """Return dict with ``fnat``, ``irmsd``, ``lrmsd``, and ``dockq``."""
    mapping = chain_mapping(model, reference)
    rev_mapping = {v: k for k, v in mapping.items()}

    ref_binder = tuple(binder_chains)
    ref_target = tuple(target_chains)
    mod_binder = tuple(rev_mapping.get(c, c) for c in ref_binder)
    mod_target = tuple(rev_mapping.get(c, c) for c in ref_target)

    # Fnat: fraction of native contacts preserved (normalized to reference chain IDs)
    nat_contacts = _interface_contacts(reference, ref_binder, ref_target)
    mod_contacts_raw = _interface_contacts(model, mod_binder, mod_target)
    mod_contacts = {
        ((mapping.get(ca, ca), ra), (mapping.get(cb, cb), rb))
        for (ca, ra), (cb, rb) in mod_contacts_raw
    }
    fnat = len(nat_contacts & mod_contacts) / len(nat_contacts) if nat_contacts else 0.0

    # iRMSD: Cα RMSD of paired interface residues after superposing interface
    int_res_ref: set[tuple[str, int]] = {pair_res for pair in nat_contacts for pair_res in pair}
    ref_int_map: dict[tuple[str, int], np.ndarray] = {}
    for chain in reference.get_chains():
        for r in chain.get_residues():
            if r.id[0] == " " and "CA" in r and (chain.id, int(r.id[1])) in int_res_ref:
                ref_int_map[(chain.id, int(r.id[1]))] = np.asarray(r["CA"].coord, dtype=float)
    mod_int_map: dict[tuple[str, int], np.ndarray] = {}
    for chain in model.get_chains():
        mapped_c = mapping.get(chain.id, chain.id)
        for r in chain.get_residues():
            if r.id[0] == " " and "CA" in r and (mapped_c, int(r.id[1])) in int_res_ref:
                mod_int_map[(mapped_c, int(r.id[1]))] = np.asarray(r["CA"].coord, dtype=float)
    shared_int_keys = sorted(set(ref_int_map) & set(mod_int_map))
    if len(shared_int_keys) >= 3:
        mob_int = np.asarray([mod_int_map[k] for k in shared_int_keys], dtype=float)
        ref_int = np.asarray([ref_int_map[k] for k in shared_int_keys], dtype=float)
        irmsd = rmsd_after_superpose(mob_int, ref_int)
    else:
        irmsd = 0.0

    # LRMSD: superpose receptor (target) chains, then measure binder (ligand) Cα RMSD
    mob_rec, ref_rec = _paired_ca_coords(model, reference, mod_target, ref_target, rev_mapping)
    mob_lig, ref_lig = _paired_ca_coords(model, reference, mod_binder, ref_binder, rev_mapping)
    if len(mob_rec) == 0 or len(ref_rec) == 0:
        mob_rec = _get_chain_ca(model, mod_target)
        ref_rec = _get_chain_ca(reference, ref_target)
        n_rec = min(len(mob_rec), len(ref_rec))
        mob_rec, ref_rec = mob_rec[:n_rec], ref_rec[:n_rec]
    if len(mob_lig) == 0 or len(ref_lig) == 0:
        mob_lig = _get_chain_ca(model, mod_binder)
        ref_lig = _get_chain_ca(reference, ref_binder)
        n_lig = min(len(mob_lig), len(ref_lig))
        mob_lig, ref_lig = mob_lig[:n_lig], ref_lig[:n_lig]

    if len(mob_rec) >= 3 and len(mob_lig) >= 1:
        R, t, _ = superpose(mob_rec, ref_rec)
        mob_lig_aligned = mob_lig @ R.T + t
        lrmsd = float(np.sqrt(((mob_lig_aligned - ref_lig) ** 2).sum(axis=1).mean()))
    elif len(mob_rec) >= 3:
        lrmsd = rmsd_after_superpose(mob_rec, ref_rec)
    else:
        lrmsd = 0.0

    dockq = (
        fnat + 1.0 / (1.0 + (irmsd / 1.5) ** 2) + 1.0 / (1.0 + (lrmsd / 8.5) ** 2)
    ) / 3.0

    return {
        "fnat": float(fnat),
        "irmsd": float(irmsd),
        "lrmsd": float(lrmsd),
        "dockq": float(dockq),
    }


@register_metric(
    MetricSpec(
        name="structure.dockq",
        category="structure",
        description="DockQ combined docking quality score (Fnat, iRMSD, receptor-aligned LRMSD)",
        version="2.0.0",
        unit="",
        direction="higher_better",
        requires=("structure", "reference", "binder_chains", "target_chains"),
        scope="sample",
        source="PXMeter / Bjerrum & Bhardwaj 2017 (10.1371/journal.pone.0161879)",
    )
)
def dockq(ctx: EvaluationContext) -> float:
    res = compute_dockq(ctx.structure, ctx.reference, ctx.binder_chains, ctx.target_chains)
    return res["dockq"]


@register_metric(
    MetricSpec(
        name="structure.fnat",
        category="structure",
        description="Fraction of native contacts preserved (DockQ component)",
        version="2.0.0",
        unit="fraction",
        direction="higher_better",
        requires=("structure", "reference", "binder_chains", "target_chains"),
        scope="sample",
        source="PXMeter / Bjerrum & Bhardwaj 2017",
    )
)
def fnat(ctx: EvaluationContext) -> float:
    res = compute_dockq(ctx.structure, ctx.reference, ctx.binder_chains, ctx.target_chains)
    return res["fnat"]
