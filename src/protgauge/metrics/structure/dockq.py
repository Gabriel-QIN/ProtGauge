"""
DockQ metric (Bjerrum & Bhardwaj 2017; Olofsson et al. 2023 v2).

Fnat + iRMSD + LRMSD combined score, ported from PXMeter (Apache-2.0).
"""
from __future__ import annotations

import numpy as np

from protgauge.core.context import EvaluationContext
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric
from protgauge.geometry.alignment import rmsd_after_superpose
from protgauge.geometry.mapping import chain_mapping, atom_mapping


def _get_chain_ca(structure, chain_ids: tuple[str, ...]) -> np.ndarray:
    coords = []
    for chain in structure.get_chains():
        if chain.id in chain_ids:
            for r in chain.get_residues():
                if r.id[0] == " " and "CA" in r:
                    coords.append(r["CA"].coord)
    return np.asarray(coords, dtype=float)


def _interface_contacts(
    structure,
    chains_a: tuple[str, ...],
    chains_b: tuple[str, ...],
    threshold: float = 5.0,
) -> set[tuple]:
    """Return set of ((chain_a, resnum_a), (chain_b, resnum_b)) contact pairs."""
    contacts = set()
    res_a = [
        (c.id, r.id[1], r)
        for c in structure.get_chains()
        if c.id in chains_a
        for r in c.get_residues()
        if r.id[0] == " "
    ]
    res_b = [
        (c.id, r.id[1], r)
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
    """Return dict with Fnat, iRMSD, LRMSD, DockQ."""
    # Map reference chains to model chains
    mapping = chain_mapping(model, reference)
    rev_mapping = {v: k for k, v in mapping.items()}

    ref_binder = tuple(binder_chains)
    ref_target = tuple(target_chains)
    mod_binder = tuple(rev_mapping.get(c, c) for c in ref_binder)
    mod_target = tuple(rev_mapping.get(c, c) for c in ref_target)

    # Fnat: fraction of native contacts preserved
    nat_contacts = _interface_contacts(reference, ref_binder, ref_target)
    mod_contacts = _interface_contacts(model, mod_binder, mod_target)
    if nat_contacts:
        fnat = len(nat_contacts & mod_contacts) / len(nat_contacts)
    else:
        fnat = 0.0

    # iRMSD: RMSD of interface residues (< 10 Å in reference) after superposing interface
    # Simplified: use Cα of interface residues
    int_res_ref = {r for pair in nat_contacts for (c, r) in pair}
    mob_int, ref_int = [], []
    for chain in reference.get_chains():
        for r in chain.get_residues():
            if r.id[0] == " " and "CA" in r and r.id[1] in int_res_ref:
                ref_int.append(r["CA"].coord)
    for chain in model.get_chains():
        for r in chain.get_residues():
            if r.id[0] == " " and "CA" in r and r.id[1] in int_res_ref:
                mob_int.append(r["CA"].coord)
    n_int = min(len(mob_int), len(ref_int))
    if n_int >= 3:
        irmsd = rmsd_after_superpose(
            np.asarray(mob_int[:n_int]), np.asarray(ref_int[:n_int])
        )
    else:
        irmsd = 0.0

    # LRMSD: RMSD of receptor (target) backbone after superposing receptor
    mob_rec = _get_chain_ca(model, mod_target)
    ref_rec = _get_chain_ca(reference, ref_target)
    n_rec = min(len(mob_rec), len(ref_rec))
    if n_rec >= 3:
        lrmsd = rmsd_after_superpose(mob_rec[:n_rec], ref_rec[:n_rec])
    else:
        lrmsd = 0.0

    # DockQ formula
    dockq = (
        fnat
        + 1.0 / (1.0 + (irmsd / 1.5) ** 2)
        + 1.0 / (1.0 + (lrmsd / 8.5) ** 2)
    ) / 3.0

    return {"fnat": fnat, "irmsd": irmsd, "lrmsd": lrmsd, "dockq": dockq}


@register_metric(
    MetricSpec(
        name="structure.dockq",
        category="structure",
        description="DockQ combined docking quality score",
        version="1.0.0",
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
        version="1.0.0",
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
