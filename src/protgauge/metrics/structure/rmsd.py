"""
Backbone / Cα / heavy-atom RMSD, ported from PXMeter (Apache-2.0).
Requires Biopython for structure atom extraction.
"""

from __future__ import annotations

import numpy as np

from protgauge.core.context import EvaluationContext
from protgauge.core.metric import MetricSpec
from protgauge.core.registry import register_metric
from protgauge.geometry.alignment import rmsd_after_superpose
from protgauge.geometry.mapping import atom_mapping, chain_mapping


def _extract_coords(structure, atom_names: set[str]) -> np.ndarray:
    coords = []
    for residue in structure.get_residues():
        if residue.id[0] != " ":
            continue  # skip HETATM
        for a in residue.get_atoms():
            if a.name in atom_names:
                coords.append(a.coord)
    return np.asarray(coords, dtype=float)


def _paired_coords(ctx: EvaluationContext, atom_names: set[str]):
    """Return (coords_model, coords_ref) with consistent residue pairing."""
    mapping = chain_mapping(ctx.structure, ctx.reference)
    mob_coords, ref_coords = [], []
    for chain_m in ctx.structure.get_chains():
        chain_r_id = mapping.get(chain_m.id)
        if chain_r_id is None:
            continue
        try:
            chain_r = ctx.reference[0][chain_r_id]
        except (KeyError, TypeError):
            continue
        res_m = {r.id[1]: r for r in chain_m.get_residues() if r.id[0] == " "}
        res_r = {r.id[1]: r for r in chain_r.get_residues() if r.id[0] == " "}
        for seqnum in sorted(set(res_m) & set(res_r)):
            pairs = atom_mapping(res_m[seqnum], res_r[seqnum])
            for a_m, a_r in pairs:
                if a_m.name in atom_names:
                    mob_coords.append(a_m.coord)
                    ref_coords.append(a_r.coord)
    if not mob_coords:
        raise ValueError("No atom pairs found between structure and reference")
    return np.asarray(mob_coords, dtype=float), np.asarray(ref_coords, dtype=float)


_BACKBONE = {"CA", "C", "N", "O"}
_CA_ONLY = {"CA"}


@register_metric(
    MetricSpec(
        name="structure.backbone_rmsd",
        category="structure",
        description="Backbone RMSD (N,CA,C,O) after superposition",
        version="1.0.0",
        unit="A",
        direction="lower_better",
        requires=("structure", "reference"),
        scope="sample",
        source="PXMeter / ProtGauge",
    )
)
def backbone_rmsd(ctx: EvaluationContext) -> float:
    mob, ref = _paired_coords(ctx, _BACKBONE)
    return rmsd_after_superpose(mob, ref)


@register_metric(
    MetricSpec(
        name="structure.calpha_rmsd",
        category="structure",
        description="Cα RMSD after superposition",
        version="1.0.0",
        unit="A",
        direction="lower_better",
        requires=("structure", "reference"),
        scope="sample",
        source="PXMeter / ProtGauge",
    )
)
def calpha_rmsd(ctx: EvaluationContext) -> float:
    mob, ref = _paired_coords(ctx, _CA_ONLY)
    return rmsd_after_superpose(mob, ref)


@register_metric(
    MetricSpec(
        name="structure.heavyatom_rmsd",
        category="structure",
        description="All heavy-atom RMSD after superposition",
        version="1.0.0",
        unit="A",
        direction="lower_better",
        requires=("structure", "reference"),
        scope="sample",
        source="PXMeter / ProtGauge",
    )
)
def heavyatom_rmsd(ctx: EvaluationContext) -> float:
    _ALL_HEAVY = {
        "CA",
        "C",
        "N",
        "O",
        "CB",
        "CG",
        "CG1",
        "CG2",
        "CD",
        "CD1",
        "CD2",
        "CE",
        "CE1",
        "CE2",
        "CE3",
        "CZ",
        "CZ2",
        "CZ3",
        "CH2",
        "SD",
        "SG",
        "OG",
        "OG1",
        "OD1",
        "OD2",
        "OE1",
        "OE2",
        "OH",
        "ND1",
        "ND2",
        "NE",
        "NE1",
        "NE2",
        "NZ",
        "NH1",
        "NH2",
    }
    mob, ref = _paired_coords(ctx, _ALL_HEAVY)
    return rmsd_after_superpose(mob, ref)
