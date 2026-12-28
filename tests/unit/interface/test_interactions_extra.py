"""Unit tests for interface salt bridge and hydrophobic contact metrics."""

from __future__ import annotations

from pathlib import Path

import numpy as np
from Bio.PDB import Atom, Chain, Model, PDBParser, Residue, Structure

from protgauge.core.context import EvaluationContext
from protgauge.metrics.interface.interactions import (
    hydrophobic_contact_count,
    salt_bridge_count,
)


def _atom(name: str, coord, elem: str, serial: int):
    return Atom.Atom(name, np.asarray(coord, dtype=float), 1.0, 1.0, " ", name, serial, elem)


def test_synthetic_salt_bridge_and_hydrophobic_contacts():
    struct = Structure.Structure("iface")
    model = Model.Model(0)

    chain_a = Chain.Chain("A")
    asp = Residue.Residue((" ", 1, " "), "ASP", "")
    asp.add(_atom("OD1", [0.0, 0.0, 0.0], "O", 1))
    leu = Residue.Residue((" ", 2, " "), "LEU", "")
    leu.add(_atom("CD1", [10.0, 0.0, 0.0], "C", 2))
    chain_a.add(asp)
    chain_a.add(leu)

    chain_b = Chain.Chain("B")
    lys = Residue.Residue((" ", 1, " "), "LYS", "")
    lys.add(_atom("NZ", [3.0, 0.0, 0.0], "N", 3))
    val = Residue.Residue((" ", 2, " "), "VAL", "")
    val.add(_atom("CG1", [13.5, 0.0, 0.0], "C", 4))
    chain_b.add(lys)
    chain_b.add(val)

    model.add(chain_a)
    model.add(chain_b)
    struct.add(model)

    ctx = EvaluationContext(
        sample_id="syn",
        structure=struct,
        binder_chains=("A",),
        target_chains=("B",),
    )
    assert salt_bridge_count(ctx) == 1.0
    assert hydrophobic_contact_count(ctx) == 1.0


def test_real_complex_1ycr():
    pdb_path = Path(__file__).resolve().parents[3] / "examples" / "test_structures" / "1YCR.pdb"
    if not pdb_path.exists():
        return
    struct = PDBParser(QUIET=True).get_structure("1YCR", str(pdb_path))
    ctx = EvaluationContext(
        sample_id="1YCR",
        structure=struct,
        binder_chains=("B",),
        target_chains=("A",),
    )
    assert salt_bridge_count(ctx) >= 0.0
    assert hydrophobic_contact_count(ctx) > 0.0
