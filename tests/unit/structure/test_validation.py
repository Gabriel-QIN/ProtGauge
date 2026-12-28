"""Unit tests for structure validation and fold-geometry metrics."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from Bio.PDB import Atom, Chain, Model, PDBParser, Residue, Structure

from protgauge.core.context import EvaluationContext
from protgauge.core.exceptions import MissingInputError


def _make_atom(name: str, coord, elem: str, serial: int):
    return Atom.Atom(name, np.asarray(coord, dtype=float), 1.0, 1.0, " ", name, serial, elem)


@pytest.fixture
def simple_ctx():
    """Create a minimal structure context from 2KL8.pdb."""
    test_pdb = Path(__file__).resolve().parents[3] / "examples" / "test_structures" / "2KL8.pdb"
    if not test_pdb.exists():
        pytest.skip("Test PDB file not found")
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("test", str(test_pdb))
    return EvaluationContext(sample_id="test_val", structure=structure)


def test_clashscore_returns_float(simple_ctx):
    from protgauge.metrics.structure.validation_metrics import clashscore

    result = clashscore(simple_ctx)
    assert isinstance(result, float)
    assert result >= 0.0


def test_clashscore_reasonable_range(simple_ctx):
    from protgauge.metrics.structure.validation_metrics import clashscore

    result = clashscore(simple_ctx)
    assert 0.0 <= result < 100.0


def test_clashscore_ignores_adjacent_and_detects_clash():
    from protgauge.metrics.structure.validation_metrics import clashscore

    struct = Structure.Structure("clash")
    model = Model.Model(0)
    chain = Chain.Chain("A")
    # Residue 1 and 2 are adjacent (ignored even if close)
    r1 = Residue.Residue((" ", 1, " "), "ALA", "")
    r1.add(_make_atom("CA", [0.0, 0.0, 0.0], "C", 1))
    r2 = Residue.Residue((" ", 2, " "), "ALA", "")
    r2.add(_make_atom("CA", [1.5, 0.0, 0.0], "C", 2))
    # Residue 3 far away: no clash
    r3 = Residue.Residue((" ", 3, " "), "ALA", "")
    r3.add(_make_atom("CA", [10.0, 0.0, 0.0], "C", 3))
    chain.add(r1)
    chain.add(r2)
    chain.add(r3)
    model.add(chain)
    struct.add(model)

    assert clashscore(EvaluationContext(sample_id="clean", structure=struct)) == 0.0

    # Add residue 4 overlapping residue 1
    r4 = Residue.Residue((" ", 4, " "), "ALA", "")
    r4.add(_make_atom("CA", [0.5, 0.0, 0.0], "C", 4))
    chain.add(r4)
    score = clashscore(EvaluationContext(sample_id="clashed", structure=struct))
    assert score > 0.0


def test_ramachandran_real_values(simple_ctx):
    from protgauge.metrics.structure.validation_metrics import (
        ramachandran_favored_fraction,
        ramachandran_outlier_fraction,
    )

    favored = ramachandran_favored_fraction(simple_ctx)
    outlier = ramachandran_outlier_fraction(simple_ctx)
    assert 0.0 < favored <= 1.0
    assert 0.0 <= outlier <= 1.0
    assert favored + outlier <= 1.0 + 1e-9


def test_ramachandran_classifier_outlier():
    from protgauge.metrics.structure.validation_metrics import _classify_ramachandran

    # Classic right-handed alpha-helix should be favored for GENERAL
    assert _classify_ramachandran(-57.0, -47.0, "GENERAL") == "favored"
    # Positive phi, negative psi is steric outlier for non-GLY
    assert _classify_ramachandran(120.0, -120.0, "GENERAL") == "outlier"
    # Glycine accepts symmetric region
    assert _classify_ramachandran(80.0, 10.0, "GLY") == "favored"


def test_chain_break_count_detects_break():
    from protgauge.metrics.structure.validation_metrics import chain_break_count

    struct = Structure.Structure("brk")
    model = Model.Model(0)
    chain = Chain.Chain("A")
    for idx, x in [(1, 0.0), (2, 3.8), (3, 13.8)]:
        res = Residue.Residue((" ", idx, " "), "ALA", "")
        res.add(_make_atom("CA", [x, 0.0, 0.0], "C", idx))
        chain.add(res)
    model.add(chain)
    struct.add(model)

    assert chain_break_count(EvaluationContext(sample_id="b", structure=struct)) == 1.0


def test_contact_order_range(simple_ctx):
    from protgauge.metrics.structure.validation_metrics import contact_order

    rco = contact_order(simple_ctx)
    assert isinstance(rco, float)
    assert 0.0 < rco < 1.0


def test_clashscore_missing_structure():
    from protgauge.metrics.structure.validation_metrics import clashscore

    ctx = EvaluationContext(sample_id="test")
    with pytest.raises(MissingInputError):
        clashscore(ctx)
