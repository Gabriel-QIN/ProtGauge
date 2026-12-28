"""Unit tests for structure-level disulfide detection (D06, structure half)."""

from __future__ import annotations

import pytest

from protgauge.core.context import EvaluationContext


def _ctx_from_pdb(tmp_path, pdb_text: str) -> EvaluationContext:
    pytest.importorskip("Bio")
    from protgauge.io.pdb import read_pdb

    p = tmp_path / "ds.pdb"
    p.write_text(pdb_text)
    structure = read_pdb(p)
    return EvaluationContext(sample_id="test", structure=structure)


def test_disulfide_count_detects_one_pair(tmp_path, disulfide_pdb_text):
    from protgauge.metrics.developability.disulfide import disulfide_count

    ctx = _ctx_from_pdb(tmp_path, disulfide_pdb_text)
    # Residues 1 & 2 are ~2.05 A apart (SG-SG); residue 3 is isolated;
    # residue 4 has no SG at all.
    assert disulfide_count(ctx) == 1.0


def test_unpaired_cysteine_count_excludes_missing_sg(tmp_path, disulfide_pdb_text):
    from protgauge.metrics.developability.disulfide import unpaired_cysteine_count

    ctx = _ctx_from_pdb(tmp_path, disulfide_pdb_text)
    # Residue 3 has an SG but is far from any other -> unpaired.
    # Residue 4 has no SG -> must NOT be counted here.
    assert unpaired_cysteine_count(ctx) == 1.0


def test_missing_sg_count(tmp_path, disulfide_pdb_text):
    from protgauge.metrics.developability.disulfide import cysteine_missing_sg_count

    ctx = _ctx_from_pdb(tmp_path, disulfide_pdb_text)
    assert cysteine_missing_sg_count(ctx) == 1.0
