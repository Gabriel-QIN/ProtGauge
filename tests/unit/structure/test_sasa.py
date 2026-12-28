"""Unit tests for SASA metrics."""

from __future__ import annotations

import pytest

from protgauge.core.context import EvaluationContext


@pytest.fixture
def simple_ctx():
    """Create a minimal structure context (requires Biopython)."""
    pytest.importorskip("Bio")
    from pathlib import Path

    from Bio.PDB import PDBParser

    # Use test structure if available
    # 2KL8: de novo designed protein, NMR structure. Taken from the
    # RFdiffusion example inputs; see examples/README.md for provenance.
    test_pdb = Path(__file__).resolve().parents[3] / "examples" / "test_structures" / "2KL8.pdb"
    if test_pdb.exists():
        parser = PDBParser(QUIET=True)
        structure = parser.get_structure("test", str(test_pdb))
        return EvaluationContext(sample_id="test_sasa", structure=structure)
    else:
        pytest.skip("Test PDB file not found")


def test_sasa_total_basic(simple_ctx):
    """Test that sasa_total returns a positive float."""
    pytest.importorskip("Bio")
    from protgauge.metrics.structure.sasa_metrics import sasa_total

    result = sasa_total(simple_ctx)
    assert isinstance(result, float)
    assert result > 0


def test_sasa_per_residue_returns_dict(simple_ctx):
    """Test that sasa_per_residue returns a dict."""
    pytest.importorskip("Bio")
    from protgauge.metrics.structure.sasa_metrics import sasa_per_residue

    result = sasa_per_residue(simple_ctx)
    assert isinstance(result, dict)
    assert len(result) > 0
    # Real Shrake-Rupley SASA is non-negative (buried core residues can be 0.0)
    assert all(v >= 0 for v in result.values())
    assert sum(result.values()) > 0


def test_sasa_total_missing_structure():
    """Test that sasa_total raises on missing structure."""
    pytest.importorskip("Bio")
    from protgauge.core.exceptions import MissingInputError
    from protgauge.metrics.structure.sasa_metrics import sasa_total

    ctx = EvaluationContext(sample_id="test")
    with pytest.raises(MissingInputError):
        sasa_total(ctx)
