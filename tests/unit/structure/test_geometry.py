"""Unit tests for geometry metrics."""
from __future__ import annotations

import pytest
from protgauge.core.context import EvaluationContext


@pytest.fixture
def simple_ctx():
    """Create a minimal structure context."""
    pytest.importorskip("Bio")
    from Bio.PDB import PDBParser
    from pathlib import Path
    
    # 2KL8: de novo designed protein, NMR structure. Taken from the
    # RFdiffusion example inputs; see examples/README.md for provenance.
    test_pdb = (
        Path(__file__).resolve().parents[3]
        / "examples" / "test_structures" / "2KL8.pdb"
    )
    if test_pdb.exists():
        parser = PDBParser(QUIET=True)
        structure = parser.get_structure("test", str(test_pdb))
        return EvaluationContext(sample_id="test_geom", structure=structure)
    else:
        pytest.skip("Test PDB file not found")


def test_radius_of_gyration_returns_float(simple_ctx):
    """Test that radius_of_gyration returns a float."""
    pytest.importorskip("Bio")
    from protgauge.metrics.structure.geometry_metrics import radius_of_gyration
    
    result = radius_of_gyration(simple_ctx)
    assert isinstance(result, float)
    assert result > 0


def test_radius_of_gyration_reasonable_range(simple_ctx):
    """Test that Rg is in reasonable range for proteins."""
    pytest.importorskip("Bio")
    from protgauge.metrics.structure.geometry_metrics import radius_of_gyration
    
    result = radius_of_gyration(simple_ctx)
    # Most proteins: Rg between 5-30 Å
    assert 1 < result < 100


def test_radius_of_gyration_missing_structure():
    """Test that radius_of_gyration raises on missing structure."""
    pytest.importorskip("Bio")
    from protgauge.core.exceptions import MissingInputError
    from protgauge.metrics.structure.geometry_metrics import radius_of_gyration
    
    ctx = EvaluationContext(sample_id="test")
    with pytest.raises(MissingInputError):
        radius_of_gyration(ctx)
