"""Unit tests for validation metrics."""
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
        return EvaluationContext(sample_id="test_val", structure=structure)
    else:
        pytest.skip("Test PDB file not found")


def test_clashscore_returns_float(simple_ctx):
    """Test that clashscore returns a float."""
    pytest.importorskip("Bio")
    from protgauge.metrics.structure.validation_metrics import clashscore
    
    result = clashscore(simple_ctx)
    assert isinstance(result, float)
    assert result >= 0


def test_clashscore_reasonable_range(simple_ctx):
    """Test that clashscore is in reasonable range."""
    pytest.importorskip("Bio")
    from protgauge.metrics.structure.validation_metrics import clashscore
    
    result = clashscore(simple_ctx)
    # Clash scores typically range from 0-100+ (outliers can be higher)
    assert 0 <= result < 1000


def test_ramachandran_outlier_fraction_returns_float(simple_ctx):
    """Test that ramachandran_outlier_fraction returns a float between 0 and 1."""
    pytest.importorskip("Bio")
    from protgauge.metrics.structure.validation_metrics import ramachandran_outlier_fraction
    
    result = ramachandran_outlier_fraction(simple_ctx)
    assert isinstance(result, float)
    assert 0 <= result <= 1


def test_clashscore_missing_structure():
    """Test that clashscore raises on missing structure."""
    pytest.importorskip("Bio")
    from protgauge.core.exceptions import MissingInputError
    from protgauge.metrics.structure.validation_metrics import clashscore
    
    ctx = EvaluationContext(sample_id="test")
    with pytest.raises(MissingInputError):
        clashscore(ctx)
