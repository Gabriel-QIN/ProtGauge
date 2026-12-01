"""Unit tests for secondary structure metrics."""
from __future__ import annotations

import pytest
from protgauge.core.context import EvaluationContext


@pytest.fixture
def simple_ctx():
    """Create a minimal structure context."""
    pytest.importorskip("Bio")
    from Bio.PDB import PDBParser
    from pathlib import Path
    
    test_pdb = Path("j:/2026/ProtGauge/examples/test_structures/test_simple.pdb")
    if test_pdb.exists():
        parser = PDBParser(QUIET=True)
        structure = parser.get_structure("test", str(test_pdb))
        return EvaluationContext(sample_id="test_ss", structure=structure)
    else:
        pytest.skip("Test PDB file not found")


def test_secondary_structure_returns_string(simple_ctx):
    """Test that secondary_structure returns a string."""
    pytest.importorskip("Bio")
    from protgauge.metrics.structure.secondary_structure import secondary_structure
    
    result = secondary_structure(simple_ctx)
    assert isinstance(result, str)
    assert len(result) > 0


def test_secondary_structure_valid_chars(simple_ctx):
    """Test that secondary structure uses only H/E/L."""
    pytest.importorskip("Bio")
    from protgauge.metrics.structure.secondary_structure import secondary_structure
    
    result = secondary_structure(simple_ctx)
    assert all(c in 'HEL' for c in result)


def test_helix_fraction_returns_float(simple_ctx):
    """Test that helix_fraction returns a float between 0 and 1."""
    pytest.importorskip("Bio")
    from protgauge.metrics.structure.secondary_structure import helix_fraction
    
    result = helix_fraction(simple_ctx)
    assert isinstance(result, float)
    assert 0 <= result <= 1


def test_sheet_fraction_returns_float(simple_ctx):
    """Test that sheet_fraction returns a float between 0 and 1."""
    pytest.importorskip("Bio")
    from protgauge.metrics.structure.secondary_structure import sheet_fraction
    
    result = sheet_fraction(simple_ctx)
    assert isinstance(result, float)
    assert 0 <= result <= 1


def test_fractions_sum_reasonably(simple_ctx):
    """Test that helix + sheet fractions are reasonable."""
    pytest.importorskip("Bio")
    from protgauge.metrics.structure.secondary_structure import helix_fraction, sheet_fraction
    
    h_frac = helix_fraction(simple_ctx)
    s_frac = sheet_fraction(simple_ctx)
    # Should both be relatively small (not sum to >1 with loops)
    assert h_frac + s_frac <= 1.01  # allow small floating point error
