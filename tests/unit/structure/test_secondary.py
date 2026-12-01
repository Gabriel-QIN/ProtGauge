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
    
    # 2KL8: de novo designed protein, NMR structure. Taken from the
    # RFdiffusion example inputs; see examples/README.md for provenance.
    test_pdb = (
        Path(__file__).resolve().parents[3]
        / "examples" / "test_structures" / "2KL8.pdb"
    )
    if test_pdb.exists():
        parser = PDBParser(QUIET=True)
        structure = parser.get_structure("test", str(test_pdb))
        return EvaluationContext(sample_id="test_ss", structure=structure)
    else:
        pytest.skip("Test PDB file not found")


def test_secondary_structure_returns_numeric_mapping(simple_ctx):
    """The metric returns per-residue numeric codes, keyed by chain:resseq.

    MetricResult.value is numeric by contract, so the metric cannot return the
    H/E/L string; assign_secondary_structure() is the string entry point.
    """
    pytest.importorskip("Bio")
    from protgauge.metrics.structure.secondary_structure import (
        SS_CODES,
        secondary_structure,
    )

    result = secondary_structure(simple_ctx)
    assert isinstance(result, dict)
    assert len(result) > 0
    assert all(isinstance(k, str) and ":" in k for k in result)
    assert all(v in set(SS_CODES.values()) for v in result.values())


def test_assign_secondary_structure_valid_chars(simple_ctx):
    """The string assignment uses only H/E/L."""
    pytest.importorskip("Bio")
    from protgauge.metrics.structure.secondary_structure import (
        assign_secondary_structure,
    )

    result = assign_secondary_structure(simple_ctx.structure)
    assert len(result) > 0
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
