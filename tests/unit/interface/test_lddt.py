"""Unit tests for interface.lddt metric."""
from __future__ import annotations

import pytest
from protgauge.core.context import EvaluationContext


def _ctx_from_pdb_pair(tmp_path, model_pdb: str, reference_pdb: str) -> EvaluationContext:
    """Create context with model and reference structures."""
    pytest.importorskip("Bio")
    from protgauge.io.pdb import read_pdb

    model_path = tmp_path / "model.pdb"
    model_path.write_text(model_pdb)
    model_struct = read_pdb(model_path)

    ref_path = tmp_path / "reference.pdb"
    ref_path.write_text(reference_pdb)
    ref_struct = read_pdb(ref_path)

    return EvaluationContext(
        sample_id="test_lddt",
        structure=model_struct,
        reference=ref_struct,
        binder_chains=("A",),
        target_chains=("B",),
    )


# Two-chain complex
MODEL_LDDT_PDB = """\
ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00 50.00           N
ATOM      2  CA  ALA A   1       1.458   0.000   0.000  1.00 50.00           C
ATOM      3  C   ALA A   1       2.000   1.420   0.000  1.00 50.00           C
ATOM      4  O   ALA A   1       1.300   2.420   0.000  1.00 50.00           O
ATOM      5  CB  ALA A   1       2.000  -0.800   1.200  1.00 50.00           C
ATOM      6  N   ALA A   2       3.400   2.420   0.000  1.00 50.00           N
ATOM      7  CA  ALA A   2       4.000   3.800   0.000  1.00 50.00           C
ATOM      8  C   ALA A   2       5.500   3.800   0.000  1.00 50.00           C
ATOM      9  O   ALA A   2       6.200   4.800   0.000  1.00 50.00           O
ATOM     10  CB  ALA A   2       3.500   4.600   1.200  1.00 50.00           C
ATOM     11  N   ALA B   1       7.000   0.000   0.000  1.00 50.00           N
ATOM     12  CA  ALA B   1       8.458   0.000   0.000  1.00 50.00           C
ATOM     13  C   ALA B   1       9.000   1.420   0.000  1.00 50.00           C
ATOM     14  O   ALA B   1       8.300   2.420   0.000  1.00 50.00           O
ATOM     15  CB  ALA B   1       9.000  -0.800   1.200  1.00 50.00           C
ATOM     16  N   ALA B   2      10.400   2.420   0.000  1.00 50.00           N
ATOM     17  CA  ALA B   2      11.000   3.800   0.000  1.00 50.00           C
ATOM     18  C   ALA B   2      12.500   3.800   0.000  1.00 50.00           C
ATOM     19  O   ALA B   2      13.200   4.800   0.000  1.00 50.00           O
ATOM     20  CB  ALA B   2      10.500   4.600   1.200  1.00 50.00           C
END
"""

# Reference: same as model
REF_LDDT_PDB = MODEL_LDDT_PDB


def test_lddt_identical_structures(tmp_path):
    """Test lDDT with identical model and reference."""
    from protgauge.metrics.interface.lddt import lddt

    ctx = _ctx_from_pdb_pair(tmp_path, MODEL_LDDT_PDB, REF_LDDT_PDB)
    score = lddt(ctx)
    # Perfect match should give lDDT ~1.0 (all distances preserved)
    assert 0.95 <= score <= 1.0, f"Expected lDDT ~1.0 for identical structures, got {score}"


def test_lddt_in_range(tmp_path):
    """Test that lDDT is always in [0, 1]."""
    from protgauge.metrics.interface.lddt import lddt

    ctx = _ctx_from_pdb_pair(tmp_path, MODEL_LDDT_PDB, REF_LDDT_PDB)
    score = lddt(ctx)
    assert 0.0 <= score <= 1.0, f"lDDT should be in [0,1], got {score}"


def test_lddt_caching(tmp_path):
    """Test that lDDT results are cached."""
    from protgauge.metrics.interface.lddt import lddt

    ctx = _ctx_from_pdb_pair(tmp_path, MODEL_LDDT_PDB, REF_LDDT_PDB)
    score1 = lddt(ctx)
    # Second call should use cache
    score2 = lddt(ctx)
    assert score1 == score2, "lDDT should be cached"


def test_lddt_direction(tmp_path):
    """Test that lDDT is higher_better in the registry."""
    from protgauge.metrics.interface.lddt import lddt
    from protgauge.core.registry import get_registry

    ctx = _ctx_from_pdb_pair(tmp_path, MODEL_LDDT_PDB, REF_LDDT_PDB)
    score = lddt(ctx)

    registry = get_registry()
    spec = registry.get_spec("interface.lddt")
    assert spec.direction == "higher_better"
