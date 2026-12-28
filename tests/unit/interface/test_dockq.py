"""Unit tests for interface.irmsd, interface.lrmsd, interface.fnat metrics."""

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
        sample_id="test_dockq",
        structure=model_struct,
        reference=ref_struct,
        binder_chains=("A",),
        target_chains=("B",),
    )


# Simple two-chain protein complex: A (binder) and B (target)
# Chain A: 3 residues (Ala)
# Chain B: 3 residues (Ala)
# A and B are close enough to form an interface

MODEL_PDB = """\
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
ATOM     11  N   ALA A   3       5.400   5.100   0.000  1.00 50.00           N
ATOM     12  CA  ALA A   3       6.800   6.000   0.000  1.00 50.00           C
ATOM     13  C   ALA A   3       7.300   7.200   0.700  1.00 50.00           C
ATOM     14  O   ALA A   3       8.500   7.400   0.700  1.00 50.00           O
ATOM     15  CB  ALA A   3       6.900   5.800   1.500  1.00 50.00           C
ATOM     16  N   ALA B   1       7.000   0.000   0.000  1.00 50.00           N
ATOM     17  CA  ALA B   1       8.458   0.000   0.000  1.00 50.00           C
ATOM     18  C   ALA B   1       9.000   1.420   0.000  1.00 50.00           C
ATOM     19  O   ALA B   1       8.300   2.420   0.000  1.00 50.00           O
ATOM     20  CB  ALA B   1       9.000  -0.800   1.200  1.00 50.00           C
ATOM     21  N   ALA B   2      10.400   2.420   0.000  1.00 50.00           N
ATOM     22  CA  ALA B   2      11.000   3.800   0.000  1.00 50.00           C
ATOM     23  C   ALA B   2      12.500   3.800   0.000  1.00 50.00           C
ATOM     24  O   ALA B   2      13.200   4.800   0.000  1.00 50.00           O
ATOM     25  CB  ALA B   2      10.500   4.600   1.200  1.00 50.00           C
ATOM     26  N   ALA B   3      12.400   5.100   0.000  1.00 50.00           N
ATOM     27  CA  ALA B   3      13.800   6.000   0.000  1.00 50.00           C
ATOM     28  C   ALA B   3      14.300   7.200   0.700  1.00 50.00           C
ATOM     29  O   ALA B   3      15.500   7.400   0.700  1.00 50.00           O
ATOM     30  CB  ALA B   3      13.900   5.800   1.500  1.00 50.00           C
END
"""

# Reference: same structure (perfect match)
REF_PDB = MODEL_PDB


def test_interface_irmsd_identical_structures(tmp_path):
    """Test iRMSD with identical model and reference."""
    from protgauge.metrics.interface.dockq_intermediates import interface_irmsd

    ctx = _ctx_from_pdb_pair(tmp_path, MODEL_PDB, REF_PDB)
    irmsd = interface_irmsd(ctx)
    # Identical structures should have ~0 iRMSD
    assert irmsd < 0.1, f"Expected iRMSD ~0 for identical structures, got {irmsd}"


def test_interface_irmsd_caching(tmp_path):
    """Test that iRMSD results are cached in ctx.properties."""
    from protgauge.metrics.interface.dockq_intermediates import interface_irmsd

    ctx = _ctx_from_pdb_pair(tmp_path, MODEL_PDB, REF_PDB)
    irmsd1 = interface_irmsd(ctx)
    # Second call should use cache
    irmsd2 = interface_irmsd(ctx)
    assert irmsd1 == irmsd2


def test_interface_lrmsd_identical_structures(tmp_path):
    """Test lRMSD with identical model and reference."""
    from protgauge.metrics.interface.dockq_intermediates import interface_lrmsd

    ctx = _ctx_from_pdb_pair(tmp_path, MODEL_PDB, REF_PDB)
    lrmsd = interface_lrmsd(ctx)
    # Identical structures should have ~0 lRMSD
    assert lrmsd < 0.1, f"Expected lRMSD ~0 for identical structures, got {lrmsd}"


def test_interface_lrmsd_direction(tmp_path):
    """Test that lRMSD is lower_better (lower value = better)."""
    from protgauge.core.registry import get_registry
    from protgauge.metrics.interface.dockq_intermediates import interface_lrmsd

    ctx = _ctx_from_pdb_pair(tmp_path, MODEL_PDB, REF_PDB)
    lrmsd = interface_lrmsd(ctx)
    assert lrmsd >= 0.0, "lRMSD should be non-negative"

    # Check metric spec
    registry = get_registry()
    spec = registry.get_spec("interface.lrmsd")
    assert spec.direction == "lower_better"


def test_interface_fnat_perfect_preservation(tmp_path):
    """Test Fnat with identical structures (perfect contact preservation)."""
    from protgauge.metrics.interface.dockq_intermediates import interface_fnat

    ctx = _ctx_from_pdb_pair(tmp_path, MODEL_PDB, REF_PDB)
    fnat = interface_fnat(ctx)
    # Perfect match should give fnat = 1.0 (or close)
    assert 0.9 <= fnat <= 1.0, f"Expected high Fnat for identical structures, got {fnat}"


def test_interface_fnat_in_range(tmp_path):
    """Test that Fnat is always in [0, 1]."""
    from protgauge.metrics.interface.dockq_intermediates import interface_fnat

    ctx = _ctx_from_pdb_pair(tmp_path, MODEL_PDB, REF_PDB)
    fnat = interface_fnat(ctx)
    assert 0.0 <= fnat <= 1.0, f"Fnat should be in [0,1], got {fnat}"
