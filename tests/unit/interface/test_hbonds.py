"""Unit tests for interface.hbond_count metric."""

from __future__ import annotations

import pytest

from protgauge.core.context import EvaluationContext


def _ctx_from_pdb(tmp_path, pdb_text: str) -> EvaluationContext:
    """Create context from PDB text."""
    pytest.importorskip("Bio")
    from protgauge.io.pdb import read_pdb

    p = tmp_path / "struct.pdb"
    p.write_text(pdb_text)
    structure = read_pdb(p)
    return EvaluationContext(
        sample_id="test_hbond",
        structure=structure,
        binder_chains=("A",),
        target_chains=("B",),
    )


# Two chains with potential H-bond donors/acceptors
# Chain A: 2 residues (SER has OH, GLN has NE2)
# Chain B: 2 residues (ASP has OD, THR has OH)
# Positioned to form H-bonds

HBOND_PDB = """\
ATOM      1  N   SER A   1       0.000   0.000   0.000  1.00 50.00           N
ATOM      2  CA  SER A   1       1.458   0.000   0.000  1.00 50.00           C
ATOM      3  C   SER A   1       2.000   1.420   0.000  1.00 50.00           C
ATOM      4  O   SER A   1       1.300   2.420   0.000  1.00 50.00           O
ATOM      5  CB  SER A   1       2.000  -0.800   1.200  1.00 50.00           C
ATOM      6  OG  SER A   1       3.400  -0.900   1.300  1.00 50.00           O
ATOM      7  H   SER A   1      -0.800   0.300   0.000  1.00 50.00           H
ATOM      8  N   GLN A   2       3.400   2.420   0.000  1.00 50.00           N
ATOM      9  CA  GLN A   2       4.000   3.800   0.000  1.00 50.00           C
ATOM     10  C   GLN A   2       5.500   3.800   0.000  1.00 50.00           C
ATOM     11  O   GLN A   2       6.200   4.800   0.000  1.00 50.00           O
ATOM     12  CB  GLN A   2       3.500   4.600   1.200  1.00 50.00           C
ATOM     13  CG  GLN A   2       4.100   3.900   2.400  1.00 50.00           C
ATOM     14  CD  GLN A   2       3.600   4.600   3.600  1.00 50.00           C
ATOM     15  OE1 GLN A   2       2.600   5.300   3.600  1.00 50.00           O
ATOM     16  NE2 GLN A   2       4.300   4.400   4.700  1.00 50.00           N
ATOM     17  H   GLN A   2       2.700   2.800   0.000  1.00 50.00           H
ATOM     18  N   ASP B   1       3.000   0.000   0.000  1.00 50.00           N
ATOM     19  CA  ASP B   1       4.458   0.000   0.000  1.00 50.00           C
ATOM     20  C   ASP B   1       5.000   1.420   0.000  1.00 50.00           C
ATOM     21  O   ASP B   1       4.300   2.420   0.000  1.00 50.00           O
ATOM     22  CB  ASP B   1       5.000  -0.800   1.200  1.00 50.00           C
ATOM     23  CG  ASP B   1       4.500  -2.200   1.200  1.00 50.00           C
ATOM     24  OD1 ASP B   1       3.600  -2.400   0.400  1.00 50.00           O
ATOM     25  OD2 ASP B   1       5.000  -3.100   1.900  1.00 50.00           O
ATOM     26  H   ASP B   1       2.200   0.300   0.000  1.00 50.00           H
ATOM     27  N   THR B   2       6.400   2.420   0.000  1.00 50.00           N
ATOM     28  CA  THR B   2       7.000   3.800   0.000  1.00 50.00           C
ATOM     29  C   THR B   2       8.500   3.800   0.000  1.00 50.00           C
ATOM     30  O   THR B   2       9.200   4.800   0.000  1.00 50.00           O
ATOM     31  CB  THR B   2       6.500   4.600   1.200  1.00 50.00           C
ATOM     32  OG1 THR B   2       7.000   3.900   2.400  1.00 50.00           O
ATOM     33  CG2 THR B   2       7.000   6.000   1.200  1.00 50.00           C
ATOM     34  H   THR B   2       7.000   2.800   0.000  1.00 50.00           H
END
"""


def test_hbond_count_returns_int(tmp_path):
    """Test that hbond_count returns an integer."""
    from protgauge.metrics.interface.hbonds import hbond_count

    ctx = _ctx_from_pdb(tmp_path, HBOND_PDB)
    count = hbond_count(ctx)
    assert isinstance(count, (int, float)), f"Expected int or float, got {type(count)}"
    assert count >= 0, f"H-bond count should be non-negative, got {count}"


def test_hbond_count_caching(tmp_path):
    """Test that H-bond count is cached."""
    from protgauge.metrics.interface.hbonds import hbond_count

    ctx = _ctx_from_pdb(tmp_path, HBOND_PDB)
    count1 = hbond_count(ctx)
    # Second call should use cache
    count2 = hbond_count(ctx)
    assert count1 == count2, "H-bond count should be cached"


def test_hbond_count_no_interface(tmp_path):
    """Test H-bond count with separated chains (no interface)."""
    from protgauge.metrics.interface.hbonds import hbond_count

    # Two chains far apart
    far_pdb = """\
ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00 50.00           N
ATOM      2  CA  ALA A   1       1.458   0.000   0.000  1.00 50.00           C
ATOM      3  C   ALA A   1       2.000   1.420   0.000  1.00 50.00           C
ATOM      4  O   ALA A   1       1.300   2.420   0.000  1.00 50.00           O
ATOM      5  CB  ALA A   1       2.000  -0.800   1.200  1.00 50.00           C
ATOM      6  N   ALA B   1      50.000   0.000   0.000  1.00 50.00           N
ATOM      7  CA  ALA B   1      51.458   0.000   0.000  1.00 50.00           C
ATOM      8  C   ALA B   1      52.000   1.420   0.000  1.00 50.00           C
ATOM      9  O   ALA B   1      51.300   2.420   0.000  1.00 50.00           O
ATOM     10  CB  ALA B   1      52.000  -0.800   1.200  1.00 50.00           C
END
"""
    ctx = _ctx_from_pdb(tmp_path, far_pdb)
    count = hbond_count(ctx)
    # Separated chains should have 0 H-bonds
    assert count == 0, f"Expected 0 H-bonds for separated chains, got {count}"
