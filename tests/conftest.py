"""Shared pytest fixtures for ProtGauge tests."""
from __future__ import annotations

import json
import textwrap
from pathlib import Path

import numpy as np
import pytest


# ---------------------------------------------------------------------------
# Minimal PDB fixture (10-residue poly-Ala helix)
# ---------------------------------------------------------------------------

MINI_PDB = textwrap.dedent("""\
    ATOM      1  N   ALA A   1       1.458   0.000   0.000  1.00 60.00           N
    ATOM      2  CA  ALA A   1       0.000   0.000   0.000  1.00 60.00           C
    ATOM      3  C   ALA A   1      -0.510   1.420   0.000  1.00 60.00           C
    ATOM      4  O   ALA A   1      -1.710   1.620   0.000  1.00 60.00           O
    ATOM      5  CB  ALA A   1      -0.510  -0.740   1.230  1.00 60.00           C
    ATOM      6  N   ALA A   2      -1.690   2.330   0.000  1.00 65.00           N
    ATOM      7  CA  ALA A   2      -3.090   2.600   0.000  1.00 65.00           C
    ATOM      8  C   ALA A   2      -3.590   3.890   0.700  1.00 65.00           C
    ATOM      9  O   ALA A   2      -4.790   4.090   0.700  1.00 65.00           O
    ATOM     10  CB  ALA A   2      -3.700   1.410   0.700  1.00 65.00           C
    ATOM     11  N   ALA A   3      -2.670   4.750   1.100  1.00 70.00           N
    ATOM     12  CA  ALA A   3      -3.070   6.040   1.700  1.00 70.00           C
    ATOM     13  C   ALA A   3      -2.410   7.210   1.000  1.00 70.00           C
    ATOM     14  O   ALA A   3      -1.210   7.410   1.000  1.00 70.00           O
    ATOM     15  CB  ALA A   3      -2.700   5.990   3.190  1.00 70.00           C
    END
""")


MINI_CONFIDENCE = {
    "plddt": [60.0, 65.0, 70.0],
    "ptm": 0.75,
    "iptm": 0.65,
    "pae": [[0.5, 1.0, 1.5], [1.0, 0.5, 1.0], [1.5, 1.0, 0.5]],
}


@pytest.fixture
def mini_pdb_file(tmp_path: Path) -> Path:
    p = tmp_path / "mini.pdb"
    p.write_text(MINI_PDB)
    return p


@pytest.fixture
def mini_confidence_file(tmp_path: Path) -> Path:
    p = tmp_path / "scores.json"
    p.write_text(json.dumps(MINI_CONFIDENCE))
    return p


@pytest.fixture
def mini_plddt() -> np.ndarray:
    return np.array([60.0, 65.0, 70.0])


@pytest.fixture
def mini_pae() -> np.ndarray:
    return np.array([[0.5, 1.0, 1.5], [1.0, 0.5, 1.0], [1.5, 1.0, 0.5]])


@pytest.fixture
def simple_sequence() -> str:
    return "MAKTVL"


@pytest.fixture
def alanine_sequence() -> str:
    return "AAAAAAAAAA"


# ---------------------------------------------------------------------------
# Developability fixtures: disulfide bonding + surface/SASA PDBs
# ---------------------------------------------------------------------------

# Four CYS residues, isolated chain:
#  - res 1 & 2: SG atoms ~2.05 A apart -> forms one disulfide bond
#  - res 3: SG atom far from everything else -> unpaired (has SG, no partner)
#  - res 4: backbone + CB only, NO SG atom -> missing-SG (unknown bonding state)
DISULFIDE_PDB = textwrap.dedent("""\
    ATOM      1  N   CYS A   1       0.000   0.000   0.000  1.00 50.00           N
    ATOM      2  CA  CYS A   1       1.458   0.000   0.000  1.00 50.00           C
    ATOM      3  C   CYS A   1       2.000   1.420   0.000  1.00 50.00           C
    ATOM      4  O   CYS A   1       1.300   2.420   0.000  1.00 50.00           O
    ATOM      5  CB  CYS A   1       2.000  -0.800   1.200  1.00 50.00           C
    ATOM      6  SG  CYS A   1       3.700  -1.300   1.200  1.00 50.00           S
    ATOM      7  N   CYS A   2       3.400   2.420   0.000  1.00 50.00           N
    ATOM      8  CA  CYS A   2       4.000   3.800   0.000  1.00 50.00           C
    ATOM      9  C   CYS A   2       5.500   3.800   0.000  1.00 50.00           C
    ATOM     10  O   CYS A   2       6.200   4.800   0.000  1.00 50.00           O
    ATOM     11  CB  CYS A   2       3.500   4.600   1.200  1.00 50.00           C
    ATOM     12  SG  CYS A   2       4.100  -0.830   1.600  1.00 50.00           S
    ATOM     13  N   CYS A   3      30.000   0.000   0.000  1.00 50.00           N
    ATOM     14  CA  CYS A   3      31.458   0.000   0.000  1.00 50.00           C
    ATOM     15  C   CYS A   3      32.000   1.420   0.000  1.00 50.00           C
    ATOM     16  O   CYS A   3      31.300   2.420   0.000  1.00 50.00           O
    ATOM     17  CB  CYS A   3      32.000  -0.800   1.200  1.00 50.00           C
    ATOM     18  SG  CYS A   3      33.700  -1.300   1.200  1.00 50.00           S
    ATOM     19  N   CYS A   4      60.000   0.000   0.000  1.00 50.00           N
    ATOM     20  CA  CYS A   4      61.458   0.000   0.000  1.00 50.00           C
    ATOM     21  C   CYS A   4      62.000   1.420   0.000  1.00 50.00           C
    ATOM     22  O   CYS A   4      61.300   2.420   0.000  1.00 50.00           O
    ATOM     23  CB  CYS A   4      62.000  -0.800   1.200  1.00 50.00           C
    END
""")


@pytest.fixture
def disulfide_pdb_text() -> str:
    return DISULFIDE_PDB


# Three well-separated residues (LEU nonpolar, ASP charged, SER polar),
# each with a minimal backbone + CB so side-chain SASA classification is
# meaningful. Residues are placed far apart (30 A spacing) to avoid any
# unintended burial between them.
SURFACE_PDB = textwrap.dedent("""\
    ATOM      1  N   LEU A   1       0.000   0.000   0.000  1.00 50.00           N
    ATOM      2  CA  LEU A   1       1.458   0.000   0.000  1.00 50.00           C
    ATOM      3  C   LEU A   1       2.000   1.420   0.000  1.00 50.00           C
    ATOM      4  O   LEU A   1       1.300   2.420   0.000  1.00 50.00           O
    ATOM      5  CB  LEU A   1       2.000  -0.800   1.200  1.00 50.00           C
    ATOM      6  CG  LEU A   1       1.900  -2.300   1.200  1.00 50.00           C
    ATOM      7  CD1 LEU A   1       2.600  -2.900   2.400  1.00 50.00           C
    ATOM      8  CD2 LEU A   1       2.500  -3.000  -0.050  1.00 50.00           C
    ATOM      9  N   ASP A   2      30.000   0.000   0.000  1.00 50.00           N
    ATOM     10  CA  ASP A   2      31.458   0.000   0.000  1.00 50.00           C
    ATOM     11  C   ASP A   2      32.000   1.420   0.000  1.00 50.00           C
    ATOM     12  O   ASP A   2      31.300   2.420   0.000  1.00 50.00           O
    ATOM     13  CB  ASP A   2      32.000  -0.800   1.200  1.00 50.00           C
    ATOM     14  CG  ASP A   2      31.900  -2.300   1.200  1.00 50.00           C
    ATOM     15  OD1 ASP A   2      32.600  -2.900   2.400  1.00 50.00           O
    ATOM     16  OD2 ASP A   2      31.200  -3.000  -0.050  1.00 50.00           O
    ATOM     17  N   SER A   3      60.000   0.000   0.000  1.00 50.00           N
    ATOM     18  CA  SER A   3      61.458   0.000   0.000  1.00 50.00           C
    ATOM     19  C   SER A   3      62.000   1.420   0.000  1.00 50.00           C
    ATOM     20  O   SER A   3      61.300   2.420   0.000  1.00 50.00           O
    ATOM     21  CB  SER A   3      62.000  -0.800   1.200  1.00 50.00           C
    ATOM     22  OG  SER A   3      61.900  -2.300   1.200  1.00 50.00           O
    END
""")


@pytest.fixture
def surface_pdb_text() -> str:
    return SURFACE_PDB
