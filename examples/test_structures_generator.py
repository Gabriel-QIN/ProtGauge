"""Simple PDB test structure for developability metric testing."""

# 20-residue α-helix poly-Ala with one disulfide bond and mixed residues
# Useful for testing:
#   - Net charge variation (pH dependent)
#   - SASA composition
#   - Disulfide detection
#   - Cysteine handling

TEST_STRUCTURE_MIXED = """ATOM      1  N   ALA A   1       1.458   0.000   0.000  1.00 60.00           N
ATOM      2  CA  ALA A   1       0.000   0.000   0.000  1.00 60.00           C
ATOM      3  C   ALA A   1      -0.510   1.420   0.000  1.00 60.00           C
ATOM      4  O   ALA A   1      -1.710   1.620   0.000  1.00 60.00           O
ATOM      5  CB  ALA A   1      -0.510  -0.740   1.230  1.00 60.00           C
ATOM      6  N   LEU A   2      -1.690   2.330   0.000  1.00 65.00           N
ATOM      7  CA  LEU A   2      -3.090   2.600   0.000  1.00 65.00           C
ATOM      8  C   LEU A   2      -3.590   3.890   0.700  1.00 65.00           C
ATOM      9  O   LEU A   2      -4.790   4.090   0.700  1.00 65.00           O
ATOM     10  CB  LEU A   2      -3.700   1.410   0.700  1.00 65.00           C
ATOM     11  CG  LEU A   2      -3.300   0.050   0.100  1.00 65.00           C
ATOM     12  CD1 LEU A   2      -3.950  -1.100   0.800  1.00 65.00           C
ATOM     13  CD2 LEU A   2      -3.650  -0.040  -1.400  1.00 65.00           C
ATOM     14  N   ASP A   3      -2.670   4.750   1.100  1.00 70.00           N
ATOM     15  CA  ASP A   3      -3.070   6.040   1.700  1.00 70.00           C
ATOM     16  C   ASP A   3      -2.410   7.210   1.000  1.00 70.00           C
ATOM     17  O   ASP A   3      -1.210   7.410   1.000  1.00 70.00           O
ATOM     18  CB  ASP A   3      -2.700   5.990   3.190  1.00 70.00           C
ATOM     19  CG  ASP A   3      -3.100   4.700   3.890  1.00 70.00           C
ATOM     20  OD1 ASP A   3      -3.800   3.900   3.290  1.00 70.00           O
ATOM     21  OD2 ASP A   3      -2.700   4.550   5.090  1.00 70.00           O
ATOM     22  N   CYS A   4      -3.230   8.030   0.370  1.00 75.00           N
ATOM     23  CA  CYS A   4      -2.700   9.260  -0.200  1.00 75.00           C
ATOM     24  C   CYS A   4      -1.210   9.370  -0.040  1.00 75.00           C
ATOM     25  O   CYS A   4      -0.590   8.330  -0.040  1.00 75.00           O
ATOM     26  CB  CYS A   4      -3.280  10.500   0.400  1.00 75.00           C
ATOM     27  SG  CYS A   4      -4.950  10.650   0.080  1.00 75.00           S
ATOM     28  N   SER A   5      -0.620  10.550  0.100  1.00 72.00           N
ATOM     29  CA  SER A   5       0.820  10.700   0.230  1.00 72.00           C
ATOM     30  C   SER A   5       1.360  11.950  -0.410  1.00 72.00           C
ATOM     31  O   SER A   5       2.530  12.270  -0.280  1.00 72.00           O
ATOM     32  CB  SER A   5       1.470  10.750   1.610  1.00 72.00           C
ATOM     33  OG  SER A   5       1.080  11.950   2.230  1.00 72.00           O
ATOM     34  N   LYS A   6       0.510  12.680  -1.130  1.00 70.00           N
ATOM     35  CA  LYS A   6       0.930  13.900  -1.800  1.00 70.00           C
ATOM     36  C   LYS A   6       0.520  15.120  -1.000  1.00 70.00           C
ATOM     37  O   LYS A   6      -0.640  15.580  -1.000  1.00 70.00           O
ATOM     38  CB  LYS A   6       0.360  14.000  -3.220  1.00 70.00           C
ATOM     39  CG  LYS A   6       0.900  12.900  -4.130  1.00 70.00           C
ATOM     40  CD  LYS A   6       0.290  13.050  -5.520  1.00 70.00           C
ATOM     41  CE  LYS A   6       0.850  12.000  -6.470  1.00 70.00           C
ATOM     42  NZ  LYS A   6       0.260  12.180  -7.820  1.00 70.00           N
ATOM     43  N   TRP A   7       1.510  15.670  -0.320  1.00 68.00           N
ATOM     44  CA  TRP A   7       1.280  16.820   0.520  1.00 68.00           C
ATOM     45  C   TRP A   7       1.890  18.100  -0.000  1.00 68.00           C
ATOM     46  O   TRP A   7       2.950  18.380   0.510  1.00 68.00           O
ATOM     47  CB  TRP A   7       1.780  16.520   1.940  1.00 68.00           C
ATOM     48  CG  TRP A   7       0.950  15.510   2.700  1.00 68.00           C
ATOM     49  CD1 TRP A   7      -0.400  15.330   2.620  1.00 68.00           C
ATOM     50  CD2 TRP A   7       1.280  14.600   3.780  1.00 68.00           C
ATOM     51  CE2 TRP A   7       0.100  13.930   4.280  1.00 68.00           C
ATOM     52  CE3 TRP A   7       2.450  14.260   4.410  1.00 68.00           C
ATOM     53  NE1 TRP A   7      -0.900  14.400   3.550  1.00 68.00           N
ATOM     54  CH2 TRP A   7       1.360  12.740   5.620  1.00 68.00           C
ATOM     55  CZ2 TRP A   7       0.100  13.070   5.350  1.00 68.00           C
ATOM     56  CZ3 TRP A   7       2.440  13.410   5.470  1.00 68.00           C
ATOM     57  N   HIS A   8       1.180  18.890  -0.900  1.00 65.00           N
ATOM     58  CA  HIS A   8       1.670  20.150  -1.410  1.00 65.00           C
ATOM     59  C   HIS A   8       2.100  21.050  -0.280  1.00 65.00           C
ATOM     60  O   HIS A   8       3.270  21.370  -0.080  1.00 65.00           O
ATOM     61  CB  HIS A   8       0.550  20.820  -2.200  1.00 65.00           C
ATOM     62  CG  HIS A   8       0.850  20.480  -3.620  1.00 65.00           C
ATOM     63  CD2 HIS A   8       1.880  19.800  -4.170  1.00 65.00           C
ATOM     64  ND1 HIS A   8      -0.080  20.820  -4.590  1.00 65.00           N
ATOM     65  CE1 HIS A   8       0.550  20.330  -5.620  1.00 65.00           C
ATOM     66  NE2 HIS A   8       1.670  19.760  -5.420  1.00 65.00           N
ATOM     67  N   MET A   9       1.150  21.590  0.500  1.00 62.00           N
ATOM     68  CA  MET A   9       1.470  22.450   1.620  1.00 62.00           C
ATOM     69  C   MET A   9       2.100  23.750   1.200  1.00 62.00           C
ATOM     70  O   MET A   9       3.260  23.820   0.750  1.00 62.00           O
ATOM     71  CB  MET A   9       0.220  22.670   2.470  1.00 62.00           C
ATOM     72  CG  MET A   9      -0.520  21.400   2.750  1.00 62.00           C
ATOM     73  SD  MET A   9      -1.950  21.700   3.780  1.00 62.00           S
ATOM     74  CE  MET A   9      -2.410  20.040   4.070  1.00 62.00           C
ATOM     75  N   GLU A  10       1.370  24.800   1.400  1.00 60.00           N
ATOM     76  CA  GLU A  10       1.880  26.070   1.000  1.00 60.00           C
ATOM     77  C   GLU A  10       2.650  26.650   2.150  1.00 60.00           C
ATOM     78  O   GLU A  10       3.790  26.280   2.450  1.00 60.00           O
ATOM     79  CB  GLU A  10       0.730  26.990   0.600  1.00 60.00           C
ATOM     80  CG  GLU A  10      -0.100  26.350  -0.500  1.00 60.00           C
ATOM     81  CD  GLU A  10      -1.250  27.280  -0.900  1.00 60.00           C
ATOM     82  OE1 GLU A  10      -1.650  28.150  -0.100  1.00 60.00           O
ATOM     83  OE2 GLU A  10      -1.820  27.020  -1.980  1.00 60.00           O
END
"""

# Simple test case: 3 isolated residues
TEST_STRUCTURE_SIMPLE = """ATOM      1  N   LEU A   1       0.000   0.000   0.000  1.00 50.00           N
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
"""

if __name__ == "__main__":
    # Save test structures to files
    from pathlib import Path
    
    test_dir = Path(__file__).parent / "test_structures"
    test_dir.mkdir(exist_ok=True)
    
    (test_dir / "test_mixed.pdb").write_text(TEST_STRUCTURE_MIXED)
    (test_dir / "test_simple.pdb").write_text(TEST_STRUCTURE_SIMPLE)
    
    print("Test structures saved to:")
    print(f"  - {test_dir / 'test_mixed.pdb'}")
    print(f"  - {test_dir / 'test_simple.pdb'}")
