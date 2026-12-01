# ProtGauge Examples

This directory contains example scripts demonstrating how to use ProtGauge metrics.

## Developability Metrics Example

The developability metrics evaluate 22 different aspects of protein sequences and structures, organized into three categories:

### Running the Examples

#### Single or Multiple Structure Evaluation

```bash
# Single target
python example_developability.py target.pdb

# Multiple targets (for comparison)
python example_developability.py target_A.pdb target_B.pdb target_C.pdb
```

#### Batch Processing with Filtering and Visualization

```bash
# Batch evaluation with filtering and plots
python developability_batch.py

# This generates:
#   - developability_results.csv (all metrics)
#   - heatmap.png (Nature-style heatmap)
#   - sasa_comparison.png (bar chart comparison)
```

#### Test Structures

`test_structures/` holds real experimental structures, taken from the
[RFdiffusion](https://github.com/RosettaCommons/RFdiffusion) example inputs:

| File | PDB entry | Contents |
|---|---|---|
| `1qys.pdb` | 1QYS | Top7, a de novo designed protein (single chain, mixed α/β) |
| `1YCR.pdb` | 1YCR | MDM2 bound to a p53 peptide (two chains, peptide-binder reference) |
| `2KL8.pdb` | 2KL8 | De novo designed protein, NMR structure (single chain) |
| `nickel_symmetric_motif.pdb` | — | Symmetric His motif for metal-binding site design |

### Input Format

- **PDB files**: Standard PDB format (see `test_structures/` for examples)
- Protein structures can be downloaded from PDB (https://www.rcsb.org)
- Local AlphaFold predictions in PDB format also work

### Output

The script outputs:

1. **Per-sample report** with all 22 metrics grouped by domain:
   - D03 Physicochemical (6 metrics): charge, hydrophobicity, composition, entropy, complexity
   - D04 Surface/SASA (9 metrics): solvent-accessible surface area components, hydrophobic patches
   - D06 Liabilities (7 metrics): sequence liabilities (glycosylation, oxidation, deamidation sites), disulfide bonds

2. **Comparison table** (if multiple targets provided) showing key metrics side-by-side

### Example Output

```
======================================================================
Sample: target_A
======================================================================

  • developability.net_charge_ph                 2.3421            e
  • developability.hydrophobic_fraction           0.3521      fraction
  • developability.cysteine_fraction              0.0245      fraction
  • developability.amino_acid_composition         0.0750      fraction
  • developability.sequence_entropy               3.2145          bits
  • developability.low_complexity_fraction        0.1234      fraction
  • developability.sasa_total                  1234.5600         A^2
  • developability.sasa_nonpolar                 456.7200         A^2
  • developability.sasa_polar                    312.4100         A^2
  • developability.sasa_charged                  465.4300         A^2
  • developability.sasa_nonpolar_fraction         0.3701      fraction
  • developability.surface_hydrophobic_patch_count    3.0000         count
  • developability.largest_hydrophobic_patch_area  245.6700         A^2
  • developability.cysteine_count                 2.0000         count
  • developability.n_glycosylation_site_count     1.0000         count
  • developability.oxidation_prone_residue_count  3.0000         count
  • developability.deamidation_motif_count        2.0000         count
  • developability.disulfide_count                1.0000         count
  • developability.unpaired_cysteine_count        0.0000         count
  • developability.cysteine_missing_sg_count      0.0000         count
```

### Metric Descriptions

| Domain | Metric | Interpretation |
|--------|--------|-----------------|
| **D03** | `net_charge_ph` | Protein charge at a given pH (default pH=7.0) |
| | `hydrophobic_fraction` | Fraction of residues with high hydrophobicity (Kyte & Doolittle) |
| | `cysteine_fraction` | Fraction of cysteines (potential disulfide bonds) |
| | `sequence_entropy` | Shannon entropy of AA composition (0-5.3 bits for 20 AAs) |
| | `low_complexity_fraction` | Fraction of low-complexity regions (sliding window entropy < 2.0 bits) |
| **D04** | `sasa_total` | Total solvent-accessible surface area (Ų) |
| | `sasa_nonpolar` | SASA of nonpolar residues (A, V, L, I, M, F, W, P, G, C) |
| | `sasa_polar` | SASA of polar residues (S, T, N, Q, Y) |
| | `sasa_charged` | SASA of charged residues (R, K, H, D, E) |
| | `surface_hydrophobic_patch_count` | Number of exposed hydrophobic clusters (connected components) |
| | `largest_hydrophobic_patch_area` | Size of largest hydrophobic patch (Ų) |
| **D06** | `n_glycosylation_site_count` | Asparagine glycosylation motifs (N[^P][ST]) |
| | `oxidation_prone_residue_count` | Methionine + Tryptophan count (oxidation-prone) |
| | `deamidation_motif_count` | Asparagine deamidation motifs (N[GS]) |
| | `disulfide_count` | Disulfide bonds detected (SG-SG distance ≤ 2.5 Å) |
| | `unpaired_cysteine_count` | Cysteines with resolved SG but no partner |
| | `cysteine_missing_sg_count` | Cysteines with missing SG coordinates (unknown bonding) |

### Input Requirements

- **Sequence**: Extracted automatically from structure
- **Structure**: Valid PDB format with backbone atoms (N, CA, C, O) + CB for SASA calculations
- **Resolution**: Works at any resolution; missing atoms handled gracefully

### Example PDB Sources

```bash
# Download from RCSB PDB
wget https://files.rcsb.org/download/1MBN.pdb

# Or use local AlphaFold predictions:
# AF_P12345_model_v4.pdb
```

### Comparing Targets

### Key indicators for DNA/RNA binding

When designing protein binders for nucleic acids, focus on:
- **net_charge_ph**: Positive charge attracts negatively charged phosphate backbone
- **hydrophobic_fraction**: Hydrophobic stacking with bases
- **cysteine_count**: Structural stability via disulfide bonds
- **sasa_total**: Surface accessibility for binding

---

## 2. Protein-Protein Binder Design

Design and evaluate protein-protein binders:

```bash
python example_protein_binder.py designed_binder.pdb target_protein.pdb
```

**Output metrics**:
- Sequence properties (MW, pI, hydrophobicity)
- Confidence scores (pLDDT, pTM, ipTM)
- Interface quality (BSA, contacts)
- Developability (charge, SASA, disulfides)

---

## 3. Protein-Nucleic Acid Binder Design

Design protein binders for DNA/RNA targets:

```bash
python example_nucleic_acid_binder.py protein.pdb target_dna.pdb
```

**Key metrics for DNA/RNA binding**:
- **Electrostatic**: net_charge_ph (positive preferred)
- **Hydrophobic**: hydrophobic_fraction (base stacking)
- **Structural**: cysteine_count, sasa components
- **Developability**: complete physicochemical profile

---

## 4. Batch Comparison and Filtering

Compare multiple designs and filter by quality criteria:

```bash
python developability_batch.py
```

**Features**:
- Evaluate 22+ metrics on batch of PDB files
- Filter by metric thresholds
- Export to CSV for downstream analysis
- Generate Nature-style heatmaps and bar charts

---

## Example Output
