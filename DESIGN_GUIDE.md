# ProtGauge Design Evaluation Guide

Complete guide for evaluating protein designs using ProtGauge metrics.

---

## Table of Contents

1. [Design Types](#design-types)
2. [Metric Categories](#metric-categories)
3. [Usage Examples](#usage-examples)
4. [Best Practices](#best-practices)
5. [Troubleshooting](#troubleshooting)

---

## Design Types

ProtGauge supports 6 design categories, each with specific evaluation strategies:

### 1. Monomer (Single Protein)

Standalone protein without binding partners. Typical uses:
- Scaffolds for protein design
- Engineered enzymes
- Stability/folding assessment

**Evaluation:**
- All 22 developability metrics
- Sequence-based liabilities
- Surface properties

**Command:**
```bash
python examples/comprehensive_design_evaluator.py monomer.pdb --type monomer
```

**Example output:**
```
Sample ID:      my_monomer
Binder Type:    Monomer
Sequence:       MKVLWAALLVTFAGCAKSDQFAA...
Length:         250 residues

Physicochemical Metrics:
  • net_charge_ph                    -2.3456 e
  • hydrophobic_fraction             0.4234 fraction
  • sequence_entropy                 3.8234 bits

Surface Metrics:
  • sasa_total                    1856.7234 A^2
  • largest_hydrophobic_patch_area  412.5600 A^2

Liability Metrics:
  • cysteine_count                  2 count
  • n_glycosylation_site_count      0 count
  • deamidation_motif_count         1 count
```

---

### 2. Protein-Protein Binder

Design targeting another protein. Typical uses:
- Neutralizing antibodies
- Protein therapeutics
- Immune checkpoint inhibitors

**Evaluation:**
- All 22 developability metrics
- Interface metrics (if target provided)
- Complex-specific analysis

**Command:**
```bash
python examples/comprehensive_design_evaluator.py binder.pdb --type protein --target target.pdb
```

**Input files:**
- `binder.pdb`: Designed binder protein
- `target.pdb`: Target protein (must be provided)

---

### 3. Small Molecule Binder

Protein designed to bind small-molecule ligands. Typical uses:
- Enzyme engineering
- Biosensors
- Therapeutic targets

**Evaluation:**
- All 22 developability metrics
- Binding pocket analysis
- Ligand interaction potential

**Command:**
```bash
python examples/comprehensive_design_evaluator.py enzyme.pdb --type small_molecule
```

---

### 4. DNA/RNA Binder

Protein designed to bind nucleic acids. Typical uses:
- Transcription factors
- Nucleic acid sensors
- Epigenetic modulators

**Evaluation:**
- All 22 developability metrics
- DNA-binding domain assessment
- Specificity metrics

**Command:**
```bash
python examples/comprehensive_design_evaluator.py dna_binder.pdb --type nucleic_acid
```

---

### 5. Metal Ion Binder

Protein designed to coordinate metal ions. Typical uses:
- Metalloenzymes
- Metal sensors
- Catalytic designs

**Evaluation:**
- All 22 developability metrics
- Metal coordination geometry
- Stability metrics

**Command:**
```bash
python examples/comprehensive_design_evaluator.py metal_enzyme.pdb --type metal_ion
```

---

### 6. Enzyme

Engineered catalyst design. Typical uses:
- Biomanufacturing
- Biosynthesis
- Waste degradation

**Evaluation:**
- All 22 developability metrics
- Catalytic site analysis
- Substrate binding assessment

**Command:**
```bash
python examples/comprehensive_design_evaluator.py enzyme.pdb --type enzyme
```

---

## Metric Categories

### D03: Physicochemical Properties

**Purpose**: Assess basic protein chemistry and composition

| Metric | Optimal Range | Interpretation |
|--------|---------------|-----------------|
| `net_charge_ph` | -1 to +1 | Lower magnitude = less aggregation risk |
| `hydrophobic_fraction` | 0.35-0.45 | Sweet spot for stability vs solubility |
| `cysteine_fraction` | 0-0.05 | High = more oxidation/aggregation risk |
| `sequence_entropy` | >3.5 bits | Higher = more sequence diversity |
| `amino_acid_composition` | <0.15 | Lower = less compositional bias |
| `low_complexity_fraction` | <0.1 | Lower = less low-complexity regions |

**Use case**: Initial protein quality assessment

---

### D04: Surface Characteristics

**Purpose**: Evaluate solvent accessibility and hydrophobicity

| Metric | Optimal Range | Interpretation |
|--------|---------------|-----------------|
| `sasa_total` | 400-1500 Å² | Varies by protein size |
| `sasa_nonpolar_fraction` | 0.4-0.5 | Hydrophobic core buried |
| `largest_hydrophobic_patch_area` | <300 Å² | Smaller patches = less aggregation |
| `surface_hydrophobic_patch_count` | 1-3 | Multiple small patches better |

**Use case**: Aggregation and solubility prediction

---

### D06: Sequence Liabilities

**Purpose**: Identify problematic sequence features

| Metric | Red Flag | Mitigation |
|--------|----------|-----------|
| `cysteine_count` | >4 free | Form disulfides or use serine/alanine |
| `n_glycosylation_site_count` | >3 | May cause inconsistent glycosylation |
| `oxidation_prone_residue_count` | >2 | Problematic in long-term storage |
| `deamidation_motif_count` | >2 | Potential backbone degradation |
| `unpaired_cysteine_count` | >0 | Will form incorrect disulfides |

**Use case**: Identifying sequence-based problems

---

## Usage Examples

### Example 1: Single Design Evaluation

```bash
python examples/example_developability.py my_design.pdb
```

Outputs all 22 metrics instantly.

---

### Example 2: Batch Comparison

```bash
python examples/example_developability.py design_v1.pdb design_v2.pdb design_v3.pdb
```

Compares across multiple designs.

---

### Example 3: Programmatic Evaluation

```python
from protgauge.core.context import EvaluationContext
from protgauge.core.registry import get_registry
from protgauge.io.pdb import read_pdb
import pandas as pd

# Setup
registry = get_registry()
registry.discover()

# Evaluate multiple PDBs
results = []
for pdb_file in ['design1.pdb', 'design2.pdb', 'design3.pdb']:
    structure = read_pdb(pdb_file)
    
    # Extract sequence
    from Bio.PDB import PPBuilder
    ppb = PPBuilder()
    chains = list(structure.get_chains())
    if chains:
        sequence = str(ppb.build_peptides(chains[0])[0].get_sequence())
    
    ctx = EvaluationContext(
        sample_id=pdb_file,
        sequence=sequence,
        structure=structure
    )
    
    # Evaluate
    row = {'design': pdb_file}
    for spec in registry.list(category='developability'):
        fn = registry.get_fn(spec.name)
        row[spec.name] = fn(ctx)
    
    results.append(row)

# Save results
df = pd.DataFrame(results)
df.to_csv('evaluation_results.csv', index=False)
print(df)
```

---

### Example 4: Filter by Thresholds

```python
from protgauge.metrics.developability import physicochemical, liabilities

# Identify problematic designs
def filter_designs(ctx_list, charge_threshold=2.0, cys_max=4):
    good_designs = []
    for ctx in ctx_list:
        charge = abs(physicochemical.net_charge_ph(ctx))
        cys_count = liabilities.cysteine_count(ctx)
        
        if charge < charge_threshold and cys_count <= cys_max:
            good_designs.append(ctx)
    
    return good_designs
```

---

## Best Practices

### 1. PDB File Preparation

```bash
# Remove water molecules and heteroatoms
pdb_remove_water input.pdb output.pdb

# Keep only chain A
pdb_selchain -A input.pdb output.pdb

# Verify structure
python -c "from Bio import PDB; p = PDB.PDBParser(); s = p.get_structure('x', 'output.pdb'); print(f'Chains: {list(s.get_chains())}')"
```

### 2. Sequence QA

Before evaluation, check:
- No missing residues (gaps indicated by missing atoms)
- Correct chain assembly
- Expected length and composition

```python
from Bio.PDB import PPBuilder

ppb = PPBuilder()
peptides = ppb.build_peptides(chain)
if peptides:
    seq = str(peptides[0].get_sequence())
    print(f"Length: {len(seq)}")
    print(f"Cysteines: {seq.count('C')}")
    print(f"Prolines: {seq.count('P')}")
```

### 3. Interpretation Guide

**Green Flags:**
- Low net charge (|charge| < 1)
- Moderate hydrophobic fraction (0.4-0.45)
- Few free cysteines (<2)
- No N-glycosylation sites

**Yellow Flags:**
- Moderate charge (1 < |charge| < 2)
- High hydrophobic fraction (>0.5)
- 2-4 free cysteines
- 1-2 N-glycosylation sites

**Red Flags:**
- High charge (|charge| > 2)
- Very high hydrophobic fraction (>0.6)
- >4 free cysteines
- >2 N-glycosylation sites
- Unpaired cysteines

### 4. Design Optimization Workflow

```
1. Generate designs (RFdiffusion, ProteinMPNN, etc.)
   ↓
2. Evaluate with ProtGauge (22 metrics)
   ↓
3. Filter by developability thresholds
   ↓
4. Identify problematic features
   ↓
5. Design mutations to improve metrics
   ↓
6. Re-evaluate → Repeat steps 2-6
```

---

## Troubleshooting

### "No peptides extracted from PDB"

**Cause**: PDB has no ATOM records or chains

**Fix**:
```bash
# Verify PDB validity
python -c "from Bio import PDB; p = PDB.PDBParser(QUIET=True); s = p.get_structure('x', 'file.pdb'); print(list(s.get_chains()))"

# Regenerate PDB if needed
pdb4amber file.pdb -o clean.pdb
```

---

### "Missing CA/CB atoms"

**Cause**: Some residues lack backbone or side-chain atoms

**Status**: Normal for some designs; ProtGauge handles this

**Check**:
```python
from protgauge.io.pdb import read_pdb

struct = read_pdb('design.pdb')
for chain in struct.get_chains():
    for res in chain:
        if 'CA' not in res:
            print(f"Missing CA in {res}")
```

---

### "Registry is empty"

**Cause**: Metrics not discovered

**Fix**:
```python
from protgauge.core.registry import get_registry

registry = get_registry()
registry.discover()  # Must call this first!

print(f"Metrics: {len(registry.list())}")
```

---

### Large SASA Values

**Normal?** Yes, depends on protein size

**Expected range**: 400-2000 Å² for typical proteins

**Check**:
```python
# Normalize by protein size
sequence_length = len(sequence)
sasa_per_residue = sasa_total / sequence_length
# Typically 100-200 Å²/residue
```

---

## References

- **D03 Metrics**: Physicochemical analysis based on amino acid properties
- **D04 Metrics**: SASA calculation via BioPython/DSSP integration
- **D06 Metrics**: Motif detection and sequence analysis

Third-party algorithms retain their original licenses.

---

## Support

- **Issues**: GitHub Issues
- **Discussion**: GitHub Discussions
- **Documentation**: See `docs/` folder

