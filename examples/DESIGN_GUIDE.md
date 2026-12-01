# Comprehensive Design Evaluation Examples

This directory contains complete examples for evaluating protein designs and predictions.

## Quick Start

### Single Design Evaluation

```bash
# Evaluate a monomer protein
python comprehensive_design_evaluator.py protein.pdb --type monomer

# Evaluate a protein-protein binder
python comprehensive_design_evaluator.py binder.pdb --type protein --target target.pdb

# Evaluate a protein-DNA binder
python comprehensive_design_evaluator.py dna_binder.pdb --type nucleic_acid

# Evaluate a protein-small molecule binder
python comprehensive_design_evaluator.py ligand_binder.pdb --type small_molecule

# Evaluate a metal-coordinating protein
python comprehensive_design_evaluator.py metal_protein.pdb --type metal_ion

# Export to CSV
python comprehensive_design_evaluator.py design.pdb --output-csv results.csv
```

## Design Types Supported

### 1. Monomer (Single Protein)
Evaluate predicted structures or design stability:
```bash
python comprehensive_design_evaluator.py af2_prediction.pdb --type monomer
```

**Key metrics**:
- Confidence: pLDDT, pTM (from AlphaFold)
- Sequence: MW, pI, hydrophobicity, charge
- Developability: SASA, disulfides, charge-pH

### 2. Protein-Protein Binder
Design binders to target proteins:
```bash
python comprehensive_design_evaluator.py my_binder.pdb --type protein --target target.pdb
```

**Key metrics**:
- Interface: buried surface area, contact count
- Confidence: interface pTM (ipTM)
- Developability: surface properties, charge

### 3. Protein-Nucleic Acid Binder
Design DNA/RNA-binding proteins:
```bash
python comprehensive_design_evaluator.py dna_binder.pdb --type nucleic_acid
```

**Key metrics**:
- Net charge pH: positive charge (DNA/RNA attraction)
- Hydrophobicity: base stacking interactions
- SASA: surface accessibility
- Disulfides: structural stability

### 4. Protein-Small Molecule Binder
Design ligand-binding proteins:
```bash
python comprehensive_design_evaluator.py ligand_binder.pdb --type small_molecule
```

**Key metrics**:
- Pocket RMSD (if reference available)
- PoseBusters validity checks
- Developability: hydrophobic fraction, cysteine count

### 5. Metal Ion Binder
Design metal-coordinating proteins:
```bash
python comprehensive_design_evaluator.py metal_protein.pdb --type metal_ion
```

**Key metrics**:
- Metal coordination number
- Coordination geometry RMSD
- Developability: cysteine/histidine content

## Batch Evaluation

Evaluate multiple designs at once:

```bash
python developability_batch.py

# This will:
# 1. Find all .pdb files in test_structures/
# 2. Evaluate each one
# 3. Export results to developability_results.csv
# 4. Generate heatmap visualization
# 5. Create comparison plots
```

## Filtering and Analysis

Filter designs by quality criteria:

```python
from comprehensive_design_evaluator import ProteinDesignEvaluator, BinderType

evaluator = ProteinDesignEvaluator()

# Evaluate multiple designs
for pdb_file in design_files:
    evaluator.evaluate_design(
        pdb_file,
        binder_type=BinderType.PROTEIN,
        target_pdb="target.pdb"
    )

# Export results
evaluator.export_csv("all_designs.csv")

# Print specific design report
evaluator.print_report("design_001")
```

## Example Workflows

### Workflow 1: AF2/AF3 Prediction Evaluation

```bash
# 1. Generate structures with AlphaFold
# → rank_000.pdb, rank_001.pdb, etc.

# 2. Evaluate each prediction
for pdb in rank_*.pdb; do
    python comprehensive_design_evaluator.py "$pdb" --type monomer
done

# 3. Export all results
python -c "
from comprehensive_design_evaluator import ProteinDesignEvaluator
e = ProteinDesignEvaluator()
for pdb in glob('rank_*.pdb'):
    e.evaluate_design(pdb)
e.export_csv('predictions.csv')
"
```

### Workflow 2: Multi-Type Design Comparison

```bash
# Evaluate different binder designs
python comprehensive_design_evaluator.py binder_v1.pdb --type protein --target target.pdb
python comprehensive_design_evaluator.py binder_v2.pdb --type protein --target target.pdb
python comprehensive_design_evaluator.py binder_v3.pdb --type protein --target target.pdb

# Compare results
python developability_batch.py  # generates heatmap and comparisons
```

## Metric Categories by Design Type

| Design Type | Categories |
|------------|-----------|
| Monomer | Sequence, Confidence, Developability |
| Protein Binder | Sequence, Confidence, Interface, Developability |
| Nucleic Acid Binder | Sequence, Developability, Nucleic Acid |
| Small Molecule Binder | Sequence, Developability, Ligand |
| Metal Ion Binder | Sequence, Developability, Metal |

## Output Examples

### Sample Report Output

```
================================================================================
Design Evaluation Report
================================================================================
Sample ID:      my_binder_v3
Binder Type:    Protein
Sequence:       MAKTVLGSGSGSVQVQVSAPAKAKAVQVQVDPVQVQVDPQVQ...
Length:         150 residues
Structure File: designs/my_binder_v3.pdb
================================================================================

SEQUENCE
--------------------------------------------------------------------------------
sequence.length                                              150           count
sequence.molecular_weight                                 16452.7            Da
sequence.isoelectric_point                                   6.34             —
sequence.instability_index                                  31.45             —

DEVELOPABILITY
--------------------------------------------------------------------------------
developability.net_charge_ph                                 2.34              e
developability.sasa_total                                 1234.56            A^2
developability.disulfide_count                             1.00            count
developability.cysteine_count                              2.00            count

INTERFACE
--------------------------------------------------------------------------------
interface.bsa                                              567.89            A^2
interface.n_contacts                                       45.00            count
```

### CSV Export Format

```csv
Sample,Binder Type,Sequence Length,sequence.length,sequence.molecular_weight,...
my_binder_v1,protein,150,150,16452.7,...
my_binder_v2,protein,155,155,16823.4,...
target_binder,nucleic_acid,142,142,15234.2,...
```

## Tips

1. **Always start with a reference target** for binder evaluation
2. **Check charge at pH 7.4** for serum stability assessment
3. **Monitor SASA components** for hydrophobicity/solubility balance
4. **Verify disulfide bonds** for structural stability
5. **Use batch evaluation** for systematic design iteration
