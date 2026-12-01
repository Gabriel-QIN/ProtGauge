# RFdiffusion + ProtGauge Integration Guide

## Quick Start (3 minutes)

### 1. Create the Conda environment

```bash
conda create -n rfd_protgauge python=3.10 pytorch::pytorch torchvision torchaudio pytorch-cuda=12.1 -c pytorch -c nvidia -y
conda activate rfd_protgauge
```

### 2. Install RFdiffusion

```bash
git clone https://github.com/RosettaCommons/RFdiffusion.git
cd RFdiffusion
pip install -e .
python scripts/download_models.py  # ~1.5 GB, one-time
cd ..
```

### 3. Install ProtGauge

```bash
cd ProtGauge
pip install -e ".[bio]"
cd ..
```

### 4. Check the installation

```bash
python -c "from rf_diffusion.inference import Diffuser; print('RFdiffusion OK')"
python -c "from protgauge.core.registry import get_registry; print('ProtGauge OK')"
```

---

## Running the full pipeline

### Generate and evaluate all 5 design types in one command

```bash
python ProtGauge/examples/rfd_full_pipeline.py \
  --designs_per_type 5 \
  --output pipeline_results/
```

This automatically:
1. ✓ Generates 5 protein-protein binders
2. ✓ Generates 5 protein-small molecule binders  
3. ✓ Generates 5 enzyme designs
4. ✓ Generates 5 metal-ion binding proteins
5. ✓ Generates 5 DNA/RNA binding proteins
6. ✓ Evaluates all 25 designs with the 22 ProtGauge metrics
7. ✓ Writes the results out as CSV

### Output

```
pipeline_results/
├── designs/
│   ├── protein_binder/          (5 PDB files)
│   ├── small_molecule_binder/   (5 PDB files)
│   ├── enzyme/                  (5 PDB files)
│   ├── metal_ion_binder/        (5 PDB files)
│   └── nucleic_acid_binder/     (5 PDB files)
├── protein_binder_results.csv
├── small_molecule_binder_results.csv
├── enzyme_results.csv
├── metal_ion_binder_results.csv
├── nucleic_acid_binder_results.csv
├── all_designs_evaluation.csv   (summary)
└── metadata.json
```

---

## Advanced: custom designs

### Protein-protein binder (against a chosen target)

```bash
# 1. Prepare the target
wget https://files.rcsb.org/download/1MBN.pdb
mv 1MBN.pdb structures/target.pdb

# 2. Generate binders (50-100 aa)
python RFdiffusion/scripts/inference.py \
  --mode protein_binder \
  --target_pdb structures/target.pdb \
  --binder_len 50-100 \
  --output_dir outputs/binders \
  --num_designs 10

# 3. Evaluate
for pdb in outputs/binders/*.pdb; do
  python ProtGauge/examples/comprehensive_design_evaluator.py "$pdb" \
    --type protein \
    --target structures/target.pdb \
    --json >> binder_eval.jsonl
done

# 4. Analyze
python << 'EOF'
import json
import pandas as pd
results = [json.loads(line) for line in open('binder_eval.jsonl')]
df = pd.DataFrame(results)
print(df[['design_id', 'ipTM', 'pDockQ', 'BSA']].sort_values('pDockQ', ascending=False))
EOF
```

### Enzyme design (active-site constraints)

```bash
# 1. Write the constraints file
mkdir -p constraints
cat > constraints/enzyme.json << 'EOF'
{
  "active_site_residues": [12, 34, 56, 78],
  "catalytic_mechanism": "serine_protease",
  "cofactor": "NAD"
}
EOF

# 2. Generate enzymes (200-300 aa)
python RFdiffusion/scripts/inference.py \
  --mode enzyme \
  --constraints_file constraints/enzyme.json \
  --binder_len 200-300 \
  --output_dir outputs/enzymes \
  --num_designs 10

# 3. Evaluate
python ProtGauge/examples/comprehensive_design_evaluator.py outputs/enzymes/*.pdb --type enzyme
```

### Metal-ion binding protein

```bash
python RFdiffusion/scripts/inference.py \
  --mode metal_ion \
  --metal ZN \
  --binder_len 100-250 \
  --output_dir outputs/metal_binders \
  --num_designs 10
```

### DNA/RNA binding protein

```bash
python RFdiffusion/scripts/inference.py \
  --mode nucleic_acid_binder \
  --nucleic_acid DNA \
  --binder_len 150-300 \
  --output_dir outputs/dna_binders \
  --num_designs 10
```

---

## What ProtGauge evaluates

Every design is scored on the following metrics:

### Physicochemical (D03)
- `net_charge_ph` — net protein charge @ pH 7.0
- `hydrophobic_fraction` — fraction of hydrophobic residues
- `sequence_entropy` — Shannon entropy of the sequence
- `instability_index` — protein stability

### Surface properties (D04)
- `sasa_total` — total solvent-accessible surface area
- `sasa_nonpolar_fraction` — fraction of hydrophobic surface
- `surface_hydrophobic_patch_count` — number of hydrophobic patches
- `largest_hydrophobic_patch_area` — area of the largest patch

### Developability liabilities (D06)
- `disulfide_count` — number of disulfide bonds
- `n_glycosylation_site_count` — glycosylation sites
- `oxidation_prone_residue_count` — oxidation-prone residues
- `deamidation_motif_count` — deamidation sites
- `cysteine_count` — total cysteines

---

## Analyzing the results

### CSV format

```csv
design,design_type,sequence_length,developability.net_charge_ph,developability.sasa_total,...
binder_001,protein_binder,78,0.34,1250.5,...
enzyme_001,enzyme,245,-0.12,2340.2,...
```

### Analysis in Python

```python
import pandas as pd

# Load the results
df = pd.read_csv('pipeline_results/all_designs_evaluation.csv')

# Summary statistics per design type
print(df.groupby('design_type')[['developability.net_charge_ph', 
                                  'developability.sasa_total',
                                  'sequence.instability_index']].mean())

# Pick out the best design
best_binder = df[df['design_type'] == 'protein_binder'].nlargest(1, 'developability.sasa_nonpolar_fraction')
print(best_binder[['design', 'sequence_length', 'developability.net_charge_ph']])

# Multi-objective optimization (Pareto front)
from scipy.spatial import ConvexHull
import numpy as np

obj1 = df['developability.net_charge_ph'].values
obj2 = df['developability.sasa_total'].values
points = np.column_stack([obj1, obj2])
hull = ConvexHull(points)
pareto_designs = df.iloc[hull.vertices]
print(f"Pareto optimal designs: {len(pareto_designs)}")
```

---

## FAQ

### Q: How long does generation take?

**A**: 5-30 minutes per design, depending on length and GPU. 5 types x 5 designs comes to roughly 2-3 hours in total.

### Q: Can I generate only some of the types?

**A**: Yes, pass the `--types` argument:
```bash
python rfd_full_pipeline.py --types protein_binder enzyme --designs_per_type 10
```

### Q: What does evaluation need?

**A**: Only the PDB files. ProtGauge then:
- Reads the structure and sequence
- Computes all 22 metrics
- Returns the results as CSV

### Q: Can I add my own metrics?

**A**: Yes. ProtGauge supports registering custom metrics; see the main ProtGauge documentation.

---

## Suggested workflow

```
Day 1: Install and verify
  → setup_rfd_pipeline.sh

Day 2-3: Generate designs
  → python rfd_full_pipeline.py --designs_per_type 20

Day 4: Analyze the results
  → Pareto front filtering
  → Shortlist the top 5 candidates

Day 5: Refine
  → Iterate on the best candidates
  → Re-evaluate

Day 6+: Experimental validation
  → Synthesize the top 3 candidates
  → Biochemical characterization
```

---

## References and citations

**RFdiffusion**:
> Watson et al. "Broadly applicable and accurate protein design by integrating structure prediction networks and diffusion generative models." 
> *Nature* 2024

**ProtGauge**:
> (Citation pending)

**ProtT5** (used for feature encoding):
> Elnaggar et al. "ProtTrans: toward cracking the language of Life's processes with pre-trained transformers."
> *IEEE/ACM Transactions on Computational Biology and Bioinformatics* 2021

---

## Getting help

RFdiffusion Issues: https://github.com/RosettaCommons/RFdiffusion/issues
ProtGauge Issues: https://github.com/[your-org]/ProtGauge/issues
