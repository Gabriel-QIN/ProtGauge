# RFdiffusion + ProtGauge Workflow

A complete protein design -> evaluation -> optimization pipeline

## Installation

### 1. RFdiffusion

```bash
# Clone the repository
git clone https://github.com/RosettaCommons/RFdiffusion.git
cd RFdiffusion

# Install dependencies
pip install -e .

# Download model weights (~1.5 GB)
python scripts/download_models.py
```

### 2. Check the installation

```bash
python -c "from rf_diffusion.inference import Diffuser; print('RFdiffusion OK')"
python -c "import torch; print(f'PyTorch: {torch.__version__}'); print(f'CUDA: {torch.cuda.is_available()}')"
```

---

## Workflow 1: Monomer design

### Step 1: Generate designs

```bash
python RFdiffusion/scripts/inference.py \
  --input_pdb structures/template.pdb \
  --output_dir outputs/monomer_designs \
  --num_designs 5 \
  --design_steps 50
```

### Step 2: Evaluate every design

```bash
cd ProtGauge
python examples/developability_batch.py ../RFdiffusion/outputs/monomer_designs/ \
  --output monomer_evaluation.csv
```

### Step 3: Select the best designs

```bash
python examples/filter_designs.py monomer_evaluation.csv \
  --metric developability.net_charge_ph \
  --min_value -1.0 \
  --max_value 1.0 \
  --top 3
```

---

## Workflow 2: Protein-protein binder design

### Step 1: Prepare the target

```bash
# Download the target structure
wget https://files.rcsb.org/download/1MBN.pdb
mv 1MBN.pdb structures/target.pdb
```

### Step 2: Generate binders

```bash
python RFdiffusion/scripts/inference.py \
  --mode protein_binder \
  --target_pdb structures/target.pdb \
  --binder_len 50-100 \
  --output_dir outputs/binders \
  --num_designs 10
```

### Step 3: Evaluate the binders

```bash
cd ProtGauge
for design in ../RFdiffusion/outputs/binders/*.pdb; do
  python examples/comprehensive_design_evaluator.py "$design" \
    --type protein \
    --target ../structures/target.pdb \
    --json >> binder_results.jsonl
done
```

### Step 4: Analyze the results

```bash
python << 'EOF'
import json
import pandas as pd

results = []
with open('binder_results.jsonl') as f:
    for line in f:
        results.append(json.loads(line))

df = pd.DataFrame([
    {
        'design': r['design_id'],
        'ipTM': r['metrics']['confidence.iptm']['value'],
        'pDockQ': r['metrics']['confidence.pdockq']['value'],
        'BSA': r['metrics']['interface.bsa']['value'],
    }
    for r in results
])

print(df.sort_values('pDockQ', ascending=False))
EOF
```

---

## Workflow 3: Enzyme active site design

### Step 1: Define the active site

```bash
# Create the constraint file (constraints.json)
{
  "active_site_residues": [12, 34, 56, 78],
  "catalytic_mechanism": "serine_protease",
  "cofactor": "NAD"
}
```

### Step 2: Generate enzymes

```bash
python RFdiffusion/scripts/inference.py \
  --mode enzyme \
  --constraints_file constraints.json \
  --scaffold_pdb structures/scaffold.pdb \
  --output_dir outputs/enzymes \
  --num_designs 20
```

### Step 3: Evaluate the enzyme designs

```bash
cd ProtGauge
python examples/comprehensive_design_evaluator.py enzyme_design.pdb \
  --type enzyme \
  --output enzyme_metrics.json
```

---

## Workflow 4: Batch design optimization loop

```python
#!/usr/bin/env python
"""
Iterative design optimization:
1. Generate candidate designs
2. Evaluate all metrics
3. Identify bottlenecks
4. Iterate and improve
"""

import json
import subprocess
from pathlib import Path
import pandas as pd

def run_generation(iteration: int, n_designs: int = 10):
    """Run RFdiffusion"""
    output_dir = f"outputs/iteration_{iteration}"
    subprocess.run([
        "python", "RFdiffusion/scripts/inference.py",
        "--output_dir", output_dir,
        "--num_designs", str(n_designs),
    ])
    return output_dir

def run_evaluation(pdb_dir: str) -> pd.DataFrame:
    """Evaluate with ProtGauge"""
    results = []
    for pdb_file in Path(pdb_dir).glob("*.pdb"):
        result = subprocess.run([
            "python", "ProtGauge/examples/comprehensive_design_evaluator.py",
            str(pdb_file),
            "--type", "monomer",
            "--json"
        ], capture_output=True, text=True)
        results.append(json.loads(result.stdout))
    return pd.DataFrame(results)

def identify_bottlenecks(df: pd.DataFrame):
    """Identify the main weaknesses of the designs"""
    metrics_summary = {}
    for col in df.columns:
        if col.startswith('metrics.'):
            metric_name = col.split('.')[-1]
            mean_val = df[col].mean()
            std_val = df[col].std()
            metrics_summary[metric_name] = {
                'mean': mean_val,
                'std': std_val,
                'low': mean_val - std_val,
                'high': mean_val + std_val,
            }
    return metrics_summary

# Main loop
for iteration in range(5):
    print(f"\n=== Iteration {iteration + 1} ===")
    
    # Generate
    output_dir = run_generation(iteration, n_designs=10)
    
    # Evaluate
    df = run_evaluation(output_dir)
    
    # Analyze
    bottlenecks = identify_bottlenecks(df)
    
    print(f"Best designs:")
    print(df.nlargest(3, 'confidence.ptm')[['design_id', 'confidence.ptm']])
    
    print(f"\nBottlenecks (avg ± std):")
    for metric, stats in bottlenecks.items():
        print(f"  {metric}: {stats['mean']:.3f} ± {stats['std']:.3f}")
```

---

## Advanced: optimizing several objectives at once

```bash
# Pareto front analysis
python examples/pareto_analysis.py evaluation_results.csv \
  --objectives "confidence.ptm:max" \
              "developability.net_charge_ph:range(-1,1)" \
              "developability.sasa_nonpolar_fraction:min" \
  --output pareto_designs.csv
```

---

## Example output

### Monomer evaluation

```
Design ID:          design_001
Design type:        monomer
Sequence length:    234 aa

Key metrics:
  • confidence.ptm                               0.89
  • developability.net_charge_ph                 0.34 e
  • developability.sasa_nonpolar_fraction        0.42 fraction
  • developability.disulfide_count               1.0000 count
  • developability.n_glycosylation_site_count    0.0000 count

Result: ✅ PASS (all key metrics in range)
```

### Binder evaluation

```
Design ID:          binder_002
Target:             1MBN (protein kinase)
Binder length:      78 aa

Interface metrics:
  • confidence.iptm                              0.75
  • confidence.pdockq                            0.68
  • interface.bsa                                1250 Ų
  • interface.n_contacts                         125

Result: ✅ GOOD (moderate affinity, open to optimization)
```

---

## Common commands

```bash
# Generate 10 monomer designs
python RFdiffusion/scripts/inference.py \
  --num_designs 10 \
  --output_dir designs/

# Generate binders 50-150 aa long
python RFdiffusion/scripts/inference.py \
  --mode protein_binder \
  --binder_len 50-150 \
  --target_pdb target.pdb

# Generate a DNA-binding protein (100-200 aa)
python RFdiffusion/scripts/inference.py \
  --mode nucleic_acid_binder \
  --binder_len 100-200 \
  --nucleic_acid DNA

# Evaluate a single PDB
python ProtGauge/examples/comprehensive_design_evaluator.py design.pdb --type monomer

# Batch evaluation with CSV output
python ProtGauge/examples/developability_batch.py designs_dir/ --output results.csv
```

---

## References and model weights

- **RFdiffusion**: https://github.com/RosettaCommons/RFdiffusion
- **Model weights**: Automatically downloaded on first use (~1.5 GB)
- **Citation**: Watson et al., Nature 2024

---

## Troubleshooting

### "CUDA out of memory"
```bash
# Reduce the batch size
python RFdiffusion/scripts/inference.py \
  --batch_size 1 \
  --num_designs 5
```

### "No CUDA device found"
```bash
# Run on CPU (slow but works)
python RFdiffusion/scripts/inference.py \
  --device cpu \
  --num_designs 1
```

### Missing ProtGauge metrics
Some metrics need extra input such as a ligand or a metal, and are skipped when the structure does not contain it. That is expected.

---

## Recommended workflow summary

```
RFdiffusion generates designs
       ↓
ProtGauge evaluation (22 metrics)
       ↓
Pareto front filtering
       ↓
Top 3 candidates (for experimental validation)
       ↓
Iterative improvement (based on feedback)
```
