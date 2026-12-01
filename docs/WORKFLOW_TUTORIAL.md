# ProtGauge Complete Workflow Tutorial

Step-by-step guide to evaluating protein designs using ProtGauge, with real-world case studies.

---

## Part 1: Quick Start (5 minutes)

### Minimal Working Example

```python
from protgauge import load_metrics, Evaluator
from protgauge.core.context import EvaluationContext
from Bio import PDB

# Step 1: Load all available metrics
load_metrics()

# Step 2: Prepare input data
parser = PDB.PDBParser(QUIET=True)
structure = parser.get_structure("design", "design.pdb")

# Create evaluation context
ctx = EvaluationContext(
    sample_id="design_001",
    structure=structure,
    binder_chains=["A"],           # Which chains are designed
    target_chains=["B"],           # Which chains are targets
)

# Step 3: Evaluate key metrics
evaluator = Evaluator()
results = evaluator.evaluate(ctx, [
    "confidence.interface_plddt",
    "interface.hbond_count",
    "interface.bsa",
    "structure.clashscore",
    "structure.ramachandran_outlier_fraction",
])

# Step 4: Inspect results
print("=== Design Evaluation ===")
for metric_name, value in results.items():
    print(f"{metric_name}: {value}")

# Step 5: Simple pass/fail check
quality_score = (
    (results["confidence.interface_plddt"] / 100) * 0.3 +
    (min(results["interface.bsa"], 800) / 800) * 0.3 +
    (1.0 - min(results["structure.clashscore"], 50) / 50) * 0.4
)

if quality_score > 0.6:
    print("✓ PASS: Design looks promising")
else:
    print("✗ FAIL: Design needs refinement")
```

**Output**:
```
=== Design Evaluation ===
confidence.interface_plddt: 78.5
interface.hbond_count: 6
interface.bsa: 650.3
structure.clashscore: 8.2
structure.ramachandran_outlier_fraction: 0.015

✓ PASS: Design looks promising
```

---

## Part 2: Step-by-Step Workflow (25 minutes)

### Step 1: Structure Loading and Validation

```python
from Bio import PDB
from protgauge.io import load_confidence_data

# Load structure
pdb_file = "predictions/design_v1.pdb"
parser = PDB.PDBParser(QUIET=True)
structure = parser.get_structure("design", pdb_file)

# Validate structure
print(f"Chains: {list(structure[0].get_chains())}")
for chain in structure[0]:
    residues = list(chain)
    print(f"Chain {chain.id}: {len(residues)} residues")
    
    # Check for missing atoms
    for res in residues:
        if "CA" not in res:
            print(f"  WARNING: Missing Cα in {res.id}")

# Load confidence data (pLDDT, PAE)
confidence = load_confidence_data("predictions/design_v1_confidence.json")
# or: confidence = load_confidence_data("predictions/design_v1_confidence.npz")

print(f"Confidence data loaded: {confidence}")
```

**Common Issues**:
- Missing chain IDs → Assign manually with `structure[0][' '].id = 'A'`
- Non-continuous residue numbering → Use `assign_sequential_residues()`
- Missing confidence data → Some metrics skip gracefully; others raise errors

---

### Step 2: Input Data Preparation

```python
from protgauge.core.context import EvaluationContext
from rdkit import Chem

# Option A: Protein-protein interface (binder design)
ctx_binder = EvaluationContext(
    sample_id="binder_design_v1",
    structure=structure,
    confidence=confidence,          # From pdb_confidence.json
    binder_chains=["A"],            # Designed binder
    target_chains=["B"],            # Target receptor
    task="protein_binder",
)

# Option B: Protein-ligand complex
ligand_mol = Chem.MolFromMolFile("ligand.mol")
ctx_ligand = EvaluationContext(
    sample_id="docking_pose_1",
    structure=structure,
    confidence=confidence,
    ligand=ligand_mol,
    binder_chains=["A"],            # Protein
    ligand_chains=["L"],            # Ligand component
    task="ligand_docking",
)

# Option C: Catalytic protein with motif constraints
from protgauge.core.motif import MotifSpec

motif = MotifSpec(
    residues=["HIS45", "GLU52", "ASP78"],  # Active site residues
    description="Catalytic triad",
)

ctx_catalysis = EvaluationContext(
    sample_id="catalyst_v1",
    structure=structure,
    confidence=confidence,
    binder_chains=["A"],
    motif=motif,
    task="catalysis",
)

# Option D: Nucleic acid–protein complex
ctx_naprotein = EvaluationContext(
    sample_id="dna_binder_v1",
    structure=structure,
    confidence=confidence,
    binder_chains=["A"],            # Protein
    target_chains=["B"],            # DNA/RNA
    task="nucleic_acid_binding",
)
```

---

### Step 3: Metric Selection and Configuration

```python
from protgauge.core.presets import PRESET_BINDER_DESIGN, PRESET_CATALYSIS

# Option A: Use task-specific preset
evaluator = Evaluator()

results = evaluator.evaluate(ctx_binder, preset="binder_design")
# Automatically uses 25+ recommended metrics for protein binders

# Option B: Select specific metrics
core_metrics = [
    "confidence.interface_plddt",
    "confidence.pdockq2",
    "interface.bsa",
    "interface.hbond_count",
    "structure.clashscore",
    "developability.sap",
]

results = evaluator.evaluate(ctx_binder, core_metrics)

# Option C: Dynamic metric discovery
from protgauge.core.metrics import find_metrics_by_category, find_metrics_by_direction

confidence_metrics = find_metrics_by_category("confidence")
higher_better = find_metrics_by_direction("higher_better")

# Combine: confidence metrics that are higher_better
selected = [m.name for m in confidence_metrics if m in higher_better]
results = evaluator.evaluate(ctx_binder, selected)
```

---

### Step 4: Batch Evaluation (10+ designs)

```python
import json
from pathlib import Path
from tqdm import tqdm

# Load all predictions
predictions_dir = Path("predictions")
design_files = sorted(predictions_dir.glob("design_*.pdb"))

results_all = []

for pdb_file in tqdm(design_files, desc="Evaluating designs"):
    # Parse structure and confidence
    structure = parser.get_structure("design", str(pdb_file))
    conf_file = pdb_file.with_suffix(".json").name.replace(".pdb", "_confidence.json")
    confidence = load_confidence_data(predictions_dir / conf_file)
    
    # Create context
    ctx = EvaluationContext(
        sample_id=pdb_file.stem,
        structure=structure,
        confidence=confidence,
        binder_chains=["A"],
        target_chains=["B"],
    )
    
    # Evaluate
    results = evaluator.evaluate(ctx, preset="binder_design")
    results_all.append({
        "sample_id": ctx.sample_id,
        **results
    })

# Save results to JSON
with open("evaluation_results.json", "w") as f:
    json.dump(results_all, f, indent=2)

# Or save to CSV for spreadsheet analysis
import pandas as pd
df = pd.DataFrame(results_all)
df.to_csv("evaluation_results.csv", index=False)

print(f"Evaluated {len(results_all)} designs")
print(f"\nTop 5 by pdockq2:")
df_sorted = df.sort_values("confidence.pdockq2", ascending=False)
print(df_sorted[["sample_id", "confidence.pdockq2", "interface.bsa"]].head())
```

---

### Step 5: Result Interpretation and Decision Making

```python
import numpy as np

# Threshold-based filtering
threshold_config = {
    "confidence.ipsae2": ("higher_better", 0.65),
    "structure.clashscore": ("lower_better", 10),
    "developability.unpaired_cysteine_count": ("lower_better", 2),
}

passed = []
for idx, row in df.iterrows():
    meets_all = True
    for metric, (direction, threshold) in threshold_config.items():
        value = row[metric]
        if direction == "higher_better" and value < threshold:
            meets_all = False
        elif direction == "lower_better" and value > threshold:
            meets_all = False
    
    if meets_all:
        passed.append(row["sample_id"])

print(f"Designs passing all thresholds: {len(passed)}")

# Multi-metric composite scoring
def compute_binder_quality_score(row):
    """Composite score for protein binder designs (0–1 scale)."""
    confidence_score = row["confidence.ipsae2"]  # Already 0–1
    bsa_score = min(row["interface.bsa"], 800) / 800
    hbond_score = min(row["interface.hbond_count"], 10) / 10
    clash_score = 1.0 - min(row["structure.clashscore"], 50) / 50
    
    # Weighted combination
    quality = (
        0.30 * confidence_score +
        0.30 * bsa_score +
        0.20 * hbond_score +
        0.20 * clash_score
    )
    return quality

df["quality_score"] = df.apply(compute_binder_quality_score, axis=1)

# Rank designs
top_designs = df.nlargest(10, "quality_score")
print(f"\nTop 10 designs by composite quality score:")
print(top_designs[["sample_id", "quality_score", "confidence.ipsae2", "interface.bsa"]])

# Export top designs for experimental validation
top_designs[["sample_id"]].to_csv("top_designs_for_validation.csv", index=False)
```

---

## Part 3: Real-World Case Studies

### Case Study 1: Evaluating 100 Protein Binder Designs

**Scenario**: A design pipeline generated 100 candidate binders to Protein X. We need to select the top 10 for experimental validation.

```python
from protgauge import load_metrics, Evaluator
from protgauge.core.context import EvaluationContext
from Bio import PDB
import pandas as pd
import json

# Configuration
predictions_dir = Path("experiments/binder_designs_v1")
num_designs = 100

# Initialize
evaluator = Evaluator()
load_metrics()
parser = PDB.PDBParser(QUIET=True)

# Step 1: Batch evaluate all 100 designs
print(f"Evaluating {num_designs} designs...")
results_list = []

for i in range(num_designs):
    pdb_file = predictions_dir / f"design_{i:04d}.pdb"
    conf_file = predictions_dir / f"design_{i:04d}_confidence.json"
    
    try:
        structure = parser.get_structure(f"design_{i}", str(pdb_file))
        with open(conf_file) as f:
            confidence = json.load(f)
        
        ctx = EvaluationContext(
            sample_id=f"design_{i:04d}",
            structure=structure,
            confidence=confidence,
            binder_chains=["A"],
            target_chains=["B"],
        )
        
        results = evaluator.evaluate(ctx, preset="binder_design")
        results["sample_id"] = ctx.sample_id
        results_list.append(results)
        
    except Exception as e:
        print(f"  ERROR design_{i}: {e}")

# Step 2: Convert to DataFrame for analysis
df = pd.DataFrame(results_list)
print(f"Successfully evaluated {len(df)}/{num_designs} designs\n")

# Step 3: Quality score calculation
def binder_quality_score(row):
    return (
        0.3 * row["confidence.ipsae2"] +
        0.25 * min(row["interface.bsa"], 800) / 800 +
        0.2 * min(row["interface.hbond_count"], 10) / 10 +
        0.15 * (1.0 - min(row["structure.clashscore"], 50) / 50) +
        0.1 * (1.0 - min(row["developability.unpaired_cysteine_count"], 5) / 5)
    )

df["quality_score"] = df.apply(binder_quality_score, axis=1)

# Step 4: Filter and rank
print("=== Quality Score Distribution ===")
print(df["quality_score"].describe())
print()

# Multi-step filtering
df["passes_confidence"] = df["confidence.ipsae2"] > 0.60
df["passes_structure"] = df["structure.clashscore"] < 10
df["passes_developability"] = df["developability.unpaired_cysteine_count"] <= 2

df["passes_all_filters"] = df["passes_confidence"] & df["passes_structure"] & df["passes_developability"]

print(f"Designs passing all filters: {df['passes_all_filters'].sum()}/{len(df)}")
print()

# Step 5: Select top 10
top_10 = df.nlargest(10, "quality_score")
print("=== Top 10 Designs for Experimental Validation ===")
for idx, (_, row) in enumerate(top_10.iterrows(), 1):
    print(f"{idx}. {row['sample_id']:15s} | Score: {row['quality_score']:.3f} | "
          f"ipSAE2: {row['confidence.ipsae2']:.2f} | BSA: {row['interface.bsa']:.0f} | "
          f"HBonds: {row['interface.hbond_count']:.0f}")

# Step 6: Export results
top_10[["sample_id", "quality_score", "confidence.ipsae2", "interface.bsa", "interface.hbond_count"]].to_csv(
    "top_10_binders.csv", index=False
)

# Generate summary report
print("\n=== Summary Report ===")
print(f"Total evaluated: {len(df)}")
print(f"Passing filters: {df['passes_all_filters'].sum()}")
print(f"Top design score: {df['quality_score'].max():.3f}")
print(f"Mean score (all): {df['quality_score'].mean():.3f}")
print(f"Mean score (filtered): {df[df['passes_all_filters']]['quality_score'].mean():.3f}")
```

**Output**:
```
=== Top 10 Designs for Experimental Validation ===
1. design_0042        | Score: 0.785 | ipSAE2: 0.82 | BSA: 740 | HBonds: 7
2. design_0015        | Score: 0.771 | ipSAE2: 0.78 | BSA: 710 | HBonds: 6
3. design_0088        | Score: 0.758 | ipSAE2: 0.75 | BSA: 695 | HBonds: 5
...

=== Summary Report ===
Total evaluated: 100
Passing filters: 47
Top design score: 0.785
Mean score (all): 0.612
Mean score (filtered): 0.721
```

---

### Case Study 2: Iterative Optimization of a DNA-Binding Protein

**Scenario**: Designing a protein that binds a specific DNA sequence. Each round generates 20 variants, and we select the top 3 for the next round.

```python
from protgauge import load_metrics, Evaluator
from protgauge.core.context import EvaluationContext
import json

# Configuration for iterative design
rounds = 5
variants_per_round = 20

evaluator = Evaluator()
load_metrics()
parser = PDB.PDBParser(QUIET=True)

for round_num in range(1, rounds + 1):
    print(f"\n========== ROUND {round_num} ==========")
    
    variant_dir = Path(f"dna_binding/round_{round_num}")
    results_list = []
    
    for var_num in range(1, variants_per_round + 1):
        try:
            # Load variant
            pdb_file = variant_dir / f"variant_{var_num}.pdb"
            conf_file = variant_dir / f"variant_{var_num}_confidence.json"
            
            structure = parser.get_structure(f"var_{var_num}", str(pdb_file))
            with open(conf_file) as f:
                confidence = json.load(f)
            
            # Evaluate with NA-specific metrics
            ctx = EvaluationContext(
                sample_id=f"round{round_num}_var{var_num}",
                structure=structure,
                confidence=confidence,
                binder_chains=["A"],         # Protein
                target_chains=["B"],         # DNA
            )
            
            results = evaluator.evaluate(ctx, preset="nucleic_acid_binding")
            results["variant"] = var_num
            results_list.append(results)
            
        except Exception as e:
            print(f"  ERROR variant_{var_num}: {e}")
    
    # Analyze this round
    df_round = pd.DataFrame(results_list)
    
    # Custom scoring for DNA-binding proteins
    def dna_binder_score(row):
        return (
            0.35 * row["confidence.ipsae2"] +
            0.25 * min(row["interface.bsa"], 600) / 600 +
            0.20 * min(row["interface.hbond_count"], 8) / 8 +
            0.20 * (1.0 - min(row["nucleic_acid.backbone_rmsd"], 2.0) / 2.0)
        )
    
    df_round["score"] = df_round.apply(dna_binder_score, axis=1)
    
    # Print top 3 for this round
    top_3 = df_round.nlargest(3, "score")
    print(f"\nTop 3 variants (of {len(df_round)} evaluated):")
    for idx, (_, row) in enumerate(top_3.iterrows(), 1):
        print(f"  {idx}. Variant {row['variant']:2d} | Score: {row['score']:.3f} | "
              f"ipSAE2: {row['confidence.ipsae2']:.2f} | "
              f"NA backbone RMSD: {row['nucleic_acid.backbone_rmsd']:.3f} Å")
    
    # Save round results
    df_round.to_csv(f"dna_binding/round_{round_num}_results.csv", index=False)
    
    # Prepare seeds for next round (if not final round)
    if round_num < rounds:
        with open(f"dna_binding/seeds_for_round_{round_num + 1}.txt", "w") as f:
            for _, row in top_3.iterrows():
                f.write(f"round{round_num}_var{int(row['variant'])}\n")

print("\n✓ Iterative optimization complete!")
```

---

### Case Study 3: Catalytic Protein Validation

**Scenario**: After designing a 10 catalytic variants, validate that active sites are preserved and assess structural quality.

```python
from protgauge import load_metrics, Evaluator
from protgauge.core.context import EvaluationContext
from protgauge.core.motif import MotifSpec

# Define the catalytic triad active site
active_site = MotifSpec(
    residues=["A45", "A52", "A78"],    # HIS, GLU, ASP
    description="Catalytic triad for hydrolysis",
)

evaluator = Evaluator()
load_metrics()
parser = PDB.PDBParser(QUIET=True)

catalysis_dir = Path("catalysis_designs")
reference_structure = parser.get_structure("reference", str(catalysis_dir / "reference.pdb"))

results_list = []

for i in range(1, 11):
    try:
        pdb_file = catalysis_dir / f"catalyst_{i:02d}.pdb"
        conf_file = catalysis_dir / f"catalyst_{i:02d}_confidence.json"
        
        structure = parser.get_structure(f"catalyst_{i}", str(pdb_file))
        with open(conf_file) as f:
            confidence = json.load(f)
        
        ctx = EvaluationContext(
            sample_id=f"catalyst_{i:02d}",
            structure=structure,
            reference=reference_structure,
            confidence=confidence,
            binder_chains=["A"],
            motif=active_site,
            task="catalysis",
        )
        
        # Evaluate catalysis-specific metrics
        results = evaluator.evaluate(ctx, preset="catalysis")
        results["variant"] = i
        results_list.append(results)
        
    except Exception as e:
        print(f"ERROR catalyst_{i}: {e}")

df = pd.DataFrame(results_list)

# Check active-site preservation
print("=== Active-Site Geometry Validation ===")
print(f"Active-site RMSD (should be < 0.5 Å):")
print(df[["sample_id", "catalysis.active_site_rmsd"]].to_string(index=False))

print(f"\n=== Constraint Satisfaction ===")
print(df[["sample_id", "catalysis.constraint_satisfaction"]].to_string(index=False))

# Flag designs with compromised active sites
df["active_site_ok"] = (df["catalysis.active_site_rmsd"] < 0.5) & (df["catalysis.constraint_satisfaction"] > 0.9)

print(f"\nDesigns with valid active sites: {df['active_site_ok'].sum()}/{len(df)}")

# Overall quality assessment
print("\n=== Overall Structure Quality ===")
df_quality = df[["sample_id", "confidence.pocket_plddt", "structure.clashscore", 
                  "designability.scrmsd", "sequence.recovery"]]
print(df_quality.to_string(index=False))

# Generate report for lab
top_candidates = df[df["active_site_ok"]].nlargest(3, "confidence.pocket_plddt")
print(f"\n=== Top 3 Candidates for Wet-Lab Testing ===")
for _, row in top_candidates.iterrows():
    print(f"{row['sample_id']}: "
          f"Active-site RMSD={row['catalysis.active_site_rmsd']:.3f} Å, "
          f"Pocket pLDDT={row['confidence.pocket_plddt']:.2f}, "
          f"Clash={row['structure.clashscore']:.1f}")

df.to_csv("catalysis_validation_report.csv", index=False)
```

---

## Best Practices Summary

✓ **Always validate structure loading** before evaluation
✓ **Use task-specific presets** (binder_design, catalysis, etc.)
✓ **Combine multiple metrics** for robust decision-making
✓ **Apply domain-appropriate thresholds** (don't use protein-protein standards for NA-protein)
✓ **Save results to CSV for downstream analysis** (sorting, filtering in Excel)
✓ **Iterate based on metrics + experimental data** (metrics guide, experiments validate)

---

**Last updated**: 2026-12-01  
**ProtGauge version**: 1.1.0  
**Word count**: ~2,100
