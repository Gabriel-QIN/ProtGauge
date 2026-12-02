# ProtGauge Best Practices Guide

Comprehensive guide to selecting, interpreting, and combining metrics for protein design evaluation in ProtGauge v1.1.0.

---

## 1. Metric Selection by Application

### Protein Binder Design

**Scenario**: Designing a protein that binds strongly and specifically to a target protein.

**Recommended Metrics** (20 core):

```python
BINDER_DESIGN_METRICS = [
    # Confidence / Prediction quality (6)
    "confidence.binder_plddt",        # pLDDT of designed binder chains
    "confidence.target_plddt",        # pLDDT of target chains (validate structure)
    "confidence.interface_plddt",     # pLDDT focused on interface region
    "confidence.pdockq2",             # Multi-variate interface prediction
    "confidence.ipsae2",              # TM-score-style interface confidence
    "confidence.ranking_confidence",  # AF-Multimer ranking metric
    
    # Interface geometry (6)
    "interface.bsa",                  # Buried surface area
    "interface.hbond_count",          # Hydrogen bond count
    "interface.shape_complementarity", # Shape fit
    "interface.packing_density",      # Interface packing
    "interface.irmsd",                # Interface RMSD (if reference available)
    "interface.fnat",                 # Native contact fraction
    
    # Overall structure quality (5)
    "structure.clashscore",           # Steric clash score
    "structure.ramachandran_outlier_fraction",  # Dihedral angles
    "structure.sasa_total",           # Total surface area (expect buried)
    "structure.lddt",                 # Global lDDT if reference available
    "sequence.length",                # Sanity check
    
    # Developability (3)
    "developability.sap",             # Aggregation propensity
    "developability.unpaired_cysteine_count",  # Avoid free cysteines
    "developability.cavity_volume",   # Internal cavities
]
```

**Thresholds for High-Quality Designs**:

```
Confidence:
  ✓ binder_plddt ≥ 75          (high confidence in binder structure)
  ✓ interface_plddt ≥ 70       (confident interface prediction)
  ✓ pdockq2 ≥ 0.60            (strong interface prediction)
  ✓ ipsae2 ≥ 0.70             (excellent interface score)

Interface:
  ✓ bsa ≥ 500 Ų              (substantial buried surface)
  ✓ hbond_count ≥ 4          (multiple hydrogen bonds)
  ✓ shape_complementarity ≥ 0.70  (good shape fit)
  ✓ packing_density ≥ 0.60    (dense interface)
  ✓ fnat ≥ 0.5               (native contact recovery, if applicable)

Structure:
  ✓ clashscore < 10           (low steric strain)
  ✓ ramachandran_outlier_fraction < 2%
  ✓ lddt > 85                 (if reference available)

Avoid:
  ✗ unpaired_cysteine_count > 2
  ✗ cavity_volume > 200 Ų
  ✗ sap > 1.0 (high aggregation risk)
```

**Analysis Workflow**:
1. Filter designs meeting confidence thresholds
2. Within that set, maximize interface metrics (bsa, hbond_count)
3. Verify structural quality (clashscore, rama)
4. Check developability flags (cysteines, cavities)
5. Select top 10% for experimental validation

---

### Nucleic Acid–Protein Complexes

**Scenario**: Designing proteins that bind DNA/RNA with high specificity and stability.

**Key Considerations**:
- Nucleic acid backbone geometry is critical
- Base-pairing interactions are primary (not hydrogen bonds from backbone)
- Interface packing is often less dense than protein-protein

**Recommended Metrics** (25):

```python
NA_PROTEIN_METRICS = [
    # Nucleic acid structure (2)
    "nucleic_acid.has_nucleic_chains",      # Verify NA present
    "nucleic_acid.backbone_rmsd",           # NA backbone quality
    
    # Protein confidence (4)
    "confidence.binder_plddt",
    "confidence.interface_plddt",
    "confidence.pdockq2",
    "confidence.ipsae2",
    
    # Interface geometry — NA-specific (5)
    "interface.bsa",                        # Total buried surface
    "interface.hbond_count",                # H-bonds (protein backbone to NA backbone)
    "interface.shape_complementarity",      # Major/minor groove fit
    "interface.packing_density",            # Typically lower than protein-protein
    "interface.n_contacts",                 # Raw contact count
    
    # Structure quality (6)
    "structure.secondary_structure",        # Check for expected motifs
    "structure.clashscore",
    "structure.ramachandran_outlier_fraction",
    "structure.lddt",                       # Reference to known structure
    "structure.sasa_total",
    "structure.helix_fraction",
    
    # Developability (3)
    "developability.sap",
    "developability.unpaired_cysteine_count",
    "developability.cavity_volume",
]
```

**Special Handling for Nucleic Acids**:

```
1. Base-pairing verification:
   - Use visualizations to confirm Watson-Crick pairing
   - interface.hbond_count captures some, but not all NA-protein contacts
   - Interface geometry is less predictive than for protein-protein

2. Backbone quality:
   - nucleic_acid.backbone_rmsd should track reference closely
   - Expected < 1Å RMSD for well-folded complexes

3. Interface density:
   - NA-protein interfaces are typically less packed (0.4–0.6)
   - Don't apply protein-protein packing thresholds

4. Confidence in AF-Multimer:
   - pDockQ2 and ipSAE2 are trained on PDB (mostly protein-protein)
   - May be less reliable; prioritize structural metrics
```

---

### Catalytic Protein Design

**Scenario**: Optimizing active sites to stabilize transition states or improve turnover.

**Recommended Metrics** (20):

```python
CATALYSIS_METRICS = [
    # Active site geometry (4)
    "catalysis.active_site_rmsd",         # Maintained active-site geometry
    "catalysis.constraint_satisfaction",  # Geometric constraints met
    "confidence.pocket_plddt",            # Confidence in pocket region
    "structure.lddt",                     # Overall quality vs reference
    
    # Confidence in design (3)
    "confidence.binder_plddt",            # Overall structure confidence
    "confidence.interface_plddt",         # Protein core confidence
    "confidence.ipsae2",                  # Interface to substrate (if bound)
    
    # Residue-level metrics (3)
    "sequence.recovery",                  # Designed residues preserved design
    "designability.scrmsd",               # Self-consistency of design
    "designability.sc_tm",                # Self-consistency TM-score
    
    # Structure quality (6)
    "structure.clashscore",
    "structure.ramachandran_outlier_fraction",
    "structure.secondary_structure",      # Maintain fold
    "structure.radius_of_gyration",       # Overall compactness
    "developability.packing_density",     # Core packing
    "developability.cavity_volume",       # Internal cavities
]
```

**Evaluation Workflow**:

```
Step 1: Validate active-site geometry
  → catalysis.active_site_rmsd < 0.5 Å (strict, to preserve function)
  → catalysis.constraint_satisfaction > 0.9
  → confidence.pocket_plddt > 0.8

Step 2: Verify overall structure maintained
  → structure.lddt > 85 (vs. reference scaffold)
  → structure.clashscore < 10
  → designability.scrmsd < 1.5 Å

Step 3: Check recovery of key residues
  → sequence.recovery > 0.7 (at least 70% of key residues designed correctly)
  → Visually inspect designed vs. recovered residues in active site

Step 4: Develop further iterations based on:
  → catalysis metrics + lab-validated activity data
```

---

### Small-Molecule Docking

**Scenario**: Validating or optimizing small-molecule ligand poses.

**Recommended Metrics** (15):

```python
LIGAND_DOCKING_METRICS = [
    # Pose quality (5)
    "ligand.rmsd",                        # RMSD to reference
    "ligand.lddt_pli",                    # Protein-ligand interface lDDT
    "ligand.pocket_volume",               # Ligand pocket size
    "ligand.pb_valid",                    # PoseBusters all checks
    "ligand.pb_check_count",              # Count of passed PoseBusters checks
    
    # Interaction profile (4)
    "ligand.hbond_count",                 # Hydrogen bonds
    "ligand.hydrophobic_contacts",        # Hydrophobic interactions
    "ligand.pi_stacking",                 # π-π stacking
    "ligand.ionic_interactions",          # Salt bridges
    
    # Protein quality (3)
    "structure.clashscore",               # Protein steric strain
    "confidence.pocket_plddt",            # Confidence in pocket
    "structure.ramachandran_outlier_fraction",
    
    # Clash detection (2)
    "ligand.clash_count",                 # Steric clashes with protein
    "developability.cavity_volume",       # Pocket cavity
]
```

**Quality Thresholds**:

```
Excellent pose:
  ✓ ligand.rmsd < 2.0 Å         (< 1.5 Å is excellent)
  ✓ ligand.pb_valid = True      (all PoseBusters checks pass)
  ✓ ligand.lddt_pli > 80        (high interface quality)
  ✓ ligand.clash_count = 0      (no steric clashes)
  ✓ hbond_count ≥ 1             (at least one H-bond expected)

Acceptable pose:
  ✓ ligand.rmsd < 3.0 Å
  ✓ ligand.pb_check_count ≥ 15/16 (1 minor check can fail)
  ✓ ligand.lddt_pli > 70

Reject pose:
  ✗ ligand.rmsd > 3.5 Å
  ✗ ligand.pb_check_count < 12
  ✗ ligand.clash_count > 2
```

---

## 2. Common Pitfalls and How to Avoid Them

### Pitfall 1: Using Deprecated Metrics

**❌ Wrong**:
```python
results = evaluator.evaluate(ctx, ["confidence.ipsae"])  # Deprecated
# confidence.ipsae is older, simplified version
```

**✅ Correct**:
```python
results = evaluator.evaluate(ctx, ["confidence.ipsae2"])  # Official TM-style
# ipsae2 is the official, validated version
```

**Lesson**: Always reference `metrics.md` for the latest metric names. Deprecated metrics are marked `[FIXED v1.1.0]` with upgrade guidance.

---

### Pitfall 2: Maximizing Lower-Better Metrics

**❌ Wrong**:
```python
# Trying to maximize RMSD (which should be minimized!)
best_design = max(results, key=lambda r: r["structure.clashscore"])
```

**✅ Correct**:
```python
# Check Direction field in metrics.md
# ↑ higher_better: maximize
# ↓ lower_better: minimize
# none: descriptive only

# For lower_better metrics, minimize:
best_design = min(results, key=lambda r: r["structure.clashscore"])

# Or use a composite scoring function that respects direction
from protgauge.scoring import compute_composite_score
score = compute_composite_score(results, task="protein_binder")
```

**Lesson**: Always check the `Direction` field in `metrics.md` before sorting or combining metrics.

---

### Pitfall 3: Ignoring Unit Mismatches

**❌ Wrong**:
```python
# Comparing metrics with different units directly
# BSA is in Ų, interface count is unitless
if results["interface.bsa"] > results["interface.n_contacts"]:
    print("Better interface")  # Nonsensical comparison
```

**✅ Correct**:
```python
# Normalize metrics to 0–1 range before combining:
bsa_norm = min(results["interface.bsa"], 800) / 800  # Expect max ~800 Ų
contacts_norm = min(results["interface.n_contacts"], 100) / 100  # Expect max ~100

combined = 0.5 * bsa_norm + 0.5 * contacts_norm
```

**Lesson**: Always normalize metrics with different units before combining. Use `protgauge.scoring` module for pre-defined composite scores.

---

### Pitfall 4: Applying Protein-Protein Thresholds to NA-Protein Interfaces

**❌ Wrong**:
```python
# Expecting NA-protein interface to have same density as protein-protein
if results["interface.packing_density"] < 0.60:
    reject("Low density")
```

**✅ Correct**:
```python
# NA-protein interfaces have lower packing density
if results["interface.packing_density"] < 0.40:
    reject("Unusually low density")
elif results["nucleic_acid.has_nucleic_chains"]:
    # This is NA-protein; density of 0.4–0.6 is normal
    accept("Acceptable for NA-protein")
```

---

### Pitfall 5: Over-Reliance on Single Metrics

**❌ Wrong**:
```python
# Selecting design only based on confidence
if results["confidence.ipsae2"] > 0.7:
    keep_design()
# Ignores structural quality, developability
```

**✅ Correct**:
```python
# Multi-metric filter: confidence AND structure AND developability
filters = {
    "confidence": results["confidence.ipsae2"] > 0.7,
    "structure": results["structure.clashscore"] < 10,
    "developability": results["developability.unpaired_cysteine_count"] <= 2,
}

if all(filters.values()):
    keep_design()
```

**Lesson**: Use task-specific presets (e.g., `PRESET_BINDER_DESIGN`) that combine metrics across all categories.

---

## 3. Composite Scoring & Thresholds

### Recommended Metric Combinations

**Binder Design Quality Score**:
```python
score = (
    0.25 * (confidence.ipsae2 / 1.0)                    # Confidence
    + 0.25 * (interface.bsa / 800)                      # BSA (normalized)
    + 0.20 * (interface.hbond_count / 10)               # H-bonds (normalized)
    + 0.15 * min(1.0, 1.0 - structure.clashscore / 50) # Low clash
    + 0.15 * (100 - structure.ramachandran_outlier_fraction) / 100
)
# Score 0–1; aim for > 0.75 for top designs
```

**Developability Index**:
```python
penalties = 0

# Aggregation risk
if developability.sap > 1.0:
    penalties += 10
    
# Free cysteines
penalties += 5 * developability.unpaired_cysteine_count

# Cavities
if developability.cavity_volume > 200:
    penalties += 5

# Charge patches
penalties += 2 * developability.exposed_charge_patch_count

developability_index = max(0, 100 - penalties)
# Aim for > 80 for developable proteins
```

---

## Summary: Quick Decision Tree

```
START: Evaluating protein design
│
├─ Is it a binder? → Use BINDER_DESIGN_METRICS + thresholds
├─ Is it a NA-protein? → Use NA_PROTEIN_METRICS + special handling
├─ Is it catalytic? → Use CATALYSIS_METRICS + constraint validation
├─ Is it a ligand docking? → Use LIGAND_DOCKING_METRICS + PoseBusters
│
↓ For all:
├─ Check confidence.ipsae2 or pdockq2
├─ Verify structure.clashscore < 10
├─ Confirm no major cysteine issues
├─ Compute composite score
│
↓ Decision:
└─ Score > threshold? → ADVANCE to experimental validation
   Score < threshold? → ITERATE or REDESIGN
```

---

**Last updated**: 2026-12-01  
**ProtGauge version**: 1.1.0  
**Word count**: ~1,600
