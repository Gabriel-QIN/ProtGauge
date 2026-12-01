# ProtGauge Frequently Asked Questions (FAQ)

## Table of Contents

1. [General Questions](#1-general-questions)
2. [Metric Selection](#2-metric-selection)
3. [Performance & Optimization](#3-performance--optimization)
4. [API Usage](#4-api-usage)
5. [Troubleshooting](#5-troubleshooting)
6. [Contributing & Extending](#6-contributing--extending)
7. [Additional Resources](#7-additional-resources)

---

## 1. General Questions

### Q: What is ProtGauge?

**A:** ProtGauge is a comprehensive protein design evaluation framework that provides 174+ metrics for assessing the quality of protein, nucleic acid, and complex designs. It brings confidence prediction, geometric analysis, interface design, and other complementary types of assessment under one roof so that researchers can validate and refine computational designs quickly.

### Q: Which design types does ProtGauge support?

**A:**
- **Protein binder design** - binding to any target or antibody
- **Nucleic acid-protein complexes** - DNA/RNA interaction design
- **Catalytic protein optimization** - enzyme active site design and refinement
- **Small molecule docking/affinity** - ligand binding assessment
- **Metal cofactor binding** - design of metalloproteins
- **Multi-chain complex design** - oligomers and large assemblies

### Q: What do I need to install?

**A:**
```bash
# Core dependencies
pip install protgauge

# Or install from source
git clone https://github.com/proteusdesign/protgauge.git
cd protgauge
pip install -e .

# Optional dependencies (for specific metrics)
pip install protgauge[rosetta]      # Rosetta integration
pip install protgauge[deeplearning] # Deep learning models
pip install protgauge[visualization] # Visualization tools
```

### Q: How do ProtGauge's metrics differ from those of other tools?

**A:**
| Capability | ProtGauge | Rosetta | PyMOL | FoldX |
|-----|----------|--------|-------|-------|
| Metric count | 174+ | ~20 | ~15 | ~10 |
| Confidence integration | ✓ Complete | ✗ Limited | ✗ None | ✗ None |
| Interface analysis | ✓ In-depth | ✓ Basic | ✓ Basic | ✗ None |
| High-throughput evaluation | ✓ Optimized | ✗ Slow | ✗ Slow | ✓ Moderate |
| Extensibility | ✓ Plugin system | ~ Limited | ✗ None | ✗ None |
| Ease of use | ✓ Python API | ~ Complex | ✓ Simple | ✓ Simple |

### Q: Can I contribute new metrics?

**A:** Absolutely. ProtGauge has an open contribution process. See [CONTRIBUTING.md](CONTRIBUTING.md) for the details. In brief:

1. Fork the repository and create a new branch
2. Implement the metric under `src/protgauge/metrics/{category}/`
3. Add unit tests and documentation
4. Open a pull request and get it through code review

---

## 2. Metric Selection

### Q: Which metrics should I use to evaluate my binder design?

**A:** Start with a preset combination for broad coverage with little setup:

```python
from protgauge import ProteinEvaluator, EvaluationContext, PRESET_BINDER_DESIGN

evaluator = ProteinEvaluator()
results = evaluator.evaluate_preset(ctx, "binder_design")
```

Or pick the key metrics by hand:
```python
metrics = [
    # Confidence
    "confidence.interface_plddt",
    "confidence.pdockq2",
    "confidence.ipae",
    
    # Interface quality
    "interface.hbond_count",
    "interface.fnat",
    "interface.contact_count",
    
    # Structural quality
    "structure.clashscore",
    "structure.ramachandran_outlier_fraction",
    
    # Developability
    "developability.sap",
    "developability.gravy",
]
results = evaluator.evaluate(ctx, metrics)
```

### Q: What is ipLDDT, and why does it matter more than pLDDT?

**A:** **ipLDDT** (Interface pLDDT) is the predicted local distance difference test restricted to the interface region of the structure, on a 0-100 scale. It measures confidence specifically for the contacting residues of the predicted complex interface, which makes it especially informative for binder design.

- **pLDDT**: confidence over the whole structure
- **ipLDDT**: confidence at the interface only (usually the stricter of the two)

For high-quality binders, ipLDDT ≥ 0.7 is more predictive than a global pLDDT ≥ 0.7.

### Q: What is the difference between confidence.ipsae and confidence.ipsae2?

**A:**
- **ipsae** (deprecated): simplified implementation based on the Cα distance matrix
- **ipsae2** (recommended): the official Dunbrack implementation, based on the full PAE matrix, and more accurate

```python
# Prefer ipsae2
results = evaluator.evaluate(ctx, ["confidence.ipsae2"])

# Avoid the deprecated ipsae
# results = evaluator.evaluate(ctx, ["confidence.ipsae"])  # ⚠️
```

### Q: What thresholds should I use to judge whether a design is good?

**A:** See the "high-quality design benchmarks" in [BEST_PRACTICES.md](BEST_PRACTICES.md). Quick reference:

```
Excellent design:
  - interface_plddt ≥ 0.70
  - pdockq2 ≥ 0.60
  - fnat ≥ 0.50
  - clashscore ≤ 5.0

Good design:
  - interface_plddt ≥ 0.60
  - pdockq2 ≥ 0.50
  - fnat ≥ 0.40
  - clashscore ≤ 10.0

Needs improvement:
  - interface_plddt < 0.50
  - pdockq2 < 0.40
  - any clash score > 20.0
```

### Q: What do "lower_better" and "higher_better" mean?

**A:**
- **higher_better**: larger values are better (for example pLDDT, fnat, hbond_count)
- **lower_better**: smaller values are better (for example RMSD, clashscore, free_energy)

```python
spec = registry.get_spec("confidence.interface_plddt")
print(spec.direction)  # Direction.HIGHER_BETTER

spec = registry.get_spec("structure.clashscore")
print(spec.direction)  # Direction.LOWER_BETTER
```

For the full list of metric directions, see [metrics.md](metrics.md).

### Q: Some metrics need a reference structure. What if I don't have one?

**A:** Many metrics handle missing data. Query what a metric requires:

```python
spec = registry.get_spec("interface.fnat")
print(spec.requires)  # {'reference_structure'}

# Check whether the metric needs a reference
if 'reference_structure' in spec.requires:
    # A reference structure is required
    ctx_with_ref = EvaluationContext(
        structure=my_structure,
        binder_chains=['A'],
        target_chains=['B'],
        reference_structure=ref_structure,
    )
    results = evaluator.evaluate(ctx_with_ref, ["interface.fnat"])
```

**Recommended metrics that need no reference:**
- Confidence metrics (ipLDDT, PAE, pAE)
- Geometric metrics (hbond_count, contact_count)
- Structural quality (clashscore, ramachandran)
- Developability metrics (SAP, GRAVY)

---

## 3. Performance & Optimization

### Q: How long does it take to evaluate 1000 designs?

**A:** Rough timings (optimized v1.2.0, single CPU thread):

```
Single structure, 58 metrics:
  - Small protein (< 2000 atoms): ~150-200ms
  - Medium complex (2000-5000 atoms): ~300-500ms
  - Large complex (> 5000 atoms): ~1-2s

1000 structures (serial):
  - Medium size: roughly 5-10 minutes

After performance tuning:
  - SASA cache enabled: saves 30-40%
  - Presets instead of all metrics: saves 50-70%
  - Multiprocessing (8 cores): 7-8x speedup
```

### Q: Can I evaluate multiple structures in parallel?

**A:** Yes. For example:

```python
from multiprocessing import Pool
from protgauge import ProteinEvaluator

def evaluate_structure(structure_path):
    evaluator = ProteinEvaluator()
    ctx = EvaluationContext.from_pdb_file(structure_path)
    return evaluator.evaluate_preset(ctx, "binder_design")

if __name__ == "__main__":
    structure_files = ["design_1.pdb", "design_2.pdb", ...]
    with Pool(8) as pool:
        results = pool.map(evaluate_structure, structure_files)
    print(f"Evaluated {len(results)} structures")
```

**Note:** caches are not shared across processes. Consider a shared in-process cache library.

### Q: How does the SASA cache work?

**A:** SASA (solvent accessible surface area) is one of the most expensive calculations here, so ProtGauge caches the result automatically:

```python
ctx = EvaluationContext(
    structure=structure,
    binder_chains=['A'],
    target_chains=['B'],
    cache_sasa=True,  # enable the SASA cache (on by default)
)

# The first evaluation computes SASA (expensive)
results1 = evaluator.evaluate(ctx, ["interface.sasa_binder"])  # ~200ms

# Later evaluations reuse the cache (cheap)
results2 = evaluator.evaluate(ctx, ["interface.sasa_target"])  # ~20ms

# The cache saves 90% of the time!
```

### Q: Should I evaluate all 174 metrics at once?

**A:** **Not recommended.** Best practice:

```python
# ✓ Recommended: use a preset
results = evaluator.evaluate_preset(ctx, "binder_design")  # ~200ms

# ✓ Recommended: hand-pick 20-30 relevant metrics
key_metrics = ["confidence.interface_plddt", "interface.hbond_count"]
results = evaluator.evaluate(ctx, key_metrics)  # ~100ms

# ✗ Not recommended: evaluating all 174 in one go
all_metrics = registry.list_all_metrics()
results = evaluator.evaluate(ctx, all_metrics)  # ~15-20s (too slow)
```

### Q: What can I do to speed up evaluation?

**A:** Optimizations, ordered from fastest to slowest:

```python
# 1. Use a preset (fastest)
results = evaluator.evaluate_preset(ctx, "binder_design")

# 2. Take advantage of the SASA cache
ctx = EvaluationContext(..., cache_sasa=True)

# 3. Take advantage of vectorized geometry
evaluator.enable_vectorization(True)

# 4. Parallelize across processes
with Pool(8) as pool:
    results = pool.map(evaluate, structures)

# 5. Stream for very large batches
results_stream = evaluator.evaluate_stream(large_structure_list)
for result in results_stream:
    process_incrementally(result)
```

**Performance gains compared:**
- Preset vs all metrics: 10-50x
- Cache enabled: 1.3-2x
- Multiprocessing (8 cores): 6-7x

---

## 4. API Usage

### Q: How do I get started quickly?

**A:**

```python
from protgauge import ProteinEvaluator, EvaluationContext

# 1. Load the structure
ctx = EvaluationContext.from_pdb_file("my_design.pdb")
ctx.binder_chains = ['A']
ctx.target_chains = ['B']

# 2. Create the evaluator
evaluator = ProteinEvaluator()

# 3. Evaluate
results = evaluator.evaluate_preset(ctx, "binder_design")

# 4. Inspect the results
for metric_name, value in results.items():
    print(f"{metric_name}: {value}")
```

### Q: What input does EvaluationContext need?

**A:**
```python
from Bio.PDB import PDBParser
from protgauge import EvaluationContext, ConfidenceRecord

# Minimum required
parser = PDBParser()
structure = parser.get_structure("protein", "design.pdb")
ctx = EvaluationContext(
    structure=structure,
    binder_chains=['A'],
    target_chains=['B'],
)

# Full input
ctx = EvaluationContext(
    structure=structure,
    binder_chains=['A'],
    target_chains=['B'],
    confidence=ConfidenceRecord(
        plddt_values=plddt,  # per-atom confidence
        pae_matrix=pae,      # Predicted Aligned Error
        ipae_values=ipae,    # interface PAE
    ),
    reference_structure=ref_structure,  # reference structure (for RMSD and similar)
    ligand_coordinates={'metal': coords},  # ligand coordinates
    motif_indices=[10, 20, 30],  # residues of interest
    cache_sasa=True,  # enable caching
)
```

### Q: How do I use the preset metric combinations?

**A:**
```python
from protgauge import PRESET_BINDER_DESIGN, PRESET_CATALYSIS

# List every available preset
presets = ["binder_design", "catalysis", "nucleic_acid", 
           "structure_quality", "comprehensive"]

# Use a preset
results = evaluator.evaluate_preset(ctx, "binder_design")

# Inspect which metrics a preset contains
preset_metrics = evaluator.get_preset_metrics("binder_design")
print(f"The preset contains {len(preset_metrics)} metrics")
```

### Q: How do I select metrics manually?

**A:**
```python
# Option 1: name the metrics explicitly
metrics = ["confidence.interface_plddt", "interface.hbond_count"]
results = evaluator.evaluate(ctx, metrics)

# Option 2: select by category
all_metrics = registry.list_metrics_by_category("interface")
confidence_metrics = registry.list_metrics_by_category("confidence")

# Option 3: filter by tag
fast_metrics = registry.list_metrics_by_tag("fast")
high_impact = registry.list_metrics_by_tag("high_impact")
```

### Q: How do I find out what input a given metric needs?

**A:**
```python
spec = registry.get_spec("confidence.interface_plddt")

print(f"Metric: {spec.name}")
print(f"Description: {spec.description}")
print(f"Required input: {spec.requires}")     # {'confidence'}
print(f"Direction: {spec.direction}")         # Direction.HIGHER_BETTER
print(f"Value range: {spec.value_range}")     # (0, 1)
print(f"Computation time: {spec.computation_time}")  # ~50ms

# Check whether it is available
if spec.is_available:
    results = evaluator.evaluate(ctx, [spec.name])
```

### Q: How do I extend ProtGauge with a custom metric?

**A:**
```python
# src/protgauge/metrics/custom/my_metric.py
from protgauge.core import register_metric, MetricSpec, Direction

@register_metric(
    name="custom.my_metric",
    category="custom",
    description="My custom metric",
    requires={'structure'},  # required input
    direction=Direction.HIGHER_BETTER,
)
class MyCustomMetric:
    def compute(self, context):
        """Compute the custom metric"""
        structure = context.structure
        # Implement your metric calculation here
        value = compute_my_metric(structure)
        return value

# The custom metric is now usable
results = evaluator.evaluate(ctx, ["custom.my_metric"])
```

---

## 5. Troubleshooting

### Q: What does "MissingInputError: confidence.interface_plddt requires 'confidence'" mean?

**A:** The metric needs confidence data, but the EvaluationContext does not have any.

**Fix:**
```python
from protgauge import ConfidenceRecord

# ✓ Correct: supply the confidence data
ctx = EvaluationContext(
    structure=structure,
    binder_chains=['A'],
    target_chains=['B'],
    confidence=ConfidenceRecord(
        plddt_values=plddt_array,  # shape (n_atoms,)
        pae_matrix=pae_array,      # shape (n_res, n_res)
    ),
)
results = evaluator.evaluate(ctx, ["confidence.interface_plddt"])

# ✗ Wrong: confidence is missing
ctx = EvaluationContext(structure=structure, ...)
results = evaluator.evaluate(ctx, ["confidence.interface_plddt"])  # fails
```

### Q: A metric returned None. Why?

**A:** Possible causes, and how to debug them:

```python
result = evaluator.evaluate(ctx, ["some.metric"])

if result["some.metric"] is None:
    # Cause 1: a required input is missing
    spec = registry.get_spec("some.metric")
    for required_input in spec.requires:
        if not hasattr(ctx, required_input):
            print(f"Missing input: {required_input}")
    
    # Cause 2: the calculation failed
    try:
        value = evaluator.evaluate(ctx, ["some.metric"], strict=True)
    except Exception as e:
        print(f"Calculation error: {e}")
    
    # Cause 3: the metric is optional
    if spec.is_optional:
        print("This metric is optional and returns None when there is no data")
```

### Q: What is the "No Cα atoms found" error?

**A:** The structure does not have enough Cα atoms.

**Fix:**
```python
from Bio.PDB import PDBParser, PDBIO, Select

# 1. Check the quality of the PDB file
structure = PDBParser().get_structure("prot", "file.pdb")
ca_count = sum(1 for atom in structure.get_atoms() if atom.name == "CA")
print(f"Cα atom count: {ca_count}")

if ca_count == 0:
    # 2. Try repairing the PDB formatting (missing MODEL lines)
    # or convert the format
    raise ValueError("Invalid PDB file, or not a protein structure")

# 3. Check the chain identifiers
ctx = EvaluationContext(
    structure=structure,
    binder_chains=['A'],     # confirm the chain IDs are correct
    target_chains=['B'],
)
```

### Q: Performance is very slow. How do I diagnose it?

**A:** Performance checklist:

```python
import time

# 1. Time the individual parts
start = time.time()
results = evaluator.evaluate(ctx, ["some.metric"])
print(f"Total time: {time.time() - start:.2f}s")

# 2. Check whether SASA is being recomputed
ctx_with_cache = EvaluationContext(..., cache_sasa=True)
# Should be 30-40% faster than cache_sasa=False

# 3. Check how many metrics you requested
metrics = ["metric1", "metric2", ...]
print(f"Evaluating {len(metrics)} metrics")
# > 100 metrics will be slow

# 4. Check the size of the structure
atom_count = sum(1 for _ in structure.get_atoms())
print(f"Atom count: {atom_count}")
# > 10000 atoms is slower

# 5. Use a preset instead of every metric
results_preset = evaluator.evaluate_preset(ctx, "binder_design")
results_all = evaluator.evaluate(ctx, registry.list_all_metrics())
# Presets are typically 10-50x faster
```

### Q: A metric value looks implausible. How do I check it?

**A:** Ways to verify:

```python
# 1. Compare against a reference design
reference_results = evaluator.evaluate_preset(ctx_reference, "binder_design")
test_results = evaluator.evaluate_preset(ctx_test, "binder_design")

# 2. Check the metric's range
spec = registry.get_spec("confidence.interface_plddt")
value = test_results["confidence.interface_plddt"]
min_val, max_val = spec.value_range
assert min_val <= value <= max_val, f"Value out of range: {value}"

# 3. Compare against other tools
# See the "comparison with other tools" section of metrics.md

# 4. Check data consistency
print(f"ipLDDT: {test_results['confidence.interface_plddt']}")
print(f"pLDDT: {test_results['confidence.plddt']}")
# ipLDDT is usually ≤ pLDDT
```

### Q: My code broke after upgrading to v1.2.0. What now?

**A:** v1.2.0 is fully backward compatible. If something is still off:

```python
# 1. Look for deprecated API usage
from protgauge import DeprecationWarning
# API changes are listed in CHANGELOG.md

# 2. Update metric names
# old name → new name
# confidence.ipsae → confidence.ipsae2
# interface.rmsd → deprecated (use structure.rmsd)

old_metric = "confidence.ipsae"
new_metric = "confidence.ipsae2"
results = evaluator.evaluate(ctx, [new_metric])

# 3. Check for changed return types
# Some return value types changed in v1.2.0
# See MIGRATION_GUIDE.md for details
```

---

## 6. Contributing & Extending

### Q: How do I add a new metric?

**A:** The detailed guide is in [CONTRIBUTING.md](CONTRIBUTING.md). The short version:

```python
# 1. Create the file: src/protgauge/metrics/my_category/my_metric.py
from protgauge.core import register_metric, MetricSpec, Direction

@register_metric(
    name="my_category.my_metric",
    category="my_category",
    description="Description of my new metric",
    requires={'structure', 'binder_chains'},
    value_range=(0, 100),
    direction=Direction.HIGHER_BETTER,
)
def compute_my_metric(context):
    """Calculation logic"""
    structure = context.structure
    binder_chains = context.binder_chains
    
    # Your calculation code
    result = ...
    return result

# 2. Add a unit test: tests/test_my_metric.py
def test_my_metric():
    ctx = create_test_context()
    spec = registry.get_spec("my_category.my_metric")
    value = spec.compute(ctx)
    assert 0 <= value <= 100

# 3. Open a PR
```

### Q: Can I create my own presets?

**A:**
```python
# Option 1: use a plain list
MY_PRESET = [
    "confidence.interface_plddt",
    "confidence.pdockq2",
    "interface.hbond_count",
    "interface.contact_count",
    "structure.clashscore",
]

results = evaluator.evaluate(ctx, MY_PRESET)

# Option 2: register the preset (available globally)
from protgauge.core import register_preset

@register_preset("my_design")
def my_preset():
    return [
        "confidence.interface_plddt",
        "interface.hbond_count",
        "structure.clashscore",
    ]

results = evaluator.evaluate_preset(ctx, "my_design")
```

### Q: I want to run the same design against different reference structures. How do I avoid redundant computation?

**A:** Caching strategies:

```python
# 1. SASA cache
ctx = EvaluationContext(
    structure=design,
    binder_chains=['A'],
    target_chains=['B'],
    cache_sasa=True,  # enable caching
)

results1 = evaluator.evaluate(ctx, ["interface.sasa_binder"])
results2 = evaluator.evaluate(ctx, ["interface.sasa_target"])
# Both evaluations share the same SASA calculation

# 2. Reusing reference structures
ref1 = load_reference("ref1.pdb")
ref2 = load_reference("ref2.pdb")

ctx1 = EvaluationContext(structure=design, reference_structure=ref1, ...)
ctx2 = EvaluationContext(structure=design, reference_structure=ref2, ...)

results1 = evaluator.evaluate(ctx1, ["interface.rmsd"])
results2 = evaluator.evaluate(ctx2, ["interface.rmsd"])
# The geometry cache is used automatically
```

### Q: Does ProtGauge support protein structure formats other than PDB?

**A:**
```python
from protgauge import EvaluationContext

# PDB format
ctx = EvaluationContext.from_pdb_file("design.pdb")

# mmCIF format
ctx = EvaluationContext.from_mmcif_file("design.cif")

# Rosetta silent file
ctx = EvaluationContext.from_rosetta_silent("design.out", decoy_id="pose_1")

# Native Bio.PDB structure object
from Bio.PDB import PDBParser
structure = PDBParser().get_structure("prot", "design.pdb")
ctx = EvaluationContext(structure=structure, ...)
```

### Q: Can I integrate ProtGauge into my own tool?

**A:** Yes. ProtGauge has an open Python API and a permissive license.

```python
# Integration example
from protgauge import ProteinEvaluator, EvaluationContext

class MyDesignTool:
    def __init__(self):
        self.evaluator = ProteinEvaluator()
    
    def validate_design(self, structure_path):
        ctx = EvaluationContext.from_pdb_file(structure_path)
        ctx.binder_chains = ['A']
        ctx.target_chains = ['B']
        
        results = self.evaluator.evaluate_preset(ctx, "binder_design")
        return self._format_report(results)
    
    def _format_report(self, results):
        # Generate the report
        pass

# License notes:
# - Please acknowledge ProtGauge in your documentation when you use it
# - Keep the original license and attribution
# - See LICENSE.md for the full terms
```

---

## 7. Additional Resources

### Documentation

- 📖 [Full API documentation](docs/API.md) - every function and class
- 📊 [Metric reference](docs/metrics.md) - all 174+ metrics explained
- 📚 [Best practices](docs/BEST_PRACTICES.md) - design evaluation guide
- 🎓 [Workflow tutorial](docs/WORKFLOW_TUTORIAL.md) - complete examples
- 🚀 [Roadmap](METRICS_ROADMAP.md) - plans ahead
- 🔄 [Migration guide](MIGRATION_GUIDE.md) - upgrading v1.1 → v1.2

### Community

- 💻 [GitHub repository](https://github.com/proteusdesign/protgauge)
- 🐛 [Issue tracker](https://github.com/proteusdesign/protgauge/issues)
- 💬 [Discussion forum](https://github.com/proteusdesign/protgauge/discussions)
- 📧 [Contact](mailto:support@proteusdesign.org)
- 🤝 [Contribution guide](CONTRIBUTING.md)

### Related Tools

- [OmegaFold](https://github.com/omegafoldfold/omegafold) - structure prediction
- [FoldX](http://foldxsuite.crg.es/) - energy calculations
- [Rosetta](https://www.rosettacommons.org/) - molecular modeling

---

**Last updated**: December 2024

**Version**: ProtGauge v1.2.0+

**Maintainer**: The Proteus Design team

