# ProtGauge

[![CI](https://github.com/Gabriel-QIN/ProtGauge/actions/workflows/ci.yml/badge.svg)](https://github.com/Gabriel-QIN/ProtGauge/actions/workflows/ci.yml)
[![PyPI](https://img.shields.io/pypi/v/protgauge.svg)](https://pypi.org/project/protgauge/)
[![Python](https://img.shields.io/pypi/pyversions/protgauge.svg)](https://pypi.org/project/protgauge/)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**Unified protein design evaluation metrics for the AlphaFold era**

ProtGauge is a comprehensive, extensible Python package for evaluating protein structure predictions and designs. It provides a unified interface to metrics ported from leading research tools including FoldMetrics, PXMeter, Scaffold-Lab, PoseBusters, ProLIF, and more.

## Features

- **Unified API**: All metrics use the same `EvaluationContext` input and `MetricResult` output
- **Extensible**: Add custom metrics via decorator without modifying the core
- **Auto-discovery**: Built-in and plugin metrics are discovered automatically
- **Multi-tool support**: Adapters for AlphaFold2, AlphaFold3, Boltz-1, Chai-1, Protenix
- **Rich metric library**: 177 metrics across 15 categories
- **CLI included**: Batch evaluation, ranking, and reporting from the command line
- **Preset workflows**: Pre-configured metric sets for common tasks

## Installation

```bash
# Lightweight core (sequence, confidence, structure, interface, designability, benchmark)
pip install protgauge

# With small-molecule ligand backends (RDKit, ProLIF, MDAnalysis, PoseBusters)
pip install "protgauge[ligand]"

# With mmCIF parser (gemmi)
pip install "protgauge[mmcif]"

# Full installation (all backends)
pip install "protgauge[all]"
```

Requires Python 3.9 or newer.

## Quick Start

### Python API

```python
from protgauge import evaluate

# Evaluate a single sample
results = evaluate(
    sample_id="design_001",
    sequence="MAKTVLGSGSG...",
    metrics=["sequence.molecular_weight", "confidence.mean_plddt"]
)

for r in results:
    print(f"{r.metric_name}: {r.value} {r.unit}")

# Batch benchmark evaluation (directory, multi-method folder, or CSV/JSON manifest)
from protgauge import DesignScorer, evaluate_benchmark

bench = evaluate_benchmark(
    "predictions/",
    metrics="benchmark_default",
    reference_dir="references/",
    multi_method=True,
    n_workers=4,
    output_dir="benchmark_results/",
)
print(bench.summary_df.head())

# Drop-in pipeline scorer (accepts file paths directly, returns flat dict)
scorer = DesignScorer(preset="protein_binder", binder_chains=("A",), target_chains=("B",))
scores = scorer.score("pred.pdb", reference="backbone.pdb", confidence="auto")
passed = scorer.passes(scores, {"designability.scrmsd": "<= 2.0", "confidence.iptm": ">= 0.7"})
```

### Command Line

```bash
# List all registered metrics
protgauge metrics list

# Get info on a specific metric
protgauge metrics info confidence.iptm

# Batch evaluation with preset
protgauge score predictions/ --preset protein_binder -o results.csv

# Full batch benchmark evaluation (long/wide CSV, summary JSON/CSV, comparisons CSV, HTML report)
protgauge benchmark predictions/ --multi-method --reference-dir references/ --workers 4 -o benchmark_results/

# Filter winning designs and copy their PDB/mmCIF files to the next pipeline stage
protgauge filter benchmark_results/results_wide.csv \
    --where "designability.scrmsd <= 2.0" \
    --where "confidence.iptm >= 0.7" \
    --sort-by confidence.iptm --top 50 \
    --copy-structures predictions/ selected_pdbs/ \
    -o selected.csv

# Single-file JSON stdout mode (Nextflow / Snakemake / Slurm friendly)
protgauge score design.pdb --preset monomer --format json

# Generate HTML report from results CSV
protgauge report benchmark_results/results_long.csv -o report.html

# Rank by a metric and compute summary statistics
protgauge rank results.csv --metric confidence.iptm --direction desc --top 20
protgauge stats results.csv

# Or invoke as a Python module
python -m protgauge --version
```

## Metric Categories

| Category | Examples |
|----------|----------|
| **sequence** | length, molecular_weight, identity_to_reference |
| **confidence** | mean_plddt, ptm, iptm, pDockQ, pDockQ2, ipSAE |
| **structure** | backbone_rmsd, tm_score, lDDT, gdt_ts, DockQ, clashscore, ramachandran_favored/outlier, chain_break_count, contact_order |
| **interface** | BSA, n_contacts, hbond_count, salt_bridge_count, hydrophobic_contact_count |
| **designability** | scRMSD, scTM, sc_plddt, sc_pae, designable |
| **ligand** | pocket_rmsd, PoseBusters checks |
| **metal** | coordination_number, coordination_rmsd |
| **catalysis** | active_site_rmsd |
| **motif** | motif_rmsd, success_rate |
| **developability** | net_charge, GRAVY, surface patches, liabilities, disulfides |
| **novelty** | max_identity_to_pdb |
| **diversity** | mean_pairwise_identity, sequence_entropy |
| **consensus** | multi-model agreement |
| **nucleic_acid** | base_pairing_fraction, groove width, helix parameters |
| **specificity** | off_target_score, selectivity, promiscuity_index |

See [docs/metrics.md](docs/metrics.md) for the complete list.

## Adding Custom Metrics

```python
from protgauge.core import register_metric, MetricSpec, EvaluationContext

@register_metric(
    MetricSpec(
        name="custom.my_metric",
        category="custom",
        description="My custom metric",
        version="1.0.0",
        unit="Å",
        direction="lower_better",
        requires=("structure",),
        scope="sample",
        source="MyLab",
    )
)
def my_metric(ctx: EvaluationContext) -> float:
    # Your implementation here
    return 42.0
```

## Adapters

ProtGauge includes adapters (plus `auto_load_confidence()`) for parsing confidence outputs from:

- **AlphaFold2 / ColabFold** (`load_colabfold_confidence`) — `*_scores.json` & `*_pae.json`
- **AlphaFold3** (`load_alphafold3_confidence`) — `*_confidences.json`, `*_summary_confidences.json`, and `full_data_*.json`
- **Boltz-1 / Boltz-2** (`load_boltz_confidence`) — `confidence_*.json`, `plddt_*.npz`, and `pae_*.npz`
- **Chai-1** (`load_chai_confidence`) — JSON and `scores.model_idx_*.npz`
- **ESMFold / OpenFold** (`load_esmfold_confidence`) — PDB/mmCIF B-factor pLDDT
- **Protenix** (`load_protenix_confidence`) — JSON confidence outputs

## License

MIT License. See [LICENSE](LICENSE) for details.

Third-party algorithms retain their original licenses.

## Citation

If you use ProtGauge in your research, please cite:

```
coming soon
```

## Acknowledgments

ProtGauge ports metrics from the following excellent research tools:

- **FoldMetrics** (BSD-3-Clause): Lin et al.
- **PXMeter** (Apache-2.0): ByteDance Research
- **Scaffold-Lab** (MIT)
- **PXDesignBench** (Apache-2.0)
- **BoltzGen** (MIT)
- **PoseBusters** (BSD-3-Clause): Buttenschoen et al.
- **ProLIF** (Apache-2.0)

## Contributing

Contributions welcome! See [docs/adding_metrics.md](docs/adding_metrics.md) for guidelines.
