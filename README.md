# ProtGauge

**Unified protein design evaluation metrics for the AlphaFold era**

ProtGauge is a comprehensive, extensible Python package for evaluating protein structure predictions and designs. It provides a unified interface to metrics ported from leading research tools including FoldMetrics, PXMeter, Scaffold-Lab, PoseBusters, ProLIF, and more.

## Features

- **Unified API**: All metrics use the same `EvaluationContext` input and `MetricResult` output
- **Extensible**: Add custom metrics via decorator without modifying the core
- **Auto-discovery**: Built-in and plugin metrics are discovered automatically
- **Multi-tool support**: Adapters for AlphaFold2, AlphaFold3, Boltz-1, Chai-1, Protenix
- **Rich metric library**: 50+ metrics across 14 categories
- **CLI included**: Batch evaluation, ranking, and reporting from the command line
- **Preset workflows**: Pre-configured metric sets for common tasks

## Installation

```bash
# Core package (sequence metrics only)
pip install protgauge

# With all optional dependencies
pip install protgauge[all]

# Individual extras
pip install protgauge[bio]           # Biopython for sequence analysis
pip install protgauge[ligand]        # RDKit for ligand metrics
pip install protgauge[posebusters]   # PoseBusters validity checks
pip install protgauge[cli]           # Command-line interface
```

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
```

### Command Line

```bash
# List all registered metrics
protgauge metrics list

# Get info on a specific metric
protgauge metrics info confidence.iptm

# Batch evaluation with preset
protgauge score predictions/ --preset protein_binder -o results.csv

# Rank by a metric
protgauge rank results.csv --metric confidence.iptm --direction desc
```

## Metric Categories

| Category | Examples |
|----------|----------|
| **sequence** | length, molecular_weight, identity_to_reference |
| **confidence** | mean_plddt, ptm, iptm, pDockQ, pDockQ2, ipSAE |
| **structure** | backbone_rmsd, tm_score, lDDT, DockQ |
| **interface** | BSA, contact count |
| **designability** | scRMSD, scTM |
| **ligand** | pocket_rmsd, PoseBusters checks |
| **metal** | coordination_number, coordination_rmsd |
| **catalysis** | active_site_rmsd |
| **motif** | motif_rmsd, success_rate |
| **developability** | net_charge, GRAVY |
| **novelty** | max_identity_to_pdb |
| **diversity** | mean_pairwise_identity, sequence_entropy |
| **consensus** | multi-model agreement |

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

ProtGauge includes adapters for parsing confidence outputs from:

- **AlphaFold2 / ColabFold** (`load_colabfold_confidence`)
- **AlphaFold3** (`load_alphafold3_confidence`)
- **Boltz-1** (`load_boltz_confidence`)
- **Chai-1** (`load_chai_confidence`)
- **Protenix** (`load_protenix_confidence`)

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
