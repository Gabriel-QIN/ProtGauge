# ProtGauge

**Unified protein design evaluation metrics for the AlphaFold era.**

ProtGauge is an extensible Python package for evaluating protein structure
predictions and designs. It exposes one consistent interface over metrics
ported from leading research tools — FoldMetrics, PXMeter, Scaffold-Lab,
PXDesignBench, BoltzGen, PoseBusters, ProLIF and others — so a design campaign
can be scored end to end without gluing together half a dozen codebases.

```bash
pip install protgauge
```

```python
from protgauge import evaluate

results = evaluate(
    sample_id="design_001",
    structure="design_001.pdb",
    metrics="protein_binder",
)

for r in results:
    print(f"{r.metric_name:40} {r.value} {r.unit}")
```

## Why ProtGauge

| | |
|---|---|
| **Unified API** | Every metric takes the same `EvaluationContext` and returns the same `MetricResult`. |
| **169 metrics, 15 categories** | Confidence, structure, interface, ligand, developability, motif, novelty, diversity and more. See [Metrics Reference](Metrics-Reference). |
| **Never aborts a batch** | A metric that is missing inputs or raises returns a typed failure result; the remaining metrics still run. |
| **Presets** | Named metric bundles for common tasks — see [Presets](Presets). |
| **Auto-discovery** | Built-in and third-party plugin metrics are found automatically. |
| **Multi-tool adapters** | AlphaFold2/ColabFold, AlphaFold3, Boltz-1, Chai-1 and Protenix confidence outputs. |
| **CLI included** | Batch scoring, ranking and summary statistics from the shell. |

## Start here

* **New to ProtGauge?** → [Installation](Installation) then [Quick Start](Quick-Start)
* **Looking for a specific metric?** → [Metrics Reference](Metrics-Reference)
* **Scoring a design campaign?** → [Design Guide](Design-Guide) and [Workflow Tutorial](Workflow-Tutorial)
* **Coming from RFdiffusion?** → [RFdiffusion Workflow](RFdiffusion-Workflow)
* **Writing your own metric?** → [Adding Metrics](Adding-Metrics)
* **Something not working?** → [FAQ](FAQ)

## Metric categories at a glance

| Category | Count | Representative metrics |
|---|---|---|
| `confidence` | 30 | `mean_plddt`, `ptm`, `iptm`, `pdockq`, `pdockq2`, `ipsae` |
| `developability` | 25 | `net_charge`, `gravy`, `surface_hydrophobic_patch`, liability motifs |
| `structure` | 20 | `backbone_rmsd`, `tm_score`, `lddt`, `dockq` |
| `ligand` | 16 | `pocket_rmsd`, PoseBusters validity checks |
| `sequence` | 11 | `length`, `molecular_weight`, `recovery` |
| `interface` | 10 | buried surface area, contact counts |
| `diversity` | 10 | `mean_pairwise_identity`, `sequence_entropy` |
| `catalysis` | 8 | active-site geometry and RMSD |
| `motif` | 8 | `motif_rmsd`, `success_rate`, `chi_deviation` |
| `nucleic_acid` | 8 | protein–nucleic-acid geometry |
| `novelty` | 7 | `max_identity_to_pdb` |
| `specificity` | 7 | on-target vs off-target discrimination |
| `metal` | 4 | coordination number and geometry |
| `consensus` | 3 | multi-model agreement |
| `designability` | 2 | `scrmsd`, `sctm` |

Full tables, units, directions and input requirements: [Metrics Reference](Metrics-Reference).

## Project info

* **License**: MIT. Third-party algorithms retain their original licenses — see `THIRD_PARTY_NOTICES.md`.
* **Python**: 3.9 or newer.
* **Source**: <https://github.com/Gabriel-QIN/ProtGauge>
* **PyPI**: <https://pypi.org/project/protgauge/>

## Acknowledgments

ProtGauge ports metrics from FoldMetrics (BSD-3-Clause), PXMeter (Apache-2.0),
Scaffold-Lab (MIT), PXDesignBench (Apache-2.0), BoltzGen (MIT), PoseBusters
(BSD-3-Clause) and ProLIF (Apache-2.0), and builds on Biopython, Biotite,
FreeSASA, DSSP, MolProbity, gemmi, MDAnalysis and RDKit.
