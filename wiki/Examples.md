# Examples

The [`examples/`](https://github.com/Gabriel-QIN/ProtGauge/tree/master/examples)
directory contains five runnable scripts and a small set of test structures.
They are deliberately thin: everything they do is available through the public
`protgauge` API or the `protgauge` CLI, so treat them as recipes rather than as
library code.

Run them from the repository root with ProtGauge installed:

```bash
pip install -e ".[bio]"
```

## Scripts

| Script | Arguments | What it shows |
|---|---|---|
| `basic_sequence.py` | none | Sequence-only metrics through `evaluate(sequence=...)` |
| `confidence_preset.py` | none | Building a `ConfidenceRecord` by hand and scoring the `protein_binder` preset |
| `developability_batch.py` | none | Batch developability scoring plus matplotlib plots |
| `comprehensive_design_evaluator.py` | `<pdb>` + options | Full per-design report, grouped by design type |
| `rfd_full_pipeline.py` | options | RFdiffusion generation → ProtGauge evaluation loop |

### `basic_sequence.py`

```bash
python examples/basic_sequence.py
```

Scores a hard-coded sequence with the sequence metrics and prints name, value
and unit for each result. The shortest possible introduction to `evaluate`.

### `confidence_preset.py`

```bash
python examples/confidence_preset.py
```

Constructs a mock `ConfidenceRecord` (per-residue pLDDT, PTM, ipTM, PAE) instead
of loading one from a predictor, then runs the `protein_binder` preset over it.
Useful for seeing which confidence metrics need which fields before you wire up
a real adapter — see [Quick Start](Quick-Start) for the real adapters.

### `developability_batch.py`

```bash
python examples/developability_batch.py
```

Takes no arguments. It scans `examples/test_structures/`, evaluates the
developability metrics for every structure it finds and writes:

* `developability_results.csv` — one row per structure
* `heatmap.png` — normalised metric heatmap across the batch
* `sasa_comparison.png` — SASA breakdown per structure

Requires `pandas`, `matplotlib` and `seaborn`.

### `comprehensive_design_evaluator.py`

```bash
python examples/comprehensive_design_evaluator.py examples/test_structures/1qys.pdb --type monomer

python examples/comprehensive_design_evaluator.py design.pdb \
  --type protein \
  --target target.pdb \
  --sample-id binder_001 \
  --output-csv binder_001.csv
```

| Flag | Default | Meaning |
|---|---|---|
| `<pdb_file>` | required | Structure to evaluate |
| `--type` | `monomer` | One of `protein`, `nucleic_acid`, `small_molecule`, `metal_ion`, `monomer`, `enzyme` |
| `--target` | – | Target/reference structure for binder designs |
| `--sample-id` | file stem | Identifier written into the results |
| `--output-csv` | – | Write the results to CSV as well as stdout |

The design type selects the metric bundle, so a `--type protein` run adds the
interface metrics that a `--type monomer` run skips.

> [!NOTE]
> This script calls `registry.discover()` explicitly. If you build a
> `MetricRegistry` yourself, you must do the same — the top-level
> `protgauge.evaluate` does it for you on import.

### `rfd_full_pipeline.py`

```bash
python examples/rfd_full_pipeline.py --designs_per_type 5 --output pipeline_results/
python examples/rfd_full_pipeline.py --types protein_binder enzyme --designs_per_type 10
```

| Flag | Default | Meaning |
|---|---|---|
| `--designs_per_type` | `5` | Designs generated per design type |
| `--output` | `pipeline_results` | Output directory |
| `--types` | all | Subset of design types to run |

Needs a working RFdiffusion installation. See
[RFdiffusion Workflow](RFdiffusion-Workflow) for the full setup.

## Test structures

`examples/test_structures/` holds four small, license-clean structures used by
the scripts and the test suite.

| File | Description | Good for |
|---|---|---|
| `1qys.pdb` | Top7, the classic de novo designed monomer | Monomer, developability, structure metrics |
| `1YCR.pdb` | MDM2 bound to the p53 transactivation peptide | Two-chain interface and binder metrics |
| `2KL8.pdb` | De novo designed monomer solved by NMR | Monomer metrics, multi-model handling |
| `nickel_symmetric_motif.pdb` | Symmetric histidine metal-binding motif | Metal and motif metrics |

## Doing the same thing from the CLI

Most of what the scripts do is one CLI command:

```bash
# comprehensive_design_evaluator.py, for a whole directory
protgauge score designs/ --preset protein_binder -o results.csv

# developability_batch.py, without the plots
protgauge score examples/test_structures/ --preset developability_full -o dev.csv

# rank and summarise
protgauge rank results.csv --metric confidence.iptm --direction desc
protgauge stats results.csv
```

See [CLI Reference](CLI-Reference) for the complete command set.
