# Quick Start

This page takes you from a fresh install to a scored set of designs in a few
minutes. If you have not installed ProtGauge yet, see [Installation](Installation).

## 1. Score a sequence

Sequence-only metrics need nothing but the sequence itself.

```python
from protgauge import evaluate

results = evaluate(
    sample_id="design_001",
    sequence="MAKTVLGSGSGKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWY",
    metrics=["sequence.length", "sequence.molecular_weight", "sequence.gravy"],
)

for r in results:
    print(f"{r.metric_name:35} {r.value:>10.3f} {r.unit}")
```

```
sequence.length                             43.000 residues
sequence.molecular_weight                 4679.312 Da
sequence.gravy                              -0.158
```

## 2. Score a structure

```python
results = evaluate(
    sample_id="design_001",
    structure="designs/design_001.pdb",
    metrics="structure.*",
)
```

The `category.*` pattern expands to every metric in that category.

## 3. Use a preset

Presets bundle the metrics that belong together for a given task, so you do not
have to curate a list by hand.

```python
results = evaluate(
    sample_id="binder_001",
    structure="designs/binder_001.pdb",
    metrics="protein_binder",
)
```

List what is available:

```bash
protgauge presets
```

The full catalogue is on the [Presets](Presets) page.

## 4. Add prediction confidence

Confidence metrics (pLDDT, PTM, ipTM, pDockQ, ipSAE…) need the confidence
output of the predictor that produced the structure. ProtGauge ships adapters
for the common formats.

```python
from protgauge import evaluate
from protgauge.adapters import load_colabfold_confidence

confidence = load_colabfold_confidence("predictions/design_001_scores.json")

results = evaluate(
    sample_id="design_001",
    structure="predictions/design_001.pdb",
    confidence=confidence,
    metrics="confidence.*",
)
```

Available adapters: `load_colabfold_confidence`, `load_alphafold3_confidence`,
`load_boltz_confidence`, `load_chai_confidence`, `load_protenix_confidence`.

## 5. Compare against a reference structure

Reference-based metrics — RMSD, TM-score, lDDT, DockQ — need a native or target
structure to compare to.

```python
results = evaluate(
    sample_id="design_001",
    structure="predictions/design_001.pdb",
    reference="natives/1ycr.pdb",
    metrics="structure",          # the 'structure' preset
)
```

## 6. Score a whole directory from the CLI

```bash
# Every structure in predictions/, scored with the binder preset
protgauge score predictions/ --preset protein_binder -o results.csv

# Rank the designs by interface confidence
protgauge rank results.csv --metric confidence.iptm --direction desc

# Summary statistics across the campaign
protgauge stats results.csv
```

See [CLI Reference](CLI-Reference) for every command and flag.

## 7. Read the results

Every metric returns a `MetricResult` with a `status` field. Nothing raises out
of a batch: a metric that cannot run reports why and the rest continue.

| `status` | Meaning |
|---|---|
| `ok` | Computed successfully; `value` is set. |
| `missing_input` | The context lacked a field the metric requires. |
| `dependency_error` | An optional external tool or package is not installed. |
| `compute_error` | The metric raised; `error_message` holds the exception text. |
| `not_applicable` | The metric does not apply to this sample. |

```python
ok = [r for r in results if r.status == "ok"]
bad = [r for r in results if r.status != "ok"]

print(f"{len(ok)} computed, {len(bad)} skipped")
for r in bad:
    print(f"  {r.metric_name}: {r.status} - {r.error_message}")
```

Export to a DataFrame for analysis:

```python
import pandas as pd

df = pd.DataFrame([r.__dict__ for r in results])
df[df.status == "ok"].to_csv("results.csv", index=False)
```

## Next steps

* [Metrics Reference](Metrics-Reference) — all 169 metrics with units and requirements
* [Design Guide](Design-Guide) — which metrics to use for which design problem
* [Workflow Tutorial](Workflow-Tutorial) — a complete end-to-end campaign
* [Adding Metrics](Adding-Metrics) — register your own
