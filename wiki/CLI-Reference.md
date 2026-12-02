# CLI Reference

ProtGauge installs a `protgauge` console script.

```bash
protgauge --help
protgauge --version
```

All commands below assume the package is installed; see [Installation](Installation).

---

## `protgauge metrics list`

List registered metrics, grouped by category.

```bash
protgauge metrics list
protgauge metrics list --category confidence
protgauge metrics list --tags interface,binder
```

| Option | Description |
|---|---|
| `--category TEXT` | Show only one category, e.g. `confidence`, `structure`. |
| `--tags TEXT` | Comma-separated tags; a metric matches if it carries any of them. |

The direction column uses `↑` for higher-is-better, `↓` for lower-is-better and
`-` for descriptive metrics.

---

## `protgauge metrics info`

Show the full specification of a single metric.

```bash
protgauge metrics info confidence.iptm
```

```
confidence.iptm
  Category:    confidence
  Description: Interface predicted TM-score
  Version:     1.0.0
  Unit:        (dimensionless)
  Direction:   higher_better
  Requires:    confidence
  Scope:       sample
  Source:      AlphaFold-Multimer
```

Exits with status 1 if the metric is not registered.

---

## `protgauge presets`

List every preset with its description.

```bash
protgauge presets
```

See [Presets](Presets) for the metrics inside each one.

---

## `protgauge score`

Batch-evaluate structures and write a CSV.

```bash
protgauge score PREDICTIONS [OPTIONS]
```

`PREDICTIONS` is either a directory — scanned for `*.pdb` and `*.cif` — or a
single structure file.

| Option | Description |
|---|---|
| `--metrics TEXT` | Comma-separated metric names, or `all`. |
| `--preset TEXT` | Preset name, e.g. `protein_binder`. Takes precedence over `--metrics`. |
| `--reference PATH` | Reference structure for comparison metrics (RMSD, TM-score, lDDT, DockQ). |
| `-o, --output PATH` | Output CSV path. Defaults to `results.csv`. |
| `--plugin PATH` | Load custom metrics from a Python file. Repeatable. |

You must pass either `--metrics` or `--preset`.

```bash
# Preset over a directory
protgauge score predictions/ --preset protein_binder -o binders.csv

# Explicit metric list against a native structure
protgauge score predictions/ \
  --metrics structure.backbone_rmsd,structure.tm_score,structure.lddt \
  --reference natives/1ycr.pdb \
  -o structural.csv

# Everything that can be computed
protgauge score predictions/ --metrics all -o full.csv

# With a custom metric file
protgauge score predictions/ --metrics custom.my_metric --plugin my_metrics.py
```

A structure that fails to evaluate is reported on stderr and skipped; the run
continues. The command exits with status 1 only if no results at all were
collected.

### Output columns

The CSV is one row per metric per sample, with `sample_id`, `metric_name`,
`value`, `unit`, `status`, `message`, `entity_id` and timing fields.

---

## `protgauge rank`

Rank samples by one metric from a results CSV.

```bash
protgauge rank results.csv --metric confidence.iptm --direction desc
```

| Option | Description |
|---|---|
| `--metric TEXT` | **Required.** Metric to rank by. |
| `--direction [asc\|desc]` | Sort order. Default `desc`. |

Use `desc` for higher-is-better metrics and `asc` for lower-is-better ones; the
direction column in [Metrics Reference](Metrics-Reference) tells you which.

---

## `protgauge stats`

Print mean and standard deviation for every metric in a results CSV, over the
rows whose status is `ok`.

```bash
protgauge stats results.csv
```

---

## Commands in progress

`protgauge report` (HTML report generation) and `protgauge benchmark` (upstream
parity suite) are registered but not yet implemented; they currently print a
placeholder message.

---

## A typical session

```bash
# 1. See what is available
protgauge presets
protgauge metrics list --category confidence

# 2. Score the campaign
protgauge score predictions/ --preset protein_binder -o results.csv

# 3. Inspect
protgauge stats results.csv
protgauge rank results.csv --metric confidence.iptm --direction desc
protgauge rank results.csv --metric designability.scrmsd --direction asc
```

For the equivalent Python calls, see [Python API](Python-API).
