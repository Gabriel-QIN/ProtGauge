# CLI Reference

ProtGauge installs a `protgauge` console script (and supports `python -m protgauge`).

```bash
protgauge --help
protgauge --version
```

All commands below assume the package is installed; see [Installation](Installation).

---

## `protgauge metrics list` / `info`

```bash
protgauge metrics list
protgauge metrics list --category confidence
protgauge metrics list --tags interface,binder
protgauge metrics info confidence.iptm
```

---

## `protgauge presets`

List all built-in presets with descriptions.

```bash
protgauge presets
```

See [Presets](Presets) for the metrics inside each one.

---

## `protgauge score`

Evaluate a single structure, a directory, or a manifest file (`.csv`/`.tsv`/`.json`/`.jsonl`).

```bash
# Preset over a directory (long CSV output)
protgauge score predictions/ --preset protein_binder -o results.csv --wide-output wide.csv

# Single-file JSON stdout mode (for Nextflow / Snakemake / Slurm / jq)
protgauge score design.pdb --preset monomer --format json

# Parallel evaluation with reference and confidence auto-pairing
protgauge score predictions/ \
  --reference-dir backbones/ \
  --confidence-dir confs/ \
  --binder-chains A --target-chains B \
  --preset protein_binder \
  --workers 4 \
  -o results.csv
```

Key options: `--metrics`, `--preset`, `--reference`, `--reference-dir`,
`--confidence-dir`, `--binder-chains`, `--target-chains`, `--workers`,
`--recursive/--no-recursive`, `--format [csv|json|jsonl]`, `-o/--output`,
`--wide-output`, `--plugin`.

---

## `protgauge benchmark`

Full batch benchmark evaluation across one or multiple methods. Produces
`results_long.csv`, `results_wide.csv`, `summary.csv`, `summary.json`,
`comparisons.csv` (Mann-Whitney U when >= 2 methods), and a self-contained
`report.html`.

```bash
protgauge benchmark predictions/ \
  --multi-method \
  --reference-dir native_refs/ \
  --preset benchmark_default \
  --workers 4 \
  -o benchmark_results/
```

---

## `protgauge filter`

Filter evaluated designs (long or wide CSV) with multiple AND threshold rules,
sort, keep Top-N, and optionally copy winning structure files.

```bash
protgauge filter benchmark_results/results_wide.csv \
  --where "designability.scrmsd <= 2.0" \
  --where "confidence.iptm >= 0.7" \
  --where "structure.clashscore <= 15" \
  --sort-by confidence.iptm --direction desc --top 50 \
  --copy-structures predictions/ selected_pdbs/ \
  -o selected.csv
```

---

## `protgauge rank` / `stats` / `report`

```bash
protgauge rank results.csv --metric confidence.iptm --direction desc --top 20 -o top20.csv
protgauge stats results.csv --method method_a
protgauge report results.csv -o report.html --title "Campaign Report"
```

For the equivalent Python API (`evaluate`, `DesignScorer`, `evaluate_benchmark`,
`filter_designs`), see [Python API](Python-API).
