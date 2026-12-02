# Python API

Everything in ProtGauge is reachable from the top-level package. The surface is
deliberately small: one function to score something, one registry to look
metrics up, and a handful of dataclasses.

```python
import protgauge

protgauge.load_metrics()
print(len(protgauge.get_registry().list()), "metrics registered")
```

---

## `evaluate`

The one-call entry point. It builds an [`EvaluationContext`](#evaluationcontext),
resolves the metric selection and runs everything, returning a list of
[`MetricResult`](#metricresult).

```python
from protgauge import evaluate

results = evaluate(
    sample_id="design_001",
    structure="designs/design_001.pdb",
    metrics="protein_binder",
)
```

### Signature

```python
evaluate(
    *,
    sequence: str | None = None,
    structure=None,
    reference=None,
    confidence=None,
    ligand=None,
    motif=None,
    sample_id: str = "sample",
    target_chains: tuple[str, ...] = (),
    binder_chains: tuple[str, ...] = (),
    ligand_chains: tuple[str, ...] = (),
    task: str | None = None,
    metrics: str | Sequence[str] | None = "all",
    parameters: dict[str, dict] | None = None,
    context: EvaluationContext | None = None,
) -> list[MetricResult]
```

All arguments are keyword-only.

| Argument | Meaning |
|---|---|
| `sequence` | Single-letter amino-acid sequence. Sequence metrics need only this. |
| `structure` | Path to a PDB/mmCIF file, or an already-parsed structure object. |
| `reference` | Native or target structure for RMSD, TM-score, lDDT, DockQ. |
| `confidence` | A `ConfidenceRecord` from one of the [adapters](#adapters). |
| `ligand` | Ligand file (SDF/MOL2/PDB) for the ligand and PoseBusters metrics. |
| `motif` | Motif specification for motif-scaffolding metrics. |
| `sample_id` | Identifier copied into every `MetricResult`. |
| `target_chains` / `binder_chains` / `ligand_chains` | Chain assignment for interface metrics. |
| `task` | Free-form task label stored on the context. |
| `metrics` | Selection — see below. |
| `parameters` | Per-metric keyword overrides: `{"developability.net_charge_ph": {"ph": 6.5}}`. |
| `context` | Supply a prebuilt `EvaluationContext` instead of the individual fields. |

### Selecting metrics

`metrics` accepts four kinds of token, and a list may mix them:

| Form | Example | Meaning |
|---|---|---|
| Exact name | `"sequence.gravy"` | That one metric. |
| Category wildcard | `"confidence.*"` | Every metric in the category. |
| Category name | `"interface"` | Same as `interface.*`. |
| Preset name | `"protein_binder"` | Every metric in that preset. |
| `"all"` (default) | `"all"` | Everything registered. |

```python
results = evaluate(
    sample_id="design_001",
    structure="design_001.pdb",
    metrics=["confidence.*", "interface.bsa", "developability_basic"],
)
```

An unknown token is logged as a warning and skipped; it never raises.

---

## `EvaluationContext`

The immutable bundle of inputs handed to every metric. Build it directly when
you want to score the same inputs with several different metric selections, or
when you are driving an `Evaluator` yourself.

```python
from protgauge import EvaluationContext, Evaluator, get_registry, load_metrics
from protgauge.io import read_structure

load_metrics()

ctx = EvaluationContext(
    sample_id="design_001",
    structure=read_structure("designs/design_001.pdb"),
    binder_chains=("A",),
    target_chains=("B",),
)

evaluator = Evaluator(registry=get_registry())
results = evaluator.evaluate(ctx, metrics=["interface.*"])
```

Fields: `sample_id`, `sequence`, `sequences`, `structure`, `reference`,
`confidence`, `ligand`, `motif`, `target_chains`, `binder_chains`,
`ligand_chains`, `task`, `properties`, `metadata`.

`sequences` maps chain ID → sequence for multi-chain inputs. `properties` and
`metadata` are free-form dicts that custom metrics can read.

---

## `MetricResult`

One row per metric. A metric that cannot run still returns a result — it never
aborts the batch.

| Field | Description |
|---|---|
| `sample_id` | Copied from the context. |
| `metric_name` | Fully qualified name, e.g. `confidence.iptm`. |
| `metric_version` | Version string of the metric implementation. |
| `value` | The number. `None` whenever `status != "ok"`. |
| `unit` | Unit string, or `None`. |
| `scope` | What the value describes — whole sample, chain, residue pair, … |
| `entity_id` | Which chain/residue, when `scope` is not global. |
| `status` | See the table below. |
| `error_message` | Why it failed. `None` when `status == "ok"`. |
| `source` | Upstream tool or publication the implementation follows. |
| `runtime` | Wall-clock seconds. |
| `parameters` | The effective parameters used. |

### Status codes

| `status` | Meaning |
|---|---|
| `ok` | Computed; `value` is set. |
| `missing_input` | The context lacked a field the metric declares in `requires`. |
| `dependency_error` | An optional backend (DSSP, FreeSASA, Foldseek…) is not installed. |
| `compute_error` | The metric raised; `error_message` holds the exception text. |
| `not_applicable` | The input is valid but the metric is meaningless for it (e.g. interface metrics on a monomer). |

```python
ok = [r for r in results if r.status == "ok"]
skipped = [r for r in results if r.status != "ok"]

print(f"{len(ok)} computed, {len(skipped)} skipped")
for r in skipped:
    print(f"  {r.metric_name}: {r.status} - {r.error_message}")
```

---

## Registry

```python
from protgauge import get_registry, load_metrics

load_metrics()                 # discover built-in and plugin metrics (idempotent)
registry = get_registry()

registry.list()                # all MetricSpec objects
registry.get("sequence.gravy") # one MetricSpec
"sequence.gravy" in registry   # membership test
```

Each `MetricSpec` carries `name`, `version`, `category`, `description`, `unit`,
`direction` (`higher_better` / `lower_better` / `None`), `requires` (the context
fields it needs) and `source`.

```python
for spec in sorted(registry.list(), key=lambda s: s.name):
    if spec.category == "interface":
        print(f"{spec.name:35} {spec.unit or '-':10} {spec.description}")
```

> [!IMPORTANT]
> `protgauge.evaluate` calls `load_metrics()` for you. If you build an
> `Evaluator` against the registry directly, call `load_metrics()` first or the
> registry will be empty.

---

## Presets

```python
from protgauge.presets import list_presets, load_preset, register_preset, Preset

list_presets()
# ['developability_basic', 'developability_full', 'developability_sequence',
#  'developability_structure', 'full', 'ligand_binder', 'monomer',
#  'motif_scaffolding', 'protein_binder', 'structure']

preset = load_preset("protein_binder")
preset.name, preset.description, preset.metrics
```

Register your own:

```python
register_preset(
    Preset(
        name="my_screen",
        description="In-house binder triage",
        metrics=(
            "confidence.iptm",
            "interface.bsa",
            "developability.net_charge_ph",
        ),
    )
)

results = evaluate(sample_id="d1", structure="d1.pdb", metrics="my_screen")
```

Full catalogue: [Presets](Presets).

---

## Adapters

Adapters turn a predictor's confidence output into the unified
`ConfidenceRecord` that every confidence metric consumes.

```python
from protgauge.adapters import load_colabfold_confidence

confidence = load_colabfold_confidence("predictions/design_001_scores.json")

results = evaluate(
    sample_id="design_001",
    structure="predictions/design_001.pdb",
    confidence=confidence,
    binder_chains=("A",),
    target_chains=("B",),
    metrics="confidence.*",
)
```

| Function | Source |
|---|---|
| `load_colabfold_confidence` | AlphaFold2 / ColabFold `*_scores.json` |
| `load_alphafold3_confidence` | AlphaFold3 `*_confidences.json` |
| `load_boltz_confidence` | Boltz-1 / Boltz-2 |
| `load_chai_confidence` | Chai-1 |
| `load_protenix_confidence` | Protenix |

`ConfidenceRecord` fields: `plddt` (per-residue array), `pae` (N×N array or
`None`), `ptm`, `iptm`, `model_name`, `chain_to_residue_indices`, `metadata`.

Build one by hand when your numbers come from somewhere else:

```python
import numpy as np
from protgauge.adapters import ConfidenceRecord

confidence = ConfidenceRecord(
    plddt=np.array([85.0, 90.0, 78.5, 92.3]),
    pae=np.random.uniform(0, 5, (4, 4)),
    ptm=0.82,
    iptm=0.75,
    chain_to_residue_indices={"A": [0, 1], "B": [2, 3]},
)
```

---

## I/O helpers

```python
from protgauge.io import read_structure, read_pdb, read_mmcif, read_ligand, read_fasta, write_fasta

structure = read_structure("design.pdb")    # dispatches on .pdb/.ent vs .cif/.mmcif
records = read_fasta("designs.fasta")       # dict of id -> sequence
```

`read_structure` raises `InputValidationError` for an unrecognised extension.

---

## Exceptions

All inherit from `ProtGaugeError`.

| Exception | Raised when |
|---|---|
| `InputValidationError` | An input file or argument is malformed or unsupported. |
| `MetricNotFoundError` | A metric name is requested from the registry and does not exist. |
| `DuplicateMetricError` | A metric name is registered twice without `overwrite=True`. |
| `RegistryError` | Other registry-level problems. |
| `DependencyNotInstalledError` | A required optional dependency is absent. |
| `AdapterError` | A confidence file could not be parsed. |
| `GeometryError` | A geometric computation failed (degenerate coordinates, etc.). |

Note these are raised by *direct* API calls. Inside `evaluate`, metric failures
are captured into the `status` field instead of propagating.

---

## Writing your own metric

```python
from protgauge import register_metric

@register_metric(
    name="custom.my_score",
    version="1.0.0",
    category="custom",
    description="Fraction of aromatic residues",
    unit="fraction",
    direction="higher_better",
    requires=("sequence",),
)
def my_score(ctx):
    seq = ctx.sequence
    return sum(c in "FWY" for c in seq) / len(seq)
```

Full walkthrough, including packaging as a discoverable plugin:
[Adding Metrics](Adding-Metrics).

---

## See also

* [Quick Start](Quick-Start) — the same material as a tutorial
* [Metrics Reference](Metrics-Reference) — every metric, unit and requirement
* [CLI Reference](CLI-Reference) — the same capabilities from the shell
