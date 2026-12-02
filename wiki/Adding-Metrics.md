# Adding New Metrics to ProtGauge

ProtGauge is designed to be easily extensible. You can add metrics in two ways:

1. **Built-in metrics**: Add directly to the `src/protgauge/metrics/` directory
2. **Plugin metrics**: Write in your own project and register via entry points or `--plugin` flag

## Anatomy of a Metric

Every metric consists of:

1. A **MetricSpec**: frozen metadata describing the metric
2. A **function**: the implementation, taking `EvaluationContext` and returning a value
3. A **registration**: the `@register_metric` decorator

### Example

```python
from protgauge.core import register_metric, MetricSpec, EvaluationContext
from protgauge.core.exceptions import MissingInputError

@register_metric(
    MetricSpec(
        name="custom.my_metric",           # Unique dot-separated name
        category="custom",                  # Category for grouping
        description="Short description",
        version="1.0.0",
        unit="Å",                           # Unit string (or "" if dimensionless)
        direction="lower_better",           # "higher_better" | "lower_better" | "none"
        requires=("structure", "reference"), # Tuple of required context fields
        scope="sample",                     # "sample" | "residue" | "atom" | "chain"
        source="YourLab / YourPaper",       # Attribution
        tags=("design", "quality"),         # Optional tags
    )
)
def my_metric(ctx: EvaluationContext) -> float:
    """Docstring describing what the metric does."""
    if ctx.structure is None:
        raise MissingInputError("structure")
    if ctx.reference is None:
        raise MissingInputError("reference")

    # Your implementation here
    value = 42.0
    return value
```

## Return Types

Metrics can return:

- `float`: single scalar value
- `dict[str, float]`: per-entity values (e.g., per-residue, per-chain)
- `list[float]`: ordered array (e.g., per-residue pLDDT)
- `MetricResult`: full control over status, error messages, etc.

The `Evaluator` automatically wraps scalars, dicts, and lists into `MetricResult` objects.

## Rules

1. **Unique names**: Use dot-separated hierarchical names (`category.metric_name`)
2. **Immutability**: Do not modify `ctx` except via `ctx.cache_set()`
3. **Missing inputs**: Raise `MissingInputError` (never return 0 or NaN to fake a result)
4. **Dependencies**: Import heavy dependencies inside the function (lazy load)
5. **Source attribution**: Always credit the upstream paper/tool in `source`

## Adding to Built-in Metrics

1. Create a new file in `src/protgauge/metrics/<category>/`
2. Write your metric function(s) with `@register_metric`
3. The auto-discovery system will find it on import

Example file structure:

```
src/protgauge/metrics/
  custom/
    __init__.py          # Empty or re-exports
    my_metric.py         # Your metrics
```

## Plugin Metrics

Write metrics in your own codebase and register them:

### Method 1: Entry Points (Recommended for Distribution)

In your `pyproject.toml`:

```toml
[project.entry-points."protgauge.metrics"]
my_plugin = "my_package.metrics"
```

ProtGauge will discover and load `my_package.metrics` automatically.

### Method 2: CLI `--plugin` Flag

```bash
protgauge score predictions/ --plugin /path/to/my_metrics.py --metrics custom.*
```

### Method 3: Programmatic

```python
from protgauge import load_metrics

load_metrics(extra_paths=["/path/to/my_metrics.py"])
```

## Testing Your Metric

1. Write unit tests in `tests/unit/test_custom.py`
2. If porting from upstream, write regression tests in `tests/regression/`
3. Run: `pytest tests/unit/ -v`

## Example: Per-Residue Metric

```python
@register_metric(
    MetricSpec(
        name="custom.per_residue_sasa",
        category="custom",
        description="Solvent-accessible surface area per residue",
        version="1.0.0",
        unit="ų",
        direction="none",
        requires=("structure",),
        scope="residue",
        source="FreeSASA",
    )
)
def per_residue_sasa(ctx: EvaluationContext) -> dict[str, float]:
    """Return {residue_id: SASA} for all residues."""
    # Pseudo-code
    return {
        "A/1": 120.5,
        "A/2": 98.3,
        # ...
    }
```

The evaluator will automatically create one `MetricResult` per residue with `entity_id` set.

## Documentation

After adding a metric, update:

- `docs/metrics.md` — add to the appropriate category table
- Metric docstring / `source` field — if porting from upstream, add attribution and license notice

## Questions?

See existing metrics in `src/protgauge/metrics/` for patterns. All built-in metrics follow the same structure.
