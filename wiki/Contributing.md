# Contributing

Thanks for considering a contribution. Bug reports, new metrics, adapters for
additional predictors and documentation fixes are all welcome.

## Development setup

```bash
git clone https://github.com/Gabriel-QIN/ProtGauge.git
cd ProtGauge
python -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate
pip install -e ".[dev]"
pytest -q
```

The `dev` extra installs pytest, pytest-cov, black and ruff.

## Before opening a pull request

```bash
black src tests
ruff check src tests
pytest -q
```

Line length is 100 characters, target Python version 3.9.

## Repository layout

| Path | Contents |
|---|---|
| `src/protgauge/core/` | Registry, evaluator, context, result, exceptions |
| `src/protgauge/metrics/` | Metric implementations, one package per category |
| `src/protgauge/adapters/` | Confidence-file parsers per predictor |
| `src/protgauge/io/` | Structure, sequence and ligand readers |
| `src/protgauge/presets/` | Named metric bundles |
| `src/protgauge/cli.py` | Click-based command line interface |
| `tests/` | pytest suite, mirroring the package layout |
| `docs/` | Long-form guides, the source of several wiki pages |
| `wiki/` | GitHub Wiki content, published by CI |
| `examples/` | Runnable example scripts and test structures |
| `tools/` | Maintenance scripts, including the wiki builder |

## Adding a metric

The full procedure — naming, the `requires` contract, versioning, failure
handling and tests — is on [Adding Metrics](Adding-Metrics). In short:

1. Put the implementation in the right category package under
   `src/protgauge/metrics/`.
2. Decorate it with `@register_metric(...)`, giving a unique
   `category.name`, a `version`, a `unit`, a `direction` and the exact
   `requires` tuple.
3. Never raise for missing inputs — declare them in `requires` and let the
   evaluator produce a `missing_input` result.
4. Add a test under `tests/` covering a normal case and a missing-input case.
5. Cite the upstream tool or paper in `source=`.

> [!WARNING]
> A metric name may only be registered once. Registering the same
> `category.name` from two modules raises `DuplicateMetricError` and the
> second module fails to import, silently removing every other metric it
> defines. If you are moving a metric between modules, delete the old
> registration in the same commit.

## Adding a confidence adapter

Add `src/protgauge/adapters/<tool>.py` with a
`load_<tool>_confidence(path) -> ConfidenceRecord` function, export it from
`src/protgauge/adapters/__init__.py`, and add a test with a small fixture file.
Populate `chain_to_residue_indices` whenever the format allows it — the
interface confidence metrics need it.

## Documentation

`wiki/` is published to the GitHub Wiki by `.github/workflows/wiki.yml` on every
push to the default branch. Some pages are generated:

```bash
python tools/build_wiki.py
```

This copies `docs/*.md`, `DESIGN_GUIDE.md` and `CHANGELOG.md` into their wiki
page names and regenerates `Metrics-Reference.md` and `Presets.md` from the live
registry. Edit the source files, not the generated pages. The remaining pages —
`Home`, `Installation`, `Quick-Start`, `CLI-Reference`, `Python-API`,
`Examples`, `RFdiffusion-Workflow`, `Contributing`, `_Sidebar`, `_Footer` — are
maintained by hand in `wiki/`.

If you add a page, link it from `wiki/_Sidebar.md`.

## Commit and pull request conventions

* One logical change per pull request.
* Describe what changed and why; reference the issue number if there is one.
* New metrics must come with tests and a citation.
* CI (`.github/workflows/ci.yml`) runs the test suite and the linters on every
  pull request; it must be green before merge.

## Reporting bugs

Open an issue at
<https://github.com/Gabriel-QIN/ProtGauge/issues> with:

* ProtGauge version (`protgauge --version`), Python version and OS
* The exact command or code that fails
* The full traceback, or the `status` and `error_message` of the metric result
* A minimal input file if the problem is input-specific

## License

Contributions are accepted under the MIT License. Ported algorithms keep their
original licenses — record them in `THIRD_PARTY_NOTICES.md`.
