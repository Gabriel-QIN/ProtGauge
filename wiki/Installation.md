# Installation

## Requirements

* Python **3.9 or newer**
* Linux, macOS or Windows
* Roughly 2 GB of disk space once the scientific dependency stack is installed

## Install from PyPI

```bash
pip install protgauge
```

This pulls in every required dependency: NumPy, pandas, SciPy, Biopython,
RDKit, gemmi, ProLIF, MDAnalysis, PoseBusters and Click.

Verify the installation:

```bash
protgauge --version
protgauge metrics list | head -n 20
```

```python
import protgauge

protgauge.load_metrics()
print(len(protgauge.get_registry().list()), "metrics registered")
```

## Install in a clean environment (recommended)

The dependency stack is heavy and pins several compiled packages, so an
isolated environment avoids clashes with an existing scientific Python setup.

### conda / mamba

```bash
conda create -n protgauge python=3.11 -y
conda activate protgauge
pip install protgauge
```

### venv

```bash
python -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate
pip install protgauge
```

## Install from source

```bash
git clone https://github.com/Gabriel-QIN/ProtGauge.git
cd ProtGauge
pip install -e ".[dev]"
pytest -q
```

The `dev` extra adds pytest, pytest-cov, black and ruff.

## Optional external tools

A handful of metrics shell out to external binaries. ProtGauge works without
them — the affected metrics simply return a `missing_dependency` result
instead of a value.

| Tool | Enables | Install |
|---|---|---|
| **DSSP** (`mkdssp`) | Secondary-structure assignment and derived metrics | `conda install -c salilab dssp` or `apt install dssp` |
| **FreeSASA** | Faster, more accurate SASA than the built-in fallback | `pip install freesasa` |
| **MolProbity** | Clashscore and rotamer outlier analysis | [MolProbity](https://github.com/rlabduke/MolProbity) |
| **TM-align** | Reference TM-score implementation | [TM-align](https://zhanggroup.org/TM-align/) |
| **Foldseek** | Structural novelty search against the PDB | `conda install -c bioconda foldseek` |

Check what is visible to ProtGauge:

```bash
protgauge metrics list --category structure
```

Metrics whose backends are missing still appear in the registry; they report
their missing dependency at evaluation time rather than at import time.

## Troubleshooting

**`RDKit` fails to install on Windows.** Install it from conda-forge first,
then install ProtGauge: `conda install -c conda-forge rdkit` followed by
`pip install protgauge`.

**A metric returns `missing_dependency`.** The metric needs an optional
external tool from the table above. Install it, or exclude the metric from
your selection.

**A metric returns `missing_input`.** The `EvaluationContext` lacks a field the
metric declares in `requires` — for example asking for `confidence.iptm`
without supplying a confidence file. The `requires` column in the
[Metrics Reference](Metrics-Reference) lists what each metric needs.

More answers: [FAQ](FAQ).
