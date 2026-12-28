# Installation

## Requirements

* Python **3.9 or newer**
* Linux, macOS or Windows

## Install from PyPI

```bash
# Lightweight core (NumPy, pandas, SciPy, Biopython, Click)
pip install protgauge

# With small-molecule ligand backends (RDKit, ProLIF, MDAnalysis, PoseBusters)
pip install "protgauge[ligand]"

# With mmCIF parser (gemmi)
pip install "protgauge[mmcif]"

# Full installation (all backends)
pip install "protgauge[all]"
```

Verify the installation:

```bash
protgauge --version
protgauge metrics list
```

```python
import protgauge

protgauge.load_metrics()
print(len(protgauge.get_registry().list()), "metrics registered")
```

## Install in a clean environment (recommended)

### conda / mamba

```bash
conda create -n protgauge python=3.11 -y
conda activate protgauge
pip install "protgauge[all]"
```

### venv

```bash
python -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate
pip install "protgauge[all]"
```

## Install from source

```bash
git clone https://github.com/Gabriel-QIN/ProtGauge.git
cd ProtGauge
pip install -e ".[dev]"
pytest -q
```

The `dev` extra installs all optional scientific backends plus `pytest`,
`pytest-cov`, `black`, and `ruff`.

## Optional external tools

Most metrics (including SASA, secondary structure, clashscore, Ramachandran,
DockQ, iterative TM-score, and shape complementarity) run out of the box with
no external binaries. Only database-backed novelty searches need an external tool:

| Tool | Enables | Install |
|---|---|---|
| **MMseqs2** | `novelty.max_identity_to_pdb`, `novelty.is_novel` | `conda install -c bioconda mmseqs2` |

When an optional backend or binary is absent, the affected metric returns a
`dependency_error` result instead of crashing the batch.
