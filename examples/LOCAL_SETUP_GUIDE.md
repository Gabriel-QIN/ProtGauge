# Quick Start Guide for Local Installation

## Option 1: Linux / macOS

Run this in your local terminal:

```bash
# 1. Go to your working directory
cd ~/projects  # or wherever you prefer

# 2. Clone ProtGauge (if you haven't already)
git clone https://github.com/[your-org]/ProtGauge.git
cd ProtGauge

# 3. Run the automated setup script
bash examples/setup_complete.sh
```

**Expected time**: 15-30 minutes (depending on your network and GPU download speed)

---

## Option 2: Windows

Run this in PowerShell or Command Prompt:

```cmd
cd %USERPROFILE%\projects
git clone https://github.com/[your-org]/ProtGauge.git
cd ProtGauge
examples\setup_complete.bat
```

---

## Manual Setup (if the automated script fails)

```bash
# 1. Create the environment
conda create -n rfd_protgauge python=3.10 -y
conda activate rfd_protgauge

# 2. PyTorch
conda install -c pytorch -c nvidia pytorch::pytorch torchvision torchaudio pytorch-cuda=12.1 -y

# 3. RFdiffusion
git clone https://github.com/RosettaCommons/RFdiffusion.git
cd RFdiffusion
pip install -e .
python scripts/download_models.py
cd ..

# 4. ProtGauge
cd ProtGauge
pip install -e ".[bio]"
pip install pandas matplotlib scipy
cd ..
```

---

## Verify the Installation

```bash
# Activate the environment
conda activate rfd_protgauge

# Test ProtGauge
python ProtGauge/examples/example_developability.py ProtGauge/examples/test_structures/1qys.pdb

# Test RFdiffusion
python -c "from rf_diffusion.inference import Diffuser; print('OK')"
```

---

## Run the Full Pipeline

```bash
# Generate + evaluate all 5 design types (25 designs)
python ProtGauge/examples/rfd_full_pipeline.py --designs_per_type 5 --output my_results/

# Results are written to the my_results/ directory:
# - protein_binder_results.csv
# - enzyme_results.csv
# - small_molecule_binder_results.csv
# - metal_ion_binder_results.csv
# - nucleic_acid_binder_results.csv
# - all_designs_evaluation.csv (combined)
```

---

## Troubleshooting

### Q: "conda command not found"

**A**: Install Anaconda or Miniconda:
- Anaconda: https://www.anaconda.com/download
- Miniconda (smaller): https://docs.conda.io/projects/miniconda/en/latest/

### Q: CUDA errors

**A**: Use the CPU-only PyTorch build:
```bash
pip install torch torchvision torchaudio
```

Or check your NVIDIA CUDA version:
```bash
nvidia-smi  # shows your CUDA version
```

### Q: RFdiffusion model download fails

**A**: Download them manually:
```bash
cd RFdiffusion
python scripts/download_models.py  # retry, or check your network
```

### Q: "No space left on device"

**A**: The RFdiffusion models need about 1.5 GB, so make sure you have enough free space.

---

## Next Steps

1. **Evaluate a single design**:
   ```bash
   python ProtGauge/examples/comprehensive_design_evaluator.py my_design.pdb --type monomer
   ```

2. **Generate designs of a specific type**:
   ```bash
   python RFdiffusion/scripts/inference.py --mode enzyme --num_designs 10 --output_dir enzyme_designs/
   ```

3. **Batch evaluation**:
   ```bash
   python ProtGauge/examples/developability_batch.py my_designs/ --output results.csv
   ```

---

## Getting Help

- RFdiffusion: https://github.com/RosettaCommons/RFdiffusion/issues
- ProtGauge: the issue tracker of this project
- PyTorch CUDA: https://pytorch.org/get-started/locally/
