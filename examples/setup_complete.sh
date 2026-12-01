#!/bin/bash
# Complete setup for RFdiffusion + ProtGauge on your local machine
# Run this in your terminal: bash setup_complete.sh

set -e

echo "================================"
echo "Setting up RFdiffusion + ProtGauge"
echo "================================"

# 1. Create Conda environment
echo -e "\n[Step 1] Creating Conda environment 'rfd_protgauge'..."
conda create -n rfd_protgauge python=3.10 -y

# 2. Activate environment
echo -e "\n[Step 2] Activating environment..."
eval "$(conda shell.bash hook)"
conda activate rfd_protgauge

# 3. Install PyTorch with CUDA 12.1
echo -e "\n[Step 3] Installing PyTorch (CUDA 12.1)..."
conda install -c pytorch -c nvidia pytorch::pytorch torchvision torchaudio pytorch-cuda=12.1 -y

# Alternative for CPU only (if no CUDA):
# pip install torch torchvision torchaudio

# 4. Clone RFdiffusion
echo -e "\n[Step 4] Cloning RFdiffusion..."
if [ ! -d "RFdiffusion" ]; then
    git clone https://github.com/RosettaCommons/RFdiffusion.git
else
    echo "RFdiffusion already exists, skipping clone"
fi

# 5. Install RFdiffusion
echo -e "\n[Step 5] Installing RFdiffusion..."
cd RFdiffusion
pip install -e .
echo "Downloading RFdiffusion models (~1.5 GB)..."
python scripts/download_models.py
cd ..

# 6. Clone ProtGauge (if not already present)
echo -e "\n[Step 6] Setting up ProtGauge..."
if [ ! -d "ProtGauge" ]; then
    echo "ProtGauge not found. Please clone it:"
    echo "  git clone https://github.com/[your-org]/ProtGauge.git"
    exit 1
fi

cd ProtGauge
pip install -e ".[bio]"
cd ..

# 7. Install additional dependencies
echo -e "\n[Step 7] Installing additional dependencies..."
pip install pandas matplotlib scipy

# 8. Verify installations
echo -e "\n[Step 8] Verifying installations..."
python << 'EOF'
import sys
checks = {
    'PyTorch': False,
    'RFdiffusion': False,
    'ProtGauge': False,
    'CUDA Available': False,
}

try:
    import torch
    checks['PyTorch'] = True
    checks['CUDA Available'] = torch.cuda.is_available()
except:
    pass

try:
    from rf_diffusion.inference import Diffuser
    checks['RFdiffusion'] = True
except:
    pass

try:
    from protgauge.core.registry import get_registry
    checks['ProtGauge'] = True
except:
    pass

print("\n================================")
print("Verification Results:")
print("================================")
for name, status in checks.items():
    symbol = "✓" if status else "✗"
    print(f"{symbol} {name}")

if all(checks.values()):
    print("\n✓ All systems ready!")
    print("\nNext steps:")
    print("  1. Test: python ProtGauge/examples/example_developability.py ProtGauge/examples/test_structures/test_mixed.pdb")
    print("  2. Full pipeline: python ProtGauge/examples/rfd_full_pipeline.py --designs_per_type 5")
else:
    print("\n✗ Some components not installed. Check above.")
    sys.exit(1)
EOF

echo -e "\n================================"
echo "Setup Complete!"
echo "================================"
echo ""
echo "To activate the environment in the future:"
echo "  conda activate rfd_protgauge"
echo ""
echo "Directory structure:"
echo "  RFdiffusion/              - Protein design generation"
echo "  ProtGauge/                - Protein evaluation metrics"
echo "  ProtGauge/examples/       - Ready-to-use scripts"
echo ""
