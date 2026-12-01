#!/bin/bash
# Complete RFdiffusion + ProtGauge Setup Script

set -e

echo "================================"
echo "RFdiffusion + ProtGauge Setup"
echo "================================"

# 1. Create environment
echo -e "\n[1/5] Creating conda environment..."
conda create -n rfd_protgauge python=3.10 pytorch::pytorch torchvision torchaudio pytorch-cuda=12.1 -c pytorch -c nvidia -y

echo -e "\n[2/5] Activating environment..."
source activate rfd_protgauge

# 2. Clone and install RFdiffusion
echo -e "\n[3/5] Installing RFdiffusion..."
if [ ! -d "RFdiffusion" ]; then
    git clone https://github.com/RosettaCommons/RFdiffusion.git
fi
cd RFdiffusion
pip install -e .
python scripts/download_models.py
cd ..

# 3. Install ProtGauge
echo -e "\n[4/5] Installing ProtGauge..."
if [ ! -d "ProtGauge" ]; then
    echo "ProtGauge directory not found. Please clone it first:"
    echo "  git clone <protgauge-repo>"
    exit 1
fi
cd ProtGauge
pip install -e ".[bio]"
cd ..

# 4. Verify installations
echo -e "\n[5/5] Verifying installations..."
python -c "from rf_diffusion.inference import Diffuser; print('✓ RFdiffusion OK')"
python -c "from protgauge.core.registry import get_registry; print('✓ ProtGauge OK')"
python -c "import torch; print(f'✓ PyTorch {torch.__version__}, CUDA: {torch.cuda.is_available()}')"

echo -e "\n================================"
echo "Setup Complete!"
echo "================================"
echo ""
echo "Run the pipeline:"
echo "  python ProtGauge/examples/rfd_full_pipeline.py --designs_per_type 5"
echo ""
echo "Or individual commands:"
echo "  # Protein binder"
echo "  python RFdiffusion/scripts/inference.py --mode protein_binder --target_pdb target.pdb --num_designs 5"
echo ""
echo "  # Enzyme design"
echo "  python RFdiffusion/scripts/inference.py --mode enzyme --num_designs 5"
echo ""
echo "  # Evaluate with ProtGauge"
echo "  python ProtGauge/examples/comprehensive_design_evaluator.py design.pdb --type enzyme"
