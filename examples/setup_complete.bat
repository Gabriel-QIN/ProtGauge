# Windows Batch Setup for RFdiffusion + ProtGauge
# Run this in Command Prompt or PowerShell: setup_complete.bat

@echo off
setlocal enabledelayedexpansion

echo ================================
echo Setting up RFdiffusion + ProtGauge
echo ================================

REM 1. Create Conda environment
echo.
echo [Step 1] Creating Conda environment 'rfd_protgauge'...
call conda create -n rfd_protgauge python=3.10 -y

REM 2. Activate environment
echo [Step 2] Activating environment...
call conda activate rfd_protgauge

REM 3. Install PyTorch with CUDA 12.1
echo [Step 3] Installing PyTorch ^(CUDA 12.1^)...
call conda install -c pytorch -c nvidia pytorch::pytorch torchvision torchaudio pytorch-cuda=12.1 -y

REM 4. Clone RFdiffusion
echo [Step 4] Cloning RFdiffusion...
if not exist RFdiffusion (
    call git clone https://github.com/RosettaCommons/RFdiffusion.git
) else (
    echo RFdiffusion already exists, skipping clone
)

REM 5. Install RFdiffusion
echo [Step 5] Installing RFdiffusion...
cd RFdiffusion
call pip install -e .
echo Downloading RFdiffusion models (~1.5 GB^)...
call python scripts/download_models.py
cd ..

REM 6. Setup ProtGauge
echo [Step 6] Setting up ProtGauge...
cd ProtGauge
call pip install -e ".[bio]"
cd ..

REM 7. Install additional dependencies
echo [Step 7] Installing additional dependencies...
call pip install pandas matplotlib scipy

REM 8. Verify installations
echo [Step 8] Verifying installations...
python << PYEOF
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
    print("  1. Test: python ProtGauge\\examples\\example_developability.py ProtGauge\\examples\\test_structures\\test_mixed.pdb")
    print("  2. Full pipeline: python ProtGauge\\examples\\rfd_full_pipeline.py --designs_per_type 5")
else:
    print("\n✗ Some components not installed. Check above.")
    sys.exit(1)
PYEOF

echo.
echo ================================
echo Setup Complete!
echo ================================
echo.
echo To activate the environment in the future:
echo   conda activate rfd_protgauge
echo.
echo Directory structure:
echo   RFdiffusion\              - Protein design generation
echo   ProtGauge\                - Protein evaluation metrics
echo   ProtGauge\examples\       - Ready-to-use scripts
echo.

pause
