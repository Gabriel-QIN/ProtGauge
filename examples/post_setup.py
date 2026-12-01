#!/usr/bin/env python
"""
Post-environment setup: Install RFdiffusion + ProtGauge
Run after: conda activate rfd_protgauge
"""

import subprocess
import sys
from pathlib import Path

def run_cmd(cmd, desc):
    """Run command with description."""
    print(f"\n{'='*70}")
    print(f"{desc}")
    print(f"{'='*70}")
    result = subprocess.run(cmd, shell=True)
    if result.returncode != 0:
        print(f"⚠️  Warning: {desc} returned code {result.returncode}")
    return result.returncode == 0

def main():
    print("""
    ============================================================
    RFdiffusion + ProtGauge Setup (Post-Conda)
    ============================================================
    
    Prerequisites:
    - Conda environment 'rfd_protgauge' created with Python 3.10 + PyTorch
    - Run this script AFTER: conda activate rfd_protgauge
    """)
    
    # 1. Install RFdiffusion
    run_cmd(
        "git clone https://github.com/RosettaCommons/RFdiffusion.git",
        "1. Cloning RFdiffusion"
    )
    
    run_cmd(
        "cd RFdiffusion && pip install -e . && python scripts/download_models.py && cd ..",
        "2. Installing RFdiffusion + downloading models"
    )
    
    # 2. Install ProtGauge
    run_cmd(
        "cd j:\\2026\\ProtGauge && pip install -e .[bio]",
        "3. Installing ProtGauge"
    )
    
    # 3. Verify
    print(f"\n{'='*70}")
    print("Verifying Installation")
    print(f"{'='*70}")
    
    checks = {}
    
    try:
        import torch
        checks['PyTorch'] = f"✓ {torch.__version__}, CUDA: {torch.cuda.is_available()}"
    except:
        checks['PyTorch'] = "✗ Failed"
    
    try:
        from rf_diffusion.inference import Diffuser
        checks['RFdiffusion'] = "✓ Installed"
    except:
        checks['RFdiffusion'] = "✗ Failed"
    
    try:
        from protgauge.core.registry import get_registry
        checks['ProtGauge'] = "✓ Installed"
    except:
        checks['ProtGauge'] = "✗ Failed"
    
    for name, status in checks.items():
        print(f"{status} {name}")
    
    # 4. Run test
    if all("✓" in v for v in checks.values()):
        print(f"\n{'='*70}")
        print("✓ All systems ready! Testing...")
        print(f"{'='*70}\n")
        
        run_cmd(
            "python j:\\2026\\ProtGauge\\examples\\example_developability.py j:\\2026\\ProtGauge\\examples\\test_structures\\test_mixed.pdb",
            "Testing: Evaluate a sample PDB"
        )
        
        print(f"\n{'='*70}")
        print("✓ Setup Complete!")
        print(f"{'='*70}")
        print("\nNext: Run the full pipeline:")
        print("  python j:\\2026\\ProtGauge\\examples\\rfd_full_pipeline.py --designs_per_type 5")
    else:
        print("\n✗ Some components failed. Check above.")

if __name__ == "__main__":
    main()
