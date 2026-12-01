#!/usr/bin/env python
"""
Complete RFdiffusion Design Generation + ProtGauge Evaluation Pipeline

Generates 5 design types using RFdiffusion and evaluates all with ProtGauge metrics:
1. Protein-protein binder
2. Small molecule binder
3. Enzyme (catalytic site)
4. Metal ion binder
5. DNA/RNA binder

Requirements:
  - RFdiffusion installed: git clone + pip install
  - ProtGauge installed: pip install -e .
  - PyTorch working (CPU or GPU)
  - Conda/pip environment

Usage:
  python rfd_full_pipeline.py --designs_per_type 5 --output pipeline_results/
"""

import sys
import json
import subprocess
from pathlib import Path
from typing import Dict, List, Tuple
import tempfile
import shutil
import pandas as pd
from datetime import datetime


class RFDiffusionPipeline:
    """End-to-end design generation and evaluation."""
    
    DESIGN_CONFIGS = {
        "protein_binder": {
            "description": "Protein-protein binder (50-100 aa)",
            "mode": "protein_binder",
            "target_pdb": "structures/target.pdb",  # User must provide
            "binder_len": "50-100",
            "num_designs": 5,
        },
        "small_molecule_binder": {
            "description": "Protein-small molecule binder (100-200 aa)",
            "mode": "small_molecule",
            "binder_len": "100-200",
            "num_designs": 5,
            # Requires ligand definition in constraints
        },
        "enzyme": {
            "description": "Enzyme design (200-300 aa)",
            "mode": "enzyme",
            "constraints_file": "constraints/enzyme_active_site.json",
            "num_designs": 5,
        },
        "metal_ion_binder": {
            "description": "Metal ion binding protein (100-250 aa)",
            "mode": "metal_ion",
            "metal": "ZN",
            "num_designs": 5,
        },
        "nucleic_acid_binder": {
            "description": "DNA/RNA binding protein (150-300 aa)",
            "mode": "nucleic_acid_binder",
            "nucleic_acid": "DNA",
            "binder_len": "150-300",
            "num_designs": 5,
        },
    }
    
    def __init__(self, output_dir: str = "pipeline_results"):
        self.output_dir = Path(output_dir)
        self.output_dir.mkdir(parents=True, exist_ok=True)
        self.designs_dir = self.output_dir / "designs"
        self.designs_dir.mkdir(exist_ok=True)
        self.results = {}
        self.timestamp = datetime.now().isoformat()
    
    def check_requirements(self) -> bool:
        """Verify RFdiffusion and ProtGauge are installed."""
        checks = {
            "PyTorch": self._check_pytorch(),
            "RFdiffusion": self._check_rfdiffusion(),
            "ProtGauge": self._check_protgauge(),
        }
        
        print("Requirements Check:")
        for name, status in checks.items():
            symbol = "✓" if status else "✗"
            print(f"  {symbol} {name}")
        
        return all(checks.values())
    
    def _check_pytorch(self) -> bool:
        try:
            import torch
            print(f"    PyTorch {torch.__version__}, CUDA: {torch.cuda.is_available()}")
            return True
        except Exception as e:
            print(f"    Error: {e}")
            return False
    
    def _check_rfdiffusion(self) -> bool:
        try:
            result = subprocess.run(
                ["python", "-c", "from rf_diffusion.inference import Diffuser"],
                capture_output=True,
                timeout=5
            )
            return result.returncode == 0
        except Exception as e:
            print(f"    Not installed: {e}")
            return False
    
    def _check_protgauge(self) -> bool:
        try:
            from protgauge.core.registry import get_registry
            return True
        except Exception as e:
            print(f"    Error: {e}")
            return False
    
    def generate_designs(self, design_type: str) -> List[Path]:
        """Generate designs for a specific type."""
        config = self.DESIGN_CONFIGS[design_type]
        design_output_dir = self.designs_dir / design_type
        design_output_dir.mkdir(exist_ok=True)
        
        print(f"\n{'='*70}")
        print(f"Generating {config['description']}")
        print(f"{'='*70}")
        
        cmd = [
            "python",
            "RFdiffusion/scripts/inference.py",
            "--output_dir", str(design_output_dir),
            "--num_designs", str(config['num_designs']),
        ]
        
        # Add mode-specific arguments
        if "mode" in config:
            cmd.extend(["--mode", config["mode"]])
        if "binder_len" in config:
            cmd.extend(["--binder_len", config["binder_len"]])
        if "target_pdb" in config and Path(config["target_pdb"]).exists():
            cmd.extend(["--target_pdb", config["target_pdb"]])
        
        try:
            print(f"Running: {' '.join(cmd)}")
            result = subprocess.run(cmd, capture_output=True, text=True, timeout=3600)
            
            if result.returncode == 0:
                pdb_files = list(design_output_dir.glob("*.pdb"))
                print(f"✓ Generated {len(pdb_files)} designs")
                return pdb_files
            else:
                print(f"✗ Error: {result.stderr}")
                return []
        
        except subprocess.TimeoutExpired:
            print("✗ Timeout (likely still generating in background)")
            return list(design_output_dir.glob("*.pdb"))
        except Exception as e:
            print(f"✗ Exception: {e}")
            return []
    
    def evaluate_designs(self, design_type: str, pdb_files: List[Path]) -> pd.DataFrame:
        """Evaluate designs using ProtGauge."""
        print(f"\nEvaluating {len(pdb_files)} {design_type} designs...")
        
        results = []
        for pdb_file in pdb_files:
            try:
                from protgauge.io.pdb import read_pdb
                from protgauge.core.context import EvaluationContext
                from protgauge.core.registry import get_registry
                from Bio.PDB import PPBuilder
                
                # Read structure and extract sequence
                structure = read_pdb(str(pdb_file))
                ppb = PPBuilder()
                chains = list(structure.get_chains())
                if not chains:
                    continue
                
                peptides = ppb.build_peptides(chains[0])
                if not peptides:
                    continue
                
                sequence = str(peptides[0].get_sequence())
                
                # Create context
                ctx = EvaluationContext(
                    sample_id=pdb_file.stem,
                    sequence=sequence,
                    structure=structure
                )
                
                # Evaluate key metrics
                registry = get_registry()
                
                result = {
                    "design": pdb_file.stem,
                    "design_type": design_type,
                    "pdb_file": str(pdb_file),
                    "sequence_length": len(sequence),
                }
                
                # Core developability metrics
                key_metrics = [
                    "developability.net_charge_ph",
                    "developability.hydrophobic_fraction",
                    "developability.sasa_total",
                    "developability.sasa_nonpolar_fraction",
                    "developability.disulfide_count",
                    "developability.cysteine_count",
                    "developability.n_glycosylation_site_count",
                    "sequence.molecular_weight",
                    "sequence.isoelectric_point",
                    "sequence.instability_index",
                ]
                
                for metric_name in key_metrics:
                    try:
                        spec = registry.get_spec(metric_name)
                        fn = registry.get_fn(metric_name)
                        value = fn(ctx)
                        result[metric_name] = float(value) if isinstance(value, (int, float)) else str(value)
                    except:
                        result[metric_name] = None
                
                results.append(result)
                print(f"  ✓ {pdb_file.stem}")
            
            except Exception as e:
                print(f"  ✗ {pdb_file.stem}: {e}")
        
        return pd.DataFrame(results)
    
    def run_full_pipeline(self, design_types: List[str] = None):
        """Run complete pipeline: generate + evaluate."""
        if not self.check_requirements():
            print("\n⚠️  Some requirements missing. Install:")
            print("  pip install torch torchvision torchaudio")
            print("  git clone https://github.com/RosettaCommons/RFdiffusion && cd RFdiffusion && pip install -e .")
            return
        
        if design_types is None:
            design_types = list(self.DESIGN_CONFIGS.keys())
        
        all_results = []
        
        for design_type in design_types:
            print(f"\n{'#'*70}")
            print(f"# {design_type.upper()}")
            print(f"{'#'*70}")
            
            # Generate
            pdb_files = self.generate_designs(design_type)
            
            if not pdb_files:
                print(f"⚠️  No designs generated for {design_type}")
                continue
            
            # Evaluate
            df_results = self.evaluate_designs(design_type, pdb_files)
            all_results.append(df_results)
            
            # Save per-type results
            csv_file = self.output_dir / f"{design_type}_results.csv"
            df_results.to_csv(csv_file, index=False)
            print(f"\n✓ Results saved to {csv_file}")
        
        # Combine all results
        if all_results:
            df_combined = pd.concat(all_results, ignore_index=True)
            combined_file = self.output_dir / "all_designs_evaluation.csv"
            df_combined.to_csv(combined_file, index=False)
            
            # Summary statistics
            print(f"\n{'='*70}")
            print("SUMMARY STATISTICS")
            print(f"{'='*70}\n")
            
            for design_type in df_combined['design_type'].unique():
                df_type = df_combined[df_combined['design_type'] == design_type]
                print(f"{design_type}:")
                print(f"  Count: {len(df_type)}")
                print(f"  Avg charge: {df_type['developability.net_charge_ph'].mean():.2f}")
                print(f"  Avg MW: {df_type['sequence.molecular_weight'].mean():.0f} Da")
                print(f"  Avg instability: {df_type['sequence.instability_index'].mean():.1f}")
                print()
            
            print(f"✓ All results: {combined_file}")
        
        # Save metadata
        metadata = {
            "timestamp": self.timestamp,
            "design_types": design_types,
            "total_designs": len(df_combined) if all_results else 0,
            "output_dir": str(self.output_dir),
        }
        
        with open(self.output_dir / "metadata.json", "w") as f:
            json.dump(metadata, f, indent=2)
        
        return self.output_dir


def main():
    import argparse
    
    parser = argparse.ArgumentParser(description="RFdiffusion + ProtGauge Pipeline")
    parser.add_argument("--designs_per_type", type=int, default=5)
    parser.add_argument("--output", default="pipeline_results")
    parser.add_argument("--types", nargs="+", default=None)
    
    args = parser.parse_args()
    
    pipeline = RFDiffusionPipeline(output_dir=args.output)
    
    # Modify config to use requested number of designs
    for design_type in pipeline.DESIGN_CONFIGS:
        pipeline.DESIGN_CONFIGS[design_type]['num_designs'] = args.designs_per_type
    
    # Run pipeline
    result_dir = pipeline.run_full_pipeline(design_types=args.types)
    
    print(f"\n✓ Pipeline complete. Results in: {result_dir}")


if __name__ == "__main__":
    main()
