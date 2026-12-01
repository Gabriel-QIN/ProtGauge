# Quick Start Guide for Local Installation

## Option 1: Linux / macOS

在你的本地终端运行:

```bash
# 1. 进入工作目录
cd ~/projects  # 或任何你想的位置

# 2. 克隆 ProtGauge (如果还没有)
git clone https://github.com/[your-org]/ProtGauge.git
cd ProtGauge

# 3. 运行自动安装脚本
bash examples/setup_complete.sh
```

**预计时间**: 15-30 分钟 (取决于网络和 GPU 下载速度)

---

## Option 2: Windows

在 PowerShell 或 Command Prompt 运行:

```cmd
cd %USERPROFILE%\projects
git clone https://github.com/[your-org]/ProtGauge.git
cd ProtGauge
examples\setup_complete.bat
```

---

## Manual Setup (如果自动脚本失败)

```bash
# 1. 创建环境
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

## 验证安装

```bash
# 激活环境
conda activate rfd_protgauge

# 测试 ProtGauge
python ProtGauge/examples/example_developability.py ProtGauge/examples/test_structures/test_mixed.pdb

# 测试 RFdiffusion
python -c "from rf_diffusion.inference import Diffuser; print('OK')"
```

---

## 运行完整管道

```bash
# 生成 + 评估所有5种设计类型 (25个设计)
python ProtGauge/examples/rfd_full_pipeline.py --designs_per_type 5 --output my_results/

# 结果会保存在 my_results/ 目录:
# - protein_binder_results.csv
# - enzyme_results.csv
# - small_molecule_binder_results.csv
# - metal_ion_binder_results.csv
# - nucleic_acid_binder_results.csv
# - all_designs_evaluation.csv (汇总)
```

---

## 常见问题

### Q: "conda command not found"

**A**: 安装 Anaconda 或 Miniconda:
- Anaconda: https://www.anaconda.com/download
- Miniconda (更小): https://docs.conda.io/projects/miniconda/en/latest/

### Q: CUDA 错误

**A**: 使用 CPU-only PyTorch:
```bash
pip install torch torchvision torchaudio
```

或检查 NVIDIA CUDA 版本:
```bash
nvidia-smi  # 查看你的 CUDA 版本
```

### Q: RFdiffusion 模型下载失败

**A**: 手动下载:
```bash
cd RFdiffusion
python scripts/download_models.py  # 重试或检查网络
```

### Q: "No space left on device"

**A**: RFdiffusion 模型需要 ~1.5 GB，确保有足够空间

---

## 下一步

1. **测试单个设计评估**:
   ```bash
   python ProtGauge/examples/comprehensive_design_evaluator.py my_design.pdb --type monomer
   ```

2. **生成特定类型设计**:
   ```bash
   python RFdiffusion/scripts/inference.py --mode enzyme --num_designs 10 --output_dir enzyme_designs/
   ```

3. **批量评估**:
   ```bash
   python ProtGauge/examples/developability_batch.py my_designs/ --output results.csv
   ```

---

## 获取帮助

- RFdiffusion: https://github.com/RosettaCommons/RFdiffusion/issues
- ProtGauge: 本项目 issues
- PyTorch CUDA: https://pytorch.org/get-started/locally/

