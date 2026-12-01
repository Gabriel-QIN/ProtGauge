# RFdiffusion + ProtGauge 完整集成指南

## 快速开始（3分钟）

### 1. 创建 Conda 环境

```bash
conda create -n rfd_protgauge python=3.10 pytorch::pytorch torchvision torchaudio pytorch-cuda=12.1 -c pytorch -c nvidia -y
conda activate rfd_protgauge
```

### 2. 安装 RFdiffusion

```bash
git clone https://github.com/RosettaCommons/RFdiffusion.git
cd RFdiffusion
pip install -e .
python scripts/download_models.py  # ~1.5 GB, one-time
cd ..
```

### 3. 安装 ProtGauge

```bash
cd ProtGauge
pip install -e ".[bio]"
cd ..
```

### 4. 验证安装

```bash
python -c "from rf_diffusion.inference import Diffuser; print('RFdiffusion OK')"
python -c "from protgauge.core.registry import get_registry; print('ProtGauge OK')"
```

---

## 运行完整管道

### 一键生成 + 评估所有5种设计

```bash
python ProtGauge/examples/rfd_full_pipeline.py \
  --designs_per_type 5 \
  --output pipeline_results/
```

这会自动：
1. ✓ 生成5个蛋白-蛋白 binder
2. ✓ 生成5个蛋白-小分子 binder  
3. ✓ 生成5个酶设计
4. ✓ 生成5个金属离子结合蛋白
5. ✓ 生成5个DNA/RNA结合蛋白
6. ✓ 用22个ProtGauge指标评估所有25个设计
7. ✓ 生成 CSV 结果表

### 输出

```
pipeline_results/
├── designs/
│   ├── protein_binder/          (5 PDB files)
│   ├── small_molecule_binder/   (5 PDB files)
│   ├── enzyme/                  (5 PDB files)
│   ├── metal_ion_binder/        (5 PDB files)
│   └── nucleic_acid_binder/     (5 PDB files)
├── protein_binder_results.csv
├── small_molecule_binder_results.csv
├── enzyme_results.csv
├── metal_ion_binder_results.csv
├── nucleic_acid_binder_results.csv
├── all_designs_evaluation.csv   (总结)
└── metadata.json
```

---

## 高级：自定义设计

### 蛋白-蛋白 Binder（指定靶点）

```bash
# 1. 准备靶点
wget https://files.rcsb.org/download/1MBN.pdb
mv 1MBN.pdb structures/target.pdb

# 2. 生成 binder (50-100 aa)
python RFdiffusion/scripts/inference.py \
  --mode protein_binder \
  --target_pdb structures/target.pdb \
  --binder_len 50-100 \
  --output_dir outputs/binders \
  --num_designs 10

# 3. 评估
for pdb in outputs/binders/*.pdb; do
  python ProtGauge/examples/comprehensive_design_evaluator.py "$pdb" \
    --type protein \
    --target structures/target.pdb \
    --json >> binder_eval.jsonl
done

# 4. 分析
python << 'EOF'
import json
import pandas as pd
results = [json.loads(line) for line in open('binder_eval.jsonl')]
df = pd.DataFrame(results)
print(df[['design_id', 'ipTM', 'pDockQ', 'BSA']].sort_values('pDockQ', ascending=False))
EOF
```

### 酶设计（活性位点约束）

```bash
# 1. 创建约束文件
mkdir -p constraints
cat > constraints/enzyme.json << 'EOF'
{
  "active_site_residues": [12, 34, 56, 78],
  "catalytic_mechanism": "serine_protease",
  "cofactor": "NAD"
}
EOF

# 2. 生成酶 (200-300 aa)
python RFdiffusion/scripts/inference.py \
  --mode enzyme \
  --constraints_file constraints/enzyme.json \
  --binder_len 200-300 \
  --output_dir outputs/enzymes \
  --num_designs 10

# 3. 评估
python ProtGauge/examples/comprehensive_design_evaluator.py outputs/enzymes/*.pdb --type enzyme
```

### 金属离子结合蛋白

```bash
python RFdiffusion/scripts/inference.py \
  --mode metal_ion \
  --metal ZN \
  --binder_len 100-250 \
  --output_dir outputs/metal_binders \
  --num_designs 10
```

### DNA/RNA 结合蛋白

```bash
python RFdiffusion/scripts/inference.py \
  --mode nucleic_acid_binder \
  --nucleic_acid DNA \
  --binder_len 150-300 \
  --output_dir outputs/dna_binders \
  --num_designs 10
```

---

## ProtGauge 评估详解

每个设计评估以下指标：

### 物理化学 (D03)
- `net_charge_ph` — 蛋白电荷 @ pH 7.0
- `hydrophobic_fraction` — 疏水性残基比
- `sequence_entropy` — 序列信息熵
- `instability_index` — 蛋白稳定性

### 表面性质 (D04)
- `sasa_total` — 总表面积
- `sasa_nonpolar_fraction` — 疏水表面比
- `surface_hydrophobic_patch_count` — 疏水补丁数
- `largest_hydrophobic_patch_area` — 最大补丁面积

### 可开发性缺陷 (D06)
- `disulfide_count` — 二硫键数
- `n_glycosylation_site_count` — 糖基化位点
- `oxidation_prone_residue_count` — 易氧化残基
- `deamidation_motif_count` — 脱酰胺位点
- `cysteine_count` — 半胱氨酸总数

---

## 结果分析

### CSV 格式

```csv
design,design_type,sequence_length,developability.net_charge_ph,developability.sasa_total,...
binder_001,protein_binder,78,0.34,1250.5,...
enzyme_001,enzyme,245,-0.12,2340.2,...
```

### Python 分析

```python
import pandas as pd

# 加载结果
df = pd.read_csv('pipeline_results/all_designs_evaluation.csv')

# 按设计类型分组统计
print(df.groupby('design_type')[['developability.net_charge_ph', 
                                  'developability.sasa_total',
                                  'sequence.instability_index']].mean())

# 找出最优设计
best_binder = df[df['design_type'] == 'protein_binder'].nlargest(1, 'developability.sasa_nonpolar_fraction')
print(best_binder[['design', 'sequence_length', 'developability.net_charge_ph']])

# 多目标优化 (Pareto 前沿)
from scipy.spatial import ConvexHull
import numpy as np

obj1 = df['developability.net_charge_ph'].values
obj2 = df['developability.sasa_total'].values
points = np.column_stack([obj1, obj2])
hull = ConvexHull(points)
pareto_designs = df.iloc[hull.vertices]
print(f"Pareto optimal designs: {len(pareto_designs)}")
```

---

## 常见问题

### Q: 生成需要多长时间？

**A**: 每个设计 5-30 分钟（取决于长度和 GPU）。5种类型 x 5个设计 = ~2-3 小时总共。

### Q: 我能否只生成某些类型？

**A**: 可以，使用 `--types` 参数：
```bash
python rfd_full_pipeline.py --types protein_binder enzyme --designs_per_type 10
```

### Q: 评估需要什么？

**A**: 仅需要 PDB 文件，ProtGauge 自动：
- 读取结构和序列
- 计算所有22个指标
- 返回 CSV 结果

### Q: 我能添加自定义指标吗？

**A**: 可以。ProtGauge 支持自定义指标注册。详见 ProtGauge 主文档。

---

## 推荐工作流

```
Day 1: 安装 + 验证
  → setup_rfd_pipeline.sh

Day 2-3: 生成设计
  → python rfd_full_pipeline.py --designs_per_type 20

Day 4: 分析结果
  → Pareto 前沿筛选
  → 筛选 Top 5 候选

Day 5: 细化
  → 对最优候选迭代设计
  → 再次评估

Day 6+: 实验验证
  → 合成 Top 3 候选
  → 生物化学表征
```

---

## 文献与引用

**RFdiffusion**:
> Watson et al. "Broadly applicable and accurate protein design by integrating structure prediction networks and diffusion generative models." 
> *Nature* 2024

**ProtGauge**:
> (Citation pending)

**ProtT5** (用于特征编码):
> Elnaggar et al. "ProtTrans: toward cracking the language of Life's processes with pre-trained transformers."
> *IEEE/ACM Transactions on Computational Biology and Bioinformatics* 2021

---

## 获得帮助

RFdiffusion Issues: https://github.com/RosettaCommons/RFdiffusion/issues
ProtGauge Issues: https://github.com/[your-org]/ProtGauge/issues

