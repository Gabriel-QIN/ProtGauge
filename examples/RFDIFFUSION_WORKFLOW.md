# RFdiffusion + ProtGauge 工作流

完整的蛋白设计 → 评估 → 优化管道

## 安装

### 1. RFdiffusion

```bash
# 克隆仓库
git clone https://github.com/RosettaCommons/RFdiffusion.git
cd RFdiffusion

# 安装依赖
pip install -e .

# 下载模型权重 (~1.5 GB)
python scripts/download_models.py
```

### 2. 验证安装

```bash
python -c "from rf_diffusion.inference import Diffuser; print('RFdiffusion OK')"
python -c "import torch; print(f'PyTorch: {torch.__version__}'); print(f'CUDA: {torch.cuda.is_available()}')"
```

---

## 工作流 1: 单体蛋白设计

### 步骤 1: 生成设计

```bash
python RFdiffusion/scripts/inference.py \
  --input_pdb structures/template.pdb \
  --output_dir outputs/monomer_designs \
  --num_designs 5 \
  --design_steps 50
```

### 步骤 2: 评估所有设计

```bash
cd ProtGauge
python examples/developability_batch.py ../RFdiffusion/outputs/monomer_designs/ \
  --output monomer_evaluation.csv
```

### 步骤 3: 筛选最佳设计

```bash
python examples/filter_designs.py monomer_evaluation.csv \
  --metric developability.net_charge_ph \
  --min_value -1.0 \
  --max_value 1.0 \
  --top 3
```

---

## 工作流 2: 蛋白-蛋白 Binder 设计

### 步骤 1: 准备靶点

```bash
# 下载靶点结构
wget https://files.rcsb.org/download/1MBN.pdb
mv 1MBN.pdb structures/target.pdb
```

### 步骤 2: 生成 Binder

```bash
python RFdiffusion/scripts/inference.py \
  --mode protein_binder \
  --target_pdb structures/target.pdb \
  --binder_len 50-100 \
  --output_dir outputs/binders \
  --num_designs 10
```

### 步骤 3: 评估 Binder

```bash
cd ProtGauge
for design in ../RFdiffusion/outputs/binders/*.pdb; do
  python examples/comprehensive_design_evaluator.py "$design" \
    --type protein \
    --target ../structures/target.pdb \
    --json >> binder_results.jsonl
done
```

### 步骤 4: 分析结果

```bash
python << 'EOF'
import json
import pandas as pd

results = []
with open('binder_results.jsonl') as f:
    for line in f:
        results.append(json.loads(line))

df = pd.DataFrame([
    {
        'design': r['design_id'],
        'ipTM': r['metrics']['confidence.iptm']['value'],
        'pDockQ': r['metrics']['confidence.pdockq']['value'],
        'BSA': r['metrics']['interface.bsa']['value'],
    }
    for r in results
])

print(df.sort_values('pDockQ', ascending=False))
EOF
```

---

## 工作流 3: 酶活性位点设计

### 步骤 1: 定义活性位点

```bash
# 创建约束文件 (constraints.json)
{
  "active_site_residues": [12, 34, 56, 78],
  "catalytic_mechanism": "serine_protease",
  "cofactor": "NAD"
}
```

### 步骤 2: 生成酶

```bash
python RFdiffusion/scripts/inference.py \
  --mode enzyme \
  --constraints_file constraints.json \
  --scaffold_pdb structures/scaffold.pdb \
  --output_dir outputs/enzymes \
  --num_designs 20
```

### 步骤 3: 评估酶设计

```bash
cd ProtGauge
python examples/comprehensive_design_evaluator.py enzyme_design.pdb \
  --type enzyme \
  --output enzyme_metrics.json
```

---

## 工作流 4: 批量设计优化循环

```python
#!/usr/bin/env python
"""
Iterative design optimization:
1. 生成候选设计
2. 评估所有指标
3. 识别瓶颈
4. 迭代改进
"""

import json
import subprocess
from pathlib import Path
import pandas as pd

def run_generation(iteration: int, n_designs: int = 10):
    """运行 RFdiffusion"""
    output_dir = f"outputs/iteration_{iteration}"
    subprocess.run([
        "python", "RFdiffusion/scripts/inference.py",
        "--output_dir", output_dir,
        "--num_designs", str(n_designs),
    ])
    return output_dir

def run_evaluation(pdb_dir: str) -> pd.DataFrame:
    """用 ProtGauge 评估"""
    results = []
    for pdb_file in Path(pdb_dir).glob("*.pdb"):
        result = subprocess.run([
            "python", "ProtGauge/examples/comprehensive_design_evaluator.py",
            str(pdb_file),
            "--type", "monomer",
            "--json"
        ], capture_output=True, text=True)
        results.append(json.loads(result.stdout))
    return pd.DataFrame(results)

def identify_bottlenecks(df: pd.DataFrame):
    """识别设计的主要缺陷"""
    metrics_summary = {}
    for col in df.columns:
        if col.startswith('metrics.'):
            metric_name = col.split('.')[-1]
            mean_val = df[col].mean()
            std_val = df[col].std()
            metrics_summary[metric_name] = {
                'mean': mean_val,
                'std': std_val,
                'low': mean_val - std_val,
                'high': mean_val + std_val,
            }
    return metrics_summary

# 主循环
for iteration in range(5):
    print(f"\n=== Iteration {iteration + 1} ===")
    
    # 生成
    output_dir = run_generation(iteration, n_designs=10)
    
    # 评估
    df = run_evaluation(output_dir)
    
    # 分析
    bottlenecks = identify_bottlenecks(df)
    
    print(f"Best designs:")
    print(df.nlargest(3, 'confidence.ptm')[['design_id', 'confidence.ptm']])
    
    print(f"\nBottlenecks (avg ± std):")
    for metric, stats in bottlenecks.items():
        print(f"  {metric}: {stats['mean']:.3f} ± {stats['std']:.3f}")
```

---

## 高级: 同时优化多个目标

```bash
# 使用 Pareto 前沿分析
python examples/pareto_analysis.py evaluation_results.csv \
  --objectives "confidence.ptm:max" \
              "developability.net_charge_ph:range(-1,1)" \
              "developability.sasa_nonpolar_fraction:min" \
  --output pareto_designs.csv
```

---

## 输出示例

### 单体蛋白评估

```
设计 ID:            design_001
设计类型:           单体蛋白
序列长度:           234 aa

关键指标:
  • confidence.ptm                               0.89
  • developability.net_charge_ph                 0.34 e
  • developability.sasa_nonpolar_fraction        0.42 fraction
  • developability.disulfide_count               1.0000 count
  • developability.n_glycosylation_site_count    0.0000 count

评估结果: ✅ PASS (所有关键指标正常)
```

### Binder 评估

```
设计 ID:            binder_002
目标:               1MBN (蛋白激酶)
Binder 长度:        78 aa

界面指标:
  • confidence.iptm                              0.75
  • confidence.pdockq                            0.68
  • interface.bsa                                1250 Ų
  • interface.n_contacts                         125

评估结果: ✅ GOOD (中等亲和力，可进行优化)
```

---

## 常见命令

```bash
# 生成 10 个单体设计
python RFdiffusion/scripts/inference.py \
  --num_designs 10 \
  --output_dir designs/

# 生成长度为 50-150 aa 的 binder
python RFdiffusion/scripts/inference.py \
  --mode protein_binder \
  --binder_len 50-150 \
  --target_pdb target.pdb

# 生成 DNA 结合蛋白 (100-200 aa)
python RFdiffusion/scripts/inference.py \
  --mode nucleic_acid_binder \
  --binder_len 100-200 \
  --nucleic_acid DNA

# 评估单个 PDB
python ProtGauge/examples/comprehensive_design_evaluator.py design.pdb --type monomer

# 批量评估 CSV 输出
python ProtGauge/examples/developability_batch.py designs_dir/ --output results.csv
```

---

## 文献与模型权重

- **RFdiffusion**: https://github.com/RosettaCommons/RFdiffusion
- **Model weights**: Automatically downloaded on first use (~1.5 GB)
- **Citation**: Watson et al., Nature 2024

---

## 故障排除

### "CUDA out of memory"
```bash
# 减少批次大小
python RFdiffusion/scripts/inference.py \
  --batch_size 1 \
  --num_designs 5
```

### "No CUDA device found"
```bash
# 使用 CPU (慢但可用)
python RFdiffusion/scripts/inference.py \
  --device cpu \
  --num_designs 1
```

### ProtGauge 指标缺失
某些指标需要额外输入（如配体、金属等），如果结构中不存在会被跳过 — 这是正常的。

---

## 推荐工作流总结

```
RFdiffusion 生成设计
       ↓
ProtGauge 评估 (22个指标)
       ↓
Pareto 前沿筛选
       ↓
Top 3 候选 (用于实验验证)
       ↓
迭代改进 (基于反馈)
```

