# ProtGauge 常见问题解答 (FAQ)

## 目录

1. [一般问题](#1-一般问题-general-questions)
2. [指标选择](#2-指标选择-metric-selection)
3. [性能与优化](#3-性能与优化-performance--optimization)
4. [API 使用](#4-api-使用-api-usage)
5. [故障排除](#5-故障排除-troubleshooting)
6. [贡献与扩展](#6-贡献与扩展-contributing--extending)
7. [更多资源](#7-更多资源)

---

## 1. 一般问题 (General Questions)

### Q: ProtGauge 是什么?

**A:** ProtGauge 是一个全面的蛋白质设计评估框架，提供 174+ 个指标来评估蛋白质、核酸和复杂物的设计质量。它集成了置信度预测、几何分析、界面设计等多维度的评估方法，帮助研究者快速验证和优化计算设计的结果。

### Q: ProtGauge 支持哪些设计类型?

**A:**
- **蛋白质 Binder 设计** - 与任何靶点或抗体结合
- **核酸-蛋白复合物** - DNA/RNA 相互作用设计
- **催化蛋白优化** - 酶活性位点设计与优化
- **小分子对接/亲和性** - 配体结合评估
- **金属协因子结合** - 含金属蛋白设计
- **多链复杂物设计** - 多聚体与大型复合体

### Q: 我需要安装什么?

**A:**
```bash
# 核心依赖
pip install protgauge

# 或从源码安装
git clone https://github.com/proteusdesign/protgauge.git
cd protgauge
pip install -e .

# 可选依赖（用于特定指标）
pip install protgauge[rosetta]      # Rosetta 集成
pip install protgauge[deeplearning] # 深度学习模型
pip install protgauge[visualization] # 可视化工具
```

### Q: ProtGauge 的指标与其他工具有什么不同?

**A:**
| 功能 | ProtGauge | Rosetta | PyMOL | FoldX |
|-----|----------|--------|-------|-------|
| 指标数量 | 174+ | ~20 | ~15 | ~10 |
| 置信度集成 | ✓ 完整支持 | ✗ 有限 | ✗ 无 | ✗ 无 |
| 界面分析 | ✓ 深入 | ✓ 基础 | ✓ 基础 | ✗ 无 |
| 高通量评估 | ✓ 优化 | ✗ 慢 | ✗ 慢 | ✓ 一般 |
| 可扩展性 | ✓ 插件系统 | ~ 有限 | ✗ 无 | ✗ 无 |
| 易用性 | ✓ Python API | ~ 复杂 | ✓ 简单 | ✓ 简单 |

### Q: 我可以贡献新指标吗?

**A:** 完全可以！ProtGauge 有开放的贡献流程。请查阅 [CONTRIBUTING.md](CONTRIBUTING.md) 了解详细信息。简要流程：

1. Fork 仓库并创建新分支
2. 在 `src/protgauge/metrics/{category}/` 下实现指标
3. 添加单元测试和文档
4. 提交 Pull Request 并通过代码审查

---

## 2. 指标选择 (Metric Selection)

### Q: 我应该使用哪些指标来评估我的 Binder 设计?

**A:** 推荐使用预设组合，快速且全面：

```python
from protgauge import ProteinEvaluator, EvaluationContext, PRESET_BINDER_DESIGN

evaluator = ProteinEvaluator()
results = evaluator.evaluate_preset(ctx, "binder_design")
```

或手动选择关键指标：
```python
metrics = [
    # 置信度
    "confidence.interface_plddt",
    "confidence.pdockq2",
    "confidence.ipae",
    
    # 界面质量
    "interface.hbond_count",
    "interface.fnat",
    "interface.contact_count",
    
    # 结构质量
    "structure.clashscore",
    "structure.ramachandran_outlier_fraction",
    
    # 可开发性
    "developability.sap",
    "developability.gravy",
]
results = evaluator.evaluate(ctx, metrics)
```

### Q: 什么是 ipLDDT? 为什么它比 pLDDT 重要?

**A:** **ipLDDT** (Interface pLDDT) 是针对结构界面区域的预测本地距离差异度量，范围为 0-100。它专门衡量预测的复合物界面接触残基的置信度，对于 Binder 设计尤其重要。

- **pLDDT**: 整体结构置信度
- **ipLDDT**: 仅界面置信度（通常更严格）

对于高质量 Binder，ipLDDT ≥ 0.7 比全局 pLDDT ≥ 0.7 更具预测性。

### Q: confidence.ipsae 和 confidence.ipsae2 有什么区别?

**A:**
- **ipsae** (已弃用): 简化实现，基于 Cα 距离矩阵
- **ipsae2** (推荐): Dunbrack 官方实现，基于完整 PAE 矩阵，准确性更高

```python
# 推荐使用 ipsae2
results = evaluator.evaluate(ctx, ["confidence.ipsae2"])

# 避免使用已弃用的 ipsae
# results = evaluator.evaluate(ctx, ["confidence.ipsae"])  # ⚠️
```

### Q: 我应该用什么阈值来判断设计好坏?

**A:** 参考 [BEST_PRACTICES.md](BEST_PRACTICES.md) 中的"高质量设计基准"。快速参考：

```
优秀设计:
  - interface_plddt ≥ 0.70
  - pdockq2 ≥ 0.60
  - fnat ≥ 0.50
  - clashscore ≤ 5.0

良好设计:
  - interface_plddt ≥ 0.60
  - pdockq2 ≥ 0.50
  - fnat ≥ 0.40
  - clashscore ≤ 10.0

需要改进:
  - interface_plddt < 0.50
  - pdockq2 < 0.40
  - 任何冲突评分 > 20.0
```

### Q: "lower_better" 和 "higher_better" 是什么意思?

**A:**
- **higher_better**: 值越大越好（如 pLDDT, fnat, hbond_count）
- **lower_better**: 值越小越好（如 RMSD, clashscore, free_energy）

```python
spec = registry.get_spec("confidence.interface_plddt")
print(spec.direction)  # Direction.HIGHER_BETTER

spec = registry.get_spec("structure.clashscore")
print(spec.direction)  # Direction.LOWER_BETTER
```

完整指标方向列表见 [metrics.md](metrics.md)。

### Q: 某些指标需要参考结构。如果我没有参考怎么办?

**A:** 许多指标支持缺失数据处理。查询指标需求：

```python
spec = registry.get_spec("interface.fnat")
print(spec.requires)  # {'reference_structure'}

# 检查指标是否需要参考
if 'reference_structure' in spec.requires:
    # 需要参考结构
    ctx_with_ref = EvaluationContext(
        structure=my_structure,
        binder_chains=['A'],
        target_chains=['B'],
        reference_structure=ref_structure,
    )
    results = evaluator.evaluate(ctx_with_ref, ["interface.fnat"])
```

**不需要参考的推荐指标:**
- 置信度指标（ipLDDT, PAE, pAE）
- 几何指标（hbond_count, contact_count）
- 结构质量（clashscore, ramachandran）
- 可开发性指标（SAP, GRAVY）

---

## 3. 性能与优化 (Performance & Optimization)

### Q: 评估 1000 个设计需要多长时间?

**A:** 时间估算（v1.2.0 优化版本，单个 CPU 线程）：

```
单个结构评估（58 个指标）:
  - 小型蛋白质（< 2000 原子）: ~150-200ms
  - 中型复合体（2000-5000 原子）: ~300-500ms
  - 大型复合体（> 5000 原子）: ~1-2s

1000 个结构（串行）:
  - 中等大小: 约 5-10 分钟

性能优化后:
  - 启用 SASA 缓存: 节省 30-40%
  - 使用预设而非全部指标: 节省 50-70%
  - 多进程并行（8 核）: 7-8 倍加速
```

### Q: 我可以并行评估多个结构吗?

**A:** 完全可以，示例：

```python
from multiprocessing import Pool
from protgauge import ProteinEvaluator

def evaluate_structure(structure_path):
    evaluator = ProteinEvaluator()
    ctx = EvaluationContext.from_pdb_file(structure_path)
    return evaluator.evaluate_preset(ctx, "binder_design")

if __name__ == "__main__":
    structure_files = ["design_1.pdb", "design_2.pdb", ...]
    with Pool(8) as pool:
        results = pool.map(evaluate_structure, structure_files)
    print(f"Evaluated {len(results)} structures")
```

**注意:** 缓存不跨进程共享。考虑使用进程内缓存共享库。

### Q: SASA 缓存如何工作?

**A:** SASA（溶剂可及表面积）是计算成本最高的操作之一。ProtGauge 自动缓存结果：

```python
ctx = EvaluationContext(
    structure=structure,
    binder_chains=['A'],
    target_chains=['B'],
    cache_sasa=True,  # 启用 SASA 缓存（默认开启）
)

# 首次评估计算 SASA（成本高）
results1 = evaluator.evaluate(ctx, ["interface.sasa_binder"])  # ~200ms

# 后续评估复用缓存（成本低）
results2 = evaluator.evaluate(ctx, ["interface.sasa_target"])  # ~20ms

# 缓存节省 90% 时间！
```

### Q: 我应该一次评估所有 174 个指标吗?

**A:** **不推荐**。最佳实践：

```python
# ✓ 推荐：使用预设
results = evaluator.evaluate_preset(ctx, "binder_design")  # ~200ms

# ✓ 推荐：手选 20-30 个相关指标
key_metrics = ["confidence.interface_plddt", "interface.hbond_count"]
results = evaluator.evaluate(ctx, key_metrics)  # ~100ms

# ✗ 不推荐：一次性评估所有 174 个
all_metrics = registry.list_all_metrics()
results = evaluator.evaluate(ctx, all_metrics)  # ~15-20s （太慢）
```

### Q: 有什么方法可以加快评估?

**A:** 优化建议（从快到慢）：

```python
# 1. 使用预设（最快）
results = evaluator.evaluate_preset(ctx, "binder_design")

# 2. 利用 SASA 缓存
ctx = EvaluationContext(..., cache_sasa=True)

# 3. 利用几何向量化
evaluator.enable_vectorization(True)

# 4. 多进程并行处理
with Pool(8) as pool:
    results = pool.map(evaluate, structures)

# 5. 大批量使用流式处理
results_stream = evaluator.evaluate_stream(large_structure_list)
for result in results_stream:
    process_incrementally(result)
```

**性能收益对比：**
- 预设 vs 全部指标：10-50 倍
- 启用缓存：1.3-2 倍
- 多进程（8 核）：6-7 倍

---

## 4. API 使用 (API Usage)

### Q: 如何快速开始?

**A:**

```python
from protgauge import ProteinEvaluator, EvaluationContext

# 1. 加载结构
ctx = EvaluationContext.from_pdb_file("my_design.pdb")
ctx.binder_chains = ['A']
ctx.target_chains = ['B']

# 2. 创建评估器
evaluator = ProteinEvaluator()

# 3. 评估
results = evaluator.evaluate_preset(ctx, "binder_design")

# 4. 查看结果
for metric_name, value in results.items():
    print(f"{metric_name}: {value}")
```

### Q: EvaluationContext 需要什么输入?

**A:**
```python
from Bio.PDB import PDBParser
from protgauge import EvaluationContext, ConfidenceRecord

# 最小必需
parser = PDBParser()
structure = parser.get_structure("protein", "design.pdb")
ctx = EvaluationContext(
    structure=structure,
    binder_chains=['A'],
    target_chains=['B'],
)

# 完整输入
ctx = EvaluationContext(
    structure=structure,
    binder_chains=['A'],
    target_chains=['B'],
    confidence=ConfidenceRecord(
        plddt_values=plddt,  # 每原子置信度
        pae_matrix=pae,      # Predicted Aligned Error
        ipae_values=ipae,    # 界面 PAE
    ),
    reference_structure=ref_structure,  # 参考结构（用于 RMSD 等）
    ligand_coordinates={'metal': coords},  # 配体坐标
    motif_indices=[10, 20, 30],  # 重要残基
    cache_sasa=True,  # 启用缓存
)
```

### Q: 如何使用预设指标组合?

**A:**
```python
from protgauge import PRESET_BINDER_DESIGN, PRESET_CATALYSIS

# 查看所有可用预设
presets = ["binder_design", "catalysis", "nucleic_acid", 
           "structure_quality", "comprehensive"]

# 使用预设
results = evaluator.evaluate_preset(ctx, "binder_design")

# 检查预设包含的指标
preset_metrics = evaluator.get_preset_metrics("binder_design")
print(f"预设包含 {len(preset_metrics)} 个指标")
```

### Q: 如何手动选择指标?

**A:**
```python
# 方法 1：指定指标名称
metrics = ["confidence.interface_plddt", "interface.hbond_count"]
results = evaluator.evaluate(ctx, metrics)

# 方法 2：按类别选择
all_metrics = registry.list_metrics_by_category("interface")
confidence_metrics = registry.list_metrics_by_category("confidence")

# 方法 3：按标签过滤
fast_metrics = registry.list_metrics_by_tag("fast")
high_impact = registry.list_metrics_by_tag("high_impact")
```

### Q: 我如何知道某个指标需要哪些输入?

**A:**
```python
spec = registry.get_spec("confidence.interface_plddt")

print(f"指标: {spec.name}")
print(f"描述: {spec.description}")
print(f"需要的输入: {spec.requires}")     # {'confidence'}
print(f"方向: {spec.direction}")         # Direction.HIGHER_BETTER
print(f"值范围: {spec.value_range}")     # (0, 1)
print(f"计算时间: {spec.computation_time}")  # ~50ms

# 检查是否可用
if spec.is_available:
    results = evaluator.evaluate(ctx, [spec.name])
```

### Q: 如何扩展 ProtGauge 添加自定义指标?

**A:**
```python
# src/protgauge/metrics/custom/my_metric.py
from protgauge.core import register_metric, MetricSpec, Direction

@register_metric(
    name="custom.my_metric",
    category="custom",
    description="我的自定义指标",
    requires={'structure'},  # 所需输入
    direction=Direction.HIGHER_BETTER,
)
class MyCustomMetric:
    def compute(self, context):
        """计算自定义指标"""
        structure = context.structure
        # 实现你的指标计算逻辑
        value = compute_my_metric(structure)
        return value

# 现在可以使用自定义指标
results = evaluator.evaluate(ctx, ["custom.my_metric"])
```

---

## 5. 故障排除 (Troubleshooting)

### Q: "MissingInputError: confidence.interface_plddt requires 'confidence'" 是什么意思?

**A:** 该指标需要置信度数据，但 EvaluationContext 中缺失。

**解决方案：**
```python
from protgauge import ConfidenceRecord

# ✓ 正确：提供置信度数据
ctx = EvaluationContext(
    structure=structure,
    binder_chains=['A'],
    target_chains=['B'],
    confidence=ConfidenceRecord(
        plddt_values=plddt_array,  # shape (n_atoms,)
        pae_matrix=pae_array,      # shape (n_res, n_res)
    ),
)
results = evaluator.evaluate(ctx, ["confidence.interface_plddt"])

# ✗ 错误：缺少置信度
ctx = EvaluationContext(structure=structure, ...)
results = evaluator.evaluate(ctx, ["confidence.interface_plddt"])  # 失败
```

### Q: 某个指标返回 None。这是什么原因?

**A:** 可能的原因和调试方法：

```python
result = evaluator.evaluate(ctx, ["some.metric"])

if result["some.metric"] is None:
    # 原因 1: 缺少必需输入
    spec = registry.get_spec("some.metric")
    for required_input in spec.requires:
        if not hasattr(ctx, required_input):
            print(f"缺少输入: {required_input}")
    
    # 原因 2: 计算失败
    try:
        value = evaluator.evaluate(ctx, ["some.metric"], strict=True)
    except Exception as e:
        print(f"计算错误: {e}")
    
    # 原因 3: 指标是可选的
    if spec.is_optional:
        print("这是可选指标，无数据时返回 None")
```

### Q: "No Cα atoms found" 是什么错误?

**A:** 结构中缺少足够的 Cα 原子。

**解决方案：**
```python
from Bio.PDB import PDBParser, PDBIO, Select

# 1. 验证 PDB 文件质量
structure = PDBParser().get_structure("prot", "file.pdb")
ca_count = sum(1 for atom in structure.get_atoms() if atom.name == "CA")
print(f"Cα 原子数: {ca_count}")

if ca_count == 0:
    # 2. 尝试修复 PDB 格式（遗漏模型行）
    # 或转换格式
    raise ValueError("PDB 文件无效或非蛋白质结构")

# 3. 检查链标识
ctx = EvaluationContext(
    structure=structure,
    binder_chains=['A'],     # 确认链标识正确
    target_chains=['B'],
)
```

### Q: 性能非常慢。如何诊断?

**A:** 性能诊断清单：

```python
import time

# 1. 分析各部分时间
start = time.time()
results = evaluator.evaluate(ctx, ["some.metric"])
print(f"总时间: {time.time() - start:.2f}s")

# 2. 检查是否重复计算 SASA
ctx_with_cache = EvaluationContext(..., cache_sasa=True)
# 应该比 cache_sasa=False 快 30-40%

# 3. 检查指标数量
metrics = ["metric1", "metric2", ...]
print(f"评估 {len(metrics)} 个指标")
# > 100 个指标会很慢

# 4. 检查结构大小
atom_count = sum(1 for _ in structure.get_atoms())
print(f"原子数: {atom_count}")
# > 10000 原子较慢

# 5. 使用预设代替全部指标
results_preset = evaluator.evaluate_preset(ctx, "binder_design")
results_all = evaluator.evaluate(ctx, registry.list_all_metrics())
# 预设通常快 10-50 倍
```

### Q: 指标值似乎不合理。如何验证?

**A:** 验证方法：

```python
# 1. 对比参考设计
reference_results = evaluator.evaluate_preset(ctx_reference, "binder_design")
test_results = evaluator.evaluate_preset(ctx_test, "binder_design")

# 2. 检查指标范围
spec = registry.get_spec("confidence.interface_plddt")
value = test_results["confidence.interface_plddt"]
min_val, max_val = spec.value_range
assert min_val <= value <= max_val, f"值超出范围: {value}"

# 3. 对比其他工具
# 参考 metrics.md 中的"与其他工具对比"章节

# 4. 检查数据一致性
print(f"ipLDDT: {test_results['confidence.interface_plddt']}")
print(f"pLDDT: {test_results['confidence.plddt']}")
# ipLDDT 通常 ≤ pLDDT
```

### Q: 我升级到 v1.2.0 后，代码中断了。怎么办?

**A:** v1.2.0 是完全后向兼容的。如果仍有问题：

```python
# 1. 检查已弃用的 API
from protgauge import DeprecationWarning
# API 变化见 CHANGELOG.md

# 2. 更新指标名称
# 旧名称 → 新名称
# confidence.ipsae → confidence.ipsae2
# interface.rmsd → deprecated（使用 structure.rmsd）

old_metric = "confidence.ipsae"
new_metric = "confidence.ipsae2"
results = evaluator.evaluate(ctx, [new_metric])

# 3. 检查返回类型变化
# v1.2.0 中某些返回值类型已改变
# 详见 MIGRATION_GUIDE.md
```

---

## 6. 贡献与扩展 (Contributing & Extending)

### Q: 如何添加新指标?

**A:** 详细指南见 [CONTRIBUTING.md](CONTRIBUTING.md)。快速流程：

```python
# 1. 创建文件: src/protgauge/metrics/my_category/my_metric.py
from protgauge.core import register_metric, MetricSpec, Direction

@register_metric(
    name="my_category.my_metric",
    category="my_category",
    description="我的新指标说明",
    requires={'structure', 'binder_chains'},
    value_range=(0, 100),
    direction=Direction.HIGHER_BETTER,
)
def compute_my_metric(context):
    """计算逻辑"""
    structure = context.structure
    binder_chains = context.binder_chains
    
    # 你的计算代码
    result = ...
    return result

# 2. 添加单元测试: tests/test_my_metric.py
def test_my_metric():
    ctx = create_test_context()
    spec = registry.get_spec("my_category.my_metric")
    value = spec.compute(ctx)
    assert 0 <= value <= 100

# 3. 提交 PR
```

### Q: 我可以创建自己的预设吗?

**A:**
```python
# 方法 1：使用列表
MY_PRESET = [
    "confidence.interface_plddt",
    "confidence.pdockq2",
    "interface.hbond_count",
    "interface.contact_count",
    "structure.clashscore",
]

results = evaluator.evaluate(ctx, MY_PRESET)

# 方法 2：注册预设（全局可用）
from protgauge.core import register_preset

@register_preset("my_design")
def my_preset():
    return [
        "confidence.interface_plddt",
        "interface.hbond_count",
        "structure.clashscore",
    ]

results = evaluator.evaluate_preset(ctx, "my_design")
```

### Q: 我想用不同的参考结构运行同一个设计。如何避免重复计算?

**A:** 缓存策略示例：

```python
# 1. SASA 缓存
ctx = EvaluationContext(
    structure=design,
    binder_chains=['A'],
    target_chains=['B'],
    cache_sasa=True,  # 启用缓存
)

results1 = evaluator.evaluate(ctx, ["interface.sasa_binder"])
results2 = evaluator.evaluate(ctx, ["interface.sasa_target"])
# 两次评估共享 SASA 计算

# 2. 参考结构复用
ref1 = load_reference("ref1.pdb")
ref2 = load_reference("ref2.pdb")

ctx1 = EvaluationContext(structure=design, reference_structure=ref1, ...)
ctx2 = EvaluationContext(structure=design, reference_structure=ref2, ...)

results1 = evaluator.evaluate(ctx1, ["interface.rmsd"])
results2 = evaluator.evaluate(ctx2, ["interface.rmsd"])
# 自动利用几何缓存
```

### Q: ProtGauge 是否支持其他蛋白质结构格式（非 PDB）?

**A:**
```python
from protgauge import EvaluationContext

# PDB 格式
ctx = EvaluationContext.from_pdb_file("design.pdb")

# mmCIF 格式
ctx = EvaluationContext.from_mmcif_file("design.cif")

# Rosetta silent 文件
ctx = EvaluationContext.from_rosetta_silent("design.out", decoy_id="pose_1")

# 原生 Bio.PDB 结构对象
from Bio.PDB import PDBParser
structure = PDBParser().get_structure("prot", "design.pdb")
ctx = EvaluationContext(structure=structure, ...)
```

### Q: 我可以在我的工具中集成 ProtGauge 吗?

**A:** 完全可以。ProtGauge 有开放的 Python API 和宽松的许可。

```python
# 集成示例
from protgauge import ProteinEvaluator, EvaluationContext

class MyDesignTool:
    def __init__(self):
        self.evaluator = ProteinEvaluator()
    
    def validate_design(self, structure_path):
        ctx = EvaluationContext.from_pdb_file(structure_path)
        ctx.binder_chains = ['A']
        ctx.target_chains = ['B']
        
        results = self.evaluator.evaluate_preset(ctx, "binder_design")
        return self._format_report(results)
    
    def _format_report(self, results):
        # 生成报告
        pass

# 许可说明：
# - 使用 ProtGauge 时请在文档中提及
# - 保留原始许可证和归属
# - 参考 LICENSE.md 了解完整条款
```

---

## 7. 更多资源

### 文档

- 📖 [完整 API 文档](docs/API.md) - 所有函数和类
- 📊 [指标参考](docs/metrics.md) - 174+ 指标详解
- 📚 [最佳实践](docs/BEST_PRACTICES.md) - 设计评估指南
- 🎓 [工作流教程](docs/WORKFLOW_TUTORIAL.md) - 完整示例
- 🚀 [路线图](METRICS_ROADMAP.md) - 未来计划
- 🔄 [迁移指南](MIGRATION_GUIDE.md) - v1.1 → v1.2 升级

### 社区

- 💻 [GitHub 仓库](https://github.com/proteusdesign/protgauge)
- 🐛 [Issue 追踪](https://github.com/proteusdesign/protgauge/issues)
- 💬 [讨论论坛](https://github.com/proteusdesign/protgauge/discussions)
- 📧 [联系方式](mailto:support@proteusdesign.org)
- 🤝 [贡献指南](CONTRIBUTING.md)

### 相关工具

- [OmegaFold](https://github.com/omegafoldfold/omegafold) - 结构预测
- [FoldX](http://foldxsuite.crg.es/) - 能量计算
- [Rosetta](https://www.rosettacommons.org/) - 分子建模

---

**最后更新**: 2024 年 12 月

**版本**: ProtGauge v1.2.0+

**维护者**: Proteus Design 团队

