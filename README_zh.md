# Beast2Py

**一个用于可重复分歧时间估计的 Python 框架，具备自动化校准先验指定、验证和诊断功能。**

[English](https://github.com/ZengZichao/Beast2Py/blob/main/README.md) | 中文

[![CI](https://github.com/ZengZichao/Beast2Py/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/ZengZichao/Beast2Py/actions/workflows/ci.yml)
[![PyPI](https://img.shields.io/pypi/v/beast2py)](https://pypi.org/project/beast2py/)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23088756.svg)](https://doi.org/10.5281/zenodo.23088756)
[![许可证: MIT AND LGPL-2.1-only](https://img.shields.io/badge/%E8%AE%B8%E5%8F%AF%E8%AF%81-MIT%20AND%20LGPL--2.1--only-yellow.svg)](https://github.com/ZengZichao/Beast2Py/blob/main/LICENSE)
[![Python 3.10+](https://img.shields.io/badge/Python-3.10%2B-blue.svg)](https://www.python.org/)
[![ORCID](https://img.shields.io/badge/ORCID-0000--0001--6553--970X-a6ce39?logo=orcid&logoColor=white)](https://orcid.org/0000-0001-6553-970X)
[![BEAST2 2.7.x](https://img.shields.io/badge/BEAST2-2.7.x-orange.svg)](https://www.beast2.org/)

---

## 概述

Beast2Py 是一个 Python 框架，用于**规范化指定、验证和诊断 BEAST2 分歧时间估计中的节点校准先验**，并生成可重复的 BEAST2 分析配置。该工具同时提供命令行接口（CLI）和 Python 应用程序编程接口（API），使研究人员能够从人类可读的 YAML 配置文件生成完整的 BEAST2 XML 文件，自动检测校准冲突，执行先验敏感性分析，并生成可重复性制品。

### 核心创新

> 功能对比基线：BEAUti2 v2.7.8（BEAST.app 包）与 beautier v2.6.15。

| 功能 | 描述 |
|------|------|
| **校准冲突检测** | 自动检测同一节点矛盾、嵌套时间顺序错误与相交非嵌套的单系拓扑冲突；区分 crown/stem，并显式报告 `unchecked` 配对，即静态检测器无法排出年龄先后的配对。先验相似度（`prior_similarity`）是独立的、需显式开启的描述性报告，不是冲突 |
| **先验敏感性分析** | 自动生成“仅先验采样”XML，评估校准先验自身的边缘影响。分析只停留在先验层面：这些 XML 从先验抽样，Beast2Py 既不运行也不读取后验 |
| **校准溯源元数据** | 每个校准点记录化石来源、参考文献 DOI、校准类型（`hard`/`soft`，即硬/软边界） |
| **可重复性框架** | YAML 配置版本化 + 分析指纹 + LaTeX 方法学描述 + Snakemake/Nextflow 管道生成 |

### 功能范围

功能集可以按三组来读：

- **与 beautier 对齐：** R 包 beautier 支持的全部功能
- **beautier 不具备的能力：** beautier “Missing features/unsupported” 清单中计入二级子项后的全部 13 项（该清单有 10 个顶级条目；“Clock models” 按其 2 个子项计、“Tree priors” 按其 3 个子项计，故 8 + 2 + 3 = 13）：分布 offset、两条以上 DNA 比对、两套以上位点/时钟/树模型、两个以上 MRCA 先验、共享位点/时钟/树模型、氨基酸比对、超参数、松弛指数时钟、随机局部时钟、Calibrated Yule、Coalescent EBSP、Birth Death Skyline Serial、初始化策略。在这 13 项之外，Beast2Py 另加 SYM、TIM、TVM 核苷酸替换模型
- **诊断与可重复性整合：** 7 项诊断与可重复性能力在配置阶段整合为一体。个别能力在其他工具中以孤立形式存在（如 BEAUti2 2.7+ 内置交互式方法学段落查看器与先验分布预览、`beast -sampleFromPrior` 可对任意 XML 做先验采样），但作为一体化、可脚本化的配置阶段工作流尚无先例

## 支持的功能

- **序列数据：** FASTA / NEXUS 导入（核苷酸和氨基酸）
- **替换模型：** JC69、HKY、TN93、GTR、SYM、TIM、TVM，另有氨基酸模型（WAG、JTT、Dayhoff、Blosum62、CPREV、MTREV）
- **位点模型：** Gamma 速率异质性、不变位点、Gamma+I
- **时钟模型：** 严格时钟、UC 松弛对数正态（UCLN）、UC 松弛指数（UCE）、随机局部时钟（RLC）
- **树先验：** Yule、CalibratedYule、Birth-Death、溯祖（恒定种群大小/指数增长）、Bayesian Skyline、EBSP；BD Skyline Serial（需要 [bdsky](https://github.com/BEAST2-Dev/bdsky) 附加包）
- **校准分布：** Normal、LogNormal、Uniform、Exponential、Gamma、Beta、Laplace、InverseGamma、OneOnX、Poisson、ChiSquare
- **多分区：** 多条比对（或同一比对的 `FilteredAlignment` 密码子位点子集），位点模型与时钟可独立或共享（`linked_to`）。所有分区都装配在**同一棵链接拓扑**上：解析阶段会直接拒绝 `tree: separate` 与任何分区专属树 id，并给出解释，因为不链接的基因树（`*BEAST`、StarDivergence 一类的分析）尚未实现。这棵树只有一套分类单元，因此**每条比对、每个分区都必须包含完全相同的 taxa 名称集合**：若各比对不一致，配置会被拒绝，并列出缺失与多余的 taxa；taxa 集合不同的数据请拆成独立分析
- **多 MRCA 先验：** 无限校准点
- **末端日期：** 用 `TraitSet` 支持时序采样数据（只要启用 `tip_dates` 块且至少有一个分类单元带非零日期，就产出 `TipDatesRandomWalker`，无需 `tipsonly` 校准）
- **MCMC：** 标准 MCMC + Nested Sampling MCMC（嵌套抽样需要 [NS](https://github.com/BEAST2-Dev/nested-sampling) 附加包）
- **初始化：** RandomTree、UPGMA、User Newick
- **超先验：** 为校准分布的参数设置先验
- **严格配置校验：** 解析阶段会拒绝未知键、加引号的布尔值、不等长或重名比对、标错的数据类型、定义域外的先验以及不可辨识的时间轴，而不是静默地采用默认值

## 安装

### 前置要求

- Python 3.10 或更高版本
- BEAST2 2.7.x。生成的 XML 面向 BEAST 2.7 的 `beast.base.*` 命名空间。持续集成针对 **2.7.7** 运行时核实，其中有一个尽力而为的步骤把 `BEAST.base` 包升级到 **2.7.8**；若该升级失败，作业只记录一条警告并继续在 2.7.7 上运行，因此一次全绿并不能证明当时用的是哪个版本（见[验证](#验证)）。其他 2.7.x 预期可用但未实测。BEAST 2.7.x 的 class 文件要求 **JDK 17 或更新版本**
- JDK 17 或更新版本，仅在使用可选的 BEAST2 实机验证（`--beast2-validate` / `validate --beast2`）时需要；其余功能为纯 Python

### 从 PyPI 安装

```bash
pip install beast2py
```

### 从源码安装

```bash
git clone https://github.com/ZengZichao/Beast2Py.git
cd Beast2Py
pip install -e .
```

### 依赖

```
pyyaml >= 6.0
biopython >= 1.80
numpy >= 1.20
scipy >= 1.8
matplotlib >= 3.5
defusedxml >= 0.7
```

## 快速开始

### 命令行使用

下面第一个代码块里的每条命令都在仓库根目录实测通过。安装之后——从 PyPI 执行 `pip install beast2py`，或在克隆中执行 `pip install -e .`——即可直接用 `beast2py …`；未安装时把 `beast2py` 换成 `python -m beast2py` 即可（行为一致）。

```bash
# 从 YAML 配置文件生成 BEAST2 XML
beast2py generate --config examples/config_basic.yaml --output output_basic.xml -v

# 运行校准诊断（冲突检测 + 敏感性分析 + 可视化）
beast2py diagnose --config examples/config_basic.yaml --report report.html --sensitivity --visualize

# 快速模式：单分区简单分析
beast2py quick \
    --alignment examples/primates.fasta \
    --tree-prior yule \
    --subst-model hky \
    --clock-model strict \
    --calibration-yaml examples/calibrations.yaml \
    --chain-length 1000000 \
    --name quick_analysis \
    --output output_quick.xml

# 验证生成的 XML（结构检查；加 --beast2 走 BEAST2 实机验证）
beast2py validate --xml examples/output_basic.xml

# 生成 LaTeX 方法学描述
beast2py methods --config examples/config_basic.yaml --output methods.tex

# 生成分析指纹
beast2py fingerprint --config examples/config_basic.yaml --output fingerprint.json

# 生成 Snakemake/Nextflow 管道
beast2py pipeline --config examples/config_basic.yaml --type snakemake --output-dir pipeline

# 列出所有支持的模型
beast2py list-models
```

把仅先验运行读回来是唯一需要先自备输入的命令，因为仓库不附带 BEAST2 日志文件：

```bash
# 1. 运行 `diagnose --sensitivity` 产出的仅先验 XML，或任意 XML
beast -sampleFromPrior output_basic.xml
# 2. 汇总日志：中位数、95% HPD、ESS、留一法位移
beast2py prior-summary --trace full.log --reference loo.log --column treeHeight
```

`generate` 与 `quick` 在没有 `--force` 时拒绝覆盖已存在的 `--output`；只要运行过的检查中有任何一个失败就返回非零，并且**不写出任何文件**（见[验证](#验证)）。命令把进度与诊断信息写到标准错误、把数据写到标准输出，因此 `beast2py methods > methods.tex` 只会捕获 LaTeX；仅当标准错误是终端且未设 `NO_COLOR`/`CLICOLOR=0` 时才使用颜色。

### API 使用

```python
from beast2py.api import Beast2Py

# 创建 API 实例
b2p = Beast2Py()

# 从 YAML 配置文件生成 XML。给出 `output` 时，XML 先走与 CLI 相同的检查，
# 全部通过才写盘；目标文件已存在时需要 force=True。
xml_str = b2p.generate_xml("examples/config_basic.yaml", output="output_basic.xml")

# 运行校准诊断
report = b2p.diagnose("examples/config_basic.yaml", output_dir="diagnostics/", report_path="report.html")
for c in report.conflicts:
    print(f"[{c.severity}] {c.description}")

# 验证生成的 XML
result = b2p.validate_xml("output_basic.xml")
print(f"Valid: {result.is_valid}")

# 生成 LaTeX 方法学描述
methods = b2p.generate_methods("examples/config_basic.yaml", output="methods.tex")

# 生成分析指纹
fingerprint = b2p.generate_fingerprint("examples/config_basic.yaml")
print(f"Analysis fingerprint: {fingerprint}")

# 列出所有支持的模型
models = b2p.list_models()
print(models["substitution_models"])
```

`generate_xml()`、`quick_generate()` 与一体化 `generate()` 都接受 `force=False`。结构检查或语义检查失败时抛出 `ValueError`，并保持输出文件原样。若显式要求了 BEAST2 实机验证而 BEAST2 无法触达，抛出 `Beast2UnavailableError`；BEAST2 拒绝该模型时抛出 `Beast2ValidationError`。`Beast2UnavailableError` 是 `Beast2ValidationError` 的子类，后者继承 `RuntimeError`，因此 `except Beast2ValidationError` 同时覆盖两种情况，而 `except ValueError` 仍然只表示“Beast2Py 自己的检查拒绝了该文件”。

## 文档

详细的文档位于 `docs/` 目录中：

- **[使用手册](https://github.com/ZengZichao/Beast2Py/blob/main/docs/user_manual_zh.md)** — 完整的安装、CLI/API、配置参考、诊断和故障排除手册
- **[架构指南](https://github.com/ZengZichao/Beast2Py/blob/main/docs/architecture_zh.md)** — 分层架构和模块设计的详细描述
- **[教程](https://github.com/ZengZichao/Beast2Py/blob/main/docs/tutorial_zh.md)** — 带有示例配置的分步教程
- **[校准指南](https://github.com/ZengZichao/Beast2Py/blob/main/docs/calibration_guide_zh.md)** — 指定校准先验与溯源元数据的指南
- **[XML 格式指南](https://github.com/ZengZichao/Beast2Py/blob/main/docs/xml_format_zh.md)** — 生成的 BEAST2 XML 格式描述
- **[能力覆盖矩阵](https://github.com/ZengZichao/Beast2Py/blob/main/docs/capability_coverage.md)** — 36 项声明能力逐条的 BEAST2 实机验证证据（仅英文版）

每份手册还各有一节**严格校验**，逐条列出解析器拒绝的输入以及对应的报错原文。

## 示例配置

`examples/` 目录中共有 **19** 个完整配置。`tests/test_beast2_validation.py` 会为全部 19 个配置生成 XML，并交给真实的 BEAST 2.7.7 `XMLParser` 检查（既解析，也调用 `initAndValidate()` 初始化模型）。它们实际覆盖的模型范围为：

- **替换模型：** 13 个支持模型中 9 个有示例——7 个核苷酸模型全部覆盖（JC69、HKY、TN93、GTR、SYM、TIM、TVM），氨基酸矩阵覆盖 WAG、JTT 两个；`dayhoff`、`blosum62`、`cprev`、`mtrev` 支持但无示例
- **时钟模型：** 全部 4 个（strict、UCLN、UCE、RLC）
- **树先验：** 8 个支持先验中 7 个有示例；`coalescent_constant` 无独立示例
- **校准分布：** 11 个支持分布中示例实际用到 3 个（lognormal、uniform、exponential）

| 文件 | 场景 | 树先验 | 替换模型 | 时钟模型 | 校准数 | 特殊功能 |
|---|---|---|---|---|---|---|
| `config_basic.yaml` | 基础分析 | Yule | HKY+Γ4 | Strict | 1 | 显式 `parameter_priors` + 溯源元数据；`output_basic.*` 的来源 |
| `config_advanced.yaml` | 高级多校准 | Birth-Death | GTR+Γ4+I / 链接位点模型 | UCLN + 链接 | 3 | 密码子分区 + 位点/时钟链接 + 超先验 + `diagnostics` 块 |
| `config_subst_jc69.yaml` | 模型比较 JC69 | Yule | JC69+Γ4 | Strict | 1 | 每个候选模型单独一次运行 |
| `config_subst_sym.yaml` | 模型比较 SYM | Birth-Death | SYM+Γ4 | UCLN | 2 | `rates` 向量 + `frequencies.mode: uniform` |
| `config_subst_tim.yaml` | 模型比较 TIM | Yule | TIM+Γ4 | Strict | 1 | 具名速率参数 + `frequencies.mode: empirical` |
| `config_subst_models.yaml` | 模型比较 TVM | Yule | TVM+Γ4 | Strict | 1 | 五个具名速率参数 |
| `config_aa_model.yaml` | 氨基酸模型 | Birth-Death | WAG+Γ4 | UCLN | 2 | `aminoacid.fasta` + 带 offset 的 lognormal 校准 |
| `config_aa_jtt.yaml` | 氨基酸模型 | Yule | JTT+Γ4+I | Strict | 2 | 蛋白数据上的 Gamma+I |
| `config_tip_dates.yaml` | 末端日期 | Birth-Death | HKY | UCLN | 1 | `TraitSet`、`date-backward`、每个分类单元都有日期 |
| `config_calibrated_yule.yaml` | CalibratedYule | CalibratedYule | HKY+Γ4 | Strict | 3 | `calibration_method` 切换：校准改为 CalibratedYuleModel 的 `CalibrationPoint` 子元素；根节点是冠群校准，因为根 + originate 会被拒绝 |
| `config_multi_partition.yaml` | 多分区 | Birth-Death | HKY+Γ4 / GTR+Γ4 | UCLN + 链接 | 2 | `FilteredAlignment` 密码子分区、时钟链接、单一链接拓扑 |
| `config_relaxed_clock.yaml` | 松弛对数正态时钟 | Birth-Death | GTR+Γ4 | UCLN | 2 | 带上下界的 `ucld_mean` / `ucld_stdev` |
| `config_relaxed_exponential.yaml` | 松弛指数时钟 | Yule | GTR+Γ4 | UCE | 2 | UCE 松弛时钟 |
| `config_rlc.yaml` | 随机局部时钟 | Yule | HKY+Γ4 | RLC | 1 | 指示变量与速率状态节点 |
| `config_skyline.yaml` | 贝叶斯天际线 | Bayesian Skyline | TN93+Γ4 | Strict | 1 | 天际线群体函数 |
| `config_coalescent_exponential.yaml` | 溯祖（指数增长） | Coalescent（指数增长） | HKY+Γ4 | Strict | 1 | 可正可负的 `growth_rate` |
| `config_ebsp.yaml` | EBSP | EBSP | HKY+Γ4 | Strict | 1 | 扩展贝叶斯天际线图（BEAST 2.7 核心包内置） |
| `config_bd_skyline.yaml` | BD Skyline Serial | BD Skyline Serial | HKY+Γ4 | Strict | 1 | 需 [bdsky](https://github.com/BEAST2-Dev/bdsky) 附加包 |
| `config_nested_sampling.yaml` | Nested Sampling | Yule | HKY+Γ4 | Strict | 1 | NS MCMC（需 [NS](https://github.com/BEAST2-Dev/nested-sampling) 附加包） |

此外，`calibrations.yaml` 是给 `quick` 子命令使用的独立校准点文件。示例数据包括 `primates.fasta`（12 个虚拟分类单元 × 898 bp）和 `aminoacid.fasta`（10 个虚拟分类单元 × 234 aa）。所有序列均为测试随机生成，分类单元标签仅作示意。

## 仓库结构

- `beast2py/` — Beast2Py Python 包源代码（CLI、API、配置解析、XML 生成、诊断、可重复性、验证等模块）
- `examples/` — 19 个示例配置文件、示例比对数据（FASTA）和示例输出制品
- `tests/` — 测试套件（共收集 740 个测试：718 个单元/语义/发布完整性测试 + 22 个 BEAST2 集成验证测试）
- `beast2py/tools/` — 随包发布的无头 BEAST2 验证助手（`Beast2Validator.java` 源码，含预编译的 `classes/` 与 `launcher.jar`），由 `pyproject.toml` 以 `package-data` 随 wheel 打包发布；仓库根目录仅保留同名的薄包装 `beast2_validate.sh`
- `docs/` — 使用手册、架构指南、教程、校准指南和 XML 格式指南（中英文），以及能力覆盖矩阵（仅英文版）
- `beast2_validate.sh` — 无头 BEAST2 验证启动脚本（需要 `BEAST.base.jar` 与 JDK 17+；自动探测 `~/.beast/2.7/BEAST.base/*/lib/BEAST.base.jar`，也可设 `BEAST2_JAR`）
- `pyproject.toml` — 包构建与依赖配置
- `.flake8` — 本地与 CI 共用的 lint 配置，使 `flake8 beast2py tests` 在两处行为一致
- `.github/workflows/` — `ci.yml`（lint、测试矩阵、BEAST2 集成、打包，以及供分支保护要求的聚合检查 `ci-gate`）、`codeql.yml`、`release.yml`
- `.github/validate_workflows.py` — 对工作流文件本身做结构校验，已作为 CI 的一步运行
- `CONTRIBUTING.md` — 开发环境搭建、CI 实际强制的提交前检查，以及发版流程
- `CHANGELOG.md` — 版本历史
- `SECURITY.md` — 如何私下报告安全问题

## 验证

`generate` 与 `quick` 依次运行四道检查：先是对输入做配置检查，再是判定已组装 XML 的三道检查。只要运行过的检查报告失败，命令就返回非零，并且 **不写出输出文件**。输出文件已存在时需要 `--force`，否则拒绝；同级 `.fingerprint.json` / `.methods.tex` 将变为陈旧文件时，命令会给出警告。四道检查是：

1. **配置检查** — 读 YAML 与 FASTA 时抛出的校准溯源规则与比对字符校验。它发生在 XML 字符串存在之前。这一关失败会打印 `[ERROR] Config check failed: Configuration error: …`，以退出码 1 返回，并且根本不进入后续检查。
2. **结构检查** — XML 格式正确性与必需元素、id/idref 一致性、重复 ID、初值落在边界内、序列数据完整性；同时确认每个被估计参数都带 `Prior`；算子的两条不变式（每个被估计状态节点都配有算子、没有算子挂在固定参数上）则在更早一步、由构建 XML 的写入器强制。
3. **语义检查** — 嵌套支系（含根校准）之间的时间一致性、同一节点矛盾与相交非嵌套的单系拓扑冲突；无法从支系包含关系排出年龄先后的配对——父节点按冠群校准、子节点按茎群校准——会被报告为状态值 `unchecked`，而不是通过；先验相似度是描述性的，默认关闭。校准点少于两个时，该行打印 `nothing to compare`，而不是 `passed`。
4. **BEAST2 实机验证**（可选，`--beast2-validate`）— 无头 BEAST2 `XMLParser` 在解析之后会对每个对象调用 `initAndValidate()`，因此检查的是模型能否**完成初始化**，不只是能否解析。

每道检查打印它回答了什么问题（`Config check`、`Structural check`、`Semantic check`、`BEAST2 live validation`），而不是一个编号，因此一行绿色结果不会被误读成另一道检查。`diagnose` 复用同一个冲突检测器，即便报告里有 error 级冲突也仍退出 0；加 `--fail-on-conflict` 后，error 级冲突会改为退出 1。逐命令的退出码与判定表见[手册附录 A](https://github.com/ZengZichao/Beast2Py/blob/main/docs/user_manual_zh.md#附录-a-退出码与判定)。

**验证不能证明什么**：四道检查都不能判断模型是否回答了你的生物学问题。BEAST2 能顺利初始化的模型，仍然可能是错误的模型。

**语义检查的能力边界（逐条列出）。** 语义检查只读 YAML，因此它判定的是*指定边缘先验*及其所附分类单元集合的结构，仅此而已。它可以检出：同一节点上互不相容或重复的一对校准；嵌套配对中父先验 **整体**年轻于子先验；一组任何有根树都无法同时满足的单系声明；以及语义非法的组合（根节点 + originate、tipsonly + originate、超出支撑集或非有限的分布参数）。它**不能**检出，因而“语义检查通过”也**不排除**以下各项：

1. **有效边缘先验被扭曲**——树先验、拓扑约束与其余校准可以在不存在任何结构矛盾的情况下截断或改变某个指定先验；
2. **后验主导**——判定它需要似然，也就是配对的后验样本轨迹，而 Beast2Py 既不运行也不读取后验；
3. **MCMC 不收敛**、混合不良或 ESS 不足；
4. **数据不足以约束某个节点**——这是比对与模型的性质，不是配置文件的性质。

上述四条所依赖的四种分布彼此不同，手册、命令行提示与 HTML 报告使用同一套名称：*指定边缘先验*是 YAML 写下的分布；*有效边缘先验*是在树先验与其余校准共同作用后该节点实际抽样的边缘分布，只能靠仅先验运行观察；*联合有效先验*是两个及以上节点年龄的联合分布，需要联合样本而非把各列边缘拼起来；*后验*是似然作用之后的分布，Beast2Py 不给出任何后验估计。第 1–4 条会随绿色的语义检查结果一并由 `generate`、`quick`、`diagnose` 打印，并写入 HTML 报告，因此这条边界不会因别处改写文字而与输出脱节。

BEAST2 实机验证只在装有 BEAST2 与 JDK 17 的环境里才会运行。若你显式要求 `--beast2-validate`，而环境中找不到 BEAST2，生成会以退出码 2 停止且不写任何文件——只读退出码的 CI 因此不会把“BEAST2 缺失”当成通过。`--allow-unvalidated` 可以恢复“照样写出”的行为，此时不应把该 XML 称为“已通过 BEAST2 验证”。独立的 `validate --beast2` 按同一种方式拒绝：退出码 2 并打印 `Level 2/2 not run (BEAST2 live validation, …)`，同样接受同名的 `--allow-unvalidated` 豁免，因此同一个缺失的运行时不可能在一个命令里是绿的、在另一个命令里是红的。`validate` 保留自己的两级措辞并打印映射关系：Level 1/2 对应结构检查，Level 2/2 对应 BEAST2 实机验证。

BEAST2 实机验证也不校验附加包之间的依赖。`XMLParser` 会解析并加载文件点名的类，从不查阅已安装附加包的 `version.xml`，所以引用 `nestedsampling.gss.NS` 的 XML，即便缺少 `NS` 声明的 `MODEL_SELECTION` 依赖照样能被解析、加载并初始化。这是解析器本身的性质，而不是某个环境的性质：上述结果核实所用的项目本地运行时——`tools/` 下的 BEAST 2.7.7 及其自带 OpenJDK 17.0.3、`BDSKY` 1.5.1、`NS` 1.2.2 与 `MODEL_SELECTION` 1.6.2——确实装着 `MODEL_SELECTION`，CI 也会从固定版本归档安装同样的三个附加包。因此实机验证变绿仍不说明任意用户的附加包集合是完整的；运行嵌套抽样分析前请先安装 `MODEL_SELECTION`。持续集成用 BEAST2 **2.7.7** 运行时执行实机验证，随后尽力把 `BEAST.base` 包升级到 **2.7.8**。

该升级是尽力而为的：若取包失败，工作流只记录一条警告并继续在 2.7.7 上运行，因此一次全绿并不能证明当时用的是哪个版本。真正核实过的范围是 BEAST 2.7.7 / 2.7.8 这一区间；其他 2.7.x 未实测。`integration` 作业会打印它实际解析到的版本，所以确切的版本组合在运行日志里可见，而不是靠假设。

测试套件共收集 740 个测试（718 个单元/语义/发布完整性测试 + 22 个 BEAST2 集成测试）。集成测试对全部 19 个示例配置、`quick` 路径以及仓库内的 `output_basic.xml` 生成 XML，并用真实的 BEAST2 解析器与模型初始化检查。当环境缺少 BEAST2 jar 或 JDK 17 时，这些测试直接跳过，不算失败。其中两个用例还依赖 `BDSKY` 与 `NS` 两个 BEAST2 附加包；CI 会从固定版本归档安装 `BDSKY` 1.5.1、`NS` 1.2.2 与 `MODEL_SELECTION` 1.6.2，缺少任何一个都会让作业失败，因此这两个用例在 CI 上会真正执行而不是跳过。本地缺少附加包 jar 时仍会跳过，所以请用 `pytest tests -rs` 查看究竟是哪些集成测试真正执行。

## 可重复性

Beast2Py 生成以下可重复性制品：

- **分析指纹** — 确定性标识符 `B2P-{sha256(config)[:12]}-{version}`（例如 `B2P-447f05c2ce86-0.3.0`）。其中**不含日期分量**，因此同一配置加同一比对数据，在任何时区、任何时刻重跑都得到相同的字节与相同的标识符。只改输出文件名不会改变指纹；序列内容、树设置、冠群/茎群标志、超先验、参数先验、末端日期、算子权重，任何一项变化都会改变指纹。`beast2py fingerprint -o` 写出 10 个键；`generate --fingerprint` 多写第 11 个键 `xml_digest`，因为只有这条路径同时组装了 XML
- **数据摘要** — XML 注释里除标识符外还带一个独立的摘要：16 位十六进制，覆盖比对的**内容**。生成时刻的墙钟时间只出现在 `.fingerprint.json` 侧车文件里，绝不写进 XML
- **报告与诊断产物** — `generate --diagnose` 在输出旁写出 `diagnostics/report.html`、N+1 份敏感性 XML、清单与校准密度图；`diagnose --report` 是同一份报告的独立入口
- **LaTeX 方法学描述** — 可直接用于论文的方法学段落
- **Snakemake/Nextflow 管道** — 端到端可重复工作流文件
- **校准溯源** — 每个校准点的化石来源、参考文献 DOI 和校准类型

## 路线图

- 支持 CladeAge 式校准（基于 Birth-Death 模拟的校准密度，映射到 `cladeage.math.distributions.FossilPrior` XML）
- 仅先验日志的 ESS/HPD 自动解析与阈值告警（Tracer 式 ACT/ESS 算法）
- BEAST2 运行编排（pybeast 式独立运行目录、种子管理、resume 快照）
- BEAST2 版本自动检查
- BEAST2 v2.6.x 命名空间兼容
- pirouette 式端到端验证（已知真树 → 模拟比对 → 注入冲突校准 → 检验冲突检测器敏感性）
- 关注 BEAST 3 / LPhy 生态演进并适时适配

## 相关工具

BEAST2 生态中与 Beast2Py 相邻的开源工具（亦见 BEAST2 博客“[10+ ways to generate BEAST XML](https://www.beast2.org/2018/03/09/10-ways-to-generate-beast-xml.html)”）：

| 工具 | 语言 | 定位 |
|---|---|---|
| BEAUti2（BEAST2 自带） | Java/JavaFX | 图形界面 XML 编辑器；v2.7+ 内置交互式方法学段落查看器与先验分布预览 |
| [beautier](https://github.com/ropensci/beautier) / [babette](https://github.com/ropensci/babette) | R | 程序化 XML 生成；babette 套件（beastier 运行、mauricer 包管理、tracerer ESS/HPD 诊断）提供 R 一站式工作流 |
| [BEASTling](https://github.com/lmaurits/BEASTling) | Python | INI 配置 → BEAST2 XML（面向语言学/CLDF 数据；含校准与单系约束冲突检查） |
| [beast2-xml (acorg)](https://github.com/acorg/beast2-xml) | Python | 基于 BEAUti 模板的命令行 XML 生成器（FASTA/FASTQ 输入） |
| [BEASTmasteR](https://github.com/nmatzke/BEASTmasteR) | R | NEXUS + Excel 工作簿 → XML，面向化石 tip-dating / FBD |
| [LPhy](https://github.com/LinguaPhylo/linguaPhylo) / [LPhyBeast](https://github.com/LinguaPhylo/LPhyBeast) | Java | 概率模型规约语言 → BEAST XML（已面向 BEAST 3） |
| [pybeast](https://github.com/Wytamma/pybeast) / [beastiary](https://github.com/Wytamma/beastiary) | Python | BEAST2 运行封装（独立运行目录/种子/resume）与实时 MCMC trace 监控（ESS/HPD） |

Beast2Py 的差异点在于把以下能力整合为一条配置阶段流水线：YAML 声明式配置、区分 crown/stem 的校准冲突检测（同一节点、嵌套时间顺序、相交非嵌套单系、显式 `unchecked`）、默认关闭的描述性先验相似度报告、留一法仅先验 XML 的自动生成，以及校准溯源卡、分析指纹、方法学描述和管道生成。

## 第三方许可

`beast2py/tools/classes/beast/pkgmgmt/` 下随包分发的编译类来自 [BEAST 2](https://github.com/CompEvol/beast2) v2.7.8，以 **GNU LGPL v2.1** 许可；本包其余部分为 MIT。许可正文见 `beast2py/tools/LICENSE.BEAST2-LGPL-2.1.txt`，溯源、版本、是否修改以及获取完整对应源码的方式见 `beast2py/tools/NOTICE`。`beast2py/tools/Beast2Validator.java` 随包分发其源码，以满足 LGPL-2.1 对该编译单元的要求。

## 许可证

本包为 MIT；随包捆绑的 BEAST2 包管理类为 LGPL-2.1（见 `beast2py/tools/NOTICE`）。SPDX 标识为 `MIT AND LGPL-2.1-only`。详见 [LICENSE](https://github.com/ZengZichao/Beast2Py/blob/main/LICENSE)。

## 引用

如果你在研究中使用 Beast2Py，请引用本软件：

> Zeng, Z. (2026). *Beast2Py: A Python framework for reproducible divergence time estimation with automated calibration prior specification, validation, and diagnostics*. Version 0.3.0. Zenodo. https://doi.org/10.5281/zenodo.25448533

机器可读的引用元数据见 [CITATION.cff](https://github.com/ZengZichao/Beast2Py/blob/main/CITATION.cff)。

仓库已在 Zenodo 归档。概念 DOI [10.5281/zenodo.23088756](https://doi.org/10.5281/zenodo.23088756) 始终指向最新归档版本；各版本 DOI 为：v0.3.0 = [10.5281/zenodo.25448533](https://doi.org/10.5281/zenodo.25448533)、v0.2.2 = [10.5281/zenodo.25437499](https://doi.org/10.5281/zenodo.25437499)、v0.2.1 = [10.5281/zenodo.24339566](https://doi.org/10.5281/zenodo.24339566)、v0.2.0 = [10.5281/zenodo.23882583](https://doi.org/10.5281/zenodo.23882583)、v0.1.2 = [10.5281/zenodo.23452749](https://doi.org/10.5281/zenodo.23452749)、v0.1.1 = [10.5281/zenodo.23088757](https://doi.org/10.5281/zenodo.23088757)。每个 GitHub release 都会自动归档并获得各自的版本 DOI——默认引用概念 DOI，需要锁定版本时引用对应版本 DOI。

## 开发

```bash
git clone https://github.com/ZengZichao/Beast2Py.git
cd Beast2Py
python -m venv .venv && source .venv/bin/activate
pip install -e ".[dev]"

flake8 beast2py tests   # 配置读自 .flake8，与 CI 完全一致
black --check .
pytest tests -v -rs
```

`main` 分支受保护：`ci-gate` 检查必须通过才能合并，因此测试、lint 或打包步骤失败的 PR 无法合入。完整检查清单、本地运行 BEAST2 实机验证的方法，以及修改 `beast2py/tools/Beast2Validator.java` 后需要注意的事项，都见 [CONTRIBUTING.md](https://github.com/ZengZichao/Beast2Py/blob/main/CONTRIBUTING.md)。报告安全问题请勿开 issue，见 [SECURITY.md](https://github.com/ZengZichao/Beast2Py/blob/main/SECURITY.md)。

## 作者

**曾子超（Zichao Zeng）**
邮箱：zengzichao@sjtu.edu.cn
ORCID：[0000-0001-6553-970X](https://orcid.org/0000-0001-6553-970X)
