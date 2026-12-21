# Beast2Py 使用手册

- **版本：** 0.3.0
- **作者：** 曾子超 (Zichao Zeng) · [ORCID: 0000-0001-6553-970X](https://orcid.org/0000-0001-6553-970X)
- **日期：** 2026 年

[文档索引](README.md) | [English](user_manual_en.md) | 中文

---

## 目录

1. [引言](#1-引言)
2. [安装](#2-安装)
3. [两种调用模式：CLI 和 API](#3-两种调用模式cli-和-api)
4. [快速开始](#4-快速开始)
5. [CLI 命令行命令详解](#5-cli-命令行命令详解)
6. [Python API 详解](#6-python-api-详解)
7. [YAML 配置文件完整参考](#7-yaml-配置文件完整参考)
8. [替换模型](#8-替换模型)
9. [时钟模型](#9-时钟模型)
10. [树先验](#10-树先验)
11. [校准分布](#11-校准分布)
12. [多分区分析](#12-多分区分析)
13. [末端日期](#13-末端日期)
14. [校准诊断](#14-校准诊断)
15. [可重复性工具](#15-可重复性工具)
16. [验证](#16-验证)
17. [MCMC 设置](#17-mcmc-设置)
18. [日志器配置](#18-日志器配置)
19. [初始化策略](#19-初始化策略)
20. [算子权重](#20-算子权重)
21. [示例配置文件](#21-示例配置文件)
22. [故障排除](#22-故障排除)
23. [附录 A：退出码与判定](#附录-a-退出码与判定)
24. [附录 B：模型完整列表](#附录-b-模型完整列表)

---

## 1. 引言

Beast2Py 是一个 Python 框架，用于生成、验证和诊断 BEAST2 分歧时间估计的 XML 配置。它提供全面的模型支持、自动化校准冲突检测、先验敏感性分析和可重复性工具。Beast2Py 同时提供命令行接口（CLI）和应用程序编程接口（API）两种调用模式，满足不同使用场景的需求。

### 核心功能

Beast2Py 从 YAML 配置生成完整的 BEAST2 XML，支持的模型包括：

- 13 种替换模型：7 种核苷酸模型和 6 种氨基酸模型
- 4 种时钟模型：严格时钟、UCLN、UCE、RLC
- 8 种树先验：Yule、CalibratedYule、Birth-Death、溯祖（恒定种群大小）与溯祖（指数增长）、Bayesian Skyline、EBSP、BD Skyline Serial

该工具支持多分区分析（含密码子分区），可在各分区之间链接或断开模型；所有分区都装配在同一棵链接拓扑上，因此每条比对、每个分区都必须使用完全相同的 taxa（见[第 12 节](#12-多分区分析)）。

诊断方面，Beast2Py 提供结构化的校准诊断（同一节点矛盾、嵌套时间顺序、相交非嵌套单系，并显式报告 unchecked 配对）和先验敏感性分析（留一法 XML 生成）。此外，工具还支持校准分布可视化、分析指纹、方法学描述自动生成，以及 Snakemake/Nextflow 工作流模板生成（生成的是文件本身，测试套件不会端到端执行它们）。

以下两条性质贯穿本手册的所有小节。

- **解析器失败即关闭。** 每个键都对照 schema 校验，每个布尔值都必须含义明确，每条比对都会检查等长、名称唯一和字符表合法，每个分布与树先验参数都会做值域检查。生成器无法兑现的输入一律报错，不会静默取默认值（见[第 22.1 节](#221-严格校验被拒绝的输入及其错误信息)）。
- **只有通过全部检查才写出 XML。** `generate` 与 `quick` 先运行配置检查（对输入做校准溯源与比对字符校验），随后运行结构检查与语义检查（校准冲突检测）；只有 `generate` 能在 `--beast2-validate` 下追加真实的 BEAST2 解析与初始化检查（BEAST2 实机验证），`quick` 没有该选项。任一运行过的检查失败，命令都以非零码退出，并且不写出文件（见[第 16 节](#16-验证)）。

### 设计理念

Beast2Py 采用分层架构设计，分离为 CLI/API 入口层、配置管理层、领域模块、数据模型层和工具支持层。领域模块中的诊断模块与可重复性模块是核心创新。模型注册表模式（`ModelRegistry`）把配置中的模型名称映射到对应的 BEAST2 XML spec 值，用户无需修改核心代码即可注册自定义模型。

### 与其他工具的关系

| 工具 | 语言 | 适用场景 |
|---|---|---|
| BEAUti2（BEAST2 自带） | 图形界面 | 交互式探索分析；v2.7+ 还内置交互式方法学段落查看器与先验分布预览图 |
| babette 套件 | R | R 一站式工作流：beautier 生成 XML、beastier 运行 BEAST2、tracerer 解析日志（ESS/HPD） |
| BEASTling / beast2-xml | Python | 配置文件/命令行式 XML 生成（面向语言学数据；FASTA/FASTQ 输入） |
| LPhy + LPhyBeast | Java | 概率模型规约语言 → BEAST XML（已面向 BEAST 3） |
| Beast2Py | Python | 声明式 YAML + 校准冲突检测 + 留一法先验敏感性 XML + 校准溯源/指纹/方法学/管道制品 |

注意：仅先验采样并非 Beast2Py 独有——对任意既有 XML 可直接运行 `beast -sampleFromPrior your.xml`。Beast2Py 的贡献在于自动完成 N+1 留一法编排，并将冲突检测与可重复性制品整合到同一配置阶段工作流中。

---

## 2. 安装

### 2.1 前提条件

Beast2Py 需要 Python 3.10 或更高版本以及 pip 包管理器。生成、诊断与结构验证器均为纯 Python 实现。可选的 BEAST2 实机验证还需要安装 BEAST2，以及 **JDK 17 或更新版本**的运行时，因为 BEAST 2.7.x 的 class 文件无法在更旧的 JDK 上加载。本文所有内容均已针对 **BEAST2 v2.7.7** 及其自带的 JDK 17 核实；其他 2.7.x 版本预期可用，但未经测试。

### 2.2 从源码安装

```bash
# 克隆仓库
git clone https://github.com/ZengZichao/Beast2Py.git
cd Beast2Py

# 以开发模式安装
pip install -e .
```

### 2.3 依赖包

以下依赖包将在安装时自动获取：

| 包 | 最低版本 | 用途 |
|---|---|---|
| pyyaml | >=6.0 | YAML 配置解析 |
| biopython | >=1.80 | 序列文件解析（FASTA/NEXUS） |
| numpy | >=1.20 | 数值计算和数组操作 |
| scipy | >=1.8 | 统计分布和 Wasserstein 距离计算 |
| matplotlib | >=3.5 | 校准分布可视化 |
| defusedxml | >=0.7 | 安全 XML 解析（结构验证器与 `validate` 子命令） |

### 2.4 可选依赖

| 包 | 用途 |
|---|---|
| pytest | 运行测试套件 |
| pytest-cov | 测试覆盖率统计 |
| black | 代码格式化 |
| flake8 | 代码风格检查 |
| mypy | 类型检查 |
| types-PyYAML | PyYAML 的类型存根（供 mypy 使用） |

安装开发依赖：

```bash
pip install -e ".[dev]"
```

没有 XML 解析 extra：`defusedxml` 是结构验证器的硬依赖，本包不使用 `lxml`。

### 2.5 验证安装

```bash
# 检查版本
beast2py --version
# 输出: Beast2Py v0.3.0

# 列出支持的模型
beast2py list-models

# 验证 Python API
python3 -c "import beast2py; print(beast2py.__version__)"
# 输出: 0.3.0
```

未安装时，在克隆出的仓库根目录下，所有命令都可以改用 `python3 -m beast2py.main <子命令>` 运行。两种形式走的是同一个入口（`[project.scripts] beast2py = "beast2py.main:main"`）。

### 2.6 安装 BEAST2（可选，用于 BEAST2 实机验证）

BEAST2 可从 https://www.beast2.org/ 下载。传入 `--beast2-validate`（仅 `generate` 提供该选项，`quick` 没有）或 `--beast2`（用于 `validate`）即可启用 BEAST2 实机验证；此时 `--beast2-path` 接受一个 BEAST2 的 `beast` 可执行文件，或一个 `beast2_validate.sh` 脚本。两者都不指定时，工具会自动定位随包发布的 `beast2_validate.sh`，依次查找安装包旁、项目根和 `PATH`。该脚本需要 `BEAST.base.jar`，按以下顺序查找：

1. `$BEAST2_JAR` 指向的路径（若设置了该变量）；
2. 最新的 `~/.beast/2.7/BEAST.base/*/lib/BEAST.base.jar`；
3. 脚本旁边的 `tools/lib/BEAST.base.jar` 或 `lib/BEAST.base.jar`。

脚本会把 `~/.beast/2.7` 下安装的附加包（BDSKY、NS 等）自动追加到 class path，因此依赖附加包的那两个示例同样可以校验。

脚本需要 JDK 17 或更新版本，并会在一批**候选路径**中搜索，而不是轻信 `PATH`。原因是 macOS 机器常常在 `PATH` 上留有一个陈旧的 Oracle `java` 垫片，而可用的 `openjdk@17` 只是未链接地留在 `/opt/homebrew` 里。第一个主版本号不低于 17 的候选胜出，顺序为：

1. `BEAST2_JAVA_CANDIDATES` 中的条目（冒号分隔的列表，需显式设置）；
2. `$JAVA_HOME/bin/java`；
3. `/usr/libexec/java_home -v 17+` 报出的路径（可用 `BEAST2_SKIP_JAVA_HOME_TOOL=1` 跳过）；
4. Homebrew、`/usr/lib/jvm` 与 `/Library/Java/JavaVirtualMachines` 目录（可用 `BEAST2_SKIP_JDK_PROBES=1` 跳过）；
5. `PATH` 上的 `java`——排在最后，因为它是所有候选中最不明确的一个。

这些候选中没有一个达到 17 时，脚本才会放弃，以 **2** 退出，并把未通过的候选逐个打印到 stderr。下面两条命令演示的是正常路径：第一条打印校验结果，第二条用 `BEAST2_VALIDATE_TRACE=1` 显示脚本实际选中的 `java`：

```bash
bash beast2_validate.sh examples/output_basic.xml
# ... 以如下行结束：VALID: examples/output_basic.xml

BEAST2_VALIDATE_TRACE=1 bash beast2_validate.sh examples/output_basic.xml
# ... 在 stderr 上打印：[beast2_validate] using java 17 at /opt/homebrew/opt/openjdk@17/...
```

`JAVA_HOME` 仍然是强制指定 JDK 的手段；只有 JDK 8 的机器依旧会得到清晰的报错：

```bash
JAVA_HOME=/opt/homebrew/opt/openjdk@17/libexec/openjdk.jdk/Contents/Home \
    bash beast2_validate.sh examples/output_basic.xml
```

退出码为 `0`（全部有效）、`1`（至少一个无效）与 `2`（环境搭建错误：jar 或 JDK 缺失、版本过旧）。一次调用可以校验多个文件。

---

## 3. 两种调用模式：CLI 和 API

Beast2Py 提供两种调用模式，用户可根据使用场景选择。API 与 CLI 逐命令对应，唯一的例外是仅命令行提供的 `prior-summary`。

### 3.1 CLI 模式（命令行接口）

CLI 模式适用于命令行环境下的批量分析、脚本化工作流和管道集成。用户通过 `beast2py` 命令调用它，CLI 提供 9 个子命令：`generate`、`diagnose`、`prior-summary`、`quick`、`validate`、`methods`、`pipeline`、`fingerprint` 和 `list-models`。

```bash
beast2py generate --config config.yaml --output output.xml
```

### 3.2 API 模式（Python 编程接口）

API 模式适用于 Jupyter Notebook 交互式分析、Python 脚本中的程序化调用，以及与其他生物信息学工具的集成。导入 `beast2py` 包即可使用。

```python
from beast2py.api import Beast2Py

# 创建 API 实例
b2p = Beast2Py()

# 生成 XML
xml_str = b2p.generate_xml("config.yaml", output="output.xml")

# 运行诊断
report = b2p.diagnose("config.yaml", report_path="report.html")

# 验证 XML
result = b2p.validate_xml("output.xml")
```

也支持模块级便捷函数：

```python
from beast2py.api import generate_xml, diagnose, validate_xml

xml = generate_xml("config.yaml", output="output.xml")
report = diagnose("config.yaml", report_path="report.html")
result = validate_xml("output.xml")
```

### 3.3 两种模式的对应关系

| CLI 命令 | API 方法 | 模块级函数 |
|---|---|---|
| `beast2py generate` | `Beast2Py.generate_xml()` | `generate_xml()` |
| `beast2py quick` | `Beast2Py.quick_generate()` | `quick_generate()` |
| `beast2py diagnose` | `Beast2Py.diagnose()` | `diagnose()` |
| `beast2py validate` | `Beast2Py.validate_xml()` | `validate_xml()` |
| `beast2py methods` | `Beast2Py.generate_methods()` | `generate_methods()` |
| `beast2py pipeline` | `Beast2Py.generate_pipeline()` | `generate_pipeline()` |
| `beast2py fingerprint` | `Beast2Py.generate_fingerprint()` | `generate_fingerprint()` |
| `beast2py list-models` | `Beast2Py.list_models()` | `list_models()` |
| `beast2py prior-summary` | —（仅 CLI 提供） | —（仅 CLI 提供） |

`prior-summary` 是唯一没有对应 Python API 的子命令。它接受 `--trace`（可重复、必填），以及可选的 `--reference`、`--column`、`--label`、`--burn-in` 或 `--burn-in-fraction`、`--ess-min` 与 `--out`，读取仅先验采样运行的 `.log` 轨迹，详见[第 14.3 节](#143-敏感性分析)。

---

## 4. 快速开始

### 4.1 基本工作流

Beast2Py 的典型工作流包括以下步骤。

1. 准备序列数据（FASTA 或 NEXUS 格式）。
2. 创建 YAML 配置文件，指定模型、校准和 MCMC 参数。
3. 用 Beast2Py 生成 BEAST2 XML。
4. 可选：运行校准诊断，检测潜在问题。
5. 用生成的 XML 运行 BEAST2，并分析结果。

### 4.2 CLI 快速开始

```bash
# 步骤 1：创建 YAML 配置文件（见第 7 节完整参考）
# 步骤 2：生成 XML（先过配置检查与三道 XML 检查；任一失败即不写出文件）
beast2py generate --config config.yaml --output output.xml -v

# 步骤 3：运行诊断（可选）
beast2py diagnose --config config.yaml --report report.html --sensitivity --visualize

# 步骤 4：验证 XML（可选，用 BEAST2 需 JDK 17）
beast2py validate --xml output.xml --beast2

# 步骤 5：运行 BEAST2
beast -overwrite output.xml
```

若 `output.xml` 已存在，`generate` 会直接拒绝并以退出码 1 结束，除非传入 `--force`。原因是同名的 `.fingerprint.json` / `.methods.tex` 仍然存在时，覆盖输出会让两次分析共用同一个名字。

在克隆本仓库后可直接运行、已实测的输出示例：

```text
$ beast2py generate -c examples/config_basic.yaml -o /tmp/output.xml -v
[INFO] Reading configuration: examples/config_basic.yaml
[OK] Config check passed: calibration provenance and alignment characters.
  [verbose] Analysis: primates_basic_calibration
  [verbose] Partitions: 1
  [verbose] Calibrations: 1
  [verbose] Tree prior: yule
[INFO] Generating BEAST2 XML...
  [verbose] Default priors supplied for: alignment.freqParameter, alignment.gammaShape, birthRate. They are also listed in the XML header comment.
[OK] Structural check passed: ids, idrefs, priors and operators are consistent.
  [verbose] Structural check: 0 errors, 0 warnings
[INFO] Semantic check: nothing to compare (1 calibration point(s); the pair rules need at least 2). No structural conflict was checked, so this is not a pass.
[INFO] Semantic check reads the specified marginal priors and their taxon sets only. It cannot rule out: distortion of the effective marginal prior; posterior dominance; MCMC non-convergence; insufficient data to inform a node.
[OK] XML written to: /tmp/output.xml
[OK] Done!
```

四道检查依次是：配置检查（对**输入**做解析期校验——校准溯源规则与比对字符校验）、结构检查、语义检查（校准冲突检测）与 BEAST2 实机验证（解析并初始化）。每一行都写明它回答了哪个问题，因此一行绿色结果不会被误读成另一道检查。只有运行过的检查全部通过，`generate` 才写出 XML；`quick` 同理。

加 `--beast2-validate` 会多出一行 `[OK] BEAST2 live validation passed: BEAST2 parsed and initialised the model.`。缺 BEAST2 时输出改为 `[ERROR] BEAST2 live validation unavailable: no BEAST2 installation was found, …`，退出码为 **2**，并且不写任何文件。加上 `--allow-unvalidated` 会把该结果降级为 `[WARN]` 并照样写出，此时不应把该 XML 称为已通过 BEAST2 验证。配置检查失败会打印 `[ERROR] Config check failed: Configuration error: …`，退出码为 **1**，同样不写任何文件——其余检查根本不会运行，因为此时还没有可供判定的 XML。

### 4.3 API 快速开始

```python
from beast2py.api import Beast2Py

b2p = Beast2Py()

# 一步完成生成、验证、指纹和方法学描述
result = b2p.generate(
    "config.yaml",
    output="output.xml",
    diagnose=True,
    fingerprint=True,
    methods=True,
)

print(f"XML: {result['xml_path']}")
print(f"Validation passed: {result['validation'].is_valid}")
print(f"Fingerprint: {result['fingerprint']}")
print(f"Methods: {result['methods_path']}")

# 查看诊断结果
if 'diagnostic_report' in result:
    report = result['diagnostic_report']
    for c in report.conflicts:
        print(f"[{c.severity}] {c.description}")
```

### 4.4 最小配置示例

```yaml
metadata:
  analysis_name: "example"

alignments:
  - id: "alignment"
    file: "primates.fasta"
    data_type: "nucleotide"

partitions:
  - id: "alignment"
    site_model:
      substitution_model: {type: "hky"}
    clock_model: {type: "strict"}
    tree: "shared"

tree_prior:
  type: "yule"
  birth_rate: {value: 1.0}

calibrations:
  - name: "root"
    taxa: null
    monophyletic: true
    distribution:
      type: "normal"
      parameters: {mean: 10.0, sigma: 1.0}

mcmc:
  chain_length: 10000000

output:
  file: "output.xml"
```

---

## 5. CLI 命令行命令详解

两条输出约定对所有子命令成立。**数据走标准输出，其余全部走标准错误**——进度、
`[OK]`/`[INFO]`/`[WARN]`/`[ERROR]` 行以及指纹标识符都在标准错误上。正因如此，
`beast2py methods > methods.tex` 才是安全的：文件里只有 LaTeX，不会混进日志。**颜色可关、
且只在终端上启用**：标准错误是终端时才上色；把 `NO_COLOR` 设为非空值（no-color.org 约定）
或设 `CLICOLOR=0` 即关闭。管道或重定向的输出永不着色，日志因此始终可被 grep。

### 5.1 `generate` — 生成 BEAST2 XML

从 YAML 配置文件生成完整的 BEAST2 XML，可同时运行诊断、生成指纹和方法学描述。只有运行过的每项检查全部通过，`generate` 才写出文件。

```bash
beast2py generate \
    --config config.yaml \
    --output output.xml \
    [--diagnose] \
    [--fingerprint] \
    [--methods] \
    [--beast2-validate] \
    [--beast2-path PATH] \
    [--allow-unvalidated] \
    [--force] \
    [--verbose]
```

**参数说明：**

| 参数 | 简写 | 必需 | 默认值 | 描述 |
|---|---|---|---|---|
| `--config` | `-c` | 是 | — | YAML 配置文件路径 |
| `--output` | `-o` | 否 | 取配置中的 `output.file` | 输出 XML 文件路径。既没有 `-o` 也没有 `output.file` 时，命令以退出码 **2** 结束，而不是自造一个文件名 |
| `--diagnose` | | 否 | False | 同时运行校准诊断：冲突检测、N+1 份敏感性 XML、密度图与 `diagnostics/report.html`，全部写在输出文件所在目录下 |
| `--fingerprint` | | 否 | False | 生成分析指纹文件（`.fingerprint.json`） |
| `--methods` | | 否 | False | 生成 LaTeX 方法学描述（`.methods.tex`） |
| `--beast2-validate` | | 否 | False | 运行 BEAST2 实机验证：BEAST2 解析器，**并对每个对象调用 `initAndValidate()`**（需 BEAST2 与 JDK 17） |
| `--beast2-path` | | 否 | `beast` | BEAST2 校验脚本（`.sh`）或可执行文件路径；缺省时自动定位随包发布的 `beast2_validate.sh`（安装包旁、项目根或 `PATH` 上） |
| `--allow-unvalidated` | | 否 | False | 与 `--beast2-validate` 同用：BEAST2 不可达时照样写出 XML；不加则该情形退出码为 **2** 且不写文件。与 `validate --beast2 --allow-unvalidated` 是同名、同拒绝方式的同一项豁免 |
| `--force` | | 否 | False | `--output` 已存在时覆盖（默认：拒绝并退出码 1） |
| `--verbose` | `-v` | 否 | False | 显示详细输出信息 |

**检查与退出码。** 四项检查按此顺序运行：配置检查（配置的解析期校验——校准溯源规则与比对字符校验，在读 YAML 与 FASTA 时抛出），随后是结构检查、语义检查（校准冲突检测），以及按需开启的 BEAST2 实机验证（解析与初始化）。三道 XML 检查全部在写文件**之前**运行。任一 XML 检查失败都会打印 `[ERROR] <检查名> failed: …`，以退出码 1 返回，并且不写出文件；配置检查失败则打印 `[ERROR] Config check failed: Configuration error: …`，同样以退出码 1 返回、不写文件。退出码 2 表示命令无法开始工作（既没有 `-o` 也没有 `output.file`；或要求了 `--beast2-validate` 但 BEAST2 不可触达且未加 `--allow-unvalidated`）；CLI 把 BEAST2 的“模型被拒”（内部记 3）折回为 1。Python API 会区分这些情况，完整矩阵见[附录 A](#附录-a-退出码与判定)。若输出旁残留早先的 `.fingerprint.json` 或 `.methods.tex`，而本次调用省略了 `--fingerprint`/`--methods`，CLI 会警告这些文件正在变陈旧。各道检查能证明什么、不能证明什么，见[第 16 节](#16-验证)。

**示例：**

```bash
# 基本生成
beast2py generate -c examples/config_basic.yaml -o /tmp/output.xml

# 生成并同时运行诊断、生成指纹和方法学描述
beast2py generate -c examples/config_basic.yaml -o /tmp/output.xml \
    --diagnose --fingerprint --methods -v

# 生成并用 BEAST2 原生验证（需 JDK 17）
JAVA_HOME=/opt/homebrew/opt/openjdk@17/libexec/openjdk.jdk/Contents/Home \
    beast2py generate -c examples/config_basic.yaml -o /tmp/output.xml --beast2-validate

# 替换已存在的输出
beast2py generate -c examples/config_basic.yaml -o /tmp/output.xml --force
```

### 5.2 `diagnose` — 运行校准诊断

运行校准冲突检测、先验敏感性分析和分布可视化，生成自包含 HTML 报告。

```bash
beast2py diagnose \
    --config config.yaml \
    --report report.html \
    [--sensitivity] \
    [--visualize] \
    [--sensitivity-xml-dir DIR] \
    [--verbose]
```

**参数说明：**

| 参数 | 简写 | 必需 | 默认值 | 描述 |
|---|---|---|---|---|
| `--config` | `-c` | 是 | — | YAML 配置文件路径 |
| `--report` | | 是 | — | 输出 HTML 报告路径 |
| `--sensitivity` | | 否 | False | 生成先验敏感性分析 XML（N+1 个） |
| `--visualize` | | 否 | False | 生成校准分布密度图 |
| `--sensitivity-xml-dir` | | 否 | `<报告目录>/diagnostics` | 敏感性 XML 写入该目录下的 `sensitivity/` 子目录 |
| `--fail-on-conflict` | | 否 | False | 报告中出现 error 级校准冲突时退出 1。默认关闭，因为 `diagnose` 是报告命令：报告里含 error 也仍退出 0。退出码 2 保留给设置类错误（配置或样本轨迹读不出来） |
| `--verbose` | `-v` | 否 | False | 显示详细输出信息 |

**示例：**

```bash
# 完整诊断
beast2py diagnose -c examples/config_basic.yaml --report /tmp/report.html --sensitivity --visualize

# 仅冲突检测
beast2py diagnose -c examples/config_basic.yaml --report /tmp/report.html

# 报告含 error 级冲突时让 CI 作业失败
beast2py diagnose -c examples/config_basic.yaml --report /tmp/report.html --fail-on-conflict
```

`generate` 已经把同一个冲突检测器作为语义检查运行过了，加 `--diagnose` 时还会在输出旁写出 `diagnostics/report.html`。`diagnose` 是独立入口：报告路径显式给出，并可追加敏感性 XML 与密度图。两者共用同一个诊断引擎；`diagnose` 在报告含 error 级冲突时仍退出 0，除非加 `--fail-on-conflict`，而 `generate` 会拒绝写出 XML。

### 5.3 `quick` — 快速模式

用户无需编写完整 YAML 配置，直接用命令行参数即可生成单分区 XML。`quick` 适用于简单分析和快速测试。

```bash
beast2py quick \
    --alignment input.fasta \
    --output output.xml \
    [--data-type auto] \
    [--tree-prior yule] \
    [--subst-model hky] \
    [--clock-model strict] \
    [--gamma-categories 0] \
    [--calibration-yaml cals.yaml] \
    [--chain-length 10000000] \
    [--pre-burnin 0] \
    [--name "analysis_name"] \
    [--force] \
    [--verbose]
```

**参数说明：**

| 参数 | 简写 | 必需 | 默认值 | 描述 |
|---|---|---|---|---|
| `--alignment` | `-a` | 是 | — | 序列文件路径（FASTA/NEXUS）；其数据类型由 `--data-type` 决定 |
| `--output` | `-o` | 是 | — | 输出 XML 文件路径 |
| `--data-type` | | 否 | `auto` | 序列类型：`nucleotide` 或 `aminoacid`，或 `auto`（按实际出现的残基推断）——正是它让氨基酸比对在快速模式下可用 |
| `--tree-prior` | | 否 | `yule` | 树先验类型 |
| `--subst-model` | | 否 | `hky` | 替换模型类型 |
| `--clock-model` | | 否 | `strict` | 时钟模型类型 |
| `--gamma-categories` | | 否 | `0` | Gamma 速率类别数，0 表示不使用；大于 0 时自动创建初值为 0.5 的 `gamma_shape` 参数 |
| `--calibration-yaml` | | 否 | — | 校准点 YAML 文件路径 |
| `--chain-length` | | 否 | `10000000` | MCMC 链长度 |
| `--pre-burnin` | | 否 | `0` | MCMC 预烧入长度 |
| `--name` | | 否 | `quick_analysis` | 分析名称 |
| `--force` | | 否 | False | `--output` 已存在时覆盖 |
| `--verbose` | `-v` | 否 | False | 显示详细输出信息 |

`quick` 运行与 `generate` 相同的结构检查与语义检查，同样遵守 `--force`，但它**没有 `--beast2-validate` 选项**。需要 BEAST2 校验时，改用 `beast2py validate --xml output.xml --beast2` 验证结果。

`quick` 并不局限于核苷酸数据：默认 `--data-type auto` 按实际出现的残基推断类型，数据类型交叉校验比较的是 `--subst-model` 与那个推断出的类型，与 YAML 模式下的做法完全一致。因此核苷酸比对会拒绝氨基酸模型，氨基酸比对会拒绝核苷酸模型，而氨基酸比对配氨基酸模型可以正常工作（`examples/aminoacid.fasta` 配 `--subst-model wag`）。要覆盖推断，请显式传入 `nucleotide` 或 `aminoacid`。同一个校验器也解析校准点 YAML，因此加引号的 `monophyletic: "false"`、反向的 `uniform` 界、未知分布类型在这里同样报错。

**校准点 YAML 文件格式（用于 `--calibration-yaml`）：**

```yaml
- name: "humanChimpMRCA"
  taxa: ["human", "chimp"]
  monophyletic: true
  distribution:
    type: "normal"
    parameters: {mean: 6.0, sigma: 0.5}
  provenance:
    source: "other"
    reference: "Synthetic example data; no publication source"
    calibration_type: "soft"

- name: "rootCalibration"
  taxa: null
  monophyletic: true
  distribution:
    type: "uniform"
    parameters: {lower: 20.0, upper: 40.0}
  use_originate: true
```

**示例：**

```bash
# 最简单的快速生成
beast2py quick -a examples/primates.fasta -o /tmp/output_quick.xml

# 带校准和 Gamma
beast2py quick -a examples/primates.fasta -o /tmp/output_quick_full.xml \
    --tree-prior birth_death \
    --subst-model gtr \
    --clock-model ucln \
    --gamma-categories 4 \
    --calibration-yaml examples/calibrations.yaml \
    --chain-length 1000000 \
    --name "my_analysis"
```

每个示例都写入各自的输出文件，因为 `quick` 与 `generate` 一样，在没有 `--force` 时不会替换已存在的输出文件。

### 5.4 `validate` — 验证 XML

先运行 Beast2Py 自身的结构与语义检查，再按需运行 BEAST2 解析与模型初始化检查。

```bash
beast2py validate \
    --xml output.xml \
    [--beast2] \
    [--beast2-path PATH] \
    [--allow-unvalidated]
```

**参数说明：**

| 参数 | 必需 | 默认值 | 描述 |
|---|---|---|---|
| `--xml` | 是 | — | 待验证的 XML 文件路径 |
| `--beast2` | 否 | False | 同时运行 BEAST2 实机验证（BEAST2 解析 + 初始化；本命令中记作 Level 2/2，`generate` 中记作 `--beast2-validate`；需 BEAST2 与 JDK 17） |
| `--beast2-path` | 否 | `beast` | BEAST2 可执行文件或 `beast2_validate.sh` 路径 |
| `--allow-unvalidated` | 否 | False | 与 `--beast2` 同用：BEAST2 不可达时仍把仅结构检查通过报告为成功；不加则该情形退出码为 **2**。与 `generate --beast2-validate --allow-unvalidated` 是同名、同豁免、同拒绝方式的同一选项 |

**两级检查与检查名的对应关系。** `validate` 读的是 XML 文件而不是 YAML 配置，所以它没有配置检查可运行——配置检查里属于良构（well-formed）的那一半就在 Level 1 内；它也重跑不了语义检查（校准冲突），因为那需要当初生成这份 XML 的配置。于是每一行都写出自己对应的检查名：Level 1/2 就是结构检查，Level 2/2 就是 BEAST2 实机验证。

**第 1 级（始终运行）。** 检查 XML 是否良构（well-formed），并检查下列各项：

- 根元素必须为 `<beast>`
- 必需元素（`<data>`、`<run>`、`<state>`）存在
- id/idref/`@ref` 引用一致，无重复 ID
- 后验引用与日志器存在
- 序列数据等长，分类单元名唯一

语义检查包括：每个被估计参数都带有 `Prior`，状态节点上下界未反向，初值落在自身界内且与声明维度匹配。有两项只给警告而不报错：`storeEvery` 关闭续算时，以及完全没有 `<sequence>` 子元素的 `<data>` 元素（`data '…' has no sequences`）——即空序列或过滤后为空的序列数据，除非它的 `spec` 是 `FilteredAlignment`（其序列保留在父比对中）。

**第 2 级（`--beast2`）。** 无头 BEAST2 `XMLParser` 解析文件，**并对每个对象调用 `initAndValidate()`**。两级用不同措辞分别报告通过信息，并各自带上检查名（`Level 1/2 passed (Structural check): ids, idrefs, priors, bounds and XML well-formedness.` 与 `Level 2/2 passed (BEAST2 live validation): BEAST2 parsed the XML and initialised every object (initAndValidate). …`）。

**退出码，以及 `validate` 为何与 `generate` 不同。** 某一级真正运行并拒绝了该文件，退出码为 1。若显式要求了 `--beast2` 而 BEAST2 根本无法触达——没有安装、没有 JDK 17、或安装中缺少随包的验证助手——命令打印 `Level 2/2 not run (BEAST2 live validation): …`，用自己的话说明原因，并以退出码 **2** 放弃：从未发生的检查被报告为拒绝，既不报告为通过，也不报告为 BEAST2 的判定，而且一个启动失败的工具不会把任何 JVM 输出交给用户。`--allow-unvalidated` 是显式降级为 `[WARN]` 与退出码 0，与 `generate` 提供的同名选项一致。不带 `--beast2` 的验证在结构通过时仍然退出 0：`generate` 要写文件，因此必须把它被要求运行的每项检查都变成门槛；`validate` 不写文件，只如实报告它被问到的那个问题。需要说明的是，两个子命令的拒绝完全一致，差别只在于各自承担的风险：`generate` 手上还有一份要落盘的文件，`validate` 什么都不写。这一不对称是有意为之。需要证明 BEAST2 读过该文件的 CI 作业必须加 `--beast2`，且不得加 `--allow-unvalidated`。

```bash
beast2py validate --xml examples/output_basic.xml
JAVA_HOME=/opt/homebrew/opt/openjdk@17/libexec/openjdk.jdk/Contents/Home \
    beast2py validate --xml examples/output_basic.xml --beast2
```

### 5.5 `methods` — 生成方法学描述

从配置自动生成 LaTeX 方法学段落，适合直接写入论文的方法学部分。

```bash
beast2py methods \
    --config config.yaml \
    [--output methods.tex]
```

| 参数 | 简写 | 必需 | 默认值 | 描述 |
|---|---|---|---|---|
| `--config` | `-c` | 是 | — | YAML 配置文件路径 |
| `--output` | `-o` | 否 | 标准输出 | 输出文件路径 |

**生成内容包括：** 替换模型描述（含引用）、时钟模型描述、树先验描述、校准点描述（含分布参数和溯源）、MCMC 设置描述、分析指纹标识。

### 5.6 `pipeline` — 生成管道文件

生成 Snakemake 或 Nextflow 管道文件，实现端到端可重复分析工作流。

```bash
beast2py pipeline \
    --config config.yaml \
    --type snakemake|nextflow|both \
    [--output-dir .] \
    [--threads 4]
```

| 参数 | 简写 | 必需 | 默认值 | 描述 |
|---|---|---|---|---|
| `--config` | `-c` | 是 | — | YAML 配置文件路径 |
| `--type` | | 否 | `snakemake` | 管道类型：`snakemake`、`nextflow` 或 `both` |
| `--output-dir` | | 否 | `.` | 输出目录 |
| `--threads` | | 否 | `mcmc.threads`（4） | 写入流程的 BEAST2 线程数（`beast -threads N`），必须是正整数 |

管道包含以下规则或进程：XML 生成（调用 `beast2py generate`）、BEAST2 执行（调用 `beast -overwrite`）、校准诊断（调用 `beast2py diagnose`）、方法学描述生成（调用 `beast2py methods`）。BEAST2 执行一步的线程数取自 `mcmc.threads`（默认 4），也可在每次调用时用 `--threads` 覆盖，因此一台双核笔记本或资源受限的 HPC 分区都可以要求 `-threads 1`。

### 5.7 `fingerprint` — 生成分析指纹

`fingerprint` 生成确定性的分析标识符：基于科学配置的 SHA-256 摘要，再加上每条比对的内容摘要。

```bash
beast2py fingerprint \
    --config config.yaml \
    [--output fingerprint.json] \
    [--verbose]
```

| 参数 | 简写 | 必需 | 默认值 | 描述 |
|---|---|---|---|---|
| `--config` | `-c` | 是 | — | YAML 配置文件路径 |
| `--output` | `-o` | 否 | 仅打印标识符 | 输出 JSON 文件路径。不给时只在标准错误上打印 `Fingerprint: B2P-…`，标准输出没有 JSON |
| `--verbose` | `-v` | 否 | False | 显示详细指纹信息 |

**指纹格式：** `B2P-{配置哈希前 12 位}-{工具版本}`，例如 `B2P-447f05c2ce86-0.3.0`。该标识符**不含日期与时区**，因此同一配置在同一比对数据上重跑，总能复现相同的标识符。12 个十六进制字符即 48 位摘要：按生日界估算，出现一次碰撞的概率达到 50% 需要 sqrt(2 * 2**48 * ln 2) = 1.98 × 10⁷ 个不同分析——即约 2 × 10⁷，而不是开方捷径给出的 2**24 = 1.7 × 10⁷。它是变更检测令牌，不是全局唯一键。

**指纹 JSON 文件内容**（`beast2py fingerprint -o`，对 `examples/config_basic.yaml` 的实测输出）：

```json
{
  "fingerprint": "B2P-447f05c2ce86-0.3.0",
  "config_hash": "447f05c2ce86cd27d56a3763c4cdfd17fc94a21da52295ef51b22a8707af63b3",
  "full_hash": "447f05c2ce86cd27d56a3763c4cdfd17fc94a21da52295ef51b22a8707af63b3",
  "data_hash": "72a8314e0bde0640",
  "hash_bits": 48,
  "collision_note": "The identifier truncates the configuration digest to 48 bits; a 50% chance of one collision needs sqrt(2 * 2**48 * ln 2), about 1.98e+07 distinct analyses, so it is a change-detection token rather than a globally unique key.",
  "tool_version": "0.3.0",
  "beast2_version": "2.7.7",
  "generation_time": "2026-12-20T16:40:06.340769",
  "analysis_name": "primates_basic_calibration"
}
```

该文件共 **10** 个键。`generate --fingerprint` 会多写第 11 个键 `xml_digest`，其值是实际写出那份 XML 的 SHA-256；只有这条路径有它，因为 `fingerprint` 从不组装 XML（因此它始终是一条快速、只读的命令）。

上述 `generation_time` 是采集该样本的时刻；标识符本身不含时间成分，同一配置在同一比对数据上重跑总得到 `B2P-447f05c2ce86-0.3.0`。

`data_hash` 由每条比对内容的摘要再汇总而成，取前 16 位，会作为 `| Data: {hash16}` 附在 XML 的指纹注释里。`generation_time` **只**出现在这个侧车文件中；XML 本体带的是无时间戳的注释（见[第 15.1 节](#151-分析指纹)）。

### 5.8 `list-models` — 列出支持的模型

显示 Beast2Py 支持的全部模型类型。

```bash
beast2py list-models
```

此命令无需参数，输出包括替换模型、时钟模型、树先验、校准分布和数据类型的完整列表。

### 5.9 全局选项

```bash
beast2py --version       # 显示版本号
beast2py --help          # 显示帮助信息
beast2py <command> --help  # 显示特定命令帮助
```

---

## 6. Python API 详解

### 6.1 `Beast2Py` 类

`Beast2Py` 类是 API 的核心入口，封装了所有功能。

```python
from beast2py.api import Beast2Py

b2p = Beast2Py(base_dir=".")  # base_dir 用于解析相对文件路径
```

**构造函数参数：**

| 参数 | 类型 | 默认值 | 描述 |
|---|---|---|---|
| `base_dir` | `str` | 当前工作目录 | 解析配置中相对文件路径的基准目录 |

### 6.2 `generate_xml` — 生成 XML

```python
xml_str = b2p.generate_xml(
    config,           # 配置文件路径、字典或 BEASTConfig 对象
    output=None,      # 可选：输出文件路径
    force=False,      # 可选：覆盖已存在的输出文件
)
```

`config` 参数接受三种类型：YAML 文件路径（字符串）、配置字典（`dict`）或已解析的 `BEASTConfig` 对象。返回生成的 XML 字符串。

给出 `output` 时，`generate_xml()` 让 XML 走**与 CLI 相同的检查**（结构检查，随后是校准冲突检测，`beast2_validate=True` 时再加 BEAST2 实机验证），全部通过才写盘。任一检查失败都会抛出 `ValueError`，并保持该文件原样；目标文件已存在时，需要 `force=True` 才会覆盖。

这是刻意的设计：若先写文件再检查，库与命令行对“已验证”的含义就会不一致。如果只需要未经检查的原始字符串，请直接调用 `XMLWriter(config).generate_xml()`。

### 6.3 `quick_generate` — 快速生成

```python
xml_str = b2p.quick_generate(
    alignment="examples/primates.fasta",
    output="output.xml",
    tree_prior="yule",
    subst_model="hky",
    clock_model="strict",
    gamma_categories=0,
    calibration_yaml="examples/calibrations.yaml",  # 可选
    chain_length=10_000_000,
    pre_burnin=0,
    name="my_analysis",
    force=False,
    data_type="auto",  # auto / nucleotide / aminoacid
)
```

它运行与 `generate_xml` 相同的检查，`force` 的语义也一致。

### 6.4 `diagnose` — 运行诊断

```python
report = b2p.diagnose(
    config,
    output_dir="diagnostics",
    run_sensitivity=True,
    run_visualization=True,
    report_path="report.html",  # 可选
)

# report 是 DiagnosticReport 对象
for conflict in report.conflicts:
    print(f"[{conflict.severity}] {conflict.conflict_type}: {conflict.description}")

for summary in report.summaries:
    print(f"{summary.name}: mean={summary.stats['mean']:.2f}")

print(f"Sensitivity XMLs: {report.sensitivity_xmls}")
print(f"Visualization file: {report.visualization_file}")
```

### 6.5 `detect_conflicts` — 仅检测冲突

```python
conflicts = b2p.detect_conflicts(config)
for c in conflicts:
    print(f"[{c.severity}] {c.calibration_a} <-> {c.calibration_b}: {c.description}")
```

### 6.6 `generate_sensitivity_xmls` — 生成敏感性 XML

```python
xml_paths = b2p.generate_sensitivity_xmls(config, output_dir="sensitivity")
print(f"Generated {len(xml_paths)} XML files")
```

### 6.7 `plot_calibrations` — 绘制校准分布

```python
b2p.plot_calibrations(config, output_file="calibrations.png")
```

支持 PNG、PDF 和 SVG 格式。

### 6.8 `validate_xml` — 验证 XML

```python
# 验证文件
result = b2p.validate_xml("output.xml")

# 验证 XML 字符串
result = b2p.validate_xml(xml_string)

# 同时使用 BEAST2 原生验证
result = b2p.validate_xml("output.xml", beast2_validate=True, beast2_path="/opt/beast/bin/beast")

print(f"Valid: {result.is_valid}")
print(f"Errors: {result.errors}")
print(f"Warnings: {result.warnings}")
```

### 6.9 `generate_fingerprint` — 生成指纹

```python
fingerprint = b2p.generate_fingerprint(config, output="fingerprint.json")
print(f"Fingerprint: {fingerprint}")
```

### 6.10 `generate_methods` — 生成方法学描述

```python
methods_text = b2p.generate_methods(config, output="methods.tex")
print(methods_text[:200])
```

### 6.11 `generate_pipeline` — 生成管道文件

```python
# 生成 Snakemake
path = b2p.generate_pipeline(config, pipeline_type="snakemake", output_dir="pipeline/")

# 生成 Nextflow
path = b2p.generate_pipeline(config, pipeline_type="nextflow", output_dir="pipeline/")

# 同时生成两者
sm_path, nf_path = b2p.generate_pipeline(config, pipeline_type="both", output_dir="pipeline/")
```

### 6.12 `generate` — 一站式生成

`generate` 方法是 `generate_xml` 的增强版，可同时完成验证、诊断、指纹和方法学描述。

```python
result = b2p.generate(
    config="config.yaml",
    output="output.xml",
    diagnose=True,
    fingerprint=True,
    methods=True,
    beast2_validate=False,
    beast2_path="beast",
    force=False,
)

# 返回字典包含：
# 'xml_path': XML 文件路径
# 'validation': ValidationResult 对象
# 'fingerprint': 指纹字符串（如果 fingerprint=True）
# 'fingerprint_path': 指纹文件路径（如果 fingerprint=True）
# 'methods_path': 方法学文件路径（如果 methods=True）
# 'diagnostic_report': DiagnosticReport 对象（如果 diagnose=True）
# 'beast2_validation': {'success': bool, 'status': 'passed' / 'failed' / 'unavailable',
#                       'output': str}（如果 beast2_validate=True）
```

`generate()` 把写盘动作委托给 `generate_xml()`，因此继承了同样的检查与 `force` 行为：任一检查失败都会先抛出 `ValueError`，不会写出文件。设 `beast2_validate=True` 而环境中没有 BEAST2 时，BEAST2 实机验证报告为*不可用*而非通过，并抛出 `Beast2UnavailableError`（除非 `allow_unvalidated=True`）；BEAST2 拒绝该模型时抛出 `Beast2ValidationError`。`XMLValidator.beast2_validation_status()` 区分 `"passed"`、`"failed"` 与 `"unavailable"`，因此缺失校验器时，该状态报告为不可用，绝不会报告为成功。

### 6.13 `list_models` — 列出模型

```python
models = b2p.list_models()
print(models["substitution_models"])  # ['blosum62', 'cprev', 'dayhoff', 'gtr', 'hky', ...]
print(models["clock_models"])          # ['rlc', 'strict', 'uce', 'ucln']
print(models["tree_priors"])           # ['bayesian_skyline', 'bd_skyline_serial', ...]
```

### 6.14 `parse_config` — 解析配置

```python
config = b2p.parse_config("config.yaml")
print(f"Analysis name: {config.metadata['analysis_name']}")
print(f"Number of partitions: {len(config.partitions)}")
print(f"Number of calibrations: {len(config.calibrations)}")
print(f"Tree prior: {config.tree_prior_type.value}")
```

### 6.15 `read_sequence` — 读取序列

```python
alignment = b2p.read_sequence("primates.fasta", data_type="nucleotide")
print(f"Number of taxa: {alignment.n_taxa}")
print(f"Number of sites: {alignment.n_sites}")
print(f"Taxon names: {alignment.taxa_names}")
```

### 6.16 模块级便捷函数

凡与 CLI 子命令一一对应的 `Beast2Py` 类方法都有对应的模块级函数，无需创建实例即可调用；`generate`、`detect_conflicts`、`generate_sensitivity_xmls` 与 `plot_calibrations` 仅在类上提供：

```python
from beast2py.api import (
    generate_xml,
    quick_generate,
    diagnose,
    validate_xml,
    generate_fingerprint,
    generate_methods,
    generate_pipeline,
    list_models,
    parse_config,
    read_sequence,
)

# 直接调用
xml = generate_xml("config.yaml", output="output.xml")
result = validate_xml("output.xml")
models = list_models()
```

### 6.17 直接使用配置类型

API 同时提供所有配置数据类，可用于程序化构建配置。`read_sequence` 返回由 `Sequence` 对象构成的 `Alignment`，因此读者最终拿在手里的数据类，都能用函数文档中的名字直接从包根导入：

```python
from beast2py import (
    BEASTConfig,
    Partition,
    SiteModelConfig,
    ClockModelConfig,
    ClockModelType,
    TreePriorType,
    MCMCConfig,
    CalibrationPoint,
    DistributionConfig,
    HyperpriorConfig,
    RealParameter,
    Alignment,
    Sequence,
    read_sequence,
)

# 读取比对文件：数据类型按残基自动推断，与 `beast2py quick` 的默认推断方式相同
alignment = read_sequence("primates.fasta")
print(alignment.data_type, len(alignment.sequences))

# 程序化构建配置
site_model = SiteModelConfig(
    substitution_model={"type": "hky"},
    gamma_categories=4,
    gamma_shape=RealParameter(value=0.5, lower=0.0),
)

clock_model = ClockModelConfig(type=ClockModelType.UCLN)

# ... 构建 Partition 等对象
```

---

## 7. YAML 配置文件完整参考

### 7.1 完整配置模板

下列每个键都属于 schema；某节未列出的键会被拒绝（见[第 22.1 节](#221-严格校验被拒绝的输入及其错误信息)）。

```yaml
# === 元数据 ===
metadata:
  analysis_name: "my_analysis"          # 分析名称（默认 "unnamed_analysis"）
  analysis_description: "分析描述"       # 分析描述（可选）
  author: "你的名字"                     # 作者（可选）
  date: "2026-08-01"                    # 自由文本日期（可选）
  beast2_version: "2.7.8"              # 写入方法学描述的 BEAST2 版本（默认 2.7.8）
  tool_version: "0.3.0"                # Beast2Py 版本（默认取运行中的包版本，0.3.0）
  embed_fingerprint: true              # 此处与 `output` 中均可写；`output` 中的同名键优先

# === 序列数据 ===
alignments:
  - id: "gene1"                         # 比对 ID（必填）
    file: "gene1.fasta"                 # 序列文件路径（相对 YAML 文件）
    format: "auto"                      # 格式：fasta / nexus / auto（默认 auto）
    data_type: "nucleotide"             # 数据类型：nucleotide / aminoacid（默认 nucleotide）

  # FilteredAlignment（密码子分区）。既可以像示例那样先单独声明源比对、再用
  # data_id 指向它（此处就是这种写法），也可以把 `file` 与 `filter` 一起给出、
  # 并用 `data_id` 指明源。filter 不得指向自身所在比对的 id，
  # 且被引用的源必须先于过滤器声明。
  - id: "codon3"
    data_id: "gene1"                    # 源比对 ID（使用 filter 时必填）
    filter: "3::3"                      # BEAST2 filter 语法，位点编号从 1 开始
    data_type: "nucleotide"

# === 分区配置 ===
partitions:
  - id: "gene1"                         # 分区 ID（必填，需与比对 ID 匹配）
    site_model:
      substitution_model:
        type: "hky"                     # 模型类型（见第 8 节）
        # 模型特定参数（见第 8 节）
      gamma_categories: 4               # Gamma 速率类别数（0=无，默认 0）
      gamma_shape:                      # Gamma 形状参数；仅当 gamma_categories > 1 时允许
        value: 0.5
        lower: 0.0
        estimate: true                  # 是否估计（默认 true）
      proportion_invariant:             # 不变位点比例（可选）
        value: 0.01
        lower: 0.0
        upper: 1.0
        estimate: true
      linked_to: null                   # 与另一个分区共享位点模型（可选）
    clock_model:
      type: "strict"                    # 时钟类型（见第 9 节）
      # 时钟特定参数（见第 9 节）
      linked_to: null                   # 链接到另一个分区的时钟（可选）
    tree: "shared"                      # 仅接受 "shared"，其他取值一律拒绝

# === 末端日期（可选） ===
tip_dates:
  enabled: false                        # 是否启用（默认 false）
  trait_name: "date-forward"            # date-forward / date-backward（不接受其他取值）
  units: "year"                         # year / month / day / coordinate
  dates:                                # 必须覆盖每个分区的每一个分类单元
    taxonA: 2000
    taxonB: 2005
  # file: "tip_dates.csv"              # 替代/额外来源：两列 CSV 文件

# === 树先验 ===
tree_prior:
  type: "yule"                          # 树先验类型（见第 10 节）
  # 树先验特定参数（见第 10 节）

# === 校准点 ===
calibrations:
  - name: "humanChimpMRCA"              # 校准点名称（必填）
    taxa: ["human", "chimp"]            # 分类单元列表（null=根节点）
    monophyletic: true                  # 是否强制单系（默认 true）
    distribution:
      type: "normal"                    # 分布类型（见第 11 节）
      parameters: {mean: 6.0, sigma: 0.5}  # 分布参数（会做值域校验）
      offset: 0.0                       # 偏移量（默认 0.0）
      hyperpriors:                      # 超先验（可选）；键必须是
        mean:                           # 上面那个分布的参数
          type: "uniform"
          parameters: {lower: 0.0, upper: 20.0}
    use_originate: false                # 是否使用 stem 节点（默认 false）
    tipsonly: false                     # 仅末端校准（默认 false）
    provenance:                         # 溯源元数据（可选）
      source: "other"                   # 来源类型：fossil / biogeographic / secondary / other
      reference: "Synthetic example data; no publication source"
      calibration_type: "soft"          # soft / hard
      original_age_min: 5.0             # 原始最小年龄
      original_age_max: 6.0             # 原始最大年龄
      notes: "虚拟示例描述"

# === 校准方法 ===
calibration_method: "mrca_prior"        # mrca_prior / calibrated_yule（默认 mrca_prior）

# === 参数先验（可选；`priors:` 作为同义键同样接受） ===
parameter_priors:
  - parameter: "birthRate"              # 参数名或别名（见第 10 节）
    distribution:
      type: "uniform"
      parameters: {lower: 0.0, upper: 1000.0}

# === MCMC 设置 ===
mcmc:
  type: "standard"                      # standard / nested_sampling（默认 standard）
  chain_length: 10000000                # 链长度，必须 > 0（默认 10000000）
  pre_burnin: 0                         # 预烧入（默认 0，须 < chain_length）
  store_every: 10000                    # 检查点间隔，按代数计；
                                        # 缺省随链长伸缩 max(1, chain_length//10)；-1 关闭
  sample_from_prior: false              # 是否仅从先验采样（默认 false）
  seed: 1                               # 会被接受并做值域校验，但**不**写入 XML：
                                        # BEAST2 的 MCMC 没有 `seed` 输入，
                                        # 种子由 `beast -seed N` 指定
  threads: 4                            # 生成的 Snakemake/Nextflow
                                        # 流程中的 `beast -threads N`；
                                        # 正整数，默认 4；
                                        # 可用 `pipeline --threads` 覆盖；
                                        # 不进入指纹（只调度，不改变分析）
  # Nested Sampling 参数（type=nested_sampling 时）：
  particle_count: 1                     # 粒子数（默认 1）
  sub_chain_length: 10000               # 子链长度（默认 10000）

# === 日志器 ===
loggers:
  trace_log:
    file_name: "output.$(seed).log"     # 日志文件名（支持 $(seed) 宏，由 BEAST2 在运行时展开）
    log_every: 1000                     # 记录间隔
  tree_log:
    file_name: "output.$(seed).trees"
    log_every: 1000
  screen_log:
    log_every: 10000                    # 屏幕日志间隔

# === 初始化 ===
initialization:
  tree_type: "random"                   # random / upgma / newick（默认 random）
  newick_file: null                     # newick 类型时指定树文件

# === 算子权重（可选覆盖） ===
operator_weights:
  tree_scaler: 3.0
  uniform: 30.0
  # ... 其他算子（自由映射；键名不做 schema 检查）

# === 校准诊断设置（可选） ===
diagnostics:
  prior_similarity: false               # 描述性报告；默认关闭
  similarity_measure: relative          # relative / absolute / both
  similarity_threshold: 0.05            # prior_similarity 为 true 时必填；未经校准，需自行选择并说明依据
  strict_distributions: false           # true = 无 offset 的 Beta/Poisson/OneOnX 升级为错误

# === 输出设置 ===
output:
  file: "output.xml"                    # 输出 XML 文件路径（默认 output.xml）
  embed_fingerprint: true               # 是否在 XML 中嵌入指纹注释（默认 true）
```

### 7.2 配置参数说明

**RealParameter 格式：** 许多参数接受 `RealParameter` 格式，可以是简单标量或完整字典：

```yaml
# 简单标量
clock_rate: 1.0

# 完整字典
clock_rate:
  value: 1.0        # 参数值
  lower: 0.0        # 下界（可选）
  upper: 10.0       # 上界（可选）
  dimension: 1      # 维度（默认 1）
  estimate: true    # 是否估计（默认 true）
```

**边界是覆盖项，而非必填项。** 不写 `lower`/`upper` 时，生成器按参数的统计角色补默认支撑集（`model.py::PARAM_SUPPORT`）：频率与概率 `[0, 1]`，速率与群体大小 `> 0`，计数与组大小 `>= 1`，`growth_rate` 等有符号量不设界。写出的 `lower`/`upper` 会替换默认值。解析阶段会拒绝两类输入：`value` 落在结果区间之外，`lower >= upper`。

**`estimate: false` 对每一类参数都真正生效** —— 替换模型速率、碱基频率、gamma 形状、不变位点比例、时钟速率、`ucld.mean` 与 `ucld.stdev`。生成器把固定参数以内联形式写出（`<parameter estimate="false">`），因此它不会成为状态节点，不会获得算子，也不会出现在轨迹里。

如果又为该参数写了 `parameter_priors` 条目，该先验就指向一个不存在的目标，解析器会拒绝这次运行——这正是设计目的：把先验删掉。

```yaml
substitution_model:
  type: "hky"
  kappa: {value: 2.0, estimate: false}   # 固定：无 kappaScaler、无轨迹列
```

**布尔值** 必须是真正的 YAML 布尔，或 `true/false/yes/no/on/off/1/0` 之一。解析器接受加引号的形式，并按字面含义解析。Python 中 `bool("false")` 为 `True`，因此加引号的形式按字面文本读取、不做布尔强转：加引号的 `"false"` 按 false 解析，解析器会拒绝 `"nope"` 这类含糊值。

---

## 8. 替换模型

### 8.1 核苷酸替换模型

表中的“参数”一列，列出每个模型在 `substitution_model:` 内**唯一**接受的键（除 `type` 之外，使用频率的模型还可带 `frequencies`）。任何其他键——例如在不容纳该键的模型上写 `rates`——解析器一律拒绝。

| 模型 | 配置名 | 参数 | 描述 |
|---|---|---|---|
| Jukes-Cantor | `jc69` | （无） | 等速率、等频率的最简模型；spec `JukesCantor` |
| HKY | `hky` | `kappa` | 转换/颠换偏倚模型 |
| TN93 | `tn93` | `kappa1`、`kappa2` | 两个转换速率 |
| GTR | `gtr` | `rateAC`、`rateAG`、`rateAT`、`rateCG`、`rateCT`、`rateGT`（或 `rates`） | 通用时间可逆模型 |
| SYM | `sym` | 六个 `rate*` 键（或 `rates`） | 对称模型：六个自由交换率、**碱基频率相等**——需显式指定，见下方注记 |
| TIM | `tim` | `rateAG`、`rateCT`、`rateTransversions1`、`rateTransversions2` | 转换模型（两个相等的颠换率 ×2） |
| TVM | `tvm` | `rateAC`、`rateAT`、`rateCG`、`rateGT`、`rateTransitions` | 颠换模型（四个自由颠换率 + 一个共享转换率） |

**`rates:` 仅是 GTR/SYM 的便捷写法。** `rates:` 必须按 `rateAC rateAG rateAT rateCG rateCT rateGT` 的顺序列出**恰好六个**值，且不能与显式命名的 `rate*` 键混用，否则展开时会静默覆盖其中一项。长度不是六的向量一律报错，既不会补 1.0，也不会被截断。

TIM 与 TVM 施加的是速率**等式约束**，六个自由速率向量无法表达，因此在这两个模型上写 `rates` 时，解析器会报错，并给出应改用的参数名。

```yaml
# 用向量写法指定 GTR
substitution_model:
  type: "gtr"
  rates: {value: "1.0 4.0 1.0 1.0 4.0 1.0", lower: 0.0}
  frequencies: {mode: "estimated", value: 0.25, dimension: 4}

# 用向量写法指定 SYM
substitution_model:
  type: "sym"
  rates: {value: "1.0 4.0 1.0 1.0 4.0 1.0", dimension: 6, lower: 0.0}

# 用 TIM 自身的参数（见 examples/config_subst_tim.yaml）
substitution_model:
  type: "tim"
  rateAG: {value: 4.0, lower: 0.0}
  rateCT: {value: 4.0, lower: 0.0}
  rateTransversions1: {value: 1.0, lower: 0.0}
  rateTransversions2: {value: 1.0, lower: 0.0}
  frequencies: {mode: "empirical"}

# 用 TVM 自身的参数（见 examples/config_subst_models.yaml）
substitution_model:
  type: "tvm"
  rateAC: {value: 1.0, lower: 0.0}
  rateAT: {value: 1.0, lower: 0.0}
  rateCG: {value: 1.0, lower: 0.0}
  rateGT: {value: 1.0, lower: 0.0}
  rateTransitions: {value: 4.0, lower: 0.0}
```

**平衡频率（`frequencies:`）。** 频率只适用于需要频率的核苷酸模型（`hky`、`tn93`、`gtr`、`sym`、`tim`、`tvm`）；`jc69` 与氨基酸矩阵自带频率。共有四种显式模式：

| `mode` | 产出的 XML | 含义 |
|---|---|---|
| `estimated`（默认） | `<frequencies frequencies="@…freqParameter">` + 状态节点 | 自由概率向量，归一化到和为 1，参与采样并记录 |
| `fixed` | `<frequencies><parameter estimate="false" value="…"/></frequencies>` | 生成器把用户向量原样写出，置于状态空间之外，既不采样也不记录 |
| `uniform` | `<frequencies spec="Frequencies" data="@aln" estimate="false"/>` | BEAST2 的“字符均匀分布”频率 |
| `empirical` | `<frequencies spec="Frequencies" data="@aln" estimate="true"/>` | BEAST2 依据比对计数得到的频率 |

> **为何需要 `mode`。** 在 BEAST2 中，`<frequencies estimate="false">` 的含义是*字符均匀分布*，**不**表示“用我给的数值”，因此要写自己的数值就必须有显式表达的方式。

> **请明确表达意图。** `mode: fixed` 写出你的向量，`mode: uniform` 向 BEAST2 索取等频率，`mode: empirical` 让 BEAST2 计数。`uniform` 与 `empirical` 需要 `data_id` 指向比对。`fixed`/`estimated` 向量必须是合法概率向量：逐项大于 0、长度匹配 `dimension`、和为 1（容差 2%，随后再归一化为严格等于 1）。

> **为向后兼容，** 未显式给 `mode` 而在向量上写 `estimate: false` 时，解析器会把它读作 `mode: fixed`。

> **SYM 的注意事项。** SYM *就是*“碱基频率相等的 GTR”，但生成器不会主动替你施加这一约束：没有任何 `frequencies:` 块时，它产出的是一个自由的（被估计的）频率向量，于是模型实际上成了 GTR。若要得到 `examples/config_subst_sym.yaml` 那样的等频率 SYM，请写 `frequencies: {mode: uniform}`。

### 8.2 氨基酸替换模型

| 模型 | 配置名 | 描述 |
|---|---|---|
| WAG | `wag` | WAG 矩阵 |
| JTT | `jtt` | JTT 矩阵 |
| Dayhoff | `dayhoff` | Dayhoff 矩阵 |
| BLOSUM62 | `blosum62` | BLOSUM62 矩阵 |
| CPREV | `cprev` | CPREV 矩阵 |
| MTREV | `mtrev` | MTREV 矩阵（线粒体） |

```yaml
substitution_model: {type: "wag"}
```

这些都是自带经验平衡频率的 `EmpiricalSubstitutionModel` 实例，因此既不生成 `<frequencies>` 元素，也不接受任何 `frequencies:` 块。

每个模型在解析阶段都做三方交叉校验：声明的 `data_type`、模型所属家族，以及比对中*实际观察到*的字符表。因此在核苷酸数据上写 `wag`、在氨基酸数据上写 `hky`、或对一份只含 `A C G T` 的文件声明 `data_type: aminoacid`，解析器都会报错。错误信息直指问题本身，而不是在离病因很远的地方抛出一个 BEAST2 解析错误。

```yaml
# 氨基酸数据：比对必须如此声明，且只允许氨基酸模型
alignments:
  - id: "protein"
    file: "examples/aminoacid.fasta"     # 10 个分类单元 × 234 个氨基酸
    data_type: "aminoacid"
partitions:
  - id: "protein"
    site_model:
      substitution_model: {type: "jtt"}
      gamma_categories: 4
      proportion_invariant: {value: 0.05, lower: 0.0, upper: 1.0}
```

### 8.3 位点模型选项

位点模型在替换模型之上添加速率异质性：

```yaml
site_model:
  substitution_model: {type: "hky"}
  gamma_categories: 4          # Gamma 速率类别数（0 = 无 Gamma）
  gamma_shape:                 # Gamma 形状参数（需 gamma_categories > 1）
    value: 0.5
    lower: 0.0
    estimate: true             # 估计或固定（默认 true）
  proportion_invariant:        # 不变位点比例（可选）
    value: 0.01
    lower: 0.0
    upper: 1.0
    estimate: true
```

**Gamma+I 组合：** 同时设置 `gamma_categories > 0` 和 `proportion_invariant` 即可实现 Gamma+I 模型。

**`gamma_shape` 的类别数必须大于 1（至少 2 个）。** BEAST2 的 `SiteModel` 把形状输入注明为 `Ignored if gammaCategoryCount 1 or less`，因此在 `gamma_categories <= 1` 时给出 `gamma_shape`，解析器会拒绝。此时被估计的形状参数只是一条纯先验随机游走，对似然毫无贡献，却仍然在轨迹里占一列，容易被误读成“γ 形状参数”。

---

## 9. 时钟模型

| 模型 | 配置名 | 关键参数 | 描述 |
|---|---|---|---|
| 严格时钟 | `strict` | `clock_rate` | 所有分支相同速率 |
| UC 松弛对数正态 | `ucln` | `ucld_mean`、`ucld_stdev` | 不相关松弛对数正态时钟 |
| UC 松弛指数 | `uce` | `ucld_mean`（`ucld_stdev` 会被接受，随后忽略） | 不相关松弛指数时钟 |
| 随机局部时钟 | `rlc` | （自动） | 随机局部时钟模型 |

`ucld_mean` 与 `ucld_stdev` **仅**对 `ucln` 与 `uce` 有效；在 `strict` 或 `rlc` 时钟上写其中之一时，解析器会报错（`… only applies to the ucln/uce clocks; the strict clock has no such parameter`）。UCLN 的速率分布是 `M = 1` 固定、`S = ucld.stdev` 的对数正态；UCE 的速率分布是均值为 1 的指数分布，因此为 `uce` 写出的 `ucld_stdev` 会被解析器接受、随后忽略——它永远到不了 UCE 的先验。

**配置示例：**

```yaml
# 严格时钟
clock_model:
  type: "strict"
  clock_rate: {value: 1.0, lower: 0.0}

# UCLN 松弛时钟 —— 上下界都被兑现，ucld.stdev 因此无从漂移
clock_model:
  type: "ucln"
  ucld_mean: {value: 1.0, lower: 0.0, upper: 10.0}
  ucld_stdev: {value: 0.333, lower: 0.0, upper: 1.0}

# UCE 松弛指数时钟
clock_model:
  type: "uce"
  ucld_mean: {value: 1.0, lower: 0.0}

# 随机局部时钟（速率与指示符状态节点会自动创建）
clock_model:
  type: "rlc"

# 链接到另一个分区的时钟
clock_model:
  linked_to: "gene1"    # 共享 gene1 的时钟模型
```

**注意**

- **生成器会兑现上下界。** `clock_rate`、`ucld.mean`、`ucld_stdev` 与 `gamma_shape` 的 `lower` 和 `upper` 都会传入 XML，因此约束 UCLN 标准差漂移是你写下的 `upper` 的职责，而不是生成器额外施加的某道界。两者都不给时，生成器套用该参数统计角色的内在支撑集，而 `ucld.stdev` 是以 `rate` 角色构建的，其支撑集为 `(0, None)`：该角色只贡献 0 这个下界，所以该状态节点在 0 处有下界、上方不设上界。这是有意为之——`ucld.stdev` 是分支间速率的对数尺度标准差，不是比例；旧的 `(0, 1]` 钳制会拒绝本来完全正常的强速率变异系统发育，现已移除。
- **固定的时钟速率不能是唯一的时间尺度。** `clock_rate: {estimate: false}` 如今同样得到兑现：该参数以 `estimate="false"` 内联写出，离开状态空间、算子集合与轨迹。如果此时没有给出任何校准，绝对时间不可识别，解析器会拒绝这次运行（错误信息见[第 22.1 节](#221-严格校验被拒绝的输入及其错误信息)）。
- **`ucld.mean` 归一化。** UCLN 的 `LogNormalDistributionModel` 带 `meanInRealSpace="true"`（不带 `normalize` 属性），从而保持速率与节点年龄可识别；随机局部时钟是另一个对象：`RandomLocalClockModel` 写出时带 `ratesAreMultipliers="false"`，且完全不带 `normalize` 属性。

---

## 10. 树先验

| 树先验 | 配置名 | 关键参数 | 描述 |
|---|---|---|---|
| Yule | `yule` | `birth_rate` | 纯生过程 |
| CalibratedYule | `calibrated_yule` | `birth_rate` | 集成校准的 Yule 模型 |
| Birth-Death | `birth_death` | `birth_rate`、`death_rate`、`sample_probability`（或 `sampling_rate`） | 生灭过程（Gernhard 2008 参数化） |
| 溯祖（恒定种群大小） | `coalescent_constant` | `pop_size` | 恒定种群大小的溯祖模型 |
| 溯祖（指数增长） | `coalescent_exponential` | `pop_size`、`growth_rate` | 指数增长群体的溯祖模型 |
| Bayesian Skyline | `bayesian_skyline` | （自动计算） | 贝叶斯天际线图 |
| EBSP | `ebsp` | （自动计算） | 扩展贝叶斯天际线图（BEAST 2.7 核心包内置） |
| BD Skyline Serial | `bd_skyline_serial` | `birth_rate`、`death_rate`、`sampling_rate`、`rho` | 分段常量 Birth-Death 天际线，支持序列化取样（需 BDSKY 附加包） |

**允许域（admissible domains）。** 解析阶段会校验以下约束。若不校验，XML 照样写出，只在其后的 BEAST2 内部报错：

- `birth_death` 要求 `0 <= death_rate < birth_rate` **且** `0 < sample_probability <= 1`。`BirthDeathGernhard08Model` 以 `birth - death`（>= 0）与 `death / birth`（< 1）参数化，因此超临界过程（`death_rate >= birth_rate`）在该模型中没有合法状态。错误信息会指向 `bd_skyline_serial`（BDSKY），后者分别估计成种、灭绝与取样率，允许 `death >= birth`。`birth_rate` 与 `death_rate` 也必须一起估计或一起固定，因为只有派生量才作为状态节点存在。
- `bd_skyline_serial` 要求 `birth_rate >= 0`、`death_rate >= 0`，且 `sampling_rate` 与 `rho` 落在 `[0, 1]`。
- `yule`、`calibrated_yule`、`birth_death` 需要 `birth_rate > 0`；溯祖先验需要 `pop_size > 0`。Yule 类先验的 `birth_rate` 是先验自身的参数，对其写 `estimate: false` 时，解析器会报错，而不是静默忽略。
- `coalescent_exponential` 的 `growth_rate` 是*有符号*的（负值表示群体下降），因此不设界，并配一个宽正态默认先验。

**默认先验。** 若某个被估计的连续参数缺少 `parameter_priors` 条目，生成器会为其指定一个弱信息默认先验（`xml_writer.py::_default_prior_element`）：正速率用以初值为中心、分散度较大的对数正态（`M = ln(initial value)`、`S = 2`）；`ucld.stdev` 用 `Normal(均值 0.4, sigma 0.3334)`（BEAUti 惯例），并按参数取值域截断；概率与频率参数用 `Uniform(下界, 上界)`；有符号参数用宽正态。离散状态节点（`IntegerParameter`、`BooleanParameter`）不需要先验。

缺少这一步，`0` 到 `∞` 上的平坦先验就是非正常密度，分析也无法从 XML 重建。

**配置示例：**

```yaml
# Yule 模型
tree_prior:
  type: "yule"
  birth_rate: {value: 1.0, lower: 0.0}

# Birth-Death 模型 —— death_rate 必须严格小于 birth_rate
tree_prior:
  type: "birth_death"
  birth_rate: {value: 1.0, lower: 0.0}
  death_rate: {value: 0.5, lower: 0.0}
  sample_probability: {value: 0.1}

# 溯祖（恒定种群大小）
tree_prior:
  type: "coalescent_constant"
  pop_size: {value: 10.0, lower: 0.0}

# 溯祖（指数增长）：growth_rate 可为负
tree_prior:
  type: "coalescent_exponential"
  pop_size: {value: 10.0, lower: 0.0}
  growth_rate: {value: 0.1}

# Bayesian Skyline
tree_prior:
  type: "bayesian_skyline"

# CalibratedYule（需同时设置 calibration_method）
calibration_method: "calibrated_yule"
tree_prior:
  type: "calibrated_yule"
  birth_rate: {value: 1.0, lower: 0.0}
```

**在 `parameter_priors` 中为参数命名。** `parameter_priors:` 条目按生成器实际构建的状态节点匹配，别名下表：左列是配置中写的名字，右列是 XML 中出现的 id。

| 配置中写 | XML 中的 id |
|---|---|
| `birth_rate` | `birthRate`, `birthDiffRate` |
| `death_rate` | `relativeDeathRate` |
| `sample_probability`, `sampling_rate` | `sampleProbability`, `bdSkylineSamplingRate` |
| `pop_size` | `popSize` |
| `pop_sizes` | `bPopSizes`, `populationSizes` |
| `growth_rate` | `growthRate` |
| `clock_rate` | `clockRate` |
| `ucld_mean` / `ucld_stdev` | `ucld.mean` / `ucld.stdev` |
| `gamma_shape` / `proportion_invariant` | `gammaShape` / `proportionInvariant` |
| `kappa` | `kappa`（任意分区的 `…hky.kappa`） |

无法解析出目标状态节点的先验是**硬错误**，错误信息会列出当前被估计的状态节点，因为这样的先验会静默地永不参与求值。反之亦然：为 `estimate: false` 固定的参数指定先验同样是错误，固定参数时应删掉对应先验。

---

## 11. 校准分布

### 11.1 支持的分布类型

| 分布 | 配置名 | 参数 | 取值约束 | 典型用途 |
|---|---|---|---|---|
| Normal | `normal` | `mean`、`sigma` | `sigma > 0` | 约束良好的对称校准 |
| LogNormal | `lognormal` | `M`、`S`、`mean_in_real_space` | `S > 0`；仅当 `mean_in_real_space: true` 时要求 `M > 0` | 右偏校准（化石数据常用） |
| Uniform | `uniform` | `lower`、`upper` | 两者必填，且 `lower < upper` | 硬边界约束 |
| Exponential | `exponential` | `mean` | `mean > 0` | 最小年龄约束 |
| Gamma | `gamma` | `alpha`、`beta` | 两者均大于 0 | 灵活偏态分布 |
| Beta | `beta` | `alpha`、`beta` | 两者均大于 0 | 有界分布 |
| Laplace | `laplace` | `mu`、`scale` | `scale > 0` | 更重尾的对称分布 |
| InverseGamma | `inverse_gamma` | `alpha`、`beta` | 两者均大于 0 | 正实数上的右偏分布 |
| OneOnX | `one_on_x` | （无） | — | 尺度不变先验 |
| Poisson | `poisson` | `lambda` | `lambda > 0` | 计数数据 |
| ChiSquare | `chi_square` | `dof` | `dof > 0`（写入 BEAST2 的 `df` 输入） | 卡方分布 |

`uniform` 要过两道检查。参数本身必须满足 `lower < upper`（加上 `offset` 之后仍然成立），因为上下界颠倒的 `Uniform` 在整个支撑上密度为 0；`provenance.original_age_min` 也不得大于 `original_age_max`。

对 `lognormal` 而言，`M` 默认是**对数尺度**上的均值（中位数等于 `exp(M)`）。只有设置 `mean_in_real_space` 时 `M` 才是真实空间均值，此时 `M` 必须为正。

**配置示例：**

```yaml
# Normal 分布
distribution:
  type: "normal"
  parameters: {mean: 6.0, sigma: 0.5}

# LogNormal 分布（M 为 log 空间均值）
distribution:
  type: "lognormal"
  parameters: {M: 1.0, S: 0.5, mean_in_real_space: false}
  offset: 12.0    # 分布从 12.0 Ma 开始

# LogNormal 分布（mean_in_real_space=true 时 M 为真实空间均值）
distribution:
  type: "lognormal"
  parameters: {M: 15.0, S: 0.5, mean_in_real_space: true}

# Uniform 分布
distribution:
  type: "uniform"
  parameters: {lower: 20.0, upper: 40.0}

# Exponential 分布
distribution:
  type: "exponential"
  parameters: {mean: 5.0}

# Gamma 分布
distribution:
  type: "gamma"
  parameters: {alpha: 2.0, beta: 0.5}
```

### 11.2 Offset 支持

所有分布支持 `offset` 属性，用于平移分布原点。这在校准点有最小年龄约束时非常有用：

```yaml
distribution:
  type: "lognormal"
  parameters: {M: 1.0, S: 0.5}
  offset: 12.0    # 分布从 12.0 Ma 开始，即实际年龄 = offset + LogNormal(M, S)
```

注意：`offset` 是**平移**，本身并不自动构成硬下界：`Normal(0, 1)` 加 `offset: 5` 后仍约有一半质量低于 5。只有当分布自身的支撑本就以 0 为下界（LogNormal、Exponential、Gamma 等）、且 offset 落在支撑下缘处时，正 offset 才构成真正的最小年龄先验。其它带 offset 的分布应按普通的平移先验对待，而不是硬最小值。

### 11.3 超先验

校准分布参数本身可以设置先验分布（超先验）：

```yaml
calibrations:
  - name: "humanChimpMRCA"
    taxa: ["human", "chimp"]
    distribution:
      type: "normal"
      parameters: {mean: 6.0, sigma: 0.5}
      hyperpriors:
        mean:
          type: "uniform"
          parameters: {lower: 0.0, upper: 20.0}
        sigma:
          type: "uniform"
          parameters: {lower: 0.0, upper: 5.0}
```

每个超先验的键都必须是其所属分布的参数名：在 `normal`（参数为 `mean` 与 `sigma`）上写 `hyperpriors: {mu: …}`，解析器会拒绝。超先验自身的参数与任何校准分布一样接受值域检查。超先验会把该参数变成一个被估计的状态节点，这正是生成器同时为它配上算子与 `Prior` 的原因。

### 11.4 校准点溯源元数据

每个校准点可附加溯源元数据（`provenance`），用于记录化石来源和校准类型：

```yaml
provenance:
  source: "other"               # 来源类型：fossil / biogeographic / secondary / other
  reference: "Synthetic example data; no publication source"
  calibration_type: "soft"      # soft（软边界）/ hard（硬边界）
  original_age_min: 5.0         # 原始最小年龄
  original_age_max: 6.0         # 原始最大年龄
  notes: "虚拟示例描述"          # 自由文本说明
```

**记录与先验不得互相矛盾。** 解析器会把 `original_age_min` / `original_age_max` 与所用先验的 95% 区间交叉核对（区间由工具自带的 `compute_distribution_stats` 计算，`offset` 已计入）：

| 情形 | 结果 |
|---|---|
| `calibration_type: hard` 且先验 95% 区间完全落在记录年龄之外 | **错误** —— 硬边界校准必须真正包含它声称施加的年龄 |
| `calibration_type: soft` 且同样的不匹配 | **警告** —— 这是合理的：软边界本就刻意把质量放到化石下限之下（例如 2.5% 分位恰落在硬最小值处的对数正态），但应在方法学正文中说明 |
| `original_age_min > original_age_max` | **错误** |

```text
Calibration 'root': provenance records an original minimum age of 20.0 but the 95%
interval of the normal prior is [4.02, 5.98], i.e. entirely younger than the fossil.
A hard-bound calibration must contain the age it claims to enforce; either change
calibration_type to soft (with a soft-bound distribution) or move the prior.
```

### 11.5 校准点其他选项

```yaml
calibrations:
  - name: "rootCalibration"
    taxa: null                    # null 表示根节点校准
    monophyletic: true            # 强制单系约束（默认 true）
    use_originate: true           # 使用 stem 节点（originate）而非 MRCA
    tipsonly: false               # 是否仅末端校准（默认 false）
```

### 11.6 延伸阅读

- [CladeAge](https://github.com/BEAST2-Dev/cladeage)（BEAST2 附加包）：基于 Birth-Death 速率与化石首现年龄，通过模拟生成校准密度。它是手工挑选 Normal/LogNormal 参数之外的另一种校准先验来源。
- [FossilCalibrations](https://fossilcalibrations.org)：精心整理的化石校准数据库；其 DOI 与年龄范围字段可直接对应上文的 `provenance` 元数据块。

---

## 12. 多分区分析

### 12.1 多个序列文件

使用多个独立的序列文件作为不同分区：

```yaml
alignments:
  - id: "gene1"
    file: "gene1.fasta"
    data_type: "nucleotide"
  - id: "gene2"
    file: "gene2.fasta"
    data_type: "nucleotide"

partitions:
  - id: "gene1"
    site_model:
      substitution_model: {type: "hky"}
    clock_model:
      type: "ucln"
      ucld_mean: {value: 1.0}
      ucld_stdev: {value: 0.333}
    tree: "shared"
  - id: "gene2"
    site_model:
      substitution_model: {type: "gtr"}
    clock_model:
      linked_to: "gene1"    # 与 gene1 共享时钟模型
    tree: "shared"
```

**所有比对必须使用同一套 taxa。** Beast2Py 为每条比对、每个分区装配**一棵共享树**，
而这棵树只有一套 `TaxonSet`。因此上面的 `gene1.fasta` 与 `gene2.fasta` 必须包含完全
相同的 taxa 名称。若不一致，解析器会拒绝该配置，并分别列出两边的差异：第一份比对有、
出错的那份缺失的 taxa，以及出错的那份额外携带的 taxa：

```text
Configuration error: Alignments do not share a taxon set: alignment 'gene2' (partition
'gene2') has missing gorilla; unexpected gibbon. The reference alignment 'gene1' has
[gorilla, human, chimp, ...]. Beast2Py assembles every alignment and partition on one
shared tree, so that tree's TaxonSet is this single common taxon set and cannot be chosen
per alignment; BEAST2 would otherwise reject the analysis later with 'Could not find
sequence ... in the alignment'. Give every alignment exactly the same taxon names, or run
one analysis per taxon set.
```

若不同比对确实覆盖不同的 taxa 集合，请把它们拆成独立分析：每个 taxa 集合一份配置，
而不是硬塞进同一棵共享树。

### 12.2 密码子分区

使用 `FilteredAlignment` 实现密码子分区，基于同一序列文件的不同位点子集：

```yaml
alignments:
  - id: "alignment"
    file: "coding.fasta"
    data_type: "nucleotide"
  - id: "codon12"
    data_id: "alignment"       # 引用源比对（必填）
    filter: "1::3,2::3"        # 密码子第 1、2 位
    data_type: "nucleotide"
  - id: "codon3"
    data_id: "alignment"
    filter: "3::3"             # 密码子第 3 位
    data_type: "nucleotide"

partitions:
  - id: "codon12"
    site_model:
      substitution_model: {type: "hky"}
      gamma_categories: 4
    clock_model:
      type: "ucln"
      ucld_mean: {value: 1.0}
      ucld_stdev: {value: 0.333}
    tree: "shared"
  - id: "codon3"
    site_model:
      substitution_model: {type: "gtr"}
      gamma_categories: 4
    clock_model:
      linked_to: "codon12"    # 共享 codon12 的时钟
    tree: "shared"
```

**Filter 表达式语法。** 表达式遵循 BEAST2 自身的 `FilteredAlignment` 语法，坐标为 **1-based**（从 1 开始计数）。表达式是一个逗号分隔列表：

| 形式 | 含义 |
|---|---|
| `N` | 单个位点 |
| `from-to` | 闭区间；空的 `from` 表示第 1 位，空的 `to` 表示最后一位 |
| `from-to\step` | 同一区间，每隔 `step` 个取一位 |
| `from:to:step` | 迭代器；`from:to:` 或 `from::step` 让空部分取默认值 |

于是 `1::3,2::3` 选出位点 1、2、4、5、7、8，依此类推（密码子第 1、2 位），`3::3` 选出位点 3、6、9，依此类推（密码子第 3 位）。解析器会针对源比对逐项校验范围，以下情况都会报错，并指名违规项：无法解析的项、`step < 1`、超出比对长度的坐标、不选出任何位点的表达式。

**声明 filter 时 `data_id` 必填。** `data_id` 指向的源比对必须已先声明，且不得是过滤器比对自身：指向自身 id 会产出 `data="@self"` 并丢弃全部序列数据。

上面的写法——源比对声明一次，每个被过滤分区用 `data_id` 指向它——正是 `examples/config_multi_partition.yaml` 与 `examples/config_advanced.yaml` 的用法，也正是让数据的未过滤副本恰好在 XML 中出现一次的机制。被过滤的比对若省略 `data_id`，解析器会报错（`… has a filter but no data_id: it would reference itself and lose all sequence data`）。

**两个分区不得覆盖同一批位点。** 解析器现在会拒绝同一份 FASTA 以两个 id 声明两次、并各建一个 `TreeLikelihood`：`_validate_partition_site_coverage` 抛出 `ConfigError: Partitions 'a1' and 'a2' both draw on the same sequence data (examples/primates.fasta) and share 898 site(s) …`，且不写出任何文件。这样的后验会是两个相同似然之积——把同一批 898 个位点计算两次，后验被平方而过度自信，而不是更尖锐。模型比较应拆成多次运行（每份配置一个候选模型，如 `examples/config_subst_jc69.yaml`、`config_subst_sym.yaml`、`config_subst_tim.yaml`、`config_subst_models.yaml`），分区分析则使用互不相交的 filter。

### 12.3 模型链接规则

- **`clock_model.linked_to: "partition_id"`**：该分区共享另一个分区的时钟模型。
- **`site_model.linked_to: "partition_id"`**：该分区共享另一个分区的位点模型（见 `config_advanced.yaml` 示例）。未指定时每个分区拥有独立的位点模型。
- `linked_to` 的值必须指向另一个已存在的分区——自链接与未知 id 都是错误。

### 12.4 拓扑：只组装一棵链接树

**`tree: "shared"` 是唯一合法取值。** 逐分区或独立拓扑尚未实现，因此解析阶段会直接拒绝该设置，而不是解析、存储之后再静默忽略：

```text
Partition 'codon3': tree: 'separate' requests a tree other than the shared one, but
Beast2Py assembles every partition on a single linked topology (per-partition /
unlinked trees are not implemented). Silently falling back to the shared tree would
turn an intended *BEAST-style multi-locus analysis into a fully linked one, so this
is an error. Remove the 'tree' key to analyse the shared topology, or run one
analysis per independent partition.
```

`tree: <某个 partition id>` 同样会遭到拒绝，错误信息一致。需要注意的后果是：本版本的多基因座分析假定单棵共享的物种树/基因树，每个分区的松弛时钟也索引同一棵树。由于这棵树只有一套 `TaxonSet`，每条比对、每个分区还必须命名**完全相同的 taxa**；不一致的配置会被拒绝，并列出缺失与多余的 taxa（见[第 12.1 节](#121-多个序列文件)），taxa 集合不同的数据请拆成独立分析。独立基因树（`*BEAST`、StarDivergence 用例）在本版本中尚未支持。

---

## 13. 末端日期

末端日期（Tip Dates）用于末端采样时间各不相同的分析，如传染病传播研究。

```yaml
tip_dates:
  enabled: true
  trait_name: "date-forward"    # date-forward 或 date-backward，别无其他
  units: "year"                # year、month、day 或 coordinate
  dates:                        # 每个分类单元一项——覆盖率必须完整
    sample_2020: 2020
    sample_2019: 2019
    sample_2018: 2018
  # 替代/额外来源：两列 taxon,date 的 CSV
  # file: "tip_dates.csv"
```

**现已在解析阶段强制的规则**

- **完整覆盖。** `dates` 必须覆盖每个分区的每个分类单元。BEAST2 会把未定年的末端视为在时刻 0 采样，因此只给出部分映射时，缺失的支系就变成了同时刻采样的样本。解析器如今会准确报出缺失的分类单元（`tip_dates.dates covers 9 of 12 taxa; these are missing: …`），也会拒绝比对中不存在的分类单元。
- **`trait_name` ∈ {`date-forward`、`date-backward`}。** `date-forward` 表示从最早采样点向前计数（0 表示最古老样本），`date-backward` 从最晚采样点向后计数（0 表示最新样本）。其他取值现在一律在解析阶段被拒绝，根本不会产出 XML；在这一校验存在之前，它确实会产出合法 XML，但 BEAST2 不把它当作日期读取，分析就按同时刻采样运行。解析器会拒绝 `date_backward`（下划线写法），并在错误信息里列出合法名。
- **`units` ∈ {`year`、`month`、`day`、`coordinate`}。**
- **日期必须为数值。** CSV 中第二列若非数值，解析器会报错（表头行除外）。
- **保持单一时间轴。** `units` 和末端数值必须与校准共用同一时间轴。`units: year` 且日期为 0-20，旁边却是一个以 Ma 计的根校准，两者就相差六个数量级。要么全部用年表达（并相应缩放时钟速率，例如 2 × 10⁻³ subs/site/Myr = 2 × 10⁻⁹ subs/site/year），要么全部保持 Ma。

**会产出什么。** 启用末端日期后，生成器把 `TraitSet` 挂到树上，*并*为已定年的末端产出一个 `TipDatesRandomWalker` 算子，无需任何 `tipsonly` 校准。该算子之所以不受 `tipsonly` 校准门控，是因为一旦那样门控，常见的 BEAUti 式“日期是性状而非校准”配置就会产出一个没有任何算子会移动的 `TraitSet`，运行返回一棵看起来已定年、实际未定年的树。

该算子只覆盖日期非零的末端。若全部末端都在同一时刻采样，就没有可移动的日期，也就不会产出 `TipDatesRandomWalker`——`examples/config_tip_dates.yaml` 正是这种情况，它的 12 个灵长类皆为现生样本。非零情形由 `tests/fixtures/coverage/config_tip_dates_nonzero.yaml` 覆盖：它设置 `units: year`，并在 `taxonA`–`taxonD` 四个分类单元上给出 0/500/1000/2000；其生成的 XML 中恰好有一个 `TipDatesRandomWalker`，覆盖日期非零的那三个末端。

**`trait_name` 的语义：** `date-forward` 表示日期随样本年龄从最老的样本起递增；`date-backward` 表示取值是相对最晚样本往回的距离，因此 0 = 最年轻的末端（这正是 BEAUti 的 “Tip dating” 选项卡产出的形式）。

---

## 14. 校准诊断

### 14.1 诊断概述

校准诊断是 Beast2Py 的核心创新功能，包含三个子模块：冲突检测器（`ConflictDetector`）、敏感性分析器（`SensitivityAnalyzer`）和可视化生成器（`VisualizationGenerator`）。

### 14.2 冲突检测

冲突检测器分析校准点对，只依据拓扑与时间顺序判定三类结构问题：

**同一节点冲突（`same_node`）：** 两个校准挂在同一节点上。同一分类单元集合上的相同分布是重复（warning）；两个分布的支撑没有正测度的交集（例如 `Uniform(1,2)` 与 `Uniform(2,3)` 只在单点相接）是结构性矛盾（error）；95% 区间互不相交但支撑仍重叠的情形只是强烈的先验张力（warning），其乘积密度仍可归一化，不是不可能的节点；同一分类单元集合上的 crown 与 stem 校准是父子关系，因此按嵌套配对比较，而不是当作重复。

**时间一致性冲突（`temporal`）：** 对于严格嵌套的分类单元集合（A 是 B 的真子集），检测器先检查父支系（B）是否被校准得比子支系（A）更老，并依据每个校准的 crown/stem 设定先解析出它作用的节点，再比较 95% HPD 区间：当父节点的 95% HPD 上界年轻于子节点的 95% HPD 下界——这两个区间没有任何树能同时满足——时报告 `error`。区间重叠不构成矛盾，不报告——即便父节点均值更年轻也不报告：长尾的柔性父先验均值更年轻仍可能完全兼容，报告它只会造成误报。父节点为 crown、子节点为 stem 时无法由包含关系判定顺序，报告 `unchecked`。

**单系性冲突（`topology`）：** 检测有交集但不嵌套的分类单元集合。若两个校准都强制单系约束，这样的拓扑就不可能存在，检测器报告错误。

**先验相似度是描述性的，不是冲突。** 两个独立支系完全可以有相似的年龄先验；相似密度并不说明化石信息冗余，也不构成合并或删除校准的理由。因此该报告**默认关闭**。只有在显式给出 `similarity_threshold` 时，检测器才把低于阈值的配对列为 `prior_similarity`，严重度为 `info`；它不给出行动建议，也绝不阻断语义检查。工具不提供经过校准的默认阈值。见[第 14.9 节](#149-diagnostics-块)。

#### 语义检查判定什么、不能判定什么

语义检查读的是配置而不是样本轨迹。`generate`、`quick`、`diagnose` 的输出与 HTML 报告都会打印这条边界，其唯一来源是 `beast2py/diagnostics.py` 中的 `DETECTABLE_CHECKS`、`NOT_DETECTABLE_CHECKS`、`PRIOR_LAYERS`：

| 语义检查能判定 | 语义检查不能判定，因而“通过”并不排除以下各项 |
| --- | --- |
| 同一节点上互不相容或重复的一对校准 | 树先验、拓扑约束与其余校准造成的**有效边缘先验扭曲** |
| 嵌套配对中父先验整体更年轻 | **后验主导**——判定它需要似然与配对的后验轨迹 |
| 任何有根树都无法同时满足的单系声明集合 | **MCMC 不收敛**、混合不良、ESS 不足 |
| 语义非法的组合（根 + originate、tipsonly + originate、超支撑集或非有限参数） | **数据不足以约束某节点**——这是比对与模型的性质 |

表格所依据的四种分布彼此不同，各处使用同一名称：

- **指定边缘先验**——YAML 里写下的分布，也是语义检查唯一能看到的；
- **有效边缘先验**——该节点在树先验、拓扑约束与其余校准共同作用后实际抽样的边缘分布，只能靠运行仅先验链观察（第 14.3 节）；
- **联合有效先验**——两个及以上节点年龄的联合分布；一条轨迹的一列只是一个边缘，联合分布需要同一轨迹里的联合样本，而不是把各列边缘拼起来；
- **后验**——似然作用之后的分布；Beast2Py 不带数据运行 MCMC，也不估计它。

无法评估的配对计为 `unchecked`，绝不写成通过：分位数未定义的分布（`OneOnX`）、无法判定的 crown/stem 关系，或仅凭分类单元集合的包含关系无法确定的单系交集。

### 14.3 敏感性分析

敏感性分析器生成 N+1 个仅先验采样 XML（N 为校准点数量）：一个包含完整校准集的版本，以及 N 个留一法版本（逐个移除每个校准点）。用户用 BEAST2 运行这些 XML，比较完整运行与每个留一法运行的树高和各校准节点年龄分布。由于这些链是从先验采样，该比较衡量的是每个校准对**有效边缘先验**的影响，而不是对后验的影响：其中不涉及似然，因此不能用来证明后验主导。链长、抽样间隔、burn-in 与 ESS 判据需由用户在运行前设定并随结果报告，生成器不代替你决定运行长度。（提示：仅先验采样本身是 BEAST2 的内置能力，对任意 XML 都可用 `beast -sampleFromPrior` 启用；敏感性分析器自动化的是 N+1 留一法设计。）这些文件落在报告 `diagnostics/` 目录下的 `sensitivity/` 子目录里；指定 `--sensitivity-xml-dir` 时，落在该目录的 `sensitivity/` 子目录里。

#### 把运行结果读回来：`prior-summary`

生成的 XML 在运行之前只是一份设计。`prior-summary` 是与之配套的结果读取命令：它按**列名**（而非列序）解析 BEAST2 的 `.log` 文件，应用 burn-in，报告树高与各校准节点的中位数、95% HPD 区间与有效样本量；加上 `--reference` 后还会报告某个留一法场景相对完整校准集移动了多少，包括区间宽度比。

```bash
# 一个留一法场景对照完整校准集。without_cladeA 运行不会记录 cladeA
# （其 MRCAPrior 已随校准一并移除），所以请读取仍然存在的列——树高，
# 以及校准被保留的节点；被移除节点的年龄需从 .trees 文件中提取
# （例如用树注释工具），不能从这份日志读取。
beast2py prior-summary \
    --trace runs/without_cladeA/without_cladeA.$(seed).log \
    --reference runs/full_calibration/full_calibration.$(seed).log \
    --column treeHeight --column cladeB \
    --label without_cladeA \
    --burn-in-fraction 0.1 --ess-min 200 --out results/without.tsv

# 合并同一场景的两条独立链
beast2py prior-summary --trace run1.log --trace run2.log --column treeHeight
```

它会拒绝什么，以及原因：

- **缺失的列是错误，不是零。** 留一法运行不再记录被移除校准所对应节点的列（其 `MRCAPrior` 已从 XML 中删除），因此请求该列会以退出码 2 失败，而不是报出一个从未被抽到的数值；
- **非数值单元格、残缺行、重复 sample id 都会让读取失败。** 重复 id 意味着两条链被串进了同一个文件——请保持分开，并用重复的 `--trace` 传入；只有在列集合相同、长度相等时才会合并；
- **低于 ESS 判据的行照样打印**，标注 `converged=False` 并给出警告。把难看的场景删掉，只会让留一法图从验证变成挑选结果。达到 ESS 判据只是这张表的筛选规则，不能当作链间收敛的证据；
- **合并的多链输入只报告逐链 ESS。** 多次传入 `--trace` 会保留链边界：两条独立链之间的接缝是文件边界，而不是真实的时间转移，因此对合并列给出单链 ESS 会依赖于文件列举顺序。合并行因此只携带各链的 ESS 值，不给合并收敛标签。

相关算式在 `beast2py/trace.py`（`read_trace`、`effective_sample_size`、`hpd_interval`、`prior_shift`），留一法汇总表可以从原始日志重算；`tests/test_trace.py` 用虚拟轨迹验证该算术，因此不依赖任何随仓库分发的实证数据。该命令读取的是仅先验边缘分布：它不估计任何后验，输出里也如此声明。

### 14.4 可视化

可视化生成器使用 matplotlib 创建所有校准分布的密度图，标注 95% HPD 区间（阴影区域）和均值（虚线）。支持 PNG、PDF 和 SVG 输出格式。

### 14.5 HTML 报告

诊断报告以自包含的 HTML 文件形式生成，包含分析概述、校准点摘要表、冲突检测结果表、分布可视化和敏感性分析说明。

### 14.6 CLI 运行诊断

```bash
beast2py diagnose \
    --config config.yaml \
    --report report.html \
    --sensitivity \
    --visualize \
    --sensitivity-xml-dir sensitivity_xmls/
```

### 14.7 API 运行诊断

```python
from beast2py.api import Beast2Py

b2p = Beast2Py()

# 完整诊断
report = b2p.diagnose(
    "config.yaml",
    output_dir="diagnostics/",
    run_sensitivity=True,
    run_visualization=True,
    report_path="report.html",
)

# 仅检测冲突
conflicts = b2p.detect_conflicts("config.yaml")

# 仅生成敏感性 XML
xmls = b2p.generate_sensitivity_xmls("config.yaml", output_dir="sensitivity/")

# 仅绘制分布图
b2p.plot_calibrations("config.yaml", output_file="calibrations.pdf")
```

### 14.8 冲突检测结果的解读

冲突检测返回 `Conflict` 对象列表，每个对象包含以下属性：`conflict_type`（冲突类型：temporal、same_node、duplicate、topology、unchecked、prior_similarity）、`severity`（严重程度：error、warning、info）、`calibration_a` 和 `calibration_b`（涉及的校准点名称）、`description`（详细描述）和 `recommendation`（建议操作）。

- **error** 级别表示必须修复的问题（同一节点上互不相交的先验、嵌套配对的时间矛盾，或相交但非嵌套的单系冲突）。
- **warning** 级别表示需要关注但非致命的问题（如同一节点的重复校准，或同一节点上两个有重叠的不同先验）。
- **info** 级别表示提示信息，包括 `unchecked` 配对与需显式开启的 `prior_similarity` 报告。

### 14.9 `diagnostics:` 块

`diagnostics:` 段控制描述性的先验相似度报告与分布用途检查。结构性冲突（同一节点、嵌套时间顺序、相交非嵌套的单系约束）始终检查，不可配置。

```yaml
diagnostics:
  prior_similarity: false          # 默认关闭；仅描述性
  similarity_measure: "relative"   # relative | absolute | both
  similarity_threshold: 0.05       # prior_similarity 为 true 时必填；未经校准，需自行选择并说明依据
  strict_distributions: false      # true = 无 offset 的 Beta/Poisson/OneOnX 升级为错误
```

- `prior_similarity` 默认关闭。开启时必须给出正的 `similarity_threshold`；工具不提供经过校准的默认值。
- `similarity_measure` 选择无量纲比值（W 除以两个 95% 区间的平均宽度）、绝对距离或两者。输出为 `prior_similarity`，严重度 `info`；它不给出合并建议，也绝不阻断语义检查。
- `strict_distributions: true` 把 Beta（无 offset）、Poisson 与 OneOnX 的用途警告升级为配置错误。
- 旧的 `overlap_measure` / `overlap_threshold` / `relative_overlap_threshold` 键仍可作为别名解析，但只会启用同一份描述性报告。

---

## 15. 可重复性工具

### 15.1 分析指纹

分析指纹是基于*科学性*配置 SHA-256 哈希生成的确定性标识符，采用不含日期的格式 `B2P-{hash12}-{version}`，例如 `B2P-447f05c2ce86-0.3.0`。它**不含日期与时区**，因此同一配置在同一比对数据上每次重跑都逐字节复现。

以下变化会改变指纹（`models.py::to_dict` 把这些都纳入哈希）：序列内容、树设置（`Partition.tree`）、冠群/茎群（`use_originate`）或 `tipsonly` 标志、超先验、`parameter_priors` 条目、末端日期、算子权重。只改输出文件名**不会**改变指纹。

除标识符外，XML 注释还记录一条独立的各比对内容摘要：`<!-- Analysis Fingerprint: B2P-{hash12}-{version} | Data: {hash16} -->`，其中 `Data:` 是对各比对序列摘要再取的前 16 位。指纹嵌入为 XML 注释，也可写入 JSON 侧车文件。墙钟时间 `generation_time` **只**出现在侧车文件中，绝不出现在标识符或 XML 里。实测 JSON 内容见[第 5.7 节](#57-fingerprint--生成分析指纹)。

```bash
# CLI 方式
beast2py fingerprint --config config.yaml --output fingerprint.json --verbose

# 或在生成时同时生成
beast2py generate --config config.yaml --output output.xml --fingerprint
```

```python
# API 方式
fp = b2p.generate_fingerprint("config.yaml", output="fingerprint.json")
print(f"Analysis fingerprint: {fp}")
```

### 15.2 方法学描述

自动生成 LaTeX 格式的方法学段落，描述替换模型（含引用）、时钟模型、树先验、校准点（含分布参数和溯源）、MCMC 设置和分析指纹。可直接插入论文的方法学部分。

```bash
beast2py methods --config config.yaml --output methods.tex
```

```python
methods_text = b2p.generate_methods("config.yaml", output="methods.tex")
```

### 15.3 管道文件生成

生成 Snakemake 或 Nextflow 管道文件，包含 XML 生成、BEAST2 执行、诊断和方法学描述的完整规则或进程。

```bash
# Snakemake
beast2py pipeline --config config.yaml --type snakemake --output-dir pipeline/

# Nextflow
beast2py pipeline --config config.yaml --type nextflow --output-dir pipeline/

# 两者都生成
beast2py pipeline --config config.yaml --type both --output-dir pipeline/
```

```python
# API 方式
path = b2p.generate_pipeline("config.yaml", pipeline_type="snakemake", output_dir="pipeline/")
sm_path, nf_path = b2p.generate_pipeline("config.yaml", pipeline_type="both", output_dir="pipeline/")
```

生成的 Snakemake 文件为 `Snakefile`，Nextflow 文件为 `main.nf`。

---

## 16. 验证

从一份配置到一个 BEAST2 真能运行的文件，中间隔着四项检查，CLI 逐项点名：**配置检查**是对输入的解析期校验（`ConfigParser.parse` 在读 YAML 与 FASTA 时抛出的校准溯源规则与比对字符校验），**结构检查**是下文的结构验证，**语义检查**是校准冲突检测（[第 14 节](#14-校准诊断)），**BEAST2 实机验证**是 16.2 的 BEAST2 原生验证。`validate` 把结构检查与 BEAST2 实机验证报告为它的两级；它没有配置检查（读的是 XML，不是配置），也没有语义检查（那需要当初生成这份 XML 的配置）。

### 16.1 结构验证

结构验证（`validator.py::XMLValidator`）在一次调用里跑两层。

**结构层**检查以下各项：

- XML 格式正确，根元素为 `<beast>`
- 必需元素（`<data>` 与 `<run>`）与 `<state>` 元素存在
- id/idref/`@ref` 引用一致：每个 idref 都指向已定义的 id（悬空引用报错），且无重复 ID
- 后验引用与日志器存在
- 命名空间属性含 `beast.base`

**语义层**（`validator.py::_check_semantic`）负责让分析*正确*，而不只是可解析：

- 每个被估计状态节点都带有 `Prior`。无界支撑上的平坦先验是非正常密度，也无法从 XML 重建；有界支撑的离散 `IntegerParameter`/`BooleanParameter` 节点豁免。
- 每个被估计状态节点都配有算子，且没有算子挂在固定参数上。这一条在构建 XML 时强制（由 `xml_writer.py` 抛出 `ValueError`），`validator.py` 根本不检查算子。
- 状态节点上下界不反向（`lower < upper`）。
- 初值落在自身界内，且与声明维度匹配。
- 同一个 `<data>` 块内的序列等长且分类单元名唯一。块内没有任何序列时，只在结构层给出一条警告；`FilteredAlignment` 块豁免，它的数据本就在源比对里。

`storeEvery` 关闭续算时，给出警告而非错误。

```bash
beast2py validate --xml output.xml
```

```python
result = b2p.validate_xml("output.xml")
print(f"Valid: {result.is_valid}")
print(f"Errors: {result.errors}")
print(f"Warnings: {result.warnings}")
```

### 16.2 BEAST2 原生验证

`--beast2` 使用 BEAST2 的 `XMLParser` 做更严格的验证。Beast2Py 随包发布一个无头验证工具（`beast2py/tools/Beast2Validator.java`），无需 JavaFX 环境即可运行。它解析文件**并对每个对象调用 `initAndValidate()`**，因此检查的是模型能否**完成初始化**，不只是能否解析。拼错的可选属性、永不触发的算子、非法的约束都会在此失败，而不是照样打印 `VALID`。

该 Java 助手及其 `launcher.jar`、`classes/` 位于包内，作为 `package-data` 随 wheel 发布。`validator.py` 会在安装包旁、项目根、`PATH` 上或 `--beast2-path` 指定处定位 `beast2_validate.sh`。

```bash
beast2py validate --xml output.xml --beast2 --beast2-path /path/to/beast
```

```python
result = b2p.validate_xml("output.xml", beast2_validate=True, beast2_path="/path/to/beast")
```

这条路径与 `generate` 的 BEAST2 实机验证完全相同，需要安装 BEAST2 与一个 **JDK 17 或更新版本**，`--beast2-path` 可指向特定安装或脚本。随包脚本在[第 2.6 节](#26-安装-beast2可选用于-beast2-实机验证)所列的候选中搜索该 JDK，而不是只信 `PATH`：`PATH` 上一个更旧的 `java` 不该遮蔽可用的 `openjdk@17`。所有候选都不合格时，脚本给出清晰的信息并以退出码 2 放弃。

`beast2_validation_status` 区分三种结果：`passed`、`failed` 与 `unavailable`。缺少 BEAST2 安装报告为*不可用*，绝不会报告为通过。由于这项检查是显式要求的，生成会以退出码 2 停止，除非加 `--allow-unvalidated`。

`validate --beast2` 对独立验证套用同一条规则：BEAST2 不可达时退出码为 2 并打印 `Level 2/2 not run (BEAST2 live validation): …`，而不是悄悄通过，也不是退出码 1——后者只留给 BEAST2 真正拒绝的模型。退出码约定，以及不带 `--beast2` 的 `validate` 为何可以合理地退出 0，见[第 5.4 节](#54-validate--验证-xml)。

**配置检查不会校验附加包之间的依赖声明。** 用到附加包的 XML 只在 `spec=` 属性里写出类名，`XMLParser` 按名字加载它当下需要的类，从不查阅已安装附加包 `version.xml` 里的 `<depends>` 条目。因此引用 `nestedsampling.gss.NS` 的文件，即便装了 NS 却没装 NS 所声明的 MODEL_SELECTION 依赖，照样能解析并初始化——BEAST2 实机验证通过，`validate --beast2` 打印 `Level 2/2 passed (BEAST2 live validation)`。这是解析器本身的性质，而不是某个环境的性质：发布覆盖矩阵所用的项目本地附加包集合里确实装了 MODEL_SELECTION 1.6.2（见 [16.3](#163-验证状态)），CI 作业也会安装同样的固定版本附加包。这句话只关于解析器，别读成别的保证：实机验证变绿并不说明任意用户的附加包集合是完整的，未满足的依赖会在别处显形——包管理器或图形界面检查包元数据时，或是运行时真的需要缺失包里某个类时。运行嵌套抽样分析之前请先安装 MODEL_SELECTION；CI 的 integration 作业从固定版本归档安装该包，只为让解析出的附加包集合与 NS 自己声明的一致。

### 16.3 验证状态

全部 **19** 个示例配置文件都通过了对其运行过的每一项检查：配置检查（解析期的溯源与字符校验）、结构检查、语义检查（校准冲突检测）与 BEAST2 实机验证（BEAST2 `parseFile` 与 `initAndValidate` 检查）。BEAST2 实机验证使用无头模式下的原生 BEAST2 **v2.7.7** 解析器，无需 JavaFX。其中两份依赖附加包的文件——`config_bd_skyline.yaml` 与 `config_nested_sampling.yaml`——已对照项目本地 BEAST home（`tools/beast_home/.beast/2.7/`）下安装的附加包核实，即 **BDSKY 1.5.1**、**NS 1.2.2** 与 **MODEL_SELECTION 1.6.2**。NS 自己的 `version.xml` 把 MODEL_SELECTION 声明为依赖，而它当时确实装着；至于它缺失时实机验证依然会过，那是 16.2 所述解析器行为的推论，而不是这个环境给出的证据。

测试套件共收集 **741** 个测试：**719** 个单元/语义/发布完整性测试与 **22** 个 BEAST2 集成测试。集成测试对全部 19 个示例配置、`quick` 路径以及仓库内已提交的 `output_basic.xml` 生成 XML，并用真实的 BEAST 2.7.7 解析器与模型初始化逐一检查。当环境缺少 BEAST2 或 JDK 17 时，这些测试直接跳过，不算失败。其中两个用例还依赖 BDSKY 与 nested-sampling 两个 BEAST2 附加包；CI 会从固定版本归档安装 BDSKY 1.5.1、NS 1.2.2 及其 MODEL_SELECTION 1.6.2 依赖，缺少任何一个都会让作业失败，因此这两个用例在 CI 上会真正执行而不是跳过。本地缺少附加包 jar 时仍会跳过，所以请用 `pytest tests -rs` 查看究竟是哪些集成测试真正执行。全部通过。

---

## 17. MCMC 设置

### 17.1 标准 MCMC

```yaml
mcmc:
  type: "standard"
  chain_length: 10000000      # 链长度（总迭代次数）
  pre_burnin: 0               # 预烧入迭代数（必须 < chain_length）
  store_every: 1000           # 检查点间隔，按*代数*计（见下）
  sample_from_prior: false    # 仅从先验采样（用于敏感性分析）
  seed: 1                     # 供 `beast -seed` 使用的随机种子（**不写入 XML**，见下）
  threads: 4                  # 生成的流程文件中 `beast -threads N` 的线程数（见下）
```

**`mcmc.threads` 只安排运行，不改变分析。** 它是 `beast2py pipeline` 生成的 Snakemake/Nextflow 流程里写入的线程数（`beast -threads N`）；这一数值曾被硬编码为 4 且无法修改。`beast2py pipeline --threads N`（API 中为 `generate_pipeline(..., threads=N)`）会为本次生成的流程覆盖配置里的取值。`N` 必须是正整数，否则报 `mcmc.threads must be >= 1, got N` 并拒绝生成；笔记本或受限的 HPC 分区可设为 1。由于它改变的是运行的调度方式而非后验，它被刻意排除在分析指纹之外：同一份 YAML 用不同线程数仍属同一个分析。

**`store_every` 计量的是代数，不是已记录的样本数。** BEAST2 的 `MCMC` 判断 `(sampleNr + 1) % storeEvery == 0`（`MCMC.java:490`），其中 `sampleNr` 计的是代数；日志器的 `log_every` 是另一项设置。因此 `store_every` 是两个 `.xml.state` 检查点之间*经历的代数*，也就是中断后可续算的位置个数。默认值**随链长伸缩**，即 `max(1, chain_length // 10)`：链长 1,000 万时为 `1,000,000`，100 万时为 `100,000`。这样任何一次运行都能得到大约十个检查点，而不是只有最末的一个。显式写 `-1` 仍然合法，但会关闭检查点，此时验证器给出 `storeEvery='-1' ... cannot be resumed` 警告。

**生成器刻意不把 `mcmc.seed` 写进 XML。** BEAST2 的 `MCMC` 没有 `seed` *输入*，写出一个会让模型无法解析（`has no input with name seed`）。随机数种子是命令行参数（`beast -seed N`）。Beast2Py 把 `mcmc.seed` 保留在配置里，供 CLI 与启动器消费。日志文件名中仍可携带 `$(seed)` 宏，由 BEAST2 在运行时展开（见[第 18 节](#18-日志器配置)）。

### 17.2 嵌套抽样（Nested Sampling）MCMC

Nested Sampling 用于模型比较和边缘似然估计，需要 BEAST2 的 NS 附加包。

```yaml
mcmc:
  type: "nested_sampling"
  chain_length: 10000000      # 每个子链的长度
  particle_count: 1           # 粒子数
  sub_chain_length: 10000     # 子链长度
```

### 17.3 仅先验采样

将 `sample_from_prior` 设为 `true` 可生成仅从先验采样的 XML（不使用序列数据）。这通常由敏感性分析器自动设置，也可手动使用：

```yaml
mcmc:
  type: "standard"
  chain_length: 1000000       # 仅是起点：需自定 ESS 判据并随结果报告
  sample_from_prior: true
```

**提示：** 对任意既有 BEAST2 XML，也可以不修改文件而直接通过 BEAST2 命令行实现同样效果：`beast -sampleFromPrior output.xml`。Beast2Py 的增值在于自动生成完整的 N+1 个留一法敏感性 XML（见第 14.3 节）。

---

## 18. 日志器配置

日志器控制 BEAST2 运行时输出文件的频率和格式。

```yaml
loggers:
  trace_log:                    # 参数轨迹日志（.log 文件）
    file_name: "output.$(seed).log"
    log_every: 1000             # 每 1000 代记录一次
  tree_log:                     # 树日志（.trees 文件）
    file_name: "output.$(seed).trees"
    log_every: 1000
  screen_log:                   # 屏幕输出
    log_every: 10000            # 每 10000 代输出一次
```

**`$(seed)` 宏：** BEAST2 会把文件名中的 `$(seed)` 替换为随机种子值，确保多次运行不会互相覆盖。

---

## 19. 初始化策略

Beast2Py 支持三种初始树生成策略：

```yaml
initialization:
  tree_type: "random"     # 随机树（默认）
  # tree_type: "upgma"    # UPGMA 聚类树
  # tree_type: "newick"   # 用户提供的 Newick 树
  newick_file: null        # newick 类型时指定树文件路径
```

- **`random`**：生成随机拓扑树，适用于大多数分析。
- **`upgma`**：基于序列距离生成 UPGMA 聚类树，提供更好的起始点。
- **`newick`**：使用用户提供的 Newick 格式树文件，适用于需要特定起始拓扑的分析。

---

## 20. 算子权重

用户可以选择性地覆盖默认的 MCMC 算子权重。树算子的默认权重为：`tree_scaler` 3.0、`uniform` 30.0、`subtree_slide` 15.0、`exchange_narrow` 15.0、`exchange_wide` 3.0、`wilson_balding` 1.0、`up_down` 3.0。

```yaml
operator_weights:
  tree_scaler: 3.0        # 树缩放算子（默认 3.0）
  uniform: 30.0           # 均匀算子（默认 30.0）
  subtree_slide: 15.0     # 子树滑动（默认 15.0）
  exchange_narrow: 15.0   # 窄交换（默认 15.0）
  exchange_wide: 3.0      # 宽交换（默认 3.0）
  wilson_balding: 1.0     # Wilson-Balding 算子（默认 1.0）
  up_down: 3.0            # 上/下算子：树向下、时钟速率向上（默认 3.0）
  # ... 其他算子
```

该功能面向高级用户，通常无需修改默认权重。

---

## 21. 示例配置文件

`examples/` 目录包含 **19** 个完整示例配置文件。如实统计，它们用到了**全部 4 种时钟模型**（strict、UCLN、UCE、RLC）、**8 种树先验中的 7 种**（除 `coalescent_constant` 外全部），以及**13 种替换模型中的 9 种**——7 种核苷酸模型（JC69、HKY、TN93、GTR、SYM、TIM、TVM）加两种氨基酸矩阵（WAG、JTT）。

未被示例覆盖的四种是氨基酸的 Dayhoff、BLOSUM62、CPREV 与 MTREV。这些示例**并不**把“所有模型塞进一个文件”：替换模型的比较拆成 `config_subst_jc69/sym/tim/models.yaml` 四份配置，一次运行一个模型。原因是在同一棵共享拓扑上放多个似然，得到的是后验的自乘，而不是模型比较（见第 12.2 节）。

| 文件 | 场景 | 树先验 | 替换模型 | 时钟模型 | 校准数 | 特殊功能 |
|---|---|---|---|---|---|---|
| `config_basic.yaml` | 基础分析 | Yule | HKY+Γ4 | Strict | 1 | 最简配置；显式 `parameter_priors` + 溯源元数据；`output_basic.*` 的来源 |
| `config_advanced.yaml` | 高级多校准 | Birth-Death | GTR+Γ4+I / 链接位点模型 | UCLN + 链接 | 3 | 密码子分区 + 位点*与*时钟链接 + 超先验 + `diagnostics` 段 + stem 校准 |
| `config_subst_models.yaml` | 替换模型（TVM） | Yule | TVM+Γ4 | Strict | 1 | 一次运行一个模型：4 个颠换率 + 1 个转换率 |
| `config_subst_jc69.yaml` | 替换模型（JC69） | Yule | JC69+Γ4 | Strict | 1 | 等速率/等频率基线模型 |
| `config_subst_sym.yaml` | 替换模型（SYM） | Birth-Death | SYM+Γ4 | UCLN | 2 | 六个自由交换率 + `frequencies.mode: uniform` |
| `config_subst_tim.yaml` | 替换模型（TIM） | Yule | TIM+Γ4 | Strict | 1 | `rateAG`/`rateCT` + 两个颠换率，`frequencies.mode: empirical` |
| `config_aa_model.yaml` | 氨基酸模型 | Birth-Death | WAG+Γ4 | UCLN | 2 | 氨基酸数据 + Laplace/LogNormal 校准 |
| `config_aa_jtt.yaml` | 氨基酸模型（JTT） | Yule | JTT+Γ4+I | Strict | 2 | 蛋白数据上的 Gamma+I |
| `config_tip_dates.yaml` | 末端日期 | Birth-Death | HKY | UCLN | 1 | `TraitSet` 末端日期（12 个分类单元全部给日期） |
| `config_calibrated_yule.yaml` | CalibratedYule | CalibratedYule | HKY+Γ4 | Strict | 3 | `calibration_method` 切换 + stem 校准 |
| `config_multi_partition.yaml` | 多分区 | Birth-Death | HKY+Γ4 / GTR+Γ4 | UCLN + 链接 | 2 | `FilteredAlignment` 密码子分区 + 时钟链接，单棵链接拓扑 |
| `config_relaxed_clock.yaml` | 松弛对数正态时钟 | Birth-Death | GTR+Γ4 | UCLN | 2 | 有界的 `ucld_mean` / `ucld_stdev` |
| `config_relaxed_exponential.yaml` | 松弛指数时钟 | Yule | GTR+Γ4 | UCE | 2 | UCE 松弛时钟 |
| `config_rlc.yaml` | 随机局部时钟 | Yule | HKY+Γ4 | RLC | 1 | 指示变量与速率状态节点 |
| `config_coalescent_exponential.yaml` | 指数增长溯祖 | 溯祖（指数增长） | HKY+Γ4 | Strict | 1 | 有符号的 `growth_rate` |
| `config_skyline.yaml` | 贝叶斯天际线 | Bayesian Skyline | TN93+Γ4 | Strict | 1 | 天际线群体历史 |
| `config_ebsp.yaml` | EBSP | EBSP | HKY+Γ4 | Strict | 1 | 扩展贝叶斯天际线图（BEAST 2.7 核心包内置） |
| `config_bd_skyline.yaml` | BD Skyline Serial | BD Skyline Serial | HKY+Γ4 | Strict | 1 | 需 bdsky 附加包（已对照 BDSKY 1.5.1 核实） |
| `config_nested_sampling.yaml` | Nested Sampling | Yule | HKY+Γ4 | Strict | 1 | NS MCMC（需 NS 附加包，已对照 NS 1.2.2 核实） |

表中的“校准数”是每个文件里 `calibrations:` 条目的实际个数，模型列是各分区实际声明的内容（`/` 分隔不同分区）。

此外，`calibrations.yaml` 是供 `quick` 子命令使用的独立校准点文件。示例数据包括 `primates.fasta`（12 个分类单元 × 898 bp）和 `aminoacid.fasta`（10 个分类单元 × 234 aa），示例输出制品包括 `output_basic.xml`、`output_basic.fingerprint.json` 和 `output_basic.methods.tex`。

**运行示例：**

```bash
# 运行基础示例
beast2py generate -c examples/config_basic.yaml -o output_basic.xml -v

# 运行高级示例（含诊断）
beast2py generate -c examples/config_advanced.yaml -o output_advanced.xml --diagnose --fingerprint --methods -v

# 运行多分区示例
beast2py generate -c examples/config_multi_partition.yaml -o output_mpart.xml -v

# 快速模式示例
beast2py quick -a examples/primates.fasta -o output_quick.xml \
    --tree-prior yule --subst-model hky --clock-model strict \
    --calibration-yaml examples/calibrations.yaml
```

```python
# API 运行示例
from beast2py.api import Beast2Py

b2p = Beast2Py(base_dir="examples/")

# 基础示例
xml = b2p.generate_xml("config_basic.yaml", output="output_basic.xml")

# 高级示例（含所有功能）
result = b2p.generate(
    "config_advanced.yaml",
    output="output_advanced.xml",
    diagnose=True,
    fingerprint=True,
    methods=True,
)
```

---

## 22. 故障排除

### 22.1 严格校验：被拒绝的输入及其错误信息

Beast2Py 是**失败即关闭**的：生成器无法兑现某个配置时，`ConfigError` 会在写出任何文件*之前*抛出（CLI：`[ERROR] Configuration error: …`，退出码 1；Python API：抛出异常）。下面这些是当前代码实际打印的字符串。

**Schema 与未知的键。** 解析器把每个段都对照一份键白名单校验（`config.py::KNOWN_KEYS`）。不属于该段 schema 的键会报错，而不是静默地填入默认值：

```text
mcmc: unknown key(s) chainlength_typo. Allowed keys for this section: chain_length,
particle_count, pre_burnin, sample_from_prior, seed, store_every, sub_chain_length,
threads, type. Beast2Py refuses unknown keys rather than silently applying a default,
because a typo in a model or MCMC setting changes the analysis without changing the
XML's validity.
```

**布尔值。** 解析器只接受真正的 YAML 布尔值，或 `true/false/yes/no/on/off/1/0` 之一，并拒绝任何含混的值（带引号的 `"false"` 仍然接受，含义为*假*）：

```text
'alignment.hky.kappa': 'maybe' is not a boolean; use true/false (unquoted in YAML) or
one of ['0', '1', 'false', 'no', 'off', 'on', 'true', 'yes']
```

**没有类别数的 Gamma 形状**（与 `SiteModel.java:64` 一致，即 `Ignored if gammaCategoryCount 1 or less`）：

```text
Partition 'alignment': gamma_shape was supplied but gamma_categories is 1. SiteModel.java
documents the shape input as 'Ignored if gammaCategoryCount 1 or less', so an estimated
shape would be a pure prior random walk that contributes nothing to the likelihood while
still appearing as a column in the trace.
```

**固定时钟速率且没有校准**（绝对时间不可识别）：

```text
The clock rate is fixed and no calibration is supplied, so absolute time is not
identifiable: node heights can only be estimated in expected-substitutions-per-site
units. Either estimate the clock rate or add at least one absolute (e.g. fossil)
calibration.
```

**独立树与逐分区的树**（`tree: separate` 或一个分区 id）：

```text
Partition 'alignment': tree: 'separate' requests a tree other than the shared one, but
Beast2Py assembles every partition on a single linked topology (per-partition /
unlinked trees are not implemented). ... Remove the 'tree' key to analyse the shared
topology, or run one analysis per independent partition.
```

**末端日期覆盖度**（每个分类单元都必须有日期，未知或缺失的分类单元会报错）：

```text
tip_dates.dates covers 2 of 12 taxa; these are missing: Gorilla, Homo_sapiens, ...
BEAST2 treats an undated tip as sampled at time zero, which silently turns those
lineages into contemporaneous samples. Supply a date for every tip, or disable tip_dates.
```

**MCMC 长度规则**（`chain_length > 0`、`pre_burnin >= 0` 且 `< chain_length`、`store_every` 为正数或 `-1`）：

```text
mcmc.pre_burnin (5000) must be smaller than chain_length (100); otherwise the chain
never samples.
```

**Filter 语法与范围**（被过滤的比对必须有 `data_id`，1-based 的区间会对照源比对长度校验）：

```text
Alignment 'codon3': 'filter' requires 'data_id' naming the source alignment; without it
the filter would reference itself
```

**频率向量必须合法**（长度与 `dimension` 匹配、逐项大于 0、在 2% 容差内和为 1，随后归一化）：

```text
alignment.frequencies: frequencies sum to 1.2, not 1.0. Supply a proper probability
vector (a rounding tolerance of 0.02 is accepted and the vector is then renormalised).
```

**反向的校准边界：**

```text
Calibration 'root': uniform lower (40.0) must be strictly below upper (20.0); as given,
the density is zero on the whole support.
```

**生灭过程的定义域**（`death_rate < birth_rate`；`death >= birth` 请改用 BDSKY）：

```text
tree_prior: death_rate (0.8) must be smaller than birth_rate (0.5) for the
BirthDeathGernhard08Model, whose parameters are birth - death (>= 0) and death / birth
(< 1). A super-critical process (death >= birth) needs the BDSKY add-on
(tree_prior.type: bd_skyline_serial), which parameterises birth, death and sampling
rates separately.
```

**无法解析的 `parameter_priors` 名称**（匹配不到任何被估计节点的先验会报错，而不是静默跳过）：

```text
parameter_priors: 'totally_bogus_name' does not match any estimated parameter of this
analysis. Estimated state nodes are: alignment.clockRate, alignment.freqParameter,
alignment.hky.kappa, birthRate. A prior whose target does not exist is silently never
evaluated.
```

### 22.2 常见错误

**`Configuration file not found`**

确保 YAML 文件路径正确。配置文件路径本身相对当前工作目录解析，若调用 API 时传入了 `base_dir`，则相对该 `base_dir` 解析；只有配置内部的序列文件路径相对 YAML 配置文件所在目录解析。

**`Invalid YAML in <file>: …`**

文件根本无法解析：流式序列未闭合、用制表符做缩进、键名重复。消息会点出文件名，并保留解析器自己的行列号，因此要改的位置直接写在消息里，而不是留给栈回溯去暴露。所有读取配置的命令都按这一形式报错，`quick --calibration-yaml` 也一样。

**`Calibration file not found: …`**

`quick --calibration-yaml` 需要的是一份校准点 **列表** 形式的 YAML，而不是完整的分析配置。若文件顶层是映射而非列表，会以同样形式被拒绝（`Calibration YAML must be a list of calibration points`）。

**`Calibration taxon not found in any alignment`**

检查校准中的分类单元名称是否与序列头完全匹配。FASTA 序列头取 `>` 之后的第一个词作为分类单元名，且大小写敏感。若序列头带描述（如 `>taxonA mitochondrial sequence`），读取器只保留 `taxonA`，并警告该序列头已被截断为第一个词、同时给出原始序列头——因为日志与树将使用截短后的名字。

**`Partition ID not matching alignment`**

确保分区 ID 与比对 ID 匹配。如果使用 `FilteredAlignment`（密码子分区），分区 ID 应与过滤后比对的 ID 匹配，而不是基础比对的 ID。

**`Duplicate partition ID`**

每个分区必须有唯一 ID。检查 YAML 配置中是否有重复的分区 ID。

**`Invalid substitution model`、`Invalid clock model`、`Invalid tree prior: '<name>'`**

使用 `beast2py list-models` 查看支持的模型类型，确保配置中使用的名称正确。

**`Namespace does not contain 'beast.base'`**

此警告表示生成的 XML 使用 BEAST2 v2.6.x 命名空间格式。Beast2Py 生成 v2.7.x 格式。如果使用 BEAST2 v2.6.x，需要升级到 v2.7.0 或更新版本。

**`BEAST2 executable not found`**

确保 BEAST2 已安装且 `beast` 命令在 `PATH` 上，或通过 `--beast2-path` 指定完整路径。

**`Could not find package: bdsky / NS`（附加包缺失）**

BD Skyline Serial 与 Nested Sampling 示例需要 [bdsky](https://github.com/BEAST2-Dev/bdsky) 和 [NS](https://github.com/BEAST2-Dev/nested-sampling) 附加包。可通过 BEAST2 Package Manager 图形界面安装，或使用命令行（`launcher.jar` 为 BEAST2 自带 `lib` 目录中的同名文件）：

```bash
java -cp launcher.jar beast.util.PackageManager -add bdsky
java -cp launcher.jar beast.util.PackageManager -add NS
```

安装后用 Package Manager 或 `beast -version` 确认附加包版本；R 用户也可使用 [mauricer](https://github.com/ropensci/mauricer) 包的等价辅助函数（`is_beast2_pkg_installed()`、`get_beast2_pkg_names()`）。

### 22.3 诊断中的常见问题

**时间一致性错误**

父支系的校准时间比子支系更年轻。检查嵌套校准点的分布参数，确保父支系的 HPD 区间覆盖的时间范围比子支系更老。

**先验相似度（描述性）**

两个独立支系的相似边缘先验并不说明化石信息冗余，也不构成合并或删除校准的理由。该报告默认关闭；只有在显式给出阈值时才返回 `prior_similarity`，严重度 `info`，不给出建议，也不影响语义检查。见[第 14.9 节](#149-diagnostics-块)。

**单系性冲突**

两个有交集但不嵌套的分类单元集合都要求单系。确保校准的分类单元集合要么完全不相交，要么完全嵌套；或放宽其中一个校准的单系约束（设置 `monophyletic: false`）。

### 22.4 API 使用问题

**`ImportError: No module named 'beast2py'`**

确保已通过 `pip install -e .` 安装了包，且当前工作目录或 Python 路径包含项目目录。

**API 调用时的 `FileNotFoundError`**

如果配置中使用了相对路径的序列文件，确保 `base_dir` 参数指向正确的目录：`Beast2Py(base_dir="examples/")`。

### 22.5 获取帮助

```bash
# 一般帮助
beast2py --help

# 命令特定帮助
beast2py generate --help
beast2py diagnose --help
beast2py quick --help
beast2py validate --help
beast2py methods --help
beast2py pipeline --help
beast2py fingerprint --help
beast2py list-models --help
```

```python
# Python 帮助
import beast2py
help(beast2py.api)
help(beast2py.api.Beast2Py)
```

### 22.6 报告问题

请在 https://github.com/ZengZichao/Beast2Py/issues 报告错误和功能请求。提交问题时请附上：Beast2Py 版本（`beast2py --version`）、Python 版本、操作系统、配置文件内容（如适用）、完整错误信息。

---

## 附录 A. 退出码与判定

一张表覆盖全部子命令，CI 作业不必再从若干章节的散文里推断某个退出码的含义。`2` 恒表示“命令无法开始工作”，`1` 表示“工作做了，答案是否定的”，`0` 表示命令完成了它被要求做的事。

| 命令 | `0` | `1` | `2` |
|---|---|---|---|
| `generate` | 写出 XML；运行过的检查全部通过 | 配置检查失败；结构检查失败；语义检查失败；输出已存在且未加 `--force`；BEAST2 拒绝该模型 | 既无 `-o` 也无 `output.file`；要求了 `--beast2-validate` 而 BEAST2 不可触达且未加 `--allow-unvalidated` |
| `quick` | 写出 XML；运行过的检查全部通过 | 配置、结构或语义检查失败；输出已存在且未加 `--force` | `--tree-prior` / `--subst-model` / `--clock-model` 取值非法（开工前即被拒绝） |
| `diagnose` | 写出报告，**包括**含 error 级冲突的报告 | 配置读不出来；或加了 `--fail-on-conflict` 且报告中有 error 级冲突 | — |
| `prior-summary` | TSV 写入 `--out` 或标准输出 | — | 样本轨迹读不出来；`--column` 指定的列不存在；轨迹里没有树高或节点年龄列 |
| `validate` | 运行过的每一级都通过（不加 `--beast2` 时即结构检查这一级） | 某一级运行并拒绝了该文件 | 加了 `--beast2`、BEAST2 不可触达，且未加 `--allow-unvalidated` |
| `methods` | 写出或打印 LaTeX | 配置读不出来 | — |
| `fingerprint` | 打印标识符；给了 `-o` 时写出 JSON | 配置读不出来 | — |
| `pipeline` | 写出工作流文件 | 配置读不出来，或模板无法生成 | — |
| `list-models` | 打印模型列表 | — | — |
| 任意命令 | — | — | 未给子命令（帮助文本写到标准错误），或参数非法 |

**各项检查打印的判定语。** 每行以 `[OK]`、`[INFO]`、`[WARN]` 或 `[ERROR]` 开头，并写出检查名而不是编号：

| 打印的判定语 | 含义 |
|---|---|
| `Config check passed` | YAML 与 FASTA 已读入，并通过解析期规则 |
| `Structural check passed` | id、idref、先验与算子彼此一致 |
| `Semantic check passed` | 至少比较了两个校准，且未发现不可能的配对 |
| `Semantic check: nothing to compare` | 校准点少于两个，因此**没有**检查任何冲突；这不是通过 |
| `unchecked` | 检测器无法判定该配对；它单独计数，永不报告为通过 |
| `BEAST2 live validation passed` | BEAST2 解析了 XML，并对每个对象调用了 `initAndValidate()` |
| `BEAST2 live validation unavailable` | 没找到 BEAST2 或 JDK 17；该 XML 只做了结构检查 |
| `BEAST2 live validation failed` | BEAST2 解析了文件，但拒绝了该模型 |
| `Level 1/2` / `Level 2/2` | `validate` 的两级：结构检查与 BEAST2 实机验证 |

---

## 附录 B. 模型完整列表

### B.1 替换模型（13 种）

**核苷酸模型（7 种）：** `jc69`、`hky`、`tn93`、`gtr`、`sym`、`tim`、`tvm`

**氨基酸模型（6 种）：** `wag`、`jtt`、`dayhoff`、`blosum62`、`cprev`、`mtrev`

### B.2 时钟模型（4 种）

`strict`、`ucln`、`uce`、`rlc`

### B.3 树先验（8 种）

`yule`、`calibrated_yule`、`birth_death`、`coalescent_constant`、`coalescent_exponential`、`bayesian_skyline`、`ebsp`、`bd_skyline_serial`

### B.4 校准分布（11 种）

`normal`、`lognormal`、`uniform`、`exponential`、`gamma`、`beta`、`laplace`、`inverse_gamma`、`one_on_x`、`poisson`、`chi_square`

### B.5 数据类型（2 种）

`nucleotide`、`aminoacid`

### B.6 MCMC 类型（2 种）

`standard`、`nested_sampling`

### B.7 初始化策略（3 种）

`random`、`upgma`、`newick`

### B.8 校准方法（2 种）

`mrca_prior`、`calibrated_yule`
