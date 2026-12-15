# Beast2Py 最终独立验收报告（2026-12-16 重跑）

- 仓库：`Beast2Py`，基线 commit `9c537d15f74ab3164aa4c1276b311697b1b43216`（`v0.2.1`）
- 验收树：`/tmp/b2p-v2/both`（干净克隆 base → `git apply --binary` 代码补丁 → 文档补丁）
- 输入：`<shared>/beast2py-audit-20261215/patches/`（本轮为 21:02/21:04 **更新版**：新增 043 两类告警守卫、异常基类与检查边界函数改名 + 弃用别名；收集 734）
- 证据日志：`final-test-log.txt`　合并补丁：`beast2py-all-fixes.patch`
- 性质：独立验收。**未修改被测代码/测试/文档使其“变绿”；未 commit、未 push。** 结论均以实测或真实 BEAST2 2.7.7 运行为据，受限项显式标注。

---

## 一、总体结论

| 维度 | 结果 |
|---|---|
| **57 项统计** | **已修复 56 / 部分修复 1 / 未修复 0** |
| 部分修复 | **003**（根因按基线保留，仅把不一致提前为配置错误） |
| 043（本轮重点） | **已修复**：新增 `TestNonFiniteParameterWarning`(5)+`TestFastaHeaderTruncationWarning`(2)；变异删除两处 `warnings.warn` → **4 failed (DID NOT WARN)**，守卫真实有效 |
| 补丁兼容 | 单独（代码/文档）、叠加（代码→文档）、反序（文档→代码）均 `git apply` 干净，`--reverse --check` 通过，**文件零重叠**，无冲突、无意外未跟踪残留 |
| 静态门禁 | black 43 files；flake8 0；mypy 42 源文件 0 错误（含 tests + `check_untyped_defs`） |
| 测试（无 BEAST2） | **711 passed / 23 skipped / 0 failed**（收集 **734**） |
| 测试（JDK17+BEAST2 2.7.7） | **730 passed / 4 skipped / 0 failed** |
| 覆盖率 | **82.71%** 分支（`--cov-fail-under=79` 通过；api.py 72%、sequence.py 74%、main.py 79%） |
| 打包 | wheel + sdist 成功；`twine check` 两产物 PASSED；release integrity **59 passed** |
| BEAST2 实机 | 集成 19 passed / 2 skipped（缺 bdsky、nested-sampling 插件）；`beast2_validate.sh examples/output_basic.xml` → **VALID** |
| 术语扫描 | `tier`=**0**；正文 `gate` 黑话=**0**；11 处命中中 8 为非-beautier 真实标识符（`ci-gate`×6 + 弃用别名 `Beast2GateError`×2） |
| 测试完整性 | 无删除测试、无新增 skip/xfail、无关键断言弱化（唯一“删除”为 `forParent`→`parentOf` 重命名并**新增反向断言**） |
| 回归 | 未发现产品缺陷回归 |

> 结论：更新版两份补丁整体满足复核要求。57 项中 56 项完整修复；003 按决策基线保留根因并已如实标注。043 的上一版缺口本轮已补齐并经变异测试证实。测试“变绿”非来自弱化测试。

---

## 二、补丁兼容性

在 4 个独立干净克隆（均 base `9c537d1`）验证：

| 场景 | 结果 |
|---|---|
| 代码补丁单独 | check/apply OK；reverse-check OK；36 条目（33 改 + 3 新增），含 `launcher.jar` 二进制 hunk |
| 文档补丁单独 | check/apply OK；reverse-check OK；21 条目（纯修改） |
| 代码→文档 叠加 | check/apply OK；reverse docs OK；57 条目 |
| 文档→代码 反序 | check/apply OK；57 条目 |
| 文件集交集 | **0**（顺序无关） |
| 未跟踪残留 | 仅代码补丁有意新增的 3 个源文件（`beast2py/__main__.py`、`tests/test_api.py`、`tests/test_audit_20261215_fixes.py`），无构建产物/缓存等意外残留 |

合并补丁 `beast2py-all-fixes.patch`：**57 文件、1 个二进制 hunk、521,957 字节**，sha256 `d64572ce86e281fa22f4627aa9821158cba59346d2ac1858169d24c507e7fb57`。在全新 base 克隆上 `--check`/`apply` 干净（57 条目）；`diff -r` 与验收树**逐文件一致（0 行差异）**。

---

## 三、门禁结果

环境：Python 3.13.5；沙箱镜像缺 5/6 钉版开发工具，已从 `pypi.org` 安装**精确钉版**（pytest 9.2.0、pytest-cov 7.1.0、flake8 7.4.1、black 26.10.1、mypy 2.4.1、types-PyYAML 6.0.12.20261030）。运行时依赖由镜像解析（pyyaml、biopython 1.87、numpy 2.5.x、scipy 1.18、matplotlib 3.11、defusedxml 0.7.1）。

| 门禁 | 命令 | 结果 |
|---|---|---|
| 格式 | `black --check .` | 通过，43 files unchanged |
| 静态 | `flake8 beast2py tests` | 0（无输出） |
| 类型 | `mypy`（files=beast2py,tests；check_untyped_defs） | Success: no issues found in 42 source files |
| 全量（无 BEAST2） | `pytest tests -q -rs` | **711 passed, 23 skipped**，0 failed；收集 734 |
| 覆盖率 | `pytest --cov-branch --cov-fail-under=79` | **82.71%** 通过；api 72% / sequence 74% / main 79% |
| 打包 | `python -m build` | wheel + sdist 构建成功 |
| 元数据 | `twine check dist/*` | wheel PASSED，sdist PASSED |
| 发布完整性 | `pytest tests/test_release_integrity.py` | 59 passed |
| BEAST2 集成 | `pytest tests/test_beast2_validation.py -q -rs` | 19 passed, 2 skipped |
| 全量（有 BEAST2） | `pytest tests -q -rs` | **730 passed, 4 skipped**，0 failed |

**skip 逐条原因**
- 无 BEAST2（23）：21 个 `test_beast2_validation.py`（“needs beast2_validate.sh, BEAST.base jar and JDK 17+ (java detected: none)”）；1 个浅克隆无 tag；1 个无 snakemake。
- 有 BEAST2（4）：2 个 add-on（bdsky / nested-sampling 未安装）；1 个浅克隆；1 个无 snakemake。

---

## 四、57 项逐条矩阵

列：**结论**＝已修复/部分/未修复；**位置**＝代码/测试/文档。全部基于本机验收树（叠加更新版两补丁）核对；核心签名均已 `grep` 定位，行为项已实测。

### 校准与 CalibratedYule（001–011）

| 编号 | 结论 | 位置 | 证据 |
|---|---|---|---|
| 001 forParent→parentOf | 已修复 | `calibration.py` | 生成 XML stem `parentOf="true"`；19 示例无 `forParent`；真机 stem VALID |
| 002 时间判据对称误杀 | 已修复 | `diagnostics.py` | 父[20,30]/子[5,7]→0；父[5,7]/子[20,30]→1（真阳性保留） |
| **003 跨 alignment taxon 空间** | **部分**（P0→P1 降级） | `config.py::_validate_shared_taxon_space` | 解析期报错并指明缺失/多余 taxon（`TestSharedTaxonSpace` 通过，exit 1）；**根因（单一共享树、taxonset 取第一分区）未消除** |
| 004 tipsonly | 已修复 | `config.py` | exit 1 且不写文件 |
| 005 RLC clock_rate | 已修复 | `model.py` | `RandomLocalClockModel`；`alignment.clockRate` stateNode estimate="true"；clock.rate 输入 + log 算子；真机 VALID |
| 006 多校准+stem | 已修复 | `config.py` | exit 1 |
| 007 monophyletic:false | 已修复 | `config.py` | exit 1 |
| 008 零校准 | 已修复 | `config.py` | exit 1 |
| 009 tip_dates | 已修复 | `config.py` | 非法 trait → exit 1 |
| 010 UCLN 均值契约 | 已修复 | `model.py` | `meanInRealSpace="true"`、M estimate="false"、`normalize` 命中 0 |
| 011 初始 rootHeight | 已修复 | `model.py` | `hpd_upper` + 中位数 5×封顶（复用复核思路并加封顶） |

### 指纹/storeEvery/Gate3/流水线（012–017）

| 编号 | 结论 | 位置 | 证据 |
|---|---|---|---|
| 012 指纹稳定性 | 已修复 | `models.py::to_canonical_dict` | 两次运行哈希字段恒等；`B2P-683694fabe0b-0.2.1` 与文档一致 |
| 013 store_every 语义 | 已修复 | `models.py` | 显式 10000 保留；默认 chain//10 |
| 014 JRE 误报 | 已修复 | `beast2_validate.sh`/`launcher.jar`/`validator.py` | jar 含 `Beast2Validator.class`；jdk.compiler/崩溃关键字防线 |
| 015 Snakemake 路径 | 已修复 | `reproducibility.py::_stage_*` | 配置/序列 stage + 裸名 |
| 016 Nextflow | 已修复 | `generate_nextflow` | params.outdir + 4×publishDir + sequences channel |
| 017 stdev 固定崩溃 | 已修复 | `model.py` | upper 仅非 None 时写；回归通过 |

### API/CLI 契约（018–024、027–030、052–056）

| 编号 | 结论 | 位置 | 证据 |
|---|---|---|---|
| 018 契约不对称 | 已修复 | `api.py`/`__init__.py` | `Beast2ValidationError`/`Beast2UnavailableError`/`allow_unvalidated`；`ConfigError is ValueError` 实测 True |
| 019 异常 traceback | 已修复 | `main.py` | `except Exception` 单行；`--debug`/`BEAST2PY_DEBUG` |
| 020 默认先验披露 | 已修复（方式偏离基线，已告知） | `xml_writer.py`/`main.py -v` | XML 头注释 + `-v`（stderr）；sidecar 键集不变 |
| 021 estimate=false | 已修复（影响降级 P3） | `model.py` | UCLN `M estimate="false"`；UCE `mean estimate="false"` |
| 022 零比较仍 OK | 已修复 | `main.py`/`diagnostics.py` | 单校准 → `nothing to compare … not a pass` |
| 023 methods 语义 | 已修复 | `reproducibility.py` | tipsonly/root/stem/crown 分措辞 |
| 024 min/max 死代码 | 已修复（方案 A，已告知） | `config.py` | 归一化 + DeprecationWarning；`TestUniformAlias` |
| 027 generate --diagnose | 已修复 | `main.py` | 产出 `diagnostics/report.html`（实测） |
| 028 退出码 | 已修复 | `main.py`+文档 | diagnose 默认 0；`--fail-on-conflict`=1；generate 冲突=1；缺输出=2 |
| 029 stdout/stderr | 已修复 | `main.py` | `generate -v` stdout 0 字节，日志全 stderr |
| 030 tool_version | 已修复（机制偏离，已告知） | `reproducibility.py` | 强制运行版本 + `declared_tool_version` |
| 052 无参数/`-m` | 已修复 | `main.py`+`__main__.py` | `python -m beast2py` OK；无子命令 exit 2、help→stderr |
| 053 未知键建议 | 已修复 | `config.py` | difflib 建议 |
| 054 `-o` 必填 | 已修复 | `config.py`/`main.py` | 无 `output.file` → exit 2；有则回落写出（--force 覆盖） |
| 055 quick choices | 已修复 | `main.py` | `type=str.lower`+choices（3 处） |
| 056 返回类型 | 已修复 | `api.py` | 具体类型 + `os.PathLike`；mypy 0 错误 |

### 工程/质量门禁（031–044、050–051）

| 编号 | 结论 | 位置 | 证据 |
|---|---|---|---|
| 031 浅克隆硬失败 | 已修复 | `test_disclosed_regressions.py`+CI | 浅克隆→skip；**全历史模拟（补 v0.1.1/v0.1.2/v0.2.0 标签）→ 23 passed** |
| 032 覆盖率门禁 | 已修复 | `pyproject.toml`+CI | `--cov-fail-under=79`（ubuntu/3.12）；本地 82.71% |
| 033 mypy 盲区 | 已修复 | `pyproject.toml`+CI | files+check_untyped_defs；42 文件 0 错 |
| 034 api 覆盖率 | 已修复 | `tests/test_api.py`（39 例） | api.py 72% |
| 035 sequence 覆盖率 | 已修复 | 新增分支测试 | sequence.py 74% |
| 036 skip 预算 | 已修复 | CI 步骤 | 原因白名单 + 动态比对 |
| 037 validator 真实进程 | 已修复 | `validator.py` timeout | 4 例真实子进程 |
| 038 snakemake dry-run | 已修复 | CI `workflow-templates` job | 本机 skip（诚实），CI 实跑 |
| 039 示例溯源 | 已修复 | `examples/config_basic.yaml` | 合成比对声明 |
| 040 FilteredAlignment | 已修复 | 测试 | 精确 spec 断言 |
| 041 lxml extra | 已修复 | `pyproject.toml`+文档 | wheel 仅 `Provides-Extra: dev` |
| 042 `-m "not slow"` | 已修复 | CI | 已删除 |
| **043 警告不受控** | **已修复** | `config.py`/`sequence.py`+测试 | 新增 5+2 告警断言；**变异删除 → 4 DID NOT WARN**（守卫有效）；pytest.warns 覆盖 min/max、Beta/OneOnX/Poisson、非有限参数、FASTA 截断、soft bound、rootCalibration |
| 044 3.13 矩阵 | 已修复 | CI+classifier | 3.10–3.13；requires-python 仍 ≥3.10 |
| 050 add-on 检测 | 已修复 | `xml_writer.py::required_packages` | CLI 复用 |
| 051 相对 spec/seed | 已修复 | `model.py`+架构文档 | 相对 `parameter.*` spec 命中 0；seed 表述改为“刻意不序列化” |

### 文档批次（025、026、045–049、057）

| 编号 | 结论 | 位置 | 证据 |
|---|---|---|---|
| 025 版本 0.2.0 | 已修复 | 文档 | 0.2.0 仅历史 DOI 列表；版本事实源 0.2.1 |
| 026 fingerprint 10/11 键 | 已修复 | 手册 | 10 键 + `generate --fingerprint` 第 11 键说明 |
| 045 发版元数据 | 已修复 | CITATION/.zenodo/README/CHANGELOG | 补 0.2.0/0.2.1 DOI；zenodo 去编号 |
| 046 教程 calibrations.yaml | 已修复 | tutorial | 前置到 quick 前 |
| 047 prior-summary 前置 | 已修复 | README | 单列 + 两步命令 |
| 048 PyPI 相对链接 | 已修复 | README（12）/README_zh | 非 http 仅页内锚点 |
| 049 能力矩阵证据 | 已修复 | capability_coverage.md | Reproducing the evidence + 前置 |
| 057 ucld.stdev 表述 | 已修复 | 示例+手册 | “本示例保守选择”；normalize→meanInRealSpace |

### 本轮“去黑话”标识符改名（配合术语验收）

| 旧名 | 新名 | 兼容 | 验证 |
|---|---|---|---|
| `api.Beast2GateError` | `Beast2ValidationError` | 模块级 `__getattr__` 弃用别名，**同一对象**，取用发 `DeprecationWarning` | `old is new`=True、warns=True；`from beast2py import *` 两者均可；`except ValueError` 仍只表示配置拒绝 |
| `diagnostics.gate2_scope_lines/html` | `semantic_check_scope_lines/html` | 旧名为包装，调用发 `DeprecationWarning`、返回值逐字相同 | `old==new`=True、warns=True |

> 改名使文档正文不再引用含 “gate” 的函数名；`Beast2GateError` 仅在 README/README_zh 兼容说明中各出现 1 次。

---

## 五、测试完整性审计

对更新版代码补丁结构化扫描 + 人工核对：

- **删除测试**：仅 1 处，实为**重命名** `test_calibrated_yule_writes_forparent_only_for_a_stem_point` → `…_parentof_…`，并**新增反向断言** `assert elem.get("forParent") is None`（强化）。
- **新增 skip/xfail**：**0** 处。
- **断言**：删除 51 行 / 新增 217 行。删行均为随语义/输出变更的**等价替换或强化**（Gate→Semantic 文案、`ret==0`→`2`、`(x or "")` 空值守卫、`rate is not None` 前置、`capsys.out`→`out+err`、mypy 基线测试改写为“不得出现 MYPY_BASELINE 且必须 `run: mypy`”）。
- **文档补丁**：`+++ b/tests/`=0、`+++ b/beast2py/`=0（不触碰代码/测试）。
- **结论**：无“删测试 / 放宽关键断言 / 失败改 skip·xfail”行为；711/730 通过均来自真实断言。

**043 变异证据**：在一次性副本删除 `config.py` 非有限参数 warn 与 `sequence.py` FASTA 截断 warn → `TestNonFiniteParameterWarning` 与 `TestFastaHeaderTruncationWarning` **4 failed (DID NOT WARN)**，其余通过。说明 043 的两类告警现已被行为断言守住（上一版仅有 lint 兜底，本轮已修复）。

---

## 六、术语验收

扫描：`grep -rniE 'gate|tier' README.md README_zh.md docs/ examples/ CONTRIBUTING.md CITATION.cff .zenodo.json`，排除 `beautier`/`babette`/`delegates`。

| 指标 | 结果 |
|---|---|
| `tier` | **0** |
| 正文 `gate` 黑话 | **0** |
| 非-beautier `gate` 命中 | **8**，全部真实标识符：`ci-gate`×6（README.md:253,439、README_zh.md:231,335、CONTRIBUTING.md:41,218）+ `Beast2GateError`×2（README.md:191、README_zh.md:173，弃用别名兼容说明） |
| 旧函数名 `gate2_scope_*` 于文档 | **0**（已全部改为 `semantic_check_*`） |
| CHANGELOG `[Unreleased]` gate/tier | **0** |

`ci-gate` 为 `ci.yml:366` 真实聚合检查名（分支保护要求）；`Beast2GateError` 为真实弃用别名，各出现 1 次用于告知新旧名对应。**正文黑话 0**。CHANGELOG 历史已发布段落保留 Gate 编号（不改写历史），`[Unreleased]` 已清零。

---

## 七、行为与兼容抽查

| 项 | 结果 |
|---|---|
| 异常别名兼容 | `Beast2GateError is Beast2ValidationError`=True；取用发 DeprecationWarning；`Beast2UnavailableError ⊂ Beast2ValidationError ⊂ RuntimeError`；`ConfigError ⊂ ValueError`；`from beast2py import *` 两名字均可解析 |
| 报告边界别名 | `gate2_scope_lines/html()` 调用告警、返回值与 `semantic_check_*` 逐字相同 |
| 19 示例 generate+validate | **19/19** generate 0 + 结构检查 0 |
| 19 示例 BEAST2 live | **17 VALID**；2 需 add-on（bdsky/NS）未装，环境缺失非缺陷 |
| fingerprint | 10 键；`B2P-683694fabe0b-0.2.1` 与文档一致；两次运行哈希字段恒等（仅 `generation_time` 变） |
| `python -m beast2py` | `--version`→`Beast2Py v0.2.1`；无子命令 exit 2、help→stderr(1646B) |
| 日志/颜色 | `generate -v` stdout 0 字节，日志全 stderr |
| `generate --diagnose` | 产出 `diagnostics/report.html` |
| 退出码 | diagnose 默认 0；`--fail-on-conflict`=1；generate 冲突=1；无输出=2 |
| CalibratedYule 拒绝 | 004/006/007/008 → exit 1 且不写文件 |
| 002 双向 | 合法嵌套=0；真不可能=1 |
| 关键 XML 属性 | UCLN `meanInRealSpace="true"`+M estimate=false+无 normalize；RLC clock.rate stateNode estimate=true；UCE mean estimate=false；无 `forParent`；相对 `parameter.*` spec=0；显式 storeEvery=10000 |
| 031 全历史 | 模拟补 tag → 23 passed |

---

## 八、残余风险与未完成项

1. **003 根因未消除（部分）**：仍是“单一共享树 + taxonset 取第一分区”。本次仅将不一致提前为配置错误（exit 1）。真正支持每分区独立 taxon 空间需模型层改造（超出本批）。
2. **031 依赖上游 release tag**：本沙箱 `origin` 仅暴露 `v0.2.1`、克隆为 shallow，本地 skip；已用“补 v0.1.1/v0.1.2/v0.2.0 标签”的全历史模拟证明 **23 passed**。**风险**：若上游真实仓库缺这些 tag，CI（fetch-depth 0）会 fail-closed（可见），需确保 tag 存在。
3. **两个 add-on 集成用例跳过**：`config_bd_skyline`/`config_nested_sampling` 需 bdsky、nested-sampling 插件（本机未装）；核心 XML 与 17 个示例真机 VALID 已覆盖。
4. **snakemake dry-run 本机 skip**：无 `snakemake-minimal`；CI `workflow-templates` job 实跑。
5. **测试侧 3 个 ResourceWarning**：`tests/test_review_a_fixes.py` 3 处未关闭文件句柄，仅 `-W default` 下显示（默认门禁不显示），属测试卫生，非产品缺陷。
6. **偏离决策基线的实现（均已告知，功能等价）**：020 用 XML 注释+`-v` 披露默认先验（不改 sidecar 键集）；024 采用归一化+弃用告警（方案 A）；030 将 `tool_version` 强制为运行版本（不改既有指纹）。
7. **开发工具版本**：镜像缺 5/6 钉版，已从 pypi.org 装精确钉版；离线镜像需预置，否则 `pip install -e ".[dev]"` 失败（环境问题，非仓库缺陷）。
8. **二进制 `launcher.jar`**：补丁以 `git diff --binary` 携带、可正常应用，但无法逐行评审；如需可回退该 hunk 仅保留 jdk.compiler 探测+崩溃关键字防线（功能不受影响）。

---

## 九、交付物

| 文件 | 说明 |
|---|---|
| `final/final-validation-report.md` | 本报告 |
| `final/final-test-log.txt` | 关键命令逐字输出（环境/补丁兼容/门禁/BEAST2/003-043/别名/行为/术语/合并补丁） |
| `final/beast2py-all-fixes.patch` | base `9c537d1` 起合并补丁（57 文件、1 二进制；干净 base 重建与验收树 0 差异；sha256 `d64572ce…e7fb57`） |

复现：
```bash
git clone <repo> && cd <repo> && git checkout 9c537d1
git apply --binary final/beast2py-all-fixes.patch
python -m venv .venv && . .venv/bin/activate && pip install -e ".[dev]"
black --check . && flake8 beast2py tests && mypy
pytest tests -q -rs
pytest tests -q --cov=beast2py --cov-branch --cov-fail-under=79
python -m build && twine check dist/*
# 真机：JDK17 + BEAST2 2.7.7，export BEAST2_JAR=.../BEAST.base.jar
pytest tests/test_beast2_validation.py -q -rs && bash beast2_validate.sh examples/output_basic.xml
```
