# Beast2Py 最终独立验收报告（2026-12-15）

- 仓库：`Beast2Py`，基线 commit `9c537d15f74ab3164aa4c1276b311697b1b43216`（`v0.2.1`）
- 验收树：`/tmp/b2p-final/both`（干净克隆 base → `git apply --binary` 代码补丁 → 文档补丁）
- 输入材料：团队共享盘 `patches/`、`verification/`、`deliverables/`
- 证据日志：同目录 `final-test-log.txt`
- 合并补丁：同目录 `beast2py-all-fixes.patch`
- 性质：独立验收。**未修改被测代码/测试/文档使其“变绿”；未 commit、未 push、未删除仓库文件。** 所有结论以实测输出或真实 BEAST2 2.7.7 运行为据；环境受限项显式标注。

---

## 一、总体结论

| 维度 | 结果 |
|---|---|
| 57 项统计 | **已修复 55 / 部分修复 2 / 未修复 0** |
| 部分修复项 | **003**（根因按基线保留，仅将不一致提前为配置错误）、**043**（告警均实现，但复核点名的 2 类告警缺 `pytest.warns` 守卫，见 §五） |
| 两份补丁兼容性 | 单独应用、叠加应用（两种顺序）均 `git apply` 干净，`--reverse --check` 通过，**文件零重叠**，无冲突 |
| 静态门禁 | black 通过（43 files）；flake8 0；mypy 0 错误（42 source files，含 tests + check_untyped_defs） |
| 测试 | 无 BEAST2：**702 passed / 23 skipped / 0 failed**（收集 725）；JDK17+BEAST2 2.7.7：**721 passed / 4 skipped / 0 failed** |
| 覆盖率 | **82.49%**（分支），`--cov-fail-under=79` 通过；api.py 72%、sequence.py 73% |
| 打包 | wheel + sdist 构建成功；`twine check` 两个产物均 PASSED；release integrity 59 passed |
| BEAST2 实机 | 集成用例 19 passed / 2 skipped（缺 bdsky、nested-sampling 插件）；`beast2_validate.sh examples/output_basic.xml` → VALID |
| 术语扫描 | `tier` 0；`gate` 10 处**全部为真实标识符**（`Beast2GateError`/`ci-gate`/`gate2_scope_lines`/`gate2_scope_html`）；正文黑话 **0**；CHANGELOG `[Unreleased]` 黑话 **0** |
| 回归 | 未发现产品缺陷回归；唯一“失败”面在 043 的测试守卫缺口（见残余风险） |

> 结论：代码与文档补丁整体达到复核要求。57 项中 55 项完整修复，2 项按决策基线/复核建议留有明确边界，已如实标注，不构成“替修复方补锅”。**“变绿”不是来自弱化测试**：测试完整性审计（§五）未发现删除测试、放宽断言或把失败改为 skip/xfail 的行为（唯一的 skip 变更是“浅克隆无 tag”环境判定，且已验证全历史下会执行）。

---

## 二、补丁兼容性（步骤 1）

在 4 个独立干净克隆上逐一验证（均从 base `9c537d1`）：

| 场景 | 结果 |
|---|---|
| 代码补丁单独 `--check` / `apply` | 干净；`--reverse --check` 通过；36 条目（33 改 + 3 新增），含 `launcher.jar` 二进制 hunk |
| 文档补丁单独 `--check` / `apply` | 干净；`--reverse --check` 通过；21 条目（纯修改，无新增） |
| 先代码后文档 | 干净；57 条目 |
| 先文档后代码 | 干净；57 条目 |
| 代码/文档补丁文件集交集 | **0**（零重叠，故顺序无关） |
| 未跟踪残留 | 代码补丁新增 3 个源文件（`beast2py/__main__.py`、`tests/test_api.py`、`tests/test_audit_20261215_fixes.py`）显示为 untracked，属补丁**有意新增**，非残留；无构建产物/缓存等意外残留 |

合并补丁 `beast2py-all-fixes.patch`（57 文件、1 个二进制 hunk、"505 KB）：在全新 base 克隆上 `--check`/`apply` 干净，`git status` 恰 57 条目；对 `diff -r` 与验收树**逐文件内容一致**（仅 `.mypy_cache` 缓存差异）。

---

## 三、门禁结果（步骤 2）

环境：Python 3.13.5；沙箱镜像缺少钉版开发工具，已从 `pypi.org` 安装**精确钉版**（pytest 9.2.0、pytest-cov 7.1.0、flake8 7.4.1、black 26.10.1、mypy 2.4.1、types-PyYAML 6.0.12.20261030）。运行时依赖由镜像解析（pyyaml 6.0.3、biopython 1.87、numpy 2.5.3、scipy 1.18.0、matplotlib 3.11.0、defusedxml 0.7.1）。

| 门禁 | 命令 | 精确结果 |
|---|---|---|
| 格式 | `black --check .` | **通过**，43 files unchanged |
| 静态 | `flake8 beast2py tests` | **0**（无输出） |
| 类型 | `mypy`（`files=["beast2py","tests"]`、`check_untyped_defs=true`） | **Success: no issues found in 42 source files** |
| 全量测试（无 BEAST2） | `pytest tests -q -rs` | **702 passed, 23 skipped**，0 failed；收集 **725** |
| 覆盖率 | `pytest --cov=beast2py --cov-branch --cov-fail-under=79` | **82.49%**，通过；api.py 72%，sequence.py 73%，main.py 79% |
| 打包 | `python -m build` | `beast2py-0.2.1.tar.gz` + `beast2py-0.2.1-py3-none-any.whl` |
| 元数据 | `twine check dist/*` | wheel **PASSED**，sdist **PASSED** |
| 发布完整性 | `pytest tests/test_release_integrity.py` | **59 passed** |
| BEAST2 集成 | `pytest tests/test_beast2_validation.py -q -rs` | **19 passed, 2 skipped**（缺 bdsky / nested-sampling 插件） |
| 全量测试（有 BEAST2） | `pytest tests -q -rs` | **721 passed, 4 skipped**，0 failed |

**23 个 skip 的逐条原因（无 BEAST2 环境）**：19+1+1 = 21 个 `test_beast2_validation.py`（“needs beast2_validate.sh, the BEAST.base jar and JDK 17+ (java detected: none)”）；1 个 `test_disclosed_regressions.py`（浅克隆无 tag）；1 个 `test_review_a_fixes.py`（本机无 snakemake）。

**4 个 skip 的逐条原因（有 BEAST2 环境）**：2 个 add-on（bdsky / nested-sampling 未安装）；1 个浅克隆；1 个 snakemake 未安装。

> 说明：代码侧总结记录的“无 BEAST2 时 701 passed / 1 failed（README 计数 624≠725）”在**叠加文档补丁后消失**——README/手册已统一为 725，`test_readme_test_counts_match_the_collected_suite` 通过，故为 702 passed。这正是文档补丁修好代码批次唯一失败项的实证。

---

## 四、57 项逐条矩阵（步骤 3）

列说明：**结论**＝已修复 / 部分 / 未修复；**位置**＝代码（`beast2py/*`）/ 测试（`tests/*`）/ 文档；**证据**＝静态定位 + 实测/真机结果。全部 57 项均在本机验收树（叠加两补丁）逐项核对。

### CalibratedYule 与校准语义（001–011）

| 编号 | 结论 | 位置 | 证据 |
|---|---|---|---|
| 001 `forParent`→`parentOf` | 已修复 | 代码 `calibration.py:385-390`；测试 `test_calibration.py`、`test_audit_…::TestStemCalibrationReachesBeast2` | 生成 XML `spec="CalibrationPoint" … parentOf="true"`；全部 19 示例 XML `forParent` 命中 0；stem 配置真机 `validate --beast2` → `Level 2/2 passed (BEAST2 live validation)`（exit 0） |
| 002 时间判据对称误杀 | 已修复 | 代码 `diagnostics.py`（单侧判据）；测试 `TestTemporalImpossibility` | 父[20,30]/子[5,7] → exit **0** 并写 XML（解锁合法）；父[5,7]/子[20,30] → exit **1** `Temporal impossibility`（真阳性保留） |
| 003 跨 alignment taxon 空间 | **部分**（按基线降级 P0→P1） | 代码 `config.py::_validate_shared_taxon_space`；测试 `TestSharedTaxonSpace` | 解析期即报错并指明缺失/多余 taxon（早失败）；**根因（单一共享树、taxonset 取第一分区）未消除**——属模型层改造，非本次范围 |
| 004 tipsonly 静默丢弃 | 已修复 | 代码 `config.py::_validate_calibrated_yule_capabilities` | `tipsonly:true` → exit 1，错误信息说明 CalibrationPoint 无 tipsonly 输入 |
| 005 RLC `clock_rate` 被忽略 | 已修复 | 代码 `model.py`（RLC 写 `clock.rate`、state 节点、默认先验、`clockRateScaler`） | `config_rlc.xml`：`RandomLocalClockModel` + `<parameter id="alignment.clockRate" name="stateNode" … estimate="true" lower="0"/>` + `clock.rate` idref + `log` 算子；真机 VALID |
| 006 多校准 + stem 未拒绝 | 已修复 | 同上 | `use_originate:true` 且多点 → exit 1（引 CalibratedYuleModel “not implemented…”） |
| 007 `monophyletic:false` 被硬化 | 已修复 | 同上 | exit 1，说明会退化为硬约束 |
| 008 零校准未拒绝 | 已修复 | 同上 | `calibrations: []` → exit 1（CalibratedYuleInitialTree 的 `calibrations` 为 REQUIRED） |
| 009 `tip_dates` 被忽略 | 已修复 | 代码 `config.py::_parse_tip_dates` | 非法 trait 名 → exit 1（合法值 `date-backward/date-forward`）；`config_tip_dates.yaml` 生成并通过结构校验 |
| 010 UCLN 均值契约 | 已修复 | 代码 `model.py`（`meanInRealSpace="true"`、去 `normalize`、M `estimate="false"`） | `config_relaxed_clock.xml`：`UCRelaxedClockModel` + `meanInRealSpace="true"` + `<parameter name="M" value="1.0" estimate="false"/>` + `normalize` 命中 0；真机 VALID |
| 011 初始树 rootHeight | 已修复 | 代码 `model.py::_estimate_calibration_age`（`compute_distribution_stats` 的 `hpd_upper`，中位数 5×封顶） | 静态定位确认；测试 `TestStartingRootHeight`（lognormal / beta 带 offset / None）。复用复核的 hpd_upper 思路，并按建议加封顶 |

### 指纹、storeEvery、Gate 3、流水线（012–017）

| 编号 | 结论 | 位置 | 证据 |
|---|---|---|---|
| 012 指纹对等价写法不稳定 | 已修复 | 代码 `models.py::to_canonical_dict`、`reproducibility.py`；测试 `TestFingerprintCanonicality` | `fingerprint` 两次运行 `config_hash/full_hash/data_hash` 恒等；指纹 `B2P-683694fabe0b-0.2.1` 与文档逐字一致（仅 `generation_time` 变，属设计） |
| 013 store_every 语义 | 已修复 | 代码 `models.py`（`STORE_EVERY_CHAIN_DIVISOR=10`、`default_store_every`）、`config.py` 文案 | 显式 `store_every:10000` → `storeEvery="10000"`；缺省 chain=10,000,000 → `storeEvery="1000000"`（=chain//10） |
| 014 JRE 误报“模型被拒” | 已修复 | 代码 `beast2_validate.sh`（jdk.compiler 探测、崩溃关键字→exit 2）、`launcher.jar`（含 `Beast2Validator.class`）、`validator.py::_validator_setup_problem` | `unzip -l launcher.jar` 见 `Beast2Validator.class`；`SETUP_CRASH_RE` 覆盖主类缺失/JNI 崩溃；`TestValidatorAvailability` |
| 015 Snakemake 路径基准 | 已修复 | 代码 `reproducibility.py::_stage_config_file/_stage_sequences` | 配置与比对复制进 workflow 目录，`configfile:`/`inputs` 用裸名；`test_reproducibility.py` + `TestPipelineTemplates` |
| 016 Nextflow 未 stage / 无 publishDir | 已修复 | 代码 `generate_nextflow` | `params.outdir="results"`、4×`publishDir`、`params.sequences` + `Channel.fromPath`；`test_nextflow_publishes_and_takes_the_sequences` |
| 017 `ucld_stdev` 固定值 TypeError | 已修复 | 代码 `model.py`（`upper` 仅非 None 时写） | `test_a_fixed_stdev_without_an_upper_bound_does_not_crash`；全量测试通过 |

### API/CLI 契约（018–024、027–030、052–056）

| 编号 | 结论 | 位置 | 证据 |
|---|---|---|---|
| 018 API/CLI 契约不对称 | 已修复 | 代码 `api.py`（`Beast2GateError/Beast2UnavailableError/Beast2ValidationError`、`allow_unvalidated`）、`__init__.py` | `TestGateExceptions`、`TestExceptionContracts`；`ConfigError` 为 `ValueError` 子类 |
| 019 组装期异常泄漏 traceback | 已修复 | 代码 `main.py`（`except Exception` 单行化、`--debug`/`BEAST2PY_DEBUG`） | `test_an_unexpected_assembly_error_is_one_line`、`test_debug_restores_the_traceback` |
| 020 默认先验未披露 | 已修复（披露方式偏离基线，已告知） | 代码 `xml_writer.py`（XML 头注释）、`main.py -v` | 生成 XML 含 `Default priors supplied by Beast2Py …`；`-v` 输出到 **stderr**（实跑确认）。sidecar 键集不变，避免与 026 冲突 |
| 021 内联参数缺 `estimate="false"` | 已修复（影响按复核降级 P3） | 代码 `model.py` | UCLN `M value=1.0 estimate="false"`；UCE `mean value=1.0 estimate="false"` |
| 022 零比较仍报 OK | 已修复 | 代码 `main.py`（三态）、`diagnostics.py`（`stat-info`） | 单校准 → `[INFO] Semantic check: nothing to compare … not a pass`；`TestSemanticTriState` |
| 023 methods.tex 节点语义 | 已修复 | 代码 `reproducibility.py`（tipsonly/root/stem/crown 分别措辞，引文拆 key） | `TestMethodsNodeWording`；`examples/output_basic.methods.tex` 重生成 |
| 024 `min`/`max` 死代码 | 已修复（方案 A，偏离复核倾向 B，已告知） | 代码 `config.py`（归一化 + `DeprecationWarning`） | `TestUniformAlias`（归一化+警告；冲突报错）；白名单移除 min/max |
| 027 `generate --diagnose` 无报告 | 已修复 | 代码 `main.py` | 实跑产出 `diagnostics/report.html` + `sensitivity/sensitivity_manifest.tsv` + `calibration_distributions.png` |
| 028 退出码语义 | 已修复 | 代码 `main.py`、文档附录 A | `diagnose` 默认 0；`--fail-on-conflict` → 1；`generate`（冲突）→ 1；缺输出 → 2（均实测） |
| 029 stdout/stderr 与 ANSI | 已修复 | 代码 `main.py`（`_info/_success/_verbose`→stderr；颜色仅 stderr TTY 且无 `NO_COLOR`/`CLICOLOR=0`） | `generate -v`：stdout **0 字节**，日志全在 stderr（1011 字节） |
| 030 `tool_version` 可伪造 | 已修复（机制偏离复核“剔除”，改为“强制为运行版本”，已告知） | 代码 `reproducibility.py` | 哈希内 `tool_version` 固定为运行版本；不同则另记 `declared_tool_version`（仅差异时出现）；`test_the_yaml_cannot_choose_the_version_suffix` |
| 052 无参数退出 0 / 缺 `-m` | 已修复 | 代码 `main.py`（无子命令→2，help→stderr）、新增 `beast2py/__main__.py`、文档 | `python -m beast2py --version` → `Beast2Py v0.2.1`（0）；无子命令 → exit **2**，stdout 0B / stderr 1646B |
| 053 未知键无建议 | 已修复 | 代码 `config.py`（`difflib.get_close_matches` cutoff 0.6） | `TestUnknownKeySuggestion` |
| 054 `-o` 必填掩盖配置错误 | 已修复 | 代码 `config.py`（`output_file` 缺省 None）、`main.py`（回落 `output.file`，皆无则 exit 2） | `test_output_falls_back_to_the_configured_file`、`test_a_config_without_an_output_file_asks_for_one` |
| 055 quick 无 choices | 已修复 | 代码 `main.py`（`type=str.lower` + `choices`） | `type=str.lower`+`choices` 三处；`test_an_invalid_quick_model_fails_at_parse_time`、大写仍可用 |
| 056 API 返回类型 | 已修复 | 代码 `api.py`（具体类型 + `os.PathLike`） | `-> DiagnosticReport/ValidationResult/List[Conflict]`；`ConfigInput` 含 `os.PathLike`；mypy 0 错误 |

### 工程与质量门禁（031–044、050–051）

| 编号 | 结论 | 位置 | 证据 |
|---|---|---|---|
| 031 浅克隆硬失败 | 已修复 | 测试 `test_disclosed_regressions.py::_is_shallow_clone`；CI `fetch-depth: 0` | 本机浅克隆 → skip；**模拟全历史（去 shallow + 补 v0.1.1/v0.1.2/v0.2.0 标签）→ 23 passed / 0 failed**，证明非过度跳过 |
| 032 覆盖率无门禁 | 已修复 | `pyproject.toml` `[tool.coverage.*]`、CI `--cov-fail-under=79`（仅 ubuntu/3.12） | 本地 82.49% ≥ 79 通过；CI 步骤确认为 79 |
| 033 mypy 盲区 | 已修复 | `pyproject.toml` `files`+`check_untyped_defs`；CI 裸 `mypy` | 42 source files 0 错误（含 tests） |
| 034 api.py 覆盖率 56% | 已修复 | 测试 `tests/test_api.py`（38 用例） | api.py **72%**（实测） |
| 035 sequence.py 覆盖率 47% | 已修复 | 测试新增 simple/NEXUS 分支；修句柄泄漏 | sequence.py **73%**（实测） |
| 036 矩阵腿 skip 无预算 | 已修复 | CI “Assert the skips are the expected ones” | 原因白名单 + 动态比对收集数；本机 `-rs` 原因均命中白名单 |
| 037 validator 缺真实进程用例 | 已修复 | 代码 `validator.py`（`timeout` 参数化）、测试 `TestValidatorFailureModes` | 4 例（VALID/INVALID/SETUP-ERROR/超时）走真实子进程 |
| 038 Snakemake dry-run 永久跳过 | 已修复 | CI `workflow-templates` job（`pip install snakemake-minimal`，纳入 `ci-gate`） | 本机无 snakemake 仍 skip（诚实标注）；CI 承担实跑 |
| 039 示例注释溯源矛盾 | 已修复 | 文档 `examples/config_basic.yaml` | 改为“taxa 名与长度取自 Primates.nex，序列随机生成；合成比对，不作生物学解读” |
| 040 FilteredAlignment 无断言 | 已修复 | 测试 `test_audit_…::TestFilteredAlignmentSpec` | 断言精确串 `beast.base.evolution.alignment.FilteredAlignment` |
| 041 未使用的 lxml extra | 已修复 | `pyproject.toml` 删除 `[xml]`；文档删除宣传 | wheel METADATA 仅 `Provides-Extra: dev`，无 lxml |
| 042 空的 `-m "not slow"` | 已修复 | CI 删除该过滤 | 全库 `not slow` 命中 0 |
| 043 警告不受控 | **部分** | 代码告警均实现；测试 `pytest.warns` 覆盖 Beta/OneOnX/Poisson/soft-bound/rootCalibration/min-max | **复核点名的 2 类（非有限参数、FASTA 表头截断）无 `pytest.warns` 守卫**；变异删除后仅 lint 报错、行为测试 0 失败（见 §五） |
| 044 3.13 未进矩阵 | 已修复 | CI 矩阵 + `pyproject` classifier | 矩阵 `3.10–3.13`；`requires-python` 仍 `>=3.10` |
| 050 add-on 检测两套实现 | 已修复 | 代码 `xml_writer.py::required_packages(xml)` 复用 | `main.py` 改调 `required_packages`；`TestAddOnDetection` |
| 051 相对 spec / seed 表述 | 已修复 | 代码 `model.py`（全限定 `beast.base.inference.parameter.*`）、文档 `architecture_{en,zh}.md` | 生成 XML `spec="parameter.*"` 命中 **0**；架构文档改为“刻意不写入 seed”（与 `xml_writer` 一致） |

### 文档批次（025、026、045–049、057）

| 编号 | 结论 | 位置 | 证据 |
|---|---|---|---|
| 025 版本字面量 0.2.0 | 已修复 | 文档 README\*/手册/capability_coverage | `0.2.0` 仅剩历史版本 DOI 列表（合法）；`--version`/手册/tool_version 均 0.2.1 |
| 026 fingerprint 10 vs 11 键 | 已修复（代码按基线 10 键，文档对齐） | 文档手册 | 手册注明 10 键 + “`generate --fingerprint` 才写第 11 键 `xml_digest`”；实测 10 键 |
| 045 发版元数据 5 项 | 已修复 | `CITATION.cff`、`.zenodo.json`、README、CHANGELOG | CITATION 补 0.2.0/0.2.1 DOI；zenodo 描述去 Gate 编号；CHANGELOG `[Unreleased]` 置顶 |
| 046 教程缺 calibrations.yaml | 已修复 | `docs/tutorial_{en,zh}.md` | 校准 YAML 块前置到 `quick` 命令前 |
| 047 README prior-summary 无法开箱 | 已修复 | `README.md` | 单列为“唯一需自备输入”，给出 `beast -sampleFromPrior` + 两步命令 |
| 048 PyPI 相对链接 | 已修复 | `README.md`（12 处）/`README_zh.md` | 非 http 链接仅剩页内锚点 `](#validation)`（合法） |
| 049 能力矩阵证据不可复现 | 已修复 | `docs/capability_coverage.md` | “BEAST2 live-validation evidence” + “Reproducing the evidence” 三命令（含 JDK17/`BEAST2_JAR`/`-rs` 前置） |
| 057 示例 `ucld.stdev` 表述 | 已修复 | `examples/config_relaxed_clock.yaml`、手册 | 改为“本示例保守选择，非 BEAUti 默认”；`normalize`→`meanInRealSpace` |

---

## 五、测试完整性审计（步骤 4）

方法：对代码补丁做结构化扫描（删除的 `def test_`、新增 skip/xfail、删除/新增 `assert`），并对可疑 hunk 逐段人工核对；文档补丁不含 `tests/**`（21 文件清单确认）。

- **删除测试**：仅 1 处“删除”，实为**重命名**：`test_calibrated_yule_writes_forparent_only_for_a_stem_point` → `…_parentof_…`，并**新增反向断言** `assert elem.get("forParent") is None`（强化，非弱化）。
- **新增 skip/xfail**：代码补丁中 **0** 处新增 `pytest.skip`/`xfail`/`skipif`。
- **断言变化**：删除 51 行 / 新增 192 行（净增）。删行全部为**随语义/输出变更的等价替换或强化**，无“直接丢弃断言”：
  - 术语替换：`"Gate 1/3 passed"` → `"Structural check passed"`（对应 029/022 的输出改名）；
  - 期望值修正：无子命令 `ret == 0` → `ret == 2`（对应 052）；
  - 类型安全强化：`elem.get("spec")` → `(elem.get("spec") or "")`；`clock_rate.estimate` 前加 `rate is not None` 断言；
  - 流分离：`capsys.out` → `out+err`（对应 029）；
  - mypy 基线测试**改写为更强**：断言 CI 不含 `MYPY_BASELINE`、且 `run: mypy` + `files`/`check_untyped_defs` 存在。
- **唯一需标注的轻微放宽**：`test_gate2_boundary.py` 中 `assert "Semantic check passed" in printed or "nothing to compare" in printed` 用了 `or`——由 022 的三态（单校准为 INFO）导致，属**合理**；该用例仍断言 `"It cannot rule out:"` 与全部 `NOT_DETECTABLE_LABELS`。
- **结论**：**未发现通过删除测试、放宽关键断言或把失败改为 skip/xfail 来“变绿”的行为。** 全部 702/721 通过都来自真实断言。

**043 的完整性缺口（实测证据）**：在一次性副本中删除 `config.py` 非有限参数 `warnings.warn` 与 `sequence.py` FASTA 截断 `warnings.warn` 后，全量测试 **2 failed / 700 passed**，而 2 个失败**均为 lint**（未使用 `warnings` 导入、未使用局部变量 `more`），**无任何行为断言失败**。说明复核点名的这 2 类告警没有 `pytest.warns`/`filterwarnings` 守卫，删除它们只会被 lint 意外捕获。故 043 记 **部分**。

---

## 六、术语验收（步骤 5）

扫描范围与命令：`grep -rniE 'gate|tier' README.md README_zh.md docs/ examples/ CONTRIBUTING.md CITATION.cff .zenodo.json`，排除 `beautier`/`babette`/`delegates`。

| 指标 | 结果 |
|---|---|
| `tier` 命中 | **0** |
| `gate` 正文黑话 | **0** |
| `gate` 真实标识符 | **10**（全部合理保留） |
| CHANGELOG `[Unreleased]` gate/tier | **0**（唯一含 “tier” 的行是 `beautier` 专有名词） |

10 处真实标识符明细：
- `Beast2GateError`（README.md:188、README_zh.md:173）——公开 Python 异常类名（`api.py:107` 存在）；
- `ci-gate`（README.md:251,437、README_zh.md:231,335、CONTRIBUTING.md:41,218）——`ci.yml:366-367` 真实的聚合检查名，分支保护要求；
- `gate2_scope_lines()` / `gate2_scope_html()`（architecture_en.md:113、architecture_zh.md:111）——`diagnostics.py:123,138` 真实函数名。

> CHANGELOG **历史已发布段落**（0.2.0/0.1.2/…，行 213–356）仍保留 `Gate 0/1/2/3` 描述——按“不删改已发布记录”原则原样保留，非回归。当前 `[Unreleased]` 与全部正文材料**正文黑话为 0**。

---

## 七、行为证据（步骤 6）

| 抽查项 | 结果 |
|---|---|
| 19 份示例 generate+validate | **19/19 全绿**：`generate` exit 0、`validate` 结构检查 exit 0 |
| 19 份示例 BEAST2 实机 | **17 VALID**；2 个需 add-on（`config_bd_skyline`→bdsky、`config_nested_sampling`→NS）本机未装，属环境缺失、非产品缺陷 |
| `generate --diagnose` 产出 report.html | 产出 `diagnostics/report.html`、`sensitivity/sensitivity_manifest.tsv`、`calibration_distributions.png` |
| `fingerprint` 稳定性 | 两次运行 `config_hash/full_hash/data_hash/tool_version` **完全一致**，指纹 `B2P-683694fabe0b-0.2.1` 与文档逐字一致；仅 `generation_time`（时间戳）变化，设计如此 |
| `diagnose --fail-on-conflict` 退出码 | 默认 0；加 `--fail-on-conflict` → **1**；`generate`（同冲突）→ 1 |
| 日志走 stderr | `generate -v`：stdout **0 字节**，全部日志在 stderr |
| `python -m beast2py` | `--version` → `Beast2Py v0.2.1`（0）；无子命令 → exit **2**，help 到 stderr |
| CalibratedYule 拒绝场景 | 004/006/007/008/009 全部 exit 1 且不写文件（错误信息明确） |
| 002 判据双向 | 合法嵌套 [20,30]/[5,7] → 0；真不可能 [5,7]/[20,30] → 1 |
| 001 stem + 真机 | `parentOf="true"` + `Level 2/2 passed (BEAST2 live validation)`；全 XML 无 `forParent` |
| RLC/UCLN 关键属性 | UCLN：`meanInRealSpace="true"`、`M estimate="false"`、无 `normalize`；RLC：`clock.rate` 状态节点 `estimate="true"` + `log` 算子；UCE：`mean estimate="false"` |
| storeEvery 语义 | 显式 10000 保留；默认 chain=10,000,000 → 1,000,000（=chain//10） |
| 全限定 spec | 生成 XML `spec="parameter.*"`（相对名）命中 **0** |

覆盖：P0/P1（001、002、004、005、008、009、010、011、012、013、014、015、016、017）均至少一条实测；P2/P3 关键项（018、019、021、022、023、027、028、029、030、052、054、055、056）以测试+静态/实测覆盖。

---

## 八、残余风险与未完成项

1. **003 根因未消除（部分）**：仍是“单一共享树 + taxonset 取第一分区”。本次仅把不一致提前为清晰的配置错误。真正支持每分区独立 taxon 空间需模型层改造（超出本批范围）。若上游继续用不一致的 taxon 名，仍会在配置检查期被拒（exit 1），不会产出错误 XML。
2. **043 有 2 类告警缺测试守卫（部分）**：`config.py` 非有限参数告警、`sequence.py` FASTA 表头截断告警均实现正确，但无 `pytest.warns`/`filterwarnings` 断言；变异测试证明删除它们只被 lint 捕获。建议补 2 条 `pytest.warns`（这是**测试守卫**缺口，非功能缺陷）。
3. **BEAST2 全历史标签不可在本沙箱端到端复现**：本沙箱 `origin` 仅暴露 `v0.2.1`，克隆为 shallow。031 的 skip 在本地成立；已用“去 shallow + 合成 v0.1.1/v0.1.2/v0.2.0 标签”的模拟证明全历史下该用例 **23 passed**。**风险**：若上游真实仓库缺少 `v0.1.1/v0.1.2/v0.2.0` 标签，CI（fetch-depth 0）会**失败而非跳过**（fail-closed，可见），需上游确保这些 release tag 存在。
4. **两个 add-on 集成用例仍跳过**：`config_bd_skyline`/`config_nested_sampling` 需 bdsky、nested-sampling 插件，本机未安装。XML 结构与 17 个核心示例的真机 VALID 已覆盖；这两个仅差“插件类可解析”这一层。
5. **snakemake dry-run 未在本机实跑**：本机无 `snakemake-minimal`，该用例 skip；CI 新增 `workflow-templates` job 会真实执行。若模板与 snakemake 8 有差异需一轮 CI 迭代。
6. **11 的回归覆盖窄于复核建议**：复核建议“11 种分布 × offset 0/>0”参数化；实现为 lognormal / beta（带 offset）/ None 代表性用例。功能修复正确，测试广度略窄。
7. **测试侧 3 个 ResourceWarning**：`test_review_a_fixes.py` 内 3 处未关闭文件句柄，仅在 `-W default` 下出现（默认门禁不显示），属测试卫生，非产品缺陷；代码侧 `sequence.py` 的句柄泄漏已修。
8. **二进制 `launcher.jar`**：补丁以 `git diff --binary` 携带，可正常应用，但代码评审无法逐行看。若团队不接受二进制入库，可回退该 hunk 仅保留 `jdk.compiler` 探测 + 崩溃关键字防线（复核备选路径），功能不受影响。
9. **开发工具版本**：沙箱镜像缺 5/6 钉版，已从 `pypi.org` 安装精确钉版；若离线镜像构建，需预置这些版本，否则 `pip install -e ".[dev]"` 会失败（这是**环境**问题，非仓库缺陷）。

---

## 九、交付物

| 文件 | 说明 |
|---|---|
| `final/final-validation-report.md` | 本报告 |
| `final/final-test-log.txt` | 关键命令的逐字输出（环境、补丁兼容、门禁、BEAST2、行为、术语） |
| `final/beast2py-all-fixes.patch` | 从 base `9c537d1` 起的合并补丁（57 文件，含 `launcher.jar` 二进制，`git apply --binary` 可在干净 base 重建与验收树一致的源码树） |

复现要点：
```bash
git clone <repo> && cd <repo> && git checkout 9c537d1
git apply --binary final/beast2py-all-fixes.patch
python -m venv .venv && . .venv/bin/activate
pip install -e ".[dev]"           # 离线镜像需预置 pytest 9.2.0 等 6 个钉版
black --check . && flake8 beast2py tests && mypy
pytest tests -q -rs
pytest tests -q --cov=beast2py --cov-branch --cov-fail-under=79
python -m build && twine check dist/*
# 真机：JDK17 + BEAST2 2.7.7，export BEAST2_JAR=.../BEAST.base.jar
pytest tests/test_beast2_validation.py -q -rs
bash beast2_validate.sh examples/output_basic.xml       # -> VALID
```
