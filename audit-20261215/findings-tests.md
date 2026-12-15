# Beast2Py「测试执行与质量门禁」深度评估报告

| 项目 | 内容 |
| --- | --- |
| 被测仓库 | Beast2Py（https://github.com/ZengZichao/Beast2Py，`main`） |
| 仓库快照 | commit `9c537d1` `chore(release): v0.2.1 (#31)`，版本 `0.2.1` |
| 审计日期 | 2026-12-15 |
| 审计范围 | 测试套件执行、失败归因、lint/类型/打包门禁有效性、Gate 3（BEAST2 集成）、覆盖率缺口与 CI 盲区 |
| 仓库改动 | **无**。未 commit、未 push、未修改任何被跟踪文件；所有破坏性/注入实验均在 `/tmp` 副本中进行 |
| 主要证据 | 本目录 `evidence/` 下 5 份完整 pytest 日志 |

---

## 0. 结论摘要（最关键的 8 条）

1. **测试套件本身是健康的**：在完整克隆（含全部 5 个 tag）下 `602 passed, 22 skipped, 0 failed`。三方版本一致（3.10.21 / 3.12.14 / 3.13.5 结果完全相同）。唯一失败用例是**浅克隆环境缺失导致的**，不是产品缺陷。
2. **但该失败暴露了一个真实的测试设计缺陷**：`test_registry_ids_are_unique_and_versions_are_released` 用 `git tag -l` 的「全有或全无」判据保护自己。`git clone --depth 1` 会得到恰好 1 个 tag，于是它既不跳过也不通过，直接红掉——任何浅克隆的开发者都会撞上。实测：depth-1 克隆 `1 failed`，`--no-tags` 克隆 `1 skipped`，完整克隆 `23 passed`。
3. **Gate 3 在无 JDK 环境下默认是"静默跳过"**：22 个跳过项中有 21 个是 BEAST2 集成测试。CI 的 PR 流水线里 6 条矩阵腿全部跳过它们，只有 `integration` 这一条 ubuntu/3.12 的腿真正跑 Gate 3 → 3.10/3.11/macOS 从未对真实 BEAST2 验证过 XML。
4. **本轮审计在临时环境里真实把 Gate 3 跑通了**（下载 BEAST 2.7.7 Linux tarball，其自带 Zulu 17.0.3 JRE）：`19 passed, 2 skipped`（2 个 skip 是 BDSKY / NS 插件未装）。通过的 19 例含 **17 份示例配置** + 已提交的 `examples/output_basic.xml` + `quick` 命令产物，全部被 BEAST2 自己的 XMLParser 接受。
5. **发现一个真实产品缺陷（高）**：当预编译字节码 `beast2py/tools/classes/` 不在、而机器上只有 BEAST2 官方 tarball 自带的 **JRE（非 JDK）**时，`beast2_validate.sh` 会落到 JDK single-file source 模式，JVM 报 `InternalError: Module jdk.compiler not in boot Layer`；脚本 `exec` 后把 java 的 exit 1 原样透出，`beast2py validate --beast2` 于是打印 **`Level 2/2 failed (Gate 3): BEAST2 rejected the model`（exit 1）**，把"工具装不全"误报成"模型被 BEAST2 拒绝"。这是脚本自己注释里明令禁止的错误映射（setup error 必须是 2）。
6. **覆盖率没有任何门禁**：`--cov` 只产报告，`pyproject.toml` 无 `--cov-fail-under`，`codecov` 上传 `fail_ci_if_error: false` 且无 coverage 状态检查。实测只跑 `tests/test_utils.py` 得到 **9% 覆盖率仍 exit 0**。当前基线 81%，`api.py` 仅 **56%**、`sequence.py` **47%**。
7. **mypy 门禁有两处结构性盲区**：`files = ["beast2py"]` 不检查 `tests/`（在测试文件里写 `x: int = "str"` 仍然 `Success: no issues found`）；未开 `check_untyped_defs`，因此漏掉一个真实的 `union-attr` 隐患 `beast2py/sequence.py:382`。量化：仅开 `check_untyped_defs`（包内）→ 1 个错误；再纳入 `tests/` → 93 个错误。
8. **变异测试显示单元测试对 XML 语义的断言偏弱**：4 个手工变异体中 3 个被杀死，但「把 `FilteredAlignment` 的 `spec` 改成 `Alignment`」**存活**（全仓库测试中没有一处断言 `FilteredAlignment`）。BEAST2 集成测试能兜住，但纯单元层兜不住。

---

## 1. 环境、依赖解析与执行方法

### 1.1 环境基线

| 项 | 值 | 说明 |
| --- | --- | --- |
| OS | Linux x86_64，时区 Asia/Shanghai | 容器内，uid 1000，无 root |
| 系统 Python | 3.13.5 | 不在 CI 矩阵内，用于兼容性探测 |
| 追加解释器 | CPython **3.12.14**、**3.10.21**（`uv python install`） | 3.12 对应 CI 的 lint/主测试腿 |
| 初始 JDK | **无**（`java: command not found`，`/usr/lib/jvm` 为空） | 需自行准备 |
| 初始 BEAST2 | **无**（`$BEAST2_JAR` 空，`~/.beast` 不存在） | 需自行准备 |
| 磁盘 | 1.3 TB 可用 | 足够安装 BEAST2 |

**环境限制说明（重要）**：本环境预置的 pip 镜像 `mirrors.volces.com` 是**旧快照**，缺 `pytest==9.2.0`、`pytest-cov==7.1.0`、`flake8==7.4.1`、`black==26.10.1`（镜像最高分别为 9.1.1 / 7.0.0 / 7.3.0 / 26.5.1）。首次 `uv pip install -e ".[dev]"` 因此报：

```
× No solution found when resolving dependencies:
╰─▶ Because there is no version of pytest==9.2.0 and beast2py[dev]==0.2.1
    depends on pytest==9.2.0, we can conclude that beast2py[dev]==0.2.1
    cannot be used.
```

逐个核对真实 PyPI（`https://pypi.org/pypi/<name>/<version>/json`）全部返回 **HTTP 200**，说明 6 个精确 pin 都是真实存在的版本，**这是镜像滞后，不是仓库缺陷**。故改用 `--index-url https://pypi.org/simple` 完成安装。

### 1.2 依赖解析结果（实际安装）

```bash
# 3.12 主环境
uv venv --python 3.12 /tmp/venv312
uv pip install --python /tmp/venv312/bin/python --index-url https://pypi.org/simple -e ".[dev]"

# 对照：真实 pip 复现（venv + pip 25.x/26.x）
python3.12 -m venv /tmp/venvpip312
PIP_INDEX_URL=https://pypi.org/simple /tmp/venvpip312/bin/python -m pip install -e ".[dev]"
```

两条路径解析结果一致，**37 个包，所有 dev pin 精确命中**：

```
beast2py==0.2.1 (editable, file:///workspace/Beast2Py-rqp03h6a)
pytest==9.2.0          pytest-cov==7.1.0      flake8==7.4.1
black==26.10.1         mypy==2.4.1            types-pyyaml==6.0.12.20261030
pyyaml==6.0.5          biopython==1.88        numpy==2.5.5
scipy==1.18.1          matplotlib==3.11.2     defusedxml==0.7.1
coverage==7.18.0       pycodestyle==2.15.0    pyflakes==4.0.3  mccabe==0.7.0
platformdirs==4.15.1   pluggy==1.7.0          iniconfig==2.3.1
contourpy==1.4.0  cycler==0.12.1  fonttools==4.69.1  kiwisolver==1.5.1
pillow==13.0.0  pyparsing==3.3.3  python-dateutil==4.0.0  pytokens==0.4.1
packaging==26.4  pathspec==1.1.1  click==8.5.1  ast-serialize==0.13.1
mypy-extensions==1.2.0  typing-extensions==4.16.0  tzdata==2026.6  librt==0.17.0
```

结论：`pip install -e ".[dev]"` 在 3.10/3.12/3.13 上均可安装，pin 有效，无版本冲突。

### 1.3 执行命令清单（全部实际执行过）

```bash
# A. 测试
pytest tests/ -v -rs --cov=beast2py                      # 3.12，无 BEAST2
pytest tests/ -v -rs --cov=beast2py                      # 3.12，有 BEAST2
pytest tests/ -q --cov=beast2py --cov-report=term-missing # 覆盖率明细
pytest tests/ -q                                         # 3.10.21 / 3.13.5
pytest tests/test_beast2_validation.py -v -rs            # Gate 3 单跑

# B. 门禁
black --check .
flake8 beast2py tests --count --statistics
mypy
python .github/validate_workflows.py

# C. 打包 / 发布完整性
python -m build --wheel --sdist
pip install dist/*.whl && python -c "...XMLValidator._bundled_validator_script()..."
beast2py list-models
twine check --strict dist/*

# D. 归因实验（均在 /tmp 副本，仓库零改动）
git clone https://github.com/ZengZichao/Beast2Py /tmp/fullclone          # 全 tag
git clone --depth 1 https://github.com/ZengZichao/Beast2Py /tmp/depth1   # 1 个 tag
git clone --depth 1 --no-tags ... /tmp/notags                            # 0 个 tag（等价 CI）
变异测试脚本 /tmp/mutate.py（4 个变异体 × 全量套件）
```

---

## 2. 测试执行结果

### 2.1 执行矩阵

| # | 环境 | 命令 | 结果 | 耗时 | 覆盖 |
| --- | --- | --- | --- | --- | --- |
| 1 | py3.12.14，无 JDK/BEAST2 | `pytest tests/ -v -rs --cov=beast2py` | **1 failed, 601 passed, 22 skipped**, 6 warnings | 33.27 s | 81% |
| 2 | py3.12.14，JRE17 + BEAST 2.7.7 | 同上 | **1 failed, 620 passed, 3 skipped** | 32.86 s | 81% |
| 3 | py3.10.21，无 JDK | `pytest tests/ -q` | **1 failed, 601 passed, 22 skipped** | 26.16 s | — |
| 4 | py3.13.5，无 JDK | `pytest tests/ -q` | **1 failed, 601 passed, 22 skipped** | 25.04 s | — |
| 5 | py3.12，**完整克隆**（5 个 tag） | `pytest tests/ -q -rs` | **602 passed, 22 skipped, 0 failed** | 15.45 s | — |
| 6 | py3.12，JRE17 + BEAST 2.7.7 | `pytest tests/test_beast2_validation.py -v -rs` | **19 passed, 2 skipped** | 12.33 s | — |
| 7 | py3.12，JRE17，**移除预编译 classes** | 同 #6 | **19 failed, 2 skipped** | 8.15 s | — |

收集数 **624**，与仓库声明的「约 624 项」完全一致。失败数在所有 Python 版本上都是同一个用例，**无版本相关失败**。

### 2.2 唯一失败用例：逐个分析

```
FAILED tests/test_disclosed_regressions.py::TestDisclosedDefectRegistry::
       test_registry_ids_are_unique_and_versions_are_released

E  AssertionError: ('TOOL-VERSION-010', '0.1.1', ['0.2.1'])
E  assert '0.1.1' in {'0.2.1'}
```

**归因：环境缺失（主因）+ 测试缺陷（次因）；不是产品缺陷。**

证据链（三组对照实验，全部实跑）：

| 克隆方式 | `git tag -l` | 该用例结果 |
| --- | --- | --- |
| `git clone --depth 1` | `v0.2.1` | **FAILED** `assert '0.1.1' in {'0.2.1'}` |
| `git clone --depth 1 --no-tags`（≈CI） | （空） | **SKIPPED** `git tags are not available in this checkout…` |
| `git clone`（完整） | `v0.1.0 v0.1.1 v0.1.2 v0.2.0 v0.2.1` | **23 passed** |

上游 API 亦确认 5 个 release 均存在：

```
$ curl -s https://api.github.com/repos/ZengZichao/Beast2Py/releases | grep tag_name
"tag_name": "v0.2.1"  "v0.2.0"  "v0.1.2"  "v0.1.1"  "v0.1.0"
```

即：`fixed_in` 里出现的 `0.1.1 / 0.1.2 / 0.2.0` 都是**真实已发布**的 tag，断言本身没错；本地是浅克隆（`.git/shallow` 存在），只拿到了指向 HEAD 的那一个 tag。

真正的**测试缺陷**在于判据设计（`tests/test_disclosed_regressions.py:379-392`）：

```python
tags = {line.strip().removeprefix("v") for line in subprocess.run(
    ["git", "tag", "-l"], cwd=str(REPO), capture_output=True, text=True).stdout.splitlines()}
if not tags:                       # ← 只有"一个 tag 都没有"才跳过
    pytest.skip("git tags are not available …")
for entry in DISCLOSED_DEFECTS:
    assert entry["fixed_in"] in tags, (...)
```

`if not tags` 无法区分「tag 不可用/不完整」与「该版本确实从未发布」。任何 `--depth N` 的浅克隆（默认就会带上 HEAD 那个 tag）都会掉进缝隙：**本该 skip 的场景变成了 hard fail**，而**本该 fail 的场景（CI 里）变成了 skip**。

### 2.3 跳过项清单（-rs 原始原因）

| 数量 | 位置 | 原因 | 性质 |
| --- | --- | --- | --- |
| 19 | `test_beast2_validation.py:159`（每个示例配置一条参数化） | `BEAST2 integration check unavailable: needs beast2_validate.sh, the BEAST.base jar and JDK 17+ (java detected: none)` | 环境缺失（本机无 JDK/BEAST2） |
| 1 | `test_beast2_validation.py:187` | 同上（`examples/output_basic.xml` 复验） | 环境缺失 |
| 1 | `test_beast2_validation.py:196` | 同上（`quick` 命令产物复验） | 环境缺失 |
| 1 | `test_review_a_fixes.py:913` | `snakemake is not installed in this environment` | **永久性**：CI 从不安装 snakemake |
| 2 | （有 BEAST2 时新增）`test_beast2_validation.py:167` | `add-on package required by config_bd_skyline.yaml / config_nested_sampling.yaml not found` | 可选插件未装（CI 会装 BDSKY/NS，故 CI 不跳） |

装好 BEAST2 后：21 个 BEAST2 skip → 19 pass + 2 add-on skip。**skip 归因清楚、可复现，符合"环境缺失"而非"产品缺陷"**。

### 2.4 覆盖率（`--cov=beast2py`，实测）

```
Name                          Stmts   Miss  Cover
beast2py/__init__.py              8      0   100%
beast2py/api.py                 274    120    56%   ← 最低
beast2py/calibration.py         152      8    95%
beast2py/config.py              908    197    78%
beast2py/diagnostics.py         533    108    80%
beast2py/main.py                621    124    80%
beast2py/model.py               654     58    91%
beast2py/models.py              208      5    98%
beast2py/partition.py            51      7    86%
beast2py/registry.py             21      4    81%
beast2py/reproducibility.py     250     35    86%
beast2py/sequence.py            188    100    47%   ← 次低
beast2py/trace.py               259     17    93%
beast2py/utils.py               203     38    81%
beast2py/validator.py           345     82    76%
beast2py/xml_writer.py          317     27    91%
TOTAL                          4992    930    81%
```

未覆盖语句按函数聚合（AST 映射，真实数据）：

| 模块 | 覆盖最差的可测函数（未覆盖语句数） |
| --- | --- |
| `api.py` | `validate_xml`(26)、`generate`(22)、`generate_pipeline`(16)、`generate_methods`(9)、`diagnose`(8)、`generate_fingerprint`(7)、`quick_generate`(6)、`detect_conflicts`(5)、`plot_calibrations`(4) |
| `sequence.py` | `_read_nexus_simple`(30)、`_read_fasta_simple`(27)、`_read_nexus`(17)、`read`(11)、`observed_characters`(8)、`validate_alignment`(5) |
| `validator.py` | `validate_with_beast2`(25)、`_check_semantic`(24)、`validate`(9)、`_beast2_reported_valid`(9)、`validate_file`(7) |
| `config.py` | `_build_config`(57)、`_parse_real_parameter`(16)、`_read_tip_date_csv`(15)、`_parse_tip_dates`(15)、`_parse_mcmc`(10) |
| `main.py` | `_run_diagnostics`(19)、`cmd_quick`(15)、`_validate_and_write`(15)、`cmd_prior_summary`(14)、`cmd_generate`(10)、`cmd_pipeline`(10) |

---

## 3. 质量门禁实测：能不能真的拦住问题

### 3.1 门禁在当前树上全部为绿

```bash
$ black --check .
All done! ✨ 🍰 ✨
40 files would be left unchanged.                      # exit 0

$ flake8 beast2py tests --count --statistics
0                                                      # exit 0

$ mypy
Success: no issues found in 16 source files            # exit 0（0 错误基线达成）

$ python .github/validate_workflows.py
ok   .github/workflows/ci.yml
ok   .github/workflows/codeql.yml
ok   .github/workflows/release.yml                     # exit 0
```

### 3.2 注入探针：门禁是否真的有牙齿（实验在 `/tmp/gatecheck` 副本）

| 探针 | 注入内容 | black | flake8 | mypy | 结论 |
| --- | --- | --- | --- | --- | --- |
| P1 | 未使用 import `os`、`List` | — | ✅ `F401` ×2 | — | flake8 有效 |
| P2 | 赋值未使用的局部变量 / 117 字符长行 | — | ✅ `F841`、`E501` | — | 100 列与未用变量均能拦 |
| P3 | 把 `class Alignment` 改成 `class   Alignment` | ✅ `would reformat` (exit 1) | — | — | black 有效 |
| P4 | `def f(a: int) -> str: return a` | — | — | ✅ `return-value` | 有注解函数能拦 |
| P5 | 语法错误 `def broken(:` | — | 解析即报 | ✅ 计 2 个 `error:`，ratchet 触发 | ratchet 不会被语法错误骗过 |
| P6 | **未注解函数体里的真实类型错误** `x + "s"` | — | — | ❌ **未报** | 见 T-04 |
| P7 | **`tests/` 里的类型错误** `x: int = "str"` | — | ✅ 无 flake8 违规 | ❌ **`Success: no issues found`** | 见 T-04 |
| P8 | 只跑 `tests/test_utils.py` 并 `--cov` | — | — | — | **9% 覆盖率，exit 0** → 见 T-03 |

### 3.3 打包与发布完整性（逐条复现 CI `packaging` job 的断言）

`python -m build --wheel --sdist` → `beast2py-0.2.1-py3-none-any.whl` + `beast2py-0.2.1.tar.gz`，全部断言通过：

| 断言 | 实测 |
| --- | --- |
| wheel 内 `beast2py/beast2_validate.sh` 可被发现 | ✅ `/tmp/venvpkg/lib/python3.12/site-packages/beast2py/beast2_validate.sh` |
| wheel 内 `tools/Beast2Validator.java` | ✅ |
| wheel 内 `tools/launcher.jar` (62 458 B)、`tools/classes/**.class`（含 `beast/pkgmgmt/*`） | ✅ |
| 控制台入口 | ✅ `beast2py list-models` → `Beast2Py v0.2.1 — Supported Models`，exit 0 |
| 许可证随 wheel 走 | ✅ `dist-info/licenses/LICENSE`、`…/beast2py/tools/NOTICE`、`…/LICENSE.BEAST2-LGPL-2.1.txt` |
| SPDX 元数据 | ✅ `License-Expression: MIT AND LGPL-2.1-only`；`License ::` 分类器为空 |
| `Requires-Python` | `>=3.10`；`Requires-Dist` 6 项运行时依赖 + dev/xml extras 正确 |
| sdist 关键文件 | ✅ `beast2_validate.sh`、`beast2py/beast2_validate.sh`、`tests/conftest.py`、`tests/__init__.py`、`tools/Beast2Validator.java`、`tools/classes/*.class` |
| sdist 可收集可运行 | ✅ `624 tests collected`；子集 `78 passed, 3 skipped, 522 deselected` |
| `twine check --strict` | ✅ `PASSED`（wheel 与 sdist） |

**打包门禁是这批门禁里最扎实的一环**：它同时校验了 wheel（用户安装面）、sdist（下游重打包面）与许可证合规面，且断言写在 workflow 里而非依赖人工。

---

## 4. Gate 3（真实 BEAST2）实测

### 4.1 环境搭建（无 root，全部装在 `$HOME`）

```bash
curl -fsSL -o beast.tgz \
  https://github.com/CompEvol/beast2/releases/download/v2.7.7/BEAST.v2.7.7.Linux.x86.tgz   # 91 MB
tar -xzf beast.tgz
DEST="$HOME/.beast/2.7/BEAST.base/2.7.7"; mkdir -p "$HOME/.beast/2.7/BEAST.base"
mv beast "$DEST"
ln -s packages/BEAST.base.jar "$DEST/lib/BEAST.base.jar"   # 与 setup-beast2 action 的布局一致

$ "$DEST/jre/bin/java" -version
openjdk version "17.0.3" 2022-04-19 LTS        # Zulu17.34+19-CA（JRE，非 JDK）
$ "$DEST/bin/beast" -version
BEAST.base v2.7.7 / BEAST.app v2.7.7 / Java version 17.0.3
```

> 注：CI 用 `actions/setup-java@v6`（temurin **JDK** 17）再叠加 BEAST 2.7.7；本机只有 tarball 自带的 **JRE**。这个差别正是第 5 条关键发现（T-01）的来源。

### 4.2 Gate 3 结果（JAVA_HOME 指向 Zulu 17 JRE）

```
$ export JAVA_HOME="$HOME/.beast/2.7/BEAST.base/2.7.7/jre"
$ pytest tests/test_beast2_validation.py -v -rs
tests/...::test_config_xml_validates[config_aa_jtt.yaml]              PASSED
tests/...::test_config_xml_validates[config_aa_model.yaml]            PASSED
tests/...::test_config_xml_validates[config_advanced.yaml]            PASSED
tests/...::test_config_xml_validates[config_basic.yaml]               PASSED
tests/...::test_config_xml_validates[config_bd_skyline.yaml]          SKIPPED   (BDSKY add-on)
tests/...::test_config_xml_validates[config_calibrated_yule.yaml]     PASSED
tests/...::test_config_xml_validates[config_coalescent_exponential]   PASSED
tests/...::test_config_xml_validates[config_ebsp.yaml]                PASSED
tests/...::test_config_xml_validates[config_multi_partition.yaml]     PASSED
tests/...::test_config_xml_validates[config_nested_sampling.yaml]     SKIPPED   (NS add-on)
tests/...::test_config_xml_validates[config_relaxed_clock.yaml]       PASSED
tests/...::test_config_xml_validates[config_relaxed_exponential.yaml] PASSED
tests/...::test_config_xml_validates[config_rlc.yaml]                 PASSED
tests/...::test_config_xml_validates[config_skyline.yaml]             PASSED
tests/...::test_config_xml_validates[config_subst_jc69.yaml]          PASSED
tests/...::test_config_xml_validates[config_subst_models.yaml]        PASSED
tests/...::test_config_xml_validates[config_subst_sym.yaml]           PASSED
tests/...::test_config_xml_validates[config_subst_tim.yaml]           PASSED
tests/...::test_config_xml_validates[config_tip_dates.yaml]           PASSED
tests/...::test_example_output_xml_validates                         PASSED
tests/...::test_quick_command_xml_validates                          PASSED
======================= 19 passed, 2 skipped in 12.33s =======================
```

17/19 份示例配置 + 已提交的 `examples/output_basic.xml` + `quick` 命令产物，全部被 BEAST2 的 `beast.base.parser.XMLParser` 接受。**Gate 3 在产品能力上是可信的。**

补充的**无 Java 静态替代验证**（用于今后没有 JDK 的环境）：

```bash
for f in examples/config_*.yaml; do
  beast2py generate --config "$f" --output /tmp/xmlout/$(basename "$f" .yaml).xml --force
  python -c "import xml.etree.ElementTree as ET; ET.parse('...')"
done
# 结果：configs=19 failures=0
```

### 4.3 **反例：移除预编译 classes + 只有 JRE → Gate 3 变成假阴/假阳**

这是本轮审计**唯一由执行发现的真实产品缺陷**。复现（在 `/tmp/classescheck` 副本中把 `beast2py/tools/classes` 移走，等价 CI 的 `rm -rf beast2py/tools/classes` 步骤）：

```bash
$ pytest tests/test_beast2_validation.py -q -rs
19 failed, 2 skipped in 8.15s

E  AssertionError: BEAST2 validation failed:
E    Error: A JNI error has occurred, please check your installation and try again
E    Exception in thread "main" java.lang.InternalError: Module jdk.compiler not in boot Layer
E    	at java.base/sun.launcher.LauncherHelper.loadModuleMainClass(Unknown Source)
```

三组对照，定位到唯一的变量是「有没有 `jdk.compiler` 模块」：

| 场景 | 命令 | 结果 |
| --- | --- | --- |
| A：classes 在，JRE 17 | `bash beast2_validate.sh /tmp/probe.xml` | `VALID: /tmp/probe.xml`，**exit 0** |
| B：classes 移除，JRE 17 | `bash /tmp/classescheck/beast2py/beast2_validate.sh /tmp/probe.xml` | `InternalError: Module jdk.compiler not in boot Layer`，**exit 1** |
| C：对 B 跑 CLI | `beast2py validate --xml /tmp/probe.xml --beast2 --beast2-path …/beast2_validate.sh` | **`[ERROR] Level 2/2 failed (Gate 3): BEAST2 rejected the model`，exit 1** |

也就是说：**一个完整合法的 XML 被判成"BEAST2 拒绝了这个模型"**，而真实原因是运行它的 java 缺 `jdk.compiler`（JRE 没有编译器）。`beast2py/beast2_validate.sh` 自己写着「Exit 2 is never a verdict about the XML, and callers must not report it as one」，而这条路径恰恰违反了它。

影响面：BEAST2 官方 Linux tarball 自带的就是 JRE；`pip` 安装后如果 `tools/classes` 因任何原因缺失（下游重打包剔除 `.class`、sdist 精简、权限问题），用户会得到"模型非法"的结论。Gate 3 是发布门禁，这类误报会直接拦掉正确产物或掩盖真实问题。

---

## 5. 覆盖缺口与 CI 盲区

| # | 盲区 | 实测证据 | 后果 |
| --- | --- | --- | --- |
| B1 | **无覆盖率地板**：`pyproject.toml` 无 `--cov-fail-under`、无 `[tool.coverage]`、`codecov` `fail_ci_if_error: false` | 只跑 `tests/test_utils.py`：`TOTAL 9%`，**exit 0** | 覆盖率可从 81% 一路掉到 9% 而 CI 全绿 |
| B2 | **mypy 不检查 `tests/`**（`files = ["beast2py"]`） | 在 `tests/test_utils.py` 写 `x: int = "definitely a string"` → `Success: no issues found in 16 source files` | 9 326 行测试代码零类型保护 |
| B3 | **mypy 不检查未注解函数体**（未开 `check_untyped_defs`） | `mypy --check-untyped-defs`（包内）→ `sequence.py:382: error: Item "None" of "Any | None" has no attribute "items"` | 真实 None 解引用隐患被门禁放过 |
| B4 | **Gate 3 只在 1 条腿跑**：`integration` job 仅 ubuntu + py3.12 | CI 矩阵 6 条腿（ubuntu/macos × 3.10–3.12）**不安装 BEAST2**，各腿 21 个 skip | 3.10/3.11/macOS 上 XML 从未被真实 BEAST2 验证 |
| B5 | **disclosed-defect tag 审计在 PR 上被跳过** | `release.yml` 注释自认：`PR checkouts do not fetch tags, so that audit skips there`；实测 `--no-tags` 克隆 → `1 skipped` | 新增错误 `fixed_in` 的 PR 在 CI 全绿，直到发版才炸 |
| B6 | **JRE 与 JDK 无区分**（T-01） | `--check-untyped-defs` 无关；见 §4.3 | Gate 3 误报"模型被拒绝" |
| B7 | **snakemake 用例永久跳过** | `test_review_a_fixes.py:913`；CI 不装 snakemake | 生成的 Snakemake 文件从未被引擎解析过 |
| B8 | **公开 API 门面几乎无直测**：`api.py` 56% | `generate`/`validate_xml`/`diagnose`/`generate_pipeline`/`generate_methods`/`generate_fingerprint` 主体未覆盖 | 文档主推的 Python API 路径缺少回归保护（CI 只从 CLI 侧间接验证） |
| B9 | **序列读取回退路径无测试**：`sequence.py` 47% | `_read_fasta_simple`(27)、`_read_nexus_simple`(30)、`_read_nexus`(17) 未覆盖；且 biopython 是硬依赖，这些回退在正式安装里基本不可达 | 要么补测试（monkeypatch 掉 `Bio`），要么删掉——现状是"没人知道它还能不能用" |
| B10 | **XML 语义断言偏弱**：变异体 M4 存活 | 全仓 `grep FilteredAlignment tests/` → **0 命中**；把 `xml_writer.py:207` 的 `spec` 改成 `Alignment`，`598 passed` | 过滤器比对（partition/filter）语义回归在单元层不可见 |
| B11 | **警告不设门**：`filterwarnings` 未配置 | 6 条 `UserWarning`（improper prior 等）只是打印 | 先验降级类警告可长期累积 |
| B12 | **`-m "not slow"` 是空操作** | 无 `markers` 配置、无 `pytest.mark.slow` 使用点，但 `ci.yml` packaging 步骤仍带该过滤 | 读者会以为有慢测分层，实际没有 |
| B13 | **`lxml` extra 是死依赖** | `grep -rn lxml beast2py tests` → 只命中 `pyproject.toml:57` | `pip install "beast2py[xml]"` 装了个没人用的包 |
| B14 | Python 3.13 未入矩阵 | 实测 `1 failed(环境), 601 passed` 与 3.12 完全一致 | `Requires-Python >=3.10` 承诺了 3.13+，却没有 CI 证据（本次实测可用，风险低） |

---

## 6. 问题清单（级别 / 证据 / 根因 / 方案 / 验证）

> 级别定义：**高**＝会导致错误结论或门禁失效；**中**＝覆盖或可维护性缺口，短期内可容忍；**低**＝整洁度/误导性。

### T-01（高，产品缺陷）JRE 环境下 source 模式失败被误报为「BEAST2 拒绝了模型」

- **证据**：§4.3 三组对照；`19 failed` vs `19 passed`，差异仅为 `beast2py/tools/classes` 是否存在 + `java` 是否为完整 JDK。
- **根因**：
  1. `beast2py/beast2_validate.sh:203-208` 只用 `java_major >= 17` 判定 java 可用，未探测 `jdk.compiler`；source 模式（`java Foo.java`）在 JRE 上必然失败。
  2. 该分支用 `exec` 直接交出进程，java 的 exit 1 原样成为脚本 exit 1，而脚本约定 exit 1 = "XML 无效"。
  3. `beast2py/validator.py:603-613` 只把 `returncode == 2` 标记为 `SETUP-ERROR:`，其余非 0 一律当判定结果。
- **解决方案**（三处，建议全做）：

  ```bash
  # beast2py/beast2_validate.sh —— 保留 classes 分支，给 source 分支加能力探测与退出码收敛
  if [ -f "$SCRIPT_DIR/tools/classes/Beast2Validator.class" ]; then
      exec "$JAVA" -cp "$CLASSPATH" Beast2Validator "$@"
  fi

  # single-file source mode needs jdk.compiler, which a BEAST2-bundled JRE lacks.
  if ! "$JAVA" --list-modules 2>/dev/null | grep -qx 'jdk.compiler'; then
      echo "ERROR: the BEAST2 parse gate could not be run: $JAVA is a JRE" >&2
      echo "  without jdk.compiler, so the bundled .java source cannot be compiled." >&2
      echo "  Install a full JDK 17+ (temurin/openjdk@17), or restore" >&2
      echo "  beast2py/tools/classes from the wheel/sdist." >&2
      exit 2                      # setup error, never a verdict
  fi
  "$JAVA" -cp "$CLASSPATH" "$SCRIPT_DIR/tools/Beast2Validator.java" "$@"
  status=$?
  # 0 = valid, 1 = BEAST2 rejected, anything else = the tool failed to run.
  case "$status" in 0|1) exit "$status" ;; *) exit 2 ;; esac
  ```

  ```python
  # beast2py/validator.py —— 兜底：把"工具崩了"从"判定结果"里摘出来
  output = result.stdout + result.stderr
  crashed = any(m in output for m in (
      "Module jdk.compiler", "A JNI error has occurred",
      "could not find or load main class", "NoClassDefFoundError",
  ))
  if result.returncode == 2 or crashed:
      output = f"SETUP-ERROR: {output}"
  ```

  最彻底的做法：发布时把 `Beast2Validator.java` 编译进 `tools/launcher.jar`，让 JRE 也能直接跑，source 模式仅作最后兜底。

- **验证方式**（可写成回归测试，直接拦住 T-01）：
  1. 造一个假 java shim：对 `-version` 输出 `openjdk version "17.0.9"`，对 `--list-modules` 不输出 `jdk.compiler`，其余调用打印 `InternalError: Module jdk.compiler not in boot Layer` 并 `exit 1`；用 `BEAST2_JAVA_CANDIDATES=<shim>` 指向它。
  2. 断言 `bash beast2_validate.sh x.xml` **exit 2**（不是 1）。
  3. 断言 `beast2py validate --xml x.xml --beast2` **exit 2** 且输出含 `SETUP-ERROR`，绝不出现 `rejected the model`。
  4. CI 增加一条腿：`actions/setup-java` 不装，改用 `setup-beast2` 的 `$HOME/.beast/.../jre` 作 `JAVA_HOME`，跑 `rm -rf beast2py/tools/classes` + 集成测试，期望"配置正确时 exit 2 / 有 classes 时 19 passed"。

### T-02（高，测试缺陷 + CI 盲区）disclosed-defect 的 tag 审计：浅克隆误杀、PR 上永久跳过

- **证据**：§2.2 三组克隆对照；`release.yml:83-87` 的注释自陈 PR 不取 tag。
- **根因**：判据用 `if not tags: skip`，无法表达"tag 集合不完整"；PR 侧 `actions/checkout` 默认 `fetch-depth: 1`（且不取 tag），因此该不变量在合并前从不执行。
- **解决方案**：

  ```python
  def _git_tags():
      shallow = subprocess.run(["git", "rev-parse", "--is-shallow-repository"],
                               cwd=str(REPO), capture_output=True, text=True).stdout.strip() == "true"
      tags = {l.strip().removeprefix("v") for l in subprocess.run(
          ["git", "tag", "-l"], cwd=str(REPO), capture_output=True, text=True).stdout.splitlines()}
      return shallow, tags

  shallow, tags = _git_tags()
  required = {e["fixed_in"] for e in DISCLOSED_DEFECTS}
  if shallow or not required <= tags:
          pytest.skip("git tags incomplete (shallow clone); the Release workflow "
                      "uses fetch-depth: 0 and enforces fixed_in versions")
  ```

  并把 CI 的 `lint`（或 `test` 的 3.12 leg）改成 `actions/checkout@v7` + `with: { fetch-depth: 0 }`，让不变量在 PR 阶段就执行；`release.yml` 可保留 `fetch-depth: 0` 作为二次保险。
- **验证**：`git clone --depth 1 <repo> && pytest tests/test_disclosed_regressions.py -q` → 期望 `23 skipped/passed`（不再 failed）；`git clone <repo>` → `23 passed`；新增一条 `fixed_in: "9.9.9"` → 期望 fail。

### T-03（高，门禁缺口）没有覆盖率地板

- **证据**：B1；`9%` 覆盖率 exit 0。
- **根因**：`pytest` 配置只有 `testpaths/python_files/...`，无 `addopts`；CI 用 `--cov` 但无 `--cov-fail-under`；codecov 不参与门禁。
- **解决方案**：

  ```toml
  # pyproject.toml
  [tool.pytest.ini_options]
  addopts = "--cov=beast2py --cov-report=term-missing --cov-fail-under=78"

  [tool.coverage.run]
  source = ["beast2py"]
  branch = true

  [tool.coverage.report]
  exclude_lines = ["if TYPE_CHECKING:", "raise NotImplementedError", "pragma: no cover"]
  ```

  基线取 78%（当前 81%，留 3 个点缓冲），随后按季度上调；`codecov` 的 `fail_ci_if_error` 改 `true`，并在分支保护里把 coverage 设为 required check。
- **验证**：`pytest tests/test_utils.py` 必须 **exit 1**；`pytest tests/` 必须 **exit 0**；故意删掉 `tests/test_validator.py` 后 CI 必须变红。

### T-04（中，门禁缺口）mypy 不覆盖 `tests/`，也不覆盖未注解函数体

- **证据**：B2、B3；量化：包内 `--check-untyped-defs` → 1 error；`+tests` → 4 errors；两者同时开 → 93 errors。
- **根因**：`[tool.mypy] files = ["beast2py"]`；未设 `check_untyped_defs`；`ignore_missing_imports` 让 numpy/scipy 的调用完全不受检。
- **解决方案**（分两步，避免一次性 93 个错误把门禁打红）：

  ```toml
  # 第一步：只收紧包内（1 个错误，改完即可基线=0）
  [tool.mypy]
  files = ["beast2py"]
  check_untyped_defs = true
  ```

  先修 `beast2py/sequence.py:382`：

  ```python
  matrix = nex.matrix or {}
  for taxon_name, seq_data in matrix.items():
  ```

  ```toml
  # 第二步：纳入测试（先按文件白名单铺开，再全量）
  files = ["beast2py", "tests"]
  # 需要修的 4 处（实测）：tests/test_beast2_validation.py:71 的 str.write_text、
  # :233 的 Path/str 参数不匹配，以及同文件另外 2 处
  ```

  同时把 `MYPY_BASELINE` 保持 0，用 ratchet 防止回退。
- **验证**：在 `tests/` 写 `x: int = "str"` → `mypy` 必须报错并让 lint 腿变红；`mypy --check-untyped-defs` 必须 0 错误。

### T-05（中，覆盖缺口）公开 Python API 门面 `api.py` 仅 56%

- **证据**：§2.4；`generate`(22 stmt)、`validate_xml`(26)、`generate_pipeline`(16)、`diagnose`(8)、`generate_methods`(9)、`generate_fingerprint`(7) 未覆盖。
- **根因**：测试主要从 CLI（`main.py`）与底层模块（`xml_writer`/`config`）两侧夹击，`api.py` 这层薄封装被当作"显然正确"，而它正是 README 首推的入口（`from beast2py.api import Beast2Py`）。
- **解决方案**：新增 `tests/test_api.py`，对每个公开函数做「与 CLI 同源同产物」的对等测试：

  ```python
  def test_generate_matches_cli_bytes(tmp_path):
      api_xml = Beast2Py().generate_xml(CONFIG, output=str(tmp_path/"a.xml"))
      subprocess.run(["beast2py","generate","--config",CONFIG,"--output",str(tmp_path/"b.xml")], check=True)
      assert Path(api_xml).read_bytes() == (tmp_path/"b.xml").read_bytes()

  def test_validate_xml_reports_structural_findings(tmp_path): ...
  def test_generate_pipeline_writes_nextflow_and_snakemake(tmp_path): ...
  def test_api_rejects_missing_config_with_documented_exception(): ...
  ```

  目标：`api.py` ≥ 85%，并把它纳入 T-03 的失败阈值。
- **验证**：`pytest tests/test_api.py --cov=beast2py --cov-report=term-missing`，`api.py` 行覆盖 ≥85%。

### T-06（中，覆盖缺口 + 死代码）`sequence.py` 47%，Biopython-less 回退与 NEXUS 分支未验证

- **证据**：B9；`_read_fasta_simple` 27 行、`_read_nexus_simple` 30 行、`_read_nexus` 17 行未覆盖。
- **根因**：`biopython>=1.80` 是硬依赖，回退分支在正常安装中不可达；NEXUS 只有少量用例。
- **解决方案**：二选一，不要维持中间态。
  - 保留回退（推荐，抗 biopython 不可用的下游环境）：用 `monkeypatch.setitem(sys.modules, "Bio", None)` 强制走 simple 分支，对同一份 FASTA 断言 simple 与 Bio 解析结果**逐字段相等**；补 NEXUS（interleaved / 非 interleaved 各一）用例。
  - 删除回退：把 `_read_fasta_simple`/`_read_nexus_simple` 及其 `except ImportError` 分支去掉，让 biopython 缺失直接报清晰错误。
- **验证**：`pytest tests/test_sequence.py --cov=beast2py` 中 `sequence.py` ≥ 85%；变异体（把 simple 分支的 `.upper()` 去掉）必须被杀死。

### T-07（中，CI 盲区）Gate 3 只在 ubuntu/3.12 一条腿执行

- **证据**：`ci.yml:139-188`（`integration` 独立 job，ubuntu + 3.12）；矩阵 6 条腿不装 BEAST2。
- **根因**：BEAST2 安装代价（~91 MB）与矩阵成本权衡，属于有意识的取舍，但**没有任何断言阻止"skip 被当成 pass"**（`-rs` 只打印）。
- **解决方案**：在矩阵 job 末尾加一条"skip 预算"断言，把"静默跳过"变成可见事实：

  ```yaml
  - name: Assert the BEAST2 skips are expected here
    run: |
      pytest tests/ -q -rs | tee out.log
      grep -q "22 skipped" out.log || (echo "::error::skip count changed: check whether Gate 3 silently disappeared"; exit 1)
  ```

  或更严格：在 3.10 与 macOS 各选 1 条腿，仅跑 `test_beast2_validation.py` 的 3 个代表用例（`config_basic`/`config_multi_partition`/`config_tip_dates`），把真实 BEAST2 覆盖到 3.10 和 macOS。
- **验证**：故意把 `config_basic.yaml` 的 `spec` 写错，CI 必须在 3.10 与 macOS 腿上也变红。

### T-08（低-中，测试缺陷）XML 语义断言不足：`FilteredAlignment` 无任何断言

- **证据**：变异体 M4（`xml_writer.py:207` 的 `spec` 从 `beast.base.evolution.alignment.FilteredAlignment` 改为 `...Alignment`）→ `598 passed`，存活；`grep -rn FilteredAlignment tests/` 无命中。
- **根因**：分区/过滤测试只断言"元素存在/属性存在"，未断言 `spec` 的具体类名。
- **解决方案**：在 `tests/test_partition.py` 或 `test_xml_writer.py` 增加显式断言：

  ```python
  def test_filtered_alignment_uses_the_filtered_spec(tmp_path):
      xml = build_xml_with_filter(CONFIG_WITH_FILTER)
      root = ET.fromstring(xml)
      specs = [e.get("spec") for e in root.iter() if e.tag == "data"]
      assert "beast.base.evolution.alignment.FilteredAlignment" in specs
      assert "beast.base.evolution.alignment.Alignment" not in specs
  ```

  并把变异测试（mutmut/cosmic-ray 或本文的 4 个手工变异体）纳入季度质量复盘。
- **验证**：重跑 M4 变异体，必须先失败。

### T-09（低，打包）`lxml` extra 声明了但代码从未使用

- **证据**：`grep -rn lxml beast2py tests` → 仅 `pyproject.toml:57`。
- **影响**：`pip install "beast2py[xml]"` 安装无用包；文档若宣称"可选加速"即为误导。
- **方案**：删除 `xml = ["lxml>=4.9"]`；若确实想用 lxml 加速 `validator.py` 的解析，则实现 `try: from lxml import etree` 分支并补测试。
- **验证**：`python -m build --wheel` 后 `METADATA` 中不再出现 `lxml; extra == "xml"`。

### T-10（低，CI）`-m "not slow"` 是空过滤器

- **证据**：B12；`ci.yml:258` 使用该过滤，但 `pyproject.toml` 无 `markers`，`grep pytest.mark.slow` 无使用点。
- **方案**：要么删除该过滤（避免读者误解有慢测分层），要么真正把 21 个 BEAST2 用例标 `@pytest.mark.slow` 并在矩阵腿里用 `-m "not slow"` 排除、在 `integration` 腿里全跑，同时注册 marker：

  ```toml
  [tool.pytest.ini_options]
  markers = ["slow: needs a BEAST2 runtime (Gate 3)"]
  addopts = "--strict-markers"
  ```

- **验证**：`pytest --strict-markers -m "not slow"` 无 `PytestUnknownMarkWarning`；被标记用例只在 `integration` 腿执行。

### T-11（低，门禁）警告不受控

- **证据**：无 `filterwarnings` 配置；3.12 全量运行有 6 条 `UserWarning`（`OneOnX` improper prior、`Poisson` 离散先验、`Beta` 支撑过窄等）。
- **根因**：这些是刻意的"可解析但需提示"降级路径，本身合理，但没有测试断言"该警告必须在什么条件下出现/不出现"。
- **方案**：对每类警告加 `pytest.warns(UserWarning, match=...)` 用例固定文案与触发条件（避免文案漂移导致用户看不到关键提示）；全局 `filterwarnings = ["error::DeprecationWarning"]`，把第三方弃用提前暴露（当前依赖 numpy 2.5/scipy 1.18 已在 3.13 验证可用）。
- **验证**：`pytest -W error::DeprecationWarning` 通过；删掉某条 `warnings.warn` 后对应用例失败。

### T-12（低，测试缺陷）`validator.py` 的 BEAST2 分支主要靠 mock，无"真实进程 + 异常退出码"用例

- **证据**：`validator.py` 595-618、625-633、639-653 部分未覆盖；`validate_with_beast2` 25 条语句未覆盖；现有用例多为 `lambda *a, **k: (False, "SETUP-ERROR: …")` 之类 mock（`test_cli.py:675`）。
- **方案**：用 `tmp_path` 造 4 个微型"伪脚本"（exit 0 无 `VALID:`、exit 0 有 `VALID:`、exit 1、exit 2），断言四态映射：`(True)`、`(True)`、`(False, 判定)`、`(False, "SETUP-ERROR: …")`；再加一个"进程挂死 121 s"用例（用 `sleep` 脚本）验证 `TimeoutExpired` 分支。
- **验证**：`coverage report -m beast2py/validator.py` 中 543-653 行基本全覆盖。

### T-13（信息）Python 3.13 可用但未入矩阵

- **证据**：3.13.5 全量 `1 failed(仅 tag 用例), 601 passed, 22 skipped`，与 3.12 完全一致；运行时依赖 numpy 2.5.5 / scipy 1.18.1 / matplotlib 3.11.2 均有 cp313 wheel。
- **建议**：`requires-python = ">=3.10"` 目前承诺 3.10+ 全部版本。要么在矩阵加 `"3.13"`（成本 1 条腿），要么改成 `>=3.10,<3.13` 让元数据与实际验证范围一致。当前实测无兼容性问题，属"证据缺失"而非"能力缺失"。

---

## 7. 建议的修复顺序（按投入产出）

| 顺序 | 动作 | 解决 | 预估改动面 | 验收 |
| --- | --- | --- | --- | --- |
| 1 | 给覆盖加上地板（`--cov-fail-under=78`）+ codecov 阻断 | T-03 | `pyproject.toml` 5 行、`ci.yml` 1 行 | 9% 覆盖率必须红 |
| 2 | `beast2_validate.sh` 探测 `jdk.compiler` + 退出码收敛；`validator.py` 识别崩溃关键字 | T-01 | 2 文件 ~20 行 + 1 新测试 | 假 JRE shim 下 exit 2，且无 "rejected the model" |
| 3 | 修 `fixed_in` 审计的浅克隆判据 + CI 取 tag | T-02 | 1 测试 + 1 workflow 参数 | depth-1 克隆不再红；错误 `fixed_in` 在 PR 就红 |
| 4 | mypy 开 `check_untyped_defs`（先包内，再 tests）并修 `sequence.py:382` | T-04 | 1 行修复 + 4 行测试修复 + 配置 | 注入类型错误必红 |
| 5 | 补 `tests/test_api.py`（与 CLI 产物对等） | T-05 | 新文件 ~150 行 | `api.py` ≥85% |
| 6 | sequence 回退路径二选一（补测或删除） | T-06 | 中 | `sequence.py` ≥85% |
| 7 | 矩阵加 skip 预算断言 / 3.10+macOS 代表性 Gate 3 | T-07 | `ci.yml` ~10 行 | skip 数变化即报错 |
| 8 | 变异测试入季度复盘；补 `FilteredAlignment` 断言等语义断言 | T-08 | 若干断言 | M1–M4 全部被杀死 |
| 9 | 清理 `lxml` extra、`-m "not slow"`、`markers`、`filterwarnings` | T-09…T-12 | 分散小改 | lint/配置自洽 |

---

## 8. 附录

### 8.1 证据文件（与本文同目录）

| 文件 | 内容 |
| --- | --- |
| `evidence/pytest-full-py312-no-beast2.log` | 3.12 全量 `-v -rs --cov`，75 KB，含每例结果、覆盖率表、skip 原因 |
| `evidence/pytest-full-py312-with-beast2.log` | 3.12 全量（JAVA_HOME=Zulu 17 JRE，BEAST 2.7.7），`1 failed, 620 passed, 3 skipped` |
| `evidence/pytest-beast2-only.log` | Gate 3 单跑 `19 passed, 2 skipped` |
| `evidence/pytest-full-py310.log` | 3.10.21 全量 |
| `evidence/pytest-full-py313.log` | 3.13.5 全量 |

### 8.2 关键数字速览

```
测试总数            624 collected
通过（完整克隆）      602 passed
跳过               22（21 BEAST2 环境 + 1 snakemake）
失败（浅克隆）        1（tag 审计，环境性）
失败（JRE only）     19（T-01 产品缺陷，非 XML 问题）
覆盖率             81%（4992 stmts / 930 missed）
最低模块            sequence.py 47%、api.py 56%、validator.py 76%、config.py 78%
门禁               black ✅ 40 files / flake8 ✅ 0 / mypy ✅ 0 errors(16 files) / workflows ✅ 3
打包               wheel+sdist 断言全过、twine --strict PASSED
变异体             4 个中 3 个被杀死（M4 FilteredAlignment 存活）
```

### 8.3 环境限制与未执行项（如实记录）

1. **无法访问私有 CI**：未运行 GitHub Actions 本身，门禁是**本地逐条复刻**（同样的命令、同样的配置文件、同样的工具版本 pin）。
2. **BDSKY / NS 插件未安装**：`config_bd_skyline.yaml` 与 `config_nested_sampling.yaml` 的 Gate 3 仍是 skip。本次未从 BEAST2 包仓库拉取这两个 add-on（需 `beast -get` 联网交互），故这 2 个示例的真实 BEAST2 验证**未完成**——CI 的 `setup-beast2` action 会装它们，本环境未复现。
3. **macOS 腿未验证**：容器为 Linux，`conftest.py` 的 Homebrew JDK 探测、`beast2_validate.sh` 的 `/usr/libexec/java_home` 分支均未能在真机验证。
4. **未做 `mutmut`/`cosmic-ray` 全量变异**：仅 4 个手工定点变异（M1–M4），用于判断断言强度，不构成完整的变异得分。
5. **`snakemake` 未安装**：`test_review_a_fixes.py:913` 的 dry-run 用例按设计跳过。
6. **`.github/validate_workflows.py` 仅执行未做单元验证**：它本身没有测试覆盖（B14 同类问题，影响低）。
7. 所有安装（BEAST2、Python 3.10/3.12、venv）均在 `$HOME` 与 `/tmp` 下完成；仓库工作树除本报告目录（`audit-20261215/`，未跟踪）外**无任何改动**，`git status` 除该目录外为空。
