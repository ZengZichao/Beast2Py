# Beast2Py 易用性与文档深度审计

**审计日期**：2026-12-15
**仓库**：Beast2Py（`https://github.com/ZengZichao/Beast2Py`，默认分支 `main`）
**被审计提交**：`9c537d1 chore(release): v0.2.1 (#31)`（挂载副本为浅克隆，`git tag -l` 仅含 `v0.2.1`）
**声明版本**：`0.2.1`（`beast2py/__init__.py:23`）
**审计范围**：安装与上手体验、CLI/API 可用性、`examples/` 全量只读验证、`docs/` 中英一致性、发版与元数据一致性
**只读保证**：所有命令在仓库副本 `/tmp/repo-copy` 或 `/tmp` 下的临时工程中执行；仓库工作树未做任何修改（无 commit / push / 删除）。本文是唯一写入的文件。

---

## 0. 结论摘要（12 条最关键发现）

| # | 级别 | 结论 |
|---|---|---|
| M-01 | **高** | 文档仍处处写 `0.2.0`（README 引用条目、中英手册页首/示例输出/`tool_version` 默认值、能力覆盖矩阵标题），与 `0.2.1` 的实际发版不一致；发版清单少列 3 处版本源，是根因 |
| E-01 | **高** | `beast2py pipeline --type snakemake` 生成的 `Snakefile` 混用两套路径基准：`configfile:` 相对调用目录、`sequences` 相对 `--output-dir`。**无论从哪个目录执行都必然缺文件** |
| E-02 | **高** | `--type nextflow` 生成的 `main.nf` 只把 YAML stage 进 workdir，不 stage 比对序列；而比对路径是按配置文件目录解析的（实测报 `file not found`），`generate_xml` 进程必然失败；且全文件无 `publishDir`，产物不会回到结果目录 |
| D-01 | **中高** | 手册把带 `xml_digest` 的 11 键 JSON 当作 `fingerprint` 子命令的"已验证输出"，但 `beast2py fingerprint -o` 只产 10 键（无 `xml_digest`）；样例中的 `xml_digest` 与 `tool_version` 均已过期 |
| D-03 | **中** | 手册 3 处 + README 1 处声明"闸门失败抛 `ValueError`"，实测 Gate 0 抛 `ConfigError`（基类 `Exception`）、Gate 3 抛 `RuntimeError`，只有 Gate 1/2 是 `ValueError` |
| D-04 | **中** | `--allow-unvalidated` 在 API 中无对应参数，而 `beast2py/__init__.py:19` 声称"两种模式功能完全一致" |
| X-01 | **中** | 日志与数据共用 stdout：`beast2py methods -c x.yaml > methods.tex` 得到以 `[INFO]` 开头的坏文件；`fingerprint` 无 `-o` 时同样只有人读文本 |
| X-02 | **中** | 非 TTY 也输出 ANSI 颜色（`od` 实测 `033 [ 9 4 m`），重定向文件与 CI 日志被污染 |
| X-03 | **中** | INFO 走 stdout、ERROR 走 stderr，重定向后顺序错乱：实测 `[ERROR] Gate 0 failed` 出现在 `[INFO] Reading configuration` **之前** |
| X-04 | **中** | `diagnose` 检出 error 级校准冲突仍 `exit 0`，同一配置 `generate` 为 `exit 1`；文档未说明，CI 无法按退出码门禁 |
| T-01 | **中** | `tests/test_disclosed_regressions.py:377` 依赖本地 git tag；浅克隆（只有 `v0.2.1`）时测试 **FAIL** 而非 skip：`('TOOL-VERSION-010', '0.1.1', ['0.2.1'])` |
| M-03 | **中** | `metadata.tool_version` 既可被用户写死又参与指纹后缀与配置哈希：`tool_version: "0.1.0"` 实测产出 `B2P-00dd974623b7-0.1.0`，标识符可被 YAML 伪造 |

**同时确认的正面结论**（见 §2）：19 份示例全部 `generate` + `validate` 通过；仓库内 `output_basic.xml`、`methods.tex` 与新生成字节完全一致；文档中英结构严格对称（手册标题 116:116、表格行 196:196）；Gate 2/测试失败的报错文案质量高、可直接照做；PyPI 上的 0.2.1 wheel 可直接安装且 `beast2py/tools/` 数据完整。

---

## 1. 审计方法与可复现性

### 1.1 环境

```text
Python 3.13.5（/tmp/venv-b2p，满足 requires-python >=3.10）
pip install -e .  →  beast2py-0.2.1（editable wheel 构建成功）
PyPI 独立验证：python3 -m venv /tmp/venv-pypi && pip install --index-url https://pypi.org/simple beast2py==0.2.1 → 成功
BEAST2 / JDK：未安装（故 Gate 3 全部走"不可用"分支，这也正好用于验证退出码契约）
pytest：镜像源缺 pyproject 锁定的 9.2.0（PyPI 上存在），改用镜像最新版执行，仅影响测试执行、不影响被测代码
```

### 1.2 只读执行方式

```bash
cp -a /workspace/Beast2Py-5apsm218 /tmp/repo-copy     # 所有写入落在副本
cd /tmp/repo-copy
beast2py generate --config examples/config_basic.yaml --output /tmp/run1/output_basic.xml -v
...
diff examples/output_basic.xml /tmp/run1/output_basic.xml   # 空
```

审计结束时 `git status --short` 在仓库内为空（仅本报告作为交付文件新增）。

---

## 2. 已通过验证的项（正面结论）

| 检查 | 结果 | 证据 |
|---|---|---|
| 19 份 `examples/config_*.yaml` 全部 `generate` | 19/19 退出码 0 | 循环执行，逐一 `ok` |
| 19 份生成 XML 全部 `validate`（Level 1/2） | 19/19 退出码 0 | 逐一 `Level 1/2 passed` |
| 提交的 `output_basic.xml` 是否过期 | **不过期**：128 行，与新生成逐字节相同 | `diff` 空 |
| 提交的 `output_basic.methods.tex` 是否过期 | **不过期** | `diff` 空，指纹同为 `B2P-683694fabe0b-0.2.1` |
| README 快速开始 9 条命令 | 8 条可直接跑通 | 仅 `prior-summary` 缺 `.log`（见 D-06） |
| README API 示例整段照抄运行 | 通过，返回类型符合预期 | `xml_str: str`、`result.is_valid: True`、`fingerprint: str` |
| `python3 -m beast2py.main` 等价入口 | 可用 | `Beast2Py v0.2.1` |
| 示例/测试计数声明 | 一致：19 份配置、624 项测试（603 + 21）、36 项能力（4+8+13+11） | `pytest --collect-only` = 624；`glob("config_*.yaml")` = 19 |
| 示例表格与配置实际内容 | 一致（抽查 jc69/sym/tim/tvm/aa_jtt/tip_dates 的模型、时钟、校准数、feature 列） | `examples/*.yaml` 对照 README 表格 |
| 文档中英结构对称性 | 标题 116:116、表格行 196:196、要点 61:60；无整章缺失 | 脚本统计（跳过代码块） |
| 附录模型清单 vs `list-models` | 完全一致（含 `one_on_x`、`inverse_gamma`、`bd_skyline_serial`） | 逐项比对 |
| PyPI 0.2.1 安装体验 | 正常，`beast2py --version` = v0.2.1；`tools/`（jar、classes、NOTICE、LGPL 文本）随 wheel 到位 | 独立 venv 安装后列目录 |
| HTML 诊断报告自包含 | 0 个外链，8.6 KB，含 4 个章节 | `grep -c https:// r.html` = 0 |
| Gate 2 冲突文案可操作性 | **优秀**，含双向定位与修改建议 | 见 §3.2 D-10 引用 |

---

## 3. 发现清单

格式：**级别 / 证据 / 根源 / 方案 / 验证**。级别：高 = 用户会直接踩坑或产出物不可用；中 = 明显摩擦或文档与行为不符；低 = 一致性与打磨项。

### 3.1 元数据与发版一致性（M）

#### M-01（高）文档与示例仍停留在 0.2.0，实际已发 0.2.1

**证据**

| 位置 | 内容 |
|---|---|
| `README.md:382` | `Version 0.2.0. Zenodo.` |
| `README_zh.md:305` | 同上（中文版） |
| `docs/user_manual_en.md:3` | `- **Version:** 0.2.0` |
| `docs/user_manual_zh.md:3` | `- **版本：** 0.2.0` |
| `docs/user_manual_en.md:143`、`:150`；`docs/user_manual_zh.md:137`、`:144` | "验证安装"章节的示例输出写作 `Beast2Py v0.2.0` / `0.2.0`（实际 `v0.2.1`） |
| `docs/user_manual_en.md:752`、`docs/user_manual_zh.md:656` | fingerprint JSON 样例 `"tool_version": "0.2.0"` |
| `docs/user_manual_en.md:1076`、`docs/user_manual_zh.md:967` | `tool_version: "0.2.0"  # Beast2Py version (default 0.2.0)` |
| `docs/capability_coverage.md:1` | 标题 `Declared-capability matrix (v0.2.0)` |

实际值：`beast2py/__init__.py:23` = `0.2.1`；`CITATION.cff:4` = `0.2.1`；`.zenodo.json:3` = `0.2.1`；`CHANGELOG.md:18` = `[0.2.1] - 2026-11-18`；PyPI `info.version` = `0.2.1`。

**根源**：`CONTRIBUTING.md:239-242` 的发版清单只要求改 4 处（`beast2py/__init__.py`、`CITATION.cff`、`.zenodo.json`、git tag），文档与 `examples/*.yaml` 的 `tool_version` 不在清单里；而 `tests/test_release_integrity.py:112` 只校验 `B2P-<12hex>` 与 16 位 data digest，不校验版本文本，所以 0.2.0 残留能长期存活。同一根因也解释了 M-05（`beast2_version`）。

**方案**

1. 把发版清单扩为 7 处：`beast2py/__init__.py`、`CITATION.cff`、`.zenodo.json`、`README.md`、`README_zh.md`（引用段）、`docs/user_manual_{en,zh}.md`（页首、示例输出、`tool_version` 注释）、`docs/capability_coverage.md` 标题、`examples/config_*.yaml` 的 `metadata.tool_version`。
2. 更彻底的做法：文档不写死版本号——手册页首改为"见 `beast2py.__version__`"，示例输出用 `v{X.Y.Z}` 占位并说明；`examples/*.yaml` 直接删除 `tool_version`（缺省即取 `__version__`，见 `reproducibility.py:152`）。
3. 在 `test_release_integrity.py` 增加一条：扫描 `*.md` 中所有 `\d+\.\d+\.\d+` 形式的 Beast2Py 版本字面量必须等于 `__version__`（对 `CHANGELOG` 旧版本标题白名单放行）。

**验证**：`grep -rn "0\.2\.0" README.md README_zh.md docs/ examples/` 应为空（CHANGELOG 历史条目除外）；新增测试在 `pytest tests/test_release_integrity.py` 下通过。

---

#### M-02（中）引用段与 DOI 记录停在 v0.2.0，0.2.0/0.2.1 的版本 DOI 未登记

**证据**：`README.md:382-391`、`README_zh.md:305-309` 写 "the v0.2.0 version DOI is minted when the tag is deposited"，而 0.2.1 已发布；`CITATION.cff:8-16` 的 `identifiers` 只有概念 DOI 与 0.1.1 / 0.1.2 两个版本 DOI，缺 0.2.0、0.2.1；`CONTRIBUTING.md:258-262` 只记录了 v0.1.1 的版本 DOI。

**根源**：Zenodo 归档是异步的（`CONTRIBUTING.md:263-266` 自己写明 release job 不等待），缺少归档后回填的 checklist 责任项。

**方案**：发版后回填表（版本 / 日期 / 版本 DOI / 概念 DOI），落地在 `CITATION.cff` 与 README 引用段；README 的引用示例改成"引用概念 DOI + 当前版本号"两行，避免每次发版改句子。

**验证**：`curl -sI https://doi.org/10.5281/zenodo.<新ID>` 返回 302/200；`CITATION.cff` 的 `identifiers` 覆盖 `__version__`。

---

#### M-03（中）`metadata.tool_version` 可被 YAML 写死并参与指纹，标识符可被伪造

**证据**

```text
$ beast2py fingerprint -c tv.yaml      # 仅把 tool_version 改成 0.1.0
[OK] Fingerprint: B2P-00dd974623b7-0.1.0     # 哈希与后缀双双变化
$ beast2py fingerprint -c examples/config_basic.yaml
[OK] Fingerprint: B2P-683694fabe0b-0.2.1
```

代码：`reproducibility.py:152-153` `tool_version = config.metadata.get("tool_version") or __version__`，`:153` 拼接后缀，`:201-209` 写进 sidecar。`tests/test_disclosed_regressions.py:41-44` 登记的 `TOOL-VERSION-010` 正是"tool_version 硬编码导致指纹后缀过期"的历史缺陷——本次修改只是把硬编码从代码挪到了 YAML。

**根源**："配置里的元数据"与"工具身份"共用了同一字段；指纹后缀的语义应是"生成它的工具版本"，不可由输入决定。

**方案**：指纹后缀固定取 `beast2py.__version__`；`metadata.tool_version` 若保留，只写入 XML/JSON 的说明字段并改名 `declared_tool_version`（或从哈希中剔除），同时在手册 §15.1 明确"后缀 = 实际运行版本"。

**验证**：改 `tool_version` 后 `B2P-<hash12>` 不变、后缀仍为当前版本；`tests/test_reproducibility.py` 增加对应用例。

---

#### M-04（低）`CONTRIBUTING.md` 的 tag 示例仍是 v0.2.0

**证据**：`CONTRIBUTING.md:249` `git tag -a v0.2.0 -m "v0.2.0"`。
**方案**：改为 `vX.Y.Z` 占位，或跟随最近一次发版。
**验证**：`grep -n "v0\.[0-9]\.[0-9]" CONTRIBUTING.md` 只剩占位符。

---

#### M-05（低）`beast2_version`：19 份示例写 2.7.7，代码默认 2.7.8

**证据**：`grep "beast2_version" examples/*.yaml` → 19 次全部 `"2.7.7"`；默认值为 `2.7.8`（`config.py:492`、`api.py:338`、`main.py:896`、`reproducibility.py:209`）；README 说明 CI 在 2.7.7 上尽力升 2.7.8、green 不代表版本（`README.md:240-...`、`:306-310`）。该字段会写进 `methods.tex`："Divergence times were estimated using BEAST2 v2.7.7"（实测输出）。

**根源**：示例声明的是"作者验证过的运行时"，代码默认是"随包 class 的版本"（`beast2py/tools` 来自 2.7.8），两者语义未区分。

**方案**：二选一并统一——(a) 示例也用 `2.7.8` 并在 README 说明 BEAST 2.7.x 全系可用；(b) 保留 2.7.7 但在手册 §7 说明"该字段只用于方法学描述，不代表实际运行版本"。

**验证**：`grep -h beast2_version examples/*.yaml | sort -u` 单值；`methods.tex` 的版本表述与 README 一致。

---

#### M-06（低）`.zenodo.json` 许可证字段与 SPDX 表达式不一致

**证据**：`.zenodo.json:6` `"license": {"id": "MIT"}`，而 `pyproject.toml:12` / `CITATION.cff:6` / `LICENSE:12` 均为 `MIT AND LGPL-2.1-only`；`.zenodo.json:7` 的 `notes` 已做解释。PyPI 侧正确：`license_expression = "MIT AND LGPL-2.1-only"`。

**方案**：Zenodo 不支持复合 SPDX，建议把 `license` 改为能覆盖实际情况的单一 id（`other-open`）并在 `description` 首段写明复合许可与 `NOTICE` 路径；或在 `notes` 之外再在标题后加"（MIT + LGPL-2.1 组件）"。

**验证**：Zenodo 草稿预览中许可证与 README 徽章语义一致。

---

#### M-07（低）`CHANGELOG.md` 的 `[Unreleased]` 位置不合约定

**证据**：`CHANGELOG.md` 章节顺序为 `[0.2.1]`(18) → `[0.2.0]`(114) → `[Unreleased]`(151) → `[0.1.2]`(239)。Keep a Changelog 要求 `[Unreleased]` 位于最前，且 `CONTRIBUTING.md:246` 也写"move the `[Unreleased]` section … under the new version heading"。

**方案**：把 `[Unreleased]` 提前到 0.2.1 之前，或在 0.2.1 发布时清空。
**验证**：`grep -n "^## " CHANGELOG.md` 第一项为 `[Unreleased]`。

---

### 3.2 文档与代码实际行为（D）

#### D-01（中高）`fingerprint` 子命令的 JSON 结构与手册不符，样例值已过期

**证据**

```text
$ beast2py fingerprint -c examples/config_basic.yaml -o fp.json
$ python -c "import json;print(list(json.load(open('fp.json'))))"
['fingerprint','config_hash','full_hash','data_hash','hash_bits','collision_note',
 'tool_version','beast2_version','generation_time','analysis_name']      # 10 键，无 xml_digest
```
而 `docs/user_manual_en.md:742-757`（中文 `648-660`）以"verified output"名义列出 11 键，含 `"xml_digest": "9f7a2771775f9fcfdf59f419576ea866f048fce879484b9d96fbd95266323bc8"`。仓库内 `examples/output_basic.fingerprint.json:5` 的 `xml_digest` 实为 `ab09c267455fec22e90224fdf7f4dbc9a2a153f14f244beaf3362e829add09c0`；同一份 sidecar 的 `tool_version` 是 `0.2.1`。

**根源**：`Reproducibility.generate_fingerprint_dict(config, xml_content=None)`（`reproducibility.py:176-220`）只在 `xml_content` 非空时补 `xml_digest`；`generate --fingerprint` 传入 XML，`fingerprint` 子命令没有 XML，于是少一键。手册把 `generate` 的产物写在了 `fingerprint` 的章节下。`tests/test_release_integrity.py:141-146` 的正则只覆盖 `B2P-([0-9a-f]{12})-` 与 `(?:Data: |"data_hash": ")([0-9a-f]{16})`，64 位 `xml_digest` 与 `tool_version` 字面量不在校验范围，所以样例过期未被发现。

**方案**

1. 文档：把 §5.7 的 JSON 样例改成 `beast2py fingerprint -o` 的**真实 10 键**输出，并补一句"`generate --fingerprint` 额外写入 `xml_digest`，用于认定实际交给 BEAST2 的 XML"；同时刷新 `xml_digest`/`tool_version`/`generation_time` 样例值。
2. 代码（可选但更一致）：让 `fingerprint` 子命令在配置可解析时顺带生成 XML 并写入 `xml_digest`，使两条路径产物同构。
3. 测试：把 `test_fingerprint_literals_in_docs_are_still_producible` 扩展到 `"xml_digest": "([0-9a-f]{64})"` 与 `"tool_version": "([^"]+)"`。

**验证**：手册样例与 `beast2py fingerprint -o` 的 `json.load` 键集合完全相等；`pytest tests/test_release_integrity.py -q` 通过。

---

#### D-02（中）`generate --diagnose` 与教程"产出报告"的措辞不符

**证据**：`docs/tutorial_en.md:107` "Add `--diagnose`, `--fingerprint` and `--methods` to produce the report and the reproducibility artifacts in the same call."（中文 `docs/tutorial_zh.md` 对应处同义）。实测：
```text
$ beast2py generate -c examples/config_basic.yaml -o /tmp/err/multi/o.xml --fingerprint --methods --diagnose
/tmp/err/multi/o.xml, o.fingerprint.json, o.methods.tex
/tmp/err/multi/diagnostics/calibration_distributions.png
/tmp/err/multi/diagnostics/sensitivity/*.xml, sensitivity_manifest.tsv     # 无 HTML
```
代码：`main.py:440-448` 的 `--diagnose` 分支只调用 `_run_diagnostics(..., run_sensitivity=True, run_visualization=True)`，从不生成 HTML。

**根源**：`generate --diagnose` 与 `diagnose` 子命令共用"诊断引擎"但不共用"报告渲染"，文档用了 `diagnose` 的口径描述 `generate`。

**方案**：(a) 让 `generate --diagnose` 也写 `<output_dir>/report.html`（与 `diagnose` 同一渲染函数），文档不动；或 (b) 把教程/手册措辞改为"跑冲突检测 + 敏感性 XML + 分布图，不产出 HTML 报告，HTML 报告请用 `beast2py diagnose`"。推荐 (a)。

**验证**：`beast2py generate ... --diagnose` 后 `ls diagnostics/report.html` 存在（方案 a）；或文档措辞与 `main.py:440-448` 行为逐字对应（方案 b）。

---

#### D-03（中）异常类型契约与文档不符

**证据**

```text
Gate 0（配置错误）      → ConfigError: Configuration file not found: ...
Gate 1/2（结构/冲突）   → ValueError: Validation gates failed for c_out.xml; ...
Gate 3（BEAST2 缺失）   → RuntimeError: BEAST2 validation failed; nothing was written. Status: unavailable.
```
`ConfigError` 定义在 `beast2py/config.py:53`，基类是 `Exception`（实测 `ConfigError.__mro__[1]` = `Exception`）。
文档声明"失败闸门抛 `ValueError`"：`README.md:172`、`docs/user_manual_en.md:452`、`:817`、`:959`。

**根源**：三种失败来源（解析期 / 生成期 / 外部运行时）用了三个异常基类，文档按最理想的单一契约描述。

**方案**：让 `ConfigError(ValueError)` 继承 `ValueError`（对现有 `except ConfigError` 无影响），Gate 3 改为抛 `ValueError`（或在文档中明确 `RuntimeError`）。文档改写为一张三行表：`ConfigError ⊂ ValueError` / `ValueError` / `RuntimeError`。

**验证**：`python -c "from beast2py.api import generate_xml;\ntry: generate_xml('nope.yaml')\nexcept ValueError: print('ok')"` 打印 `ok`；手册 API 章节与实际异常一致。

---

#### D-04（中）CLI 有 `--allow-unvalidated`，API 无对应参数

**证据**：`beast2py/api.py:867-875` `generate(self, config, output, diagnose=False, fingerprint=False, methods=False, beast2_validate=False, beast2_path='beast', force=False)` —— 无 `allow_unvalidated`。实测：
```text
>>> b.generate("examples/config_basic.yaml", output="x.xml", beast2_validate=True, force=True)
RuntimeError: BEAST2 validation failed; nothing was written. Status: unavailable.
```
而 `beast2py/__init__.py:19` 写 "Both modes provide identical functionality."；`docs/user_manual_en.md` 5.x/6.x 也把 CLI/API 描述为等价（`docs/user_manual_en.md:262` 的映射表）。

**根源**：`--allow-unvalidated` 是后加入的 CLI 开关，未同步到 API 层。

**方案**：给 `generate()` / `generate_xml()` / `quick_generate()` 增加 `allow_unvalidated: bool = False` 并透传到 `validate_and_write`；同步手册映射表并补一条 API 用例。

**验证**：`inspect.signature(Beast2Py.generate).parameters` 含 `allow_unvalidated`；无 BEAST2 时该参数为 `True` 可写出文件并返回结构化"未验证"标记。

---

#### D-05（中）教程按顺序执行会因缺少 `calibrations.yaml` 中断

**证据**：`docs/tutorial_en.md:139-148` 的 `quick` 命令使用 `--calibration-yaml calibrations.yaml`，但该文件内容出现在**其后**（`:161-170`），且没有一句"把上面存成 `calibrations.yaml`"。§2 只创建了 `input.fasta` 与 `config.yaml`。

**方案**：在 `:161` 前加"Save this as `calibrations.yaml`"，或把内容块上移到命令之前；中文版 `docs/tutorial_zh.md` 同步。

**验证**：在空目录按教程逐条执行到 §3 不报 `ConfigError: ... not found`。

---

#### D-06（低）README 快速开始的 `prior-summary` 无法开箱执行

**证据**：`README.md:99-101` 的 `beast2py prior-summary --trace full.log --reference loo.log --column treeHeight`；`examples/` 下无任何 `.log`（`find examples -name '*.log'` 为空），也没有"如何产生 prior-only trace"的步骤（需要 `--sensitivity` 生成的 XML 再跑 `beast -sampleFromPrior`，manifest 里有命令：`beast -seed 1 <xml>`）。

**方案**：三选一——(a) 在 examples 放两份很小的合成 prior-only 日志（例如各 200 行）并命名为 `examples/prior/full.log`、`loo.log`；(b) 把该行移出"快速开始"，放到 §15 并说明前置条件；(c) 在快速开始该行前插入两步：`beast2py diagnose ... --sensitivity` + 按 `sensitivity_manifest.tsv` 跑 `beast -sampleFromPrior`。

**验证**：按 README 顺序逐行执行，`prior-summary` 退出码 0 并输出 TSV。

---

#### D-07（低）PyPI 页面的相对链接不可解析

**证据**：`pypi.org/pypi/beast2py/json` 的 `description` 中，非 http 链接共 12 个：`CITATION.cff`、`CONTRIBUTING.md`、`LICENSE`、`README_zh.md`、`SECURITY.md`、`docs/architecture_en.md`、`docs/calibration_guide_en.md`、`docs/capability_coverage.md`、`docs/tutorial_en.md`、`docs/user_manual_en.md`、`docs/xml_format_en.md`（以及 `#validation` 锚点，锚点可用）。

**根源**：`readme = "README.md"` 直接把仓库相对链接带到了 PyPI。

**方案**：README 中的文件引用改为绝对链接（`https://github.com/ZengZichao/Beast2Py/blob/main/docs/...`），徽章与 `#anchor` 保持原样；如需保持仓库内可点，可在发版脚本里做一次链接重写。

**验证**：`pip install` 后打开 PyPI 页面，逐个点击文件链接可达。

---

#### D-08（低）示例注释里的数据溯源与 README 矛盾

**证据**：`examples/config_basic.yaml:29-30` 注释：" primates.fasta: 12 taxa x 898 bp mitochondrial alignment (BEAST2's Primates.nex converted to FASTA)"；而 `README.md:222` / `README_zh.md:211`："All sequences are randomly generated for testing; taxon labels are illustrative."；同文件 `:69-76`、`:87-91` 的校准 provenance 又反复声明 "Synthetic … not derived from any fossil, publication, or empirical dataset"。实测维数一致（12 条 × 898 bp，`aminoacid.fasta` 10 × 234 aa）。

**根源**：示例从真实 Primates 数据集演化而来，注释未随数据替换更新——对一个以"provenance"为核心卖点的工具，这是自我打脸式缺陷。

**方案**：把 `:29-30` 改为与 README 一致的合成数据描述，并统一全部 19 份示例的注释口径（"synthetic, randomly generated"）。

**验证**：`grep -rn "Primates.nex" examples/ docs/ README*.md` 为空；同一份 fasta 的描述在 README、示例注释、校准 provenance 三处一致。

---

#### D-09（低）手册"验证安装"的示例输出过期

**证据**：`docs/user_manual_en.md:143`/`:150`、`docs/user_manual_zh.md:137`/`:144` 写 `beast2py --version` → `Beast2Py v0.2.0`、API `__version__` → `0.2.0`。实测 `Beast2Py v0.2.1`、`0.2.1`。属 M-01 子项，但独立影响"第一步是否照做成功"的判断，建议随 M-01 一并修复。

---

#### D-10（低）退出码语义分散、缺统一表；`diagnose` 的 0 退出码无说明

**证据**：退出码说明散在 `docs/user_manual_en.md:205`（提到 0/1/2 但语境是校验脚本）、`:443-455`（generate）、`:658-671`（validate）、`:2247-2251`（Gate 3）；无汇总表。`diagnose` 在检出 error 级冲突时实测 `rc=0`：
```text
$ beast2py diagnose -c c.yaml --report r.html   # c.yaml 含父先验 [3,4] < 子先验 [5,6]
  ✗ [temporal] apes ↔ hominina ...
[OK] Diagnostics complete!
DIAG rc=0
```
**方案**：新增手册附录"退出码与判定矩阵"表（命令 × 情形 × 退出码），并把 `diagnose` 的语义写清（默认只报告）；给 `diagnose` 增加 `--fail-on-conflict/--strict` 开关，供 CI 使用。

**验证**：`docs/user_manual_en.md` 存在该表且与实际逐一对应；`beast2py diagnose ... --fail-on-conflict` 在冲突时退出 1。

---

### 3.3 示例与生成物（E）

#### E-01（高）Snakemake 模板路径基准不一致，任何目录下都跑不起来

**证据**

```text
$ cd /tmp/repo-copy && beast2py pipeline -c examples/config_basic.yaml --type snakemake --output-dir pipeline
$ grep -n "configfile\|'\.\./examples" pipeline/Snakefile
9:configfile: "examples/config_basic.yaml"
28:            '../examples/primates.fasta'
$ ls ../examples            # 从仓库根看：不存在
$ ls pipeline/examples      # 从 pipeline/ 看：不存在
```
代码：`reproducibility.py:642-647` 用 `_relative_to(f, output_dir)` 把序列路径写成"相对 `--output-dir`"，而 `config_file` 原样写进 `configfile:` 与 `--config`（`:668`、`:687`）。两者基准不同：从仓库根执行时 config 对、序列错；从 `pipeline/` 执行时序列对、config 错。

**根源**：注释（`:637-641`）明确说"路径按 Snakefile 视角书写"，但只对序列生效，未对 `config_file` 做同样处理。以绝对路径 `--output-dir /tmp/...` 生成时更明显（实测出现 `../../repo-copy/examples/primates.fasta`）。

**方案**：统一基准——把 `config_file` 也用 `_relative_to(config_file, output_dir)` 写进 `configfile:`；或（更稳）在模板顶部加 `workdir:` 指令并用 `snakemake.workflow.basedir` 拼接；序列输入保留现相对逻辑。同时加一条冒烟测试：在临时目录里生成 pipeline，断言 `configfile` 与 `sequences` 指向的文件都存在。

**验证**：`cd <output_dir> && snakemake -n` 的计划构建成功（无需真正运行 BEAST2）。

---

#### E-02（高）Nextflow 模板未 stage 比对序列，`generate_xml` 必失败；且无 `publishDir`

**证据**

```text
$ beast2py pipeline -c examples/config_basic.yaml --type nextflow --output-dir /tmp/run1/nf
process generate_xml {
    input:  path config_file
    ...
    beast2py generate --config $config_file --output primates_basic.xml
}
```
代码：`reproducibility.py:766-777` 只声明 `path config_file`。而比对路径是**相对配置文件所在目录**解析的，实测：
```text
$ mkdir /tmp/pipe1 && cp examples/config_basic.yaml /tmp/pipe1 && cd /tmp/pipe1
$ beast2py generate -c config_basic.yaml -o x.xml
[ERROR] Gate 0 ... Configuration error: Alignment 'alignment': file not found: /tmp/pipe1/primates.fasta
```
Nextflow 的 workdir 里只有 `config_basic.yaml`，故进程必然以同样方式失败。另外模板全程无 `publishDir`，`run_beast` 只发布 `beast2_run.done`，`$(seed).log/.trees` 与 XML 都留在 work 目录（`reproducibility.py:784-794`）。

**根源**：模板按"配置文件是自包含的"假设编写，但 Beast2Py 的配置只含相对路径；同时缺 Nextflow 常用的 `publishDir`。

**方案**：`generate_xml` 的 `input:` 增加 `path "examples/primates.fasta"` 之类的序列通道（从配置里读 `all_alignments[].source_file`，与 Snakemake 分支共用 `seq_files` 逻辑），并把序列放入与 YAML 相同的子目录以保持相对路径；`run_beast`/`generate_xml` 增加 `publishDir params.outdir, mode: 'copy'`。

**验证**：`nextflow run main.nf -with-dag` 通过语法检查；在装有 BEAST2 的环境里 `nextflow run main.nf` 至少完成 `generate_xml` 进程。

---

#### E-03（中）示例产物与"证据"的可复现性

**证据**：三个提交产物均不过期（`output_basic.xml`、`output_basic.methods.tex` 与新生成逐字节相同），`output_basic.fingerprint.json` 与新 `generate --fingerprint` 的差异仅 `generation_time`（预期）。但 `docs/capability_coverage.md:23-76` 的 "Gate 3 evidence" 列全部指向 `logs/...`，仓库不含（`:12-15` 已明确说明"kept outside this repository"），新手无法自行复现证据链。

**方案**：在 `:12-15` 之外补一句"复现命令"（`python -m pytest tests/test_beast2_validation.py -rs` 与对应 BEAST2 版本），或把 CI 运行的日志作为 release 资产附上并在表格里给资产链接。

**验证**：读者按文档能在本地重跑出同样的 `VALID: …` 输出。

---

### 3.4 CLI / API 易用性（X）

#### X-01（中）日志与数据共用 stdout，重定向产出坏文件

**证据**

```text
$ beast2py methods -c examples/config_basic.yaml > m.tex
$ head -3 m.tex | cat -v
^[[94m[INFO]^[[0m Reading configuration: examples/config_basic.yaml
^[[94m[INFO]^[[0m Generating methods description...
```
`methods --help` 明确写 `-o` 默认 "print to stdout"，因此"重定向"是官方用法；`fingerprint` 无 `-o` 时同样只有一行人读文本（`Fingerprint: B2P-…`），无 JSON。代码：`main.py:68-83`，`_info`/`_success` 用 `print()`（stdout），`_warn`/`_error` 用 stderr。

**方案**：数据（LaTeX / JSON / TSV）走 stdout，所有日志改走 stderr（`print(..., file=sys.stderr)`）；`fingerprint` 无 `-o` 时输出 JSON 到 stdout。另加 `--quiet` 与 `--json` 全局开关。

**验证**：`beast2py methods -c x.yaml > m.tex && grep -c '\[' m.tex` 为 0，且 `latex` 可编译；`beast2py fingerprint -c x.yaml | python -c "import json,sys;json.load(sys.stdin)"` 成功。

---

#### X-02（中）非 TTY 仍输出 ANSI 颜色

**证据**
```text
$ beast2py fingerprint -c x.yaml > out.txt 2>&1; grep -c $'\033' out.txt   # 3
$ head -c 16 out.txt | od -c
0000000 033 [ 9 4 m [ I N F O ] 033 [ 0 m
```
代码：`main.py:55-83` 的 `Colors` 常量（`:55`）与 print 辅助函数无条件拼接，无 `isatty()` / `NO_COLOR` 判定。

**方案**：`_use_color = sys.stdout.isatty() and not os.environ.get("NO_COLOR")`，颜色按此裁剪；`CLICOLOR=0` 也遵循。

**验证**：重定向后 `grep -c $'\033'` 为 0；TTY 下仍彩色。

---

#### X-03（中）stdout/stderr 分流导致日志顺序错乱

**证据**（`2>&1` 后观察）
```text
$ beast2py generate -c badkey.yaml -o x.xml 2>&1
[ERROR] Gate 0 ... failed: Configuration error: ... unknown key(s) clock, input. ...
[INFO] Reading configuration: badkey.yaml                 <-- 出现在 ERROR 之后
```
同样现象在"文件不存在"、"拒绝覆盖"等 3 个场景复现。原因是 stdout 被块缓冲、stderr 无缓冲。

**方案**：随 X-01 一并把所有日志改走 stderr（同一流即保序）；或每个 `print` 加 `flush=True`。

**验证**：`... 2>&1 | cat` 时 `Reading configuration` 始终在 ERROR 之前。

---

#### X-04（中）`diagnose` 检出 error 级冲突仍退出 0

见 D-10 的证据。**方案**：加 `--fail-on-conflict`（默认保持 0 以兼容），文档补退出码表；或在 `diagnose` 末尾按"error 级冲突数 > 0 → 1"并写进 CHANGELOG 的破坏性变更说明。**验证**：冲突配置下 `--fail-on-conflict` 退出 1，无冲突退出 0。

---

#### X-05（低）无参数调用 `beast2py` 退出 0

**证据**：`$ beast2py; echo $?` → 打印完整帮助，`rc=0`。脚本中误写 `beast2py` 会静默成功。
**方案**：无子命令时帮助输出到 stderr 并 `exit 2`（符合 argparse 约定）。
**验证**：`beast2py >/dev/null; echo $?` → 2。

---

#### X-06（低）缺 `python -m beast2py` 入口

**证据**：`python -m beast2py.main --version` 可用；`python -m beast2py --version` 报 `No module named beast2py.__main__`。文档只承诺前者（`README.md:90-92`），故不算错，但 `python -m beast2py` 是最常见直觉。
**方案**：新增 `beast2py/__main__.py`（3 行转发 `main.main()`），文档补一句。
**验证**：`python -m beast2py list-models` 与 `beast2py list-models` 输出一致。

---

#### X-07（低）未知键报错缺"最接近的合法键"

**证据**：`metadata: {typo_key: 1}` → 报错列出 8 个允许键（顺序为字母序），但不指出最可能是 `tool_version`/`output_file`；顶层拼错时一次列出 15 个键。文案本身已很不错（说明了为何拒绝），只是缺少建议项。
**方案**：用 `difflib.get_close_matches` 追加 `Did you mean 'tool_version'?`；同时给出文档锚点（`docs/user_manual_en.md#7-yaml…`）。
**验证**：`generate -c meta_typo2.yaml` 输出含 `Did you mean`。

---

#### X-08（低）参数缺失会掩盖更关键的配置错误

**证据**：`beast2py generate --config nope.yaml` → `error: the following arguments are required: -o/--output`（退出 2），用户看不到"配置不存在"。属 argparse 常规行为，但对"先写配置、后给输出"的新手不友好。
**方案**：把 `-o` 的默认值改为由配置解析（`output.file` / `metadata.output_file` 已在 schema 中，`config.py:175`、`:492`），或至少在 `-o` 缺失时提示"也可在 YAML 的 `output.file` 中指定"。
**验证**：`beast2py generate -c examples/config_basic.yaml` 成功写出 `primates_basic.xml`（或给出上述提示）。

---

#### X-09（低）`quick` 的模型参数无 `choices=`，合法值只能靠报错得知

**证据**：`beast2py quick --help` 中 `--tree-prior/--subst-model/--clock-model` 均无候选列表（`main.py` 的 `quick` 参数定义）；而运行时错误信息其实已有完整列表：`Invalid substitution model: 'hkyx' (valid: blosum62, cprev, …)`。
**方案**：为三个参数加 `choices=`（复用 `registry` 的名称表），`argparse` 的报错即自带候选；同时 `--help` 直接可读。
**验证**：`beast2py quick -a x.fasta -o x.xml --subst-model hkyx` 在解析阶段失败并列出 choices。

---

#### X-10（低）API 返回类型不统一

**证据**：`generate_xml()→str`、`generate()→dict`、`validate_xml()→ValidationResult`、`diagnose()→DiagnosticReport`、`generate_fingerprint()→str`（`api.py:161/867/536/375/614`）。同名概念在不同入口返回不同层级的对象，文档需逐个说明（`docs/user_manual_en.md:262` 的映射表）。
**方案**：为核心入口统一返回 dataclass（如 `GeneratedXML(xml: str, fingerprint: str, path: str|None)`），保留现有返回值的向后兼容访问器；或在手册加一张"入口 → 返回类型 → 典型用途"表。
**验证**：`help(Beast2Py)` 的返回注解自解释；手册中的映射表与实际一致。

---

### 3.5 测试健壮性（T）

#### T-01（中）依赖本地 git tag 的测试在浅克隆下 FAIL 而非 skip

**证据**
```text
$ python -m pytest tests -q --ignore=tests/test_beast2_validation.py
FAILED tests/test_disclosed_regressions.py::TestDisclosedDefectRegistry::test_registry_ids_are_unique_and_versions_are_released
AssertionError: ('TOOL-VERSION-010', '0.1.1', ['0.2.1'])
600 passed, 2 skipped, 1 failed
```
`git tag -l` 只有 `v0.2.1`（`.git/shallow` 存在）。测试在 `:386-390` 只在"完全无 tag"时 skip；CI 的 `ci.yml` 用默认 checkout（无 tag）恰好走 skip，`release.yml:85-87` 用 `fetch-depth: 0`，但任何 `git clone --depth 1 --branch v0.2.1` 的用户会得到 FAIL。

**根源**：把"仓库是否带全量 tag"当成"版本是否发布"的代理，未区分浅克隆。

**方案**：`git rev-parse --is-shallow-repository` 为 `true` 时 `pytest.skip("shallow clone: tags not fetched")`；或改为读取 `CHANGELOG.md` 的版本标题作为"已发布"的判定源（与 tag 解耦）。

**验证**：在 `git clone --depth 1` 的副本上 `pytest tests/test_disclosed_regressions.py -q` → 全部 skip/pass，无 FAIL。

---

#### T-02（低）发版一致性测试覆盖面不足（M-01/D-01 能长期存活的直接原因）

**证据**：`tests/test_release_integrity.py:112-147` 仅以正则校验 `B2P-([0-9a-f]{12})-` 与 `(?:Data: |"data_hash": ")([0-9a-f]{16})`；不含 `xml_digest`（64 位）、`tool_version` 字面量、`Version 0.2.0` 之类的版本句子。
**方案**：扩展为三类扫描——(1) 12/16/64 位摘要都必须由当前代码可产出；(2) 文档中出现的 `tool_version` 值必须等于 `__version__`；(3) 文档中"Version x.y.z"必须等于 `__version__`（CHANGELOG 白名单）。
**验证**：人为把手册的 `tool_version` 改回 0.2.0，测试失败并指出文件行号。

---

### 3.6 "好用一万倍"的差距（G，改进建议，非缺陷）

| # | 差距 | 建议 | 优先级 |
|---|---|---|---|
| G-01 | 无脚手架/模板：新用户只能 `cp` 示例再删改 | `beast2py init --preset strict-hky --fasta x.fasta -o config.yaml`（从 registry 生成最小合法配置） | P1 |
| G-02 | 无错误码体系，Issue/文档无法稳定引用某条报错 | 给 `ConfigError` 的每类消息加稳定编号（`B2P-E101` 未知键、`B2P-E2xx` 校准、`B2P-E3xx` Gate 3），文档表 + `--error-codes` 打印 | P1 |
| G-03 | 无结构化输出 | `diagnose --json`、`validate --json`、`fingerprint` 默认 JSON，便于 CI 断言 | P1 |
| G-04 | 无 `--dry-run` / `--print-xml` | 不写文件只跑 Gates 0–2 并打印 XML 摘要，降低"先写再删"的摩擦 | P2 |
| G-05 | `quick` 默认 `chain_length=10000000`，新用户第一条命令就是长跑 | 保持默认值但打印"预计采样量/日志体积"提示，或在教程里显式用 `--chain-length 1000000` | P2 |
| G-06 | Gate 2 文案优秀但只在日志里 | 把 `→ Correct the support of …` 这类建议同时写进 HTML 报告（当前报告仅有冲突描述） | P2 |
| G-07 | 报告与产物命名不统一（`output_basic.xml` vs 配置里的 `primates_basic.xml`） | 文档说明 `-o` 覆盖 `output.file` 的优先级；或在生成时打印"配置声明 X，命令行指定 Y" | P2 |

---

## 4. 关键主题的文档覆盖矩阵

| 主题 | 覆盖情况 | 位置 | 评价 |
|---|---|---|---|
| 校准先验（分布、参数、offset、软/硬边界、溯源自洽性校验） | **讲清** | `docs/calibration_guide_en.md:11-57`（中 `:11-59`）、`docs/user_manual_en.md` §11、`docs/xml_format_en.md:146-168` | 11 种分布逐一说明，明确 `one_on_x` 为非正常密度、`poisson` 用中心区间、offset 跳过上限比较；与代码 `calibration.py` 行为一致 |
| 冠群 / 茎群 | **讲清** | `docs/user_manual_en.md` §11、README Gate 2 段 | 含 `unchecked` 语义与"crown 父 + stem 子不可比"的具体规则 |
| 单系 / tipsonly / originate | **讲清** | `docs/user_manual_en.md` §11、`docs/user_manual_en.md:1962` 与 `README.md:273` 的非法组合清单 | 与 `config.py` 的 parse-time 拒绝一致 |
| 四种时钟模型 | **讲清** | `docs/user_manual_en.md:…` §9（表格 + 每模型 YAML） | 甚至解释了 UCE 接受并忽略 `ucld_stdev`、RLC 无 `normalize`、`ucld.stdev` 上界不再夹到 1 等细节；质量高于同类工具 |
| Gate 0/1/2/3 语义与"不能证明什么" | **讲清** | `README.md:240-328`、`docs/user_manual_en.md` §16、`docs/architecture_en.md:63-71` | 四道闸门 + 四种分布（指定/有效/联合/后验）的辨析段落是中英双语完整对应 |
| 错误信息 | **讲清** | `docs/user_manual_en.md` §22.1（中英同构） | 直接给出真实报错原文，可 grep |
| 退出码 | **缺失汇总** | 分散于 `:205`、`:443-455`、`:658-671`、`:2247-2251`；`diagnose` 未提 | 见 D-10；建议新增附录表 |
| 错误码（编号化） | **缺失** | — | 见 G-02 |
| 教程可执行性 | **基本可用，1 处断链** | `docs/tutorial_en.md:139-170` | 见 D-05 |

中英对称性结论：**不存在整章缺失**（标题 116:116、表格行 196:196、要点 61:60，仅 §16.1 把英文两条合并为一条，信息未丢）。行数差（手册 2731 vs 2370、教程 325 vs 272）来自中文表达更紧凑与折行差异，而非内容删减——这一点应作为正面结论写入最终报告，避免其他路误判为"翻译缺失"。

---

## 5. 发版与元数据一致性核对表

| 元数据 | 值 | 来源 | 结论 |
|---|---|---|---|
| 版本号 | 0.2.1 | `beast2py/__init__.py:23`、`pyproject.toml`（dynamic attr） | ✅ 单一来源 |
| PyPI 最新版 | 0.2.1 | `pypi.org/pypi/beast2py/json` | ✅ |
| `CITATION.cff` version / date | 0.2.1 / 2026-11-18 | `CITATION.cff:4-5` | ✅ 与 CHANGELOG 一致 |
| `.zenodo.json` version | 0.2.1 | `.zenodo.json:3` | ✅ |
| `CHANGELOG` | `[0.2.1] - 2026-11-18` | `CHANGELOG.md:18` | ✅；`[Unreleased]` 位置见 M-07 |
| README / 手册 / 能力矩阵 | 0.2.0 | M-01 所列 8 处 | ❌ |
| ORCID | 0000-0001-6553-970X | `__init__.py:26`、`pyproject.toml` `[project.urls]`、`CITATION.cff:21`、`.zenodo.json:11`、README/README_zh 徽章、两份手册页首 | ✅ 全部一致 |
| 许可证（SPDX） | `MIT AND LGPL-2.1-only` | `pyproject.toml:12`、`LICENSE:12`、`CITATION.cff:6`、`__init__.py:27`、README 徽章、`beast2py/tools/NOTICE` | ✅；仅 `.zenodo.json:6` 为 `MIT`（见 M-06） |
| PyPI 许可证元数据 | `license_expression: MIT AND LGPL-2.1-only` | PyPI JSON | ✅ |
| 概念 DOI / 版本 DOI | 23088756 / 23088757、23452749 | README、CITATION.cff、CHANGELOG | ⚠️ DOI 可解析（`doi.org` 302 → zenodo），但缺 0.2.0、0.2.1 版本 DOI（M-02） |
| wheel 内容 | `tools/{Beast2Validator.java,NOTICE,LICENSE.BEAST2-LGPL-2.1.txt,classes/,launcher.jar}` + `beast2_validate.sh` | PyPI 安装后列目录 | ✅ 与 `pyproject.toml` 的 `package-data` 声明一致 |
| 测试/示例计数声明 | 624（603+21）、19 份配置、36 项能力 | `pytest --collect-only`、`glob`、能力矩阵行数 | ✅ |

---

## 6. 建议的修复顺序（按投入产出比）

1. **P0（一天内，纯文本）**：M-01/M-04/M-09/M-08/D-01 的文档刷新 + README 引用版本；E-01/E-02 的模板路径修复（代码各约 10 行 + 1 条冒烟测试）。
2. **P1（一周内）**：X-01/X-02/X-03（日志分流与配色），D-03/D-04（异常契约与 API 参数对齐），X-04 + D-10（退出码表与 `--fail-on-conflict`），T-01/T-02（测试健壮性）。
3. **P2（结构性改进）**：G-01（脚手架）、G-02（错误码）、G-03（`--json`）、E-02 的 `publishDir`、M-03 的指纹版本语义。

---

## 7. 复现附录

```bash
# 0. 准备（不触碰仓库）
cp -a /workspace/Beast2Py-5apsm218 /tmp/repo-copy
python3 -m venv /tmp/venv-b2p && /tmp/venv-b2p/bin/pip install -e /tmp/repo-copy
B=/tmp/venv-b2p/bin/beast2py

# 1. README 快速开始
cd /tmp/repo-copy && mkdir -p /tmp/run1
$B --version
$B generate --config examples/config_basic.yaml --output /tmp/run1/output_basic.xml -v
$B diagnose --config examples/config_basic.yaml --report /tmp/run1/report.html --sensitivity --visualize
$B methods --config examples/config_basic.yaml --output /tmp/run1/methods.tex
$B fingerprint --config examples/config_basic.yaml --output /tmp/run1/fingerprint.json
$B pipeline --config examples/config_basic.yaml --type snakemake --output-dir /tmp/run1/pipeline
$B validate --xml examples/output_basic.xml
$B quick --alignment examples/primates.fasta --tree-prior yule --subst-model hky \
    --clock-model strict --calibration-yaml examples/calibrations.yaml \
    --chain-length 1000000 --name quick_analysis --output /tmp/run1/output_quick.xml

# 2. 19 份示例全量
for f in examples/config_*.yaml; do $B generate --config "$f" --output "/tmp/exout/$(basename $f .yaml).xml" --force; done
for f in /tmp/exout/*.xml; do $B validate --xml "$f"; done
diff examples/output_basic.xml /tmp/run1/output_basic.xml   # 空
diff examples/output_basic.methods.tex /tmp/run1/methods.tex # 空

# 3. 关键缺陷复现
cat /tmp/run1/pipeline/Snakefile | grep -n "configfile\|\.\./"        # E-01
grep -n "path config_file" /tmp/run1/nf/main.nf                      # E-02
$B fingerprint -c examples/config_basic.yaml -o /tmp/fp.json && python -c "import json;print(sorted(json.load(open('/tmp/fp.json'))))"  # D-01
$B methods -c examples/config_basic.yaml > /tmp/m.tex && head -1 /tmp/m.tex | cat -v   # X-01
$B fingerprint -c examples/config_basic.yaml > /tmp/o.txt 2>&1 && grep -c $'\033' /tmp/o.txt  # X-02
$B diagnose -c /tmp/conf/c.yaml --report /tmp/r.html; echo $?        # X-04（c.yaml 含父先验[3,4]<子先验[5,6]）

# 4. 元数据
grep -rn "0\.2\.0" README.md README_zh.md docs/ | head
curl -s https://pypi.org/pypi/beast2py/json | python -c "import json,sys;d=json.load(sys.stdin);print(d['info']['version'],d['info']['license_expression'])"
```

---

## 8. 边界与未覆盖

- **Gate 3（真实 BEAST2）未执行**：环境无 BEAST2/JDK 17，本轮只验证了"不可用时的退出码与拒绝语义"（与 README 声明一致：`generate` 退出 2 且不写文件、`validate --beast2` 退出 2、`--allow-unvalidated` 退出 0）。XML 的 `initAndValidate()` 层面未复核。
- **未做**：`examples` 的生物学合理性、MCMC 收敛、ESS 评估；HTML 报告的视觉/交互质量只在结构层抽查（自包含、4 章节）。
- **未改仓库**：无 commit / push / 删除；`git status --short` 除本报告外为空。
- **环境噪声**：默认 pip 镜像缺 `pytest==9.2.0`（PyPI 上有），`pip install -e ".[dev]"` 在该镜像上失败。这是镜像滞后而非仓库缺陷，但说明"精确 pin 的 dev extra"对受限镜像不友好，建议在 `CONTRIBUTING.md` 补一句"若镜像缺版本，可用 `pip install pytest pytest-cov` 绕过"。
