# 校准先验最佳实践指南

[文档索引](README.md) | [English](calibration_guide_en.md) | 中文

## 引言

节点校准是分歧时间估计的关键步骤。不当的校准设定可能让后验估计产生偏差，甚至出现“先验支配”——即先验压过序列数据的现象。本指南给出在 Beast2Py 中指定校准先验的最佳实践。

## 关键原则

### 1. 使用适当的分布

- **正态分布**：适用于不确定性对称的精确校准
- **对数正态分布**：适用于右偏不确定性（化石数据中常见）
- **均匀分布**：仅适用于硬边界约束
- **指数分布**：适用于只有最小年龄约束、**完全没有上界**的情况（其右尾无界，因此无法表达最大年龄）

Beast2Py 共接受 11 种分布类型。上述四种用来描述节点年龄，在生物学上通常说得通。其余为 `gamma`、`beta`、`laplace`、`inverse_gamma`、`poisson`、`chi_square`（可参数化的形状），以及 `one_on_x`（`f(x) = 1/x`）。后者是**非正常密度**（improper）：既没有均值，也没有 95% 区间，因此 Beast2Py 把它的统计量报为“未定义”，并把涉及它的配对排除在时间/范围比较之外，将该配对报告为 `unchecked`。若某个正常分布没有闭式的 95% 区间，工具会按最短概率区间 HPD 求出它；离散的 `poisson` 是唯一的例外，给它的是 95% 中心区间。只有当参数的范围由别的东西界定时，才适合用 `one_on_x` 作为刻意平坦的先验。

### 2. 软边界与硬边界

- **软边界**（推荐）：允许后验超出先验范围，让数据参与估计
- **硬边界**：严格约束后验；仅在化石证据确定时使用

每个校准点用 `provenance.calibration_type` 记录这一选择（只接受 `soft` 与 `hard`，大小写、空格、连字符都不敏感；其它写法在解析阶段就会报 `ConfigError`；省略时默认为**软边界**）。Beast2Py 还会**校验并落实**你记录的声明：解析阶段把先验的 95% 区间与 `provenance.original_age_min` / `original_age_max` 比较，于是

- 校准声明为**硬边界**，而先验整体落在所记录的化石范围之外，即为**错误**——流程在写出任何文件之前终止；
- 同样情形下，**软边界**的校准只给出**警告**，因为软边界本就把大部分质量放在化石最小值之上（让对数正态分布的 2.5% 分位数落在硬最小值处，正是 BEAST2 的惯例）。
- 只要先验带 `offset`（`offset > 0` 使它成为一个最小年龄型先验，其上尾本该越过化石自身的年龄区间），上界一侧的比较就会被跳过，因此一个带 `offset` 的先验即使落在 `original_age_max` 之外也不会被标记。

### 3. 记录溯源信息

始终为每个校准点指定 `provenance` 块：

```yaml
calibrations:
  - name: "homininaMRCA"
    taxa: ["Homo_sapiens", "Pan"]
    distribution:
      type: "lognormal"
      parameters: {M: 0.2, S: 0.35}
      offset: 5.0
    provenance:
      source: "other"            # fossil / biogeographic / secondary / other
      reference: "Synthetic example data; no publication source"
      calibration_type: "soft"    # soft / hard
      original_age_min: 5.0
      original_age_max: 6.0
      notes: "Synthetic example calibration; values are illustrative only"
```

`provenance` 恰好接受 `source`、`reference`、`calibration_type`、`original_age_min`、`original_age_max` 与 `notes` 六个键，解析阶段会拒绝其他任何键；`original_age_min` 不得大于 `original_age_max`。

### 4. 检查冲突

使用 `diagnose` 命令检测：

- **时间不一致**：嵌套配对中父节点先验**整体**比子节点先验更年轻。只有当父支系的 95% 区间上界比子支系的 95% 区间下界更年轻时才判为错误；区间重叠时不报告，包括父节点均值比子节点更年轻的场合——长尾且软边界的父先验均值更年轻仍可能完全兼容。根校准（`taxa: null`）充当其余每个支系的父节点参与比较
- **先验相似度（描述性，默认关闭）**：两个独立支系完全可以有相似的年龄先验。若显式开启 `diagnostics.prior_similarity` 并给出 `similarity_threshold`，工具会返回严重度 `info` 的 `prior_similarity` 条目；它不给出合并建议，也不阻断语义检查。`OneOnX` 没有定义的均值与区间，涉及它的配对报告为 `unchecked`。
- **单系性冲突**（`topology`）：有交集但不嵌套的分类单元集合。只有当两侧校准都声明单系性（`monophyletic: true`，默认值）时才判为错误；若一侧设为 `monophyletic: false`，就不存在可违反的单系性约束，该配对转而报告为 `unchecked`。

同一套冲突检测会作为 `generate` 与 `quick` 的语义检查自动运行：出现 `error` 级别的冲突时，命令不写出任何文件，并以非零码退出。

### 5. 运行敏感性分析

始终评估每个校准点的边缘影响：

```bash
beast2py diagnose --config config.yaml --report report.html --sensitivity
```

此命令生成 N+1 个仅先验采样 XML（N 为校准点数量）：一个包含完整校准集，外加 N 个留一法版本。它们落在 `<report dir>/diagnostics/sensitivity/` 下，或落在 `--sensitivity-xml-dir` 所指目录的 `sensitivity/` 子目录里。用 BEAST2 运行每个 XML，然后比较完整运行与各留一法运行的树高及校准节点年龄。这些链从先验采样，因此该比较针对的是每组校准所产生的**有效边缘先验**；其中不涉及似然，故与后验无关。请区分两类曲线的来源：仅先验链给出的是**有效**先验样本，由整个模型（树先验、约束、其余校准）共同塑造；而**指定**密度曲线是 YAML 中所写分布的解析结果——二者不是同一对象的抽样，把它们画在一起正是为了让有效先验现形。同样，联合有效先验是同一迭代行上年龄**向量**的分布；对一份日志逐列取中位数只是一堆边缘分布，会丢掉这种依赖结构。链长、抽样间隔与 burn-in 需自行设定，需在运行前确定 ESS 判据，并把这三项随结果一并报告——仅先验运行既不自动很快，也不自动收敛。

## 常见陷阱

### 1. 先验支配

**问题**：校准先验压倒序列数据，使后验与先验无法区分。

**解决方案**：把仅先验采样的结果与后验作对比。如果两者相同，说明数据对该边缘量几乎没有信息——先验到后验的更新有限。这本身并不能证明先验“过强”，更不能作为删除或收窄一个有依据的化石校准的理由：曲线相同也可能只是比对数据对该节点没有信息。在动化石先验之前，先诊断数据的信息量。模型过度受约束时，不额外运行一次也能看到同样的有限更新效应：轨迹只是跟着先验的 HPD 走。

### 2. 冲突校准

**问题**：两个校准为嵌套支系指定了不兼容的时间范围。

**解决方案**：运行 `diagnose` 检测时间冲突，然后调整校准，让父支系的范围比子支系更老。注意：语义检查报出 `error` 级别的冲突时，`generate` 不会写出任何文件，因此退出码为 0 的流水线已经通过了这一检查。

### 3. 过窄先验

**问题**：使用很窄的正态分布（`sigma` 很小）可能人为地约束后验。

**解决方案**：对化石校准使用更宽的分布或对数正态分布，因为化石校准通常具有不对称的不确定性。

### 4. 溯源记录与实际先验不一致

**问题**：记录的化石年龄范围与实际使用的先验是两个不同的年龄。BEAST2 只看得到分布，看不见这类记录错误。

**解决方案**：如实填写 `original_age_min` / `original_age_max`。Beast2Py 会在解析阶段把这两个范围与先验的 95% 区间比较：硬边界不一致判为错误，软边界不一致判为警告，提醒你在方法学里把两者一起交代清楚。

## 参考文献

- Heled & Drummond (2012) Syst Biol 61: 138-149, DOI:10.1093/sysbio/syr087 — Calibrated Yule 与 MRCA 校准方法
- Rieux & Balloux (2016) Mol Ecol 25: 1911-1924, DOI:10.1111/mec.13586 — 校准最佳实践
- Ho & Phillips (2009) Syst Biol 58: 367-380, DOI:10.1093/sysbio/syp035 — 分子钟校准
- Parham et al. (2012) Syst Biol 61: 346-359, DOI:10.1093/sysbio/syr107 — 为化石校准提供依据的最佳实践
