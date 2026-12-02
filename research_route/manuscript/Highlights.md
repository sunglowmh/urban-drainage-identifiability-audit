# Highlights

> EMS 硬性要求（Guide for authors 实测）：**3–5 条**；每条 **≤85 字符（含空格）**；作为单独可编辑文件提交，**文件名含 "highlights"**；内容覆盖**新结果 + 新方法**，利于检索发现。
> 实测：5 条，字符数 84/82/82/80/83，全部合规（程序化 `len()` 计数，2026-12-02 复核）。

---

## 提交块（逐字使用）

- A pre-registered audit grades roughness identifiability under three error structures
- Error-structure shifts (68.3%) exceed rainfall (9.2%) and forcing (0.9%) contrasts
- 6 of 33 gradings flip across error structures; datum-offset correction removes all
- No leave-one-event-out task met the pre-registered 5% CRPS improvement threshold
- Grading gains and posterior contraction do not demonstrate holdout prediction skill

---

## 合规与溯源核对

| # | 字符数 | 限值 | 内容定位 | 正文/摘要溯源 |
|---|---|---|---|---|
| 1 | 84 | ≤85 ✓ | 新方法：预注册判级协议 × 三误差结构 | Abstract 句 2；§3.3/§3.6（twin-calibrated thresholds + pre-registered rules） |
| 2 | 82 | ≤85 ✓ | 主结果：误差结构轴为最大效应轴 | Abstract 句 3（68.3/9.2）；§4.3 与 Table 5 末行（0.9%，摘要未含）。**口径**：后验均值漂移占先验宽度中位百分比；68.3/9.2/0.9% 为跨设计描述性量级比较（正文明确声明非方差分解），括注省略 "median % of prior width" 系 85 字符限制，限定语见 Abstract |
| 3 | 82 | ≤85 ✓ | 判级翻转：6/33 + datum-offset 校正后全消（B0/R-A8 机制发现）。措辞用 "datum-offset correction removes all" 与正文 r14b 术语统一（"all vanish under datum-offset correction" 为 87 字符超限） | Abstract 句 3；§4.5 datum-offset correction diagnostic（flips 6 → 0，33/33 全 PASS）；升级依据：模拟评审 R-A8 计算结果，机制性表述取代描述性 "clustering upstream" |
| 4 | 80 | ≤85 ✓ | 负结果：0/33 LOEO 达标 | Abstract 句 4；§4.4（0/33、预注册 5% CRPS 阈值） |
| 5 | 83 | ≤85 ✓ | 核心结论：判级+收缩≠预测质量证据 | Abstract 句 5；§5.2/§6 结论 2。措辞沿用正文 "non-detection is not equivalence" 的谨慎口径，未升格为普适否定 |

## 用词纪律

- 无 "novel / first / significant"（统计含义）等夸饰词；
- 全部数字与 Abstract/§4 逐位一致（68.3%、9.2%、0.9%、6/33、5%）；
- 第 2 条用 "exceed"（描述性量级），未用 "dominate/dwarf"，避免被读作方差分解主张；
- 第 5 条 "do not demonstrate" 与修订后摘要/结论同款（P1-3 措辞收敛：evidence→demonstrate），保留限定而非宣称"判级无用"。

## 备选（如需替换）

| 备选 | 字符数 | 说明 |
|---|---|---|
| The frozen audit protocol transfers to other networks, models, and parameterizations | 84 | 可替换 #1 或 #5；突出可复用性，但与 #1 的方法学信息部分重叠 |
| Error structure moves posterior means most: 68.3% vs 9.2% rain, 0.9% forcing | 76 | #2 的口语化变体，可读性高但损失平行结构 |
