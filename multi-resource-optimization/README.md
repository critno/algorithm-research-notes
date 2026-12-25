# 多资源组合优化与最小范数路径

**正式论文 / Manuscript：** [Near-Linear Multi-Resource Shortest Paths with an Exact Objective（PDF）](paper/main.pdf) · [LaTeX 源码](paper/main.tex) · [论文说明](paper/README.md)

## Abstract / 摘要

研究同时具有多个加性资源限制的组合优化问题，以及由资源向量或选中元素权值列表定义的范数目标。针对一般有向图，最新研究给出确定性单源全目标算法：在每个预算允许 \(1+\varepsilon\) 倍放宽时，价格不超过严格可行的原最优值，时间为 \(C^d\varepsilon^{-2d-O(1)}(m+n\log n)\operatorname{poly}(d,L)\)。另一条双准则算法取消对权值数量级的算术运算次数依赖；普通单预算 RSP 的时间为 \(\widetilde O((m+n)/\varepsilon^2)\)。此外，任意单调对称的物理边权范数取得匹配的黑盒查询精度指数。

## Introduction / 引言

经典最短路只优化一个加性代价。若同时约束耗时、价格、能耗等多个资源，最优路径需要在多个坐标间权衡；即使一个预算，Restricted Shortest Path（RSP）已是 NP-hard。传统舍入 DP 容易在资源维数、精度或数值范围上产生很大的开销。另一方面，[Chen、Li、Rabani、Zhang（ICALP 2025）](https://doi.org/10.4230/LIPIcs.ICALP.2025.50) 将一般最小范数优化与若干预算约束联系起来，使多预算算法成为处理范数问题的通用工具。

[Ashvinkumar（2026 年 10 月，v2）](https://arxiv.org/abs/2610.18337v2) 已给出确定性近线性时间的多资源双准则 RSP，并在单源全目标情形提出强多项式次 \(mn\) 时间的开放方向。因此本研究并不以首次确定性近线性为卖点，而是进一步研究精确保价、算术强多项式性、精度指数及其他组合对象上的推广。双准则主定理对不同资源精度的完整因子为 \(2^{O(d)}\prod_i\lceil C\varepsilon_i^{-2}\log(2+(d+1)/\varepsilon_p)\rceil\)，乘近线性图时间及普通多对数因子。两条定理的保证和模型应分别理解。

以下四份主稿给出数学推导及适用条件；技术依赖和早期方法分别归档。

## 主结果与完整证明

- [A. 一般有向图多预算近似：全目标精确保价](PROOF-A-EXACT-PRICE.md)。直接非线性扫描、共享影子图与资源势函数。
- [B. 强多项式双准则 RSP 与多预算路径](PROOF-B-STRONG-RSP.md)。有理随机时钟和离线价格乘子的策略插值。
- [C. 任意单调对称范数的 MinNorm Path](PROOF-MINNORM.md)。近似菜单、精度指数及黑盒查询下界。
- [D. 一般图多预算完美匹配的线性修复](PROOF-MATCHING-REPAIR.md)。违禁边引理、补全与带结构条件的预算算法。

## 辅助材料

- [主证明技术依赖](proof-support/README.md)
- [12 月 25 日主要进展概述](DEC25-RESEARCH-UPDATE.md)
- [早期密度流、范数归约和中间路线](research-notes/early-density-flow/README.md)

一般非二分多预算完美匹配需要额外条件；路径精确保价与双准则强多项式版本的复杂度模型不同。详见主稿。
