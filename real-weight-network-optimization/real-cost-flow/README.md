# 实数网络优化：最小费用流

本目录汇总在旧的 \(3/4\) 指数证明之后，关于实数费用、实数容量及额外实数约束的推进。以 \(N=n+m+2\)（必要时加入容量点后的规模）记输入规模。所有复杂度为精确算术运算和比较次数；除明确说明的整数模型外，不是位复杂度。

## 1. 主结果与边界

| 问题 | 确定性结论 | 证明入口 |
|---|---|---|
| 任意实费用、多项式有界整数容量和供需 | \(N2^{O((\log N)^{2/3}(\log\log N)^{1/3})}\)，精确费用流；任意实边权 SSSP 同阶 | [2/3 主证明 §7](matoya-two-thirds/05_封顶副本与动态转例外.md) |
| 任意实容量与供需、多项式有界**整数费用** | \(N^{1+o(1)}\)，精确 primal 和 dual；见 Song–Yue 的实容量转运、支撑恢复及我们拆解的确定性动态方向、路由和恢复证明 | [方向与报告](real-capacity-integer-cost/DETERMINISTIC-DYNAMIC-ROUTING-HRG-DEBT.md)、[支撑恢复](real-capacity-integer-cost/DUAL-TO-PRIMAL-CYCLE-KERNEL.md) |
| 任意实费用、实容量与供需，给定森林模调集合 \(K\) | \(O(N(|K|+3)^3\log^3 N)\)，精确原流；删去 \(K\) 后无向底图是森林且每对内部邻点共用有向线性斜率 | [结构算法](forest-modulator/13-STRONGLY-POLYNOMIAL-REAL-FLOW-DIRECT.md) |
| 一条任意实系数额外等式，整数容量与供需、任意实费用 | 确定性 \(N2^{O((\log N)^{3/4}(\log\log N)^{1/4})}\) 候选；两份整数端点流插值，field 模型 | [主证明](one-real-side/PROOF.md) |
| 实数容量、供需、费用都任意，给定固定维整数特征空间 | \(N^{1+o(1)}\) 的候选推论；可有任意多固定特征空间内的线性不等式 | [实数特征](real-capacity-integer-cost/REAL-MCF-LOW-RANK-REAL-SIDE-CIRCUITS.md)、[多不等式](real-capacity-integer-cost/MANY-INEQUALITIES-FIXED-FEATURE.md) |
| 任意实费用、实容量、实供需，已知双侧最优面 margin 或双侧平滑输入 | 给定逆多项式相对 margin 确定性精确 \(N^{1+o(1)}\)；所述平滑分布下高概率/期望近线性 | [双 margin](special-models/25-DOUBLE-SMOOTHED-INTEGER-ONLY.md) |
| 一般任意实费用、实容量、实供需 | 确定性强多项式 \(O_\varepsilon(N^{34/19+\varepsilon})\)（[公开预印本](https://hexagonmath.org/2612.11890v1)）（依赖两类混合模型的近线性子程序推广） | [次二次主证明](subquadratic-all-real/README.md) |

第一行的“2/3”指数是子指数额外因子的指数，而非整体 \(N^{2/3}\) 时间。其证明继承并改进 [旧证明](../proofs/START_HERE.md)，核心是封顶副本/跨块主动转例外、可见分割势能与动态提升计费，不再将容量组的损失逐级相乘。详细材料保留为 [00–06](matoya-two-thirds/00_研究结论.md)。

第二行须与 Song–Yue 的 [2026-12-23 确定性强多项式实容量最大流预印本](https://hexagonmath.org/2612.06531v1) 及其较早随机稿 [2612.05937v1](https://hexagonmath.org/2612.05937v1) 区分；原文已包含整数费用转运/支撑恢复的关键构造。本目录收录我们对该机制的确定性路由、方向、报告、恢复与模型推广的具体推导，并不把公开定理当作新的未知黑盒，也不声称原有公开结论的新颖性。

## 2. 文件组织

- [Matoya 2/3 证明](matoya-two-thirds/00_研究结论.md)：主定理及原稿的局部改进，包含整数容量费用流与实边权最短路规约。
- [实容量整数费用](real-capacity-integer-cost/START-HERE.md)：动态报告、方向及确定性恢复；整数费用位长扩展、低秩实费用及固定维额外约束。
- [森林模调](forest-modulator/13-STRONGLY-POLYNOMIAL-REAL-FLOW-DIRECT.md)：不使用一般实数费用流作为子程序，直接构造可行与最优原流。
- [单任意实等式](one-real-side/START_HERE.md)：双过滤器和乘子规约。两条独立任意实等式的通常优化仍未解决。
- [特殊模型](special-models/25-DOUBLE-SMOOTHED-INTEGER-ONLY.md)：平滑双 margin、低树宽等限定条件结果。
- [一般实数次二次算法](subquadratic-all-real/README.md)：双向排名网格、终端压缩、预测修复及两种较早的 \(9/5\) 推导；最新 \(34/19\) 见公开论文。
- [一般实数问题](general-exactification/README.md)：中心流/中心价、稳定商图、SCC 守卫近似、固定价格批量缩容、任意权重 cut-or-router；明确具体尚缺的动态与全局摊还接口。

## 3. 研究状态

这里的“候选”表示数学研究稿给出的完整推导及其明确列出的依赖，尚待正式发表或独立核验。公开算法均直接列出来源；已经在本研究中拆解的构造均保留相应证明。不能将目前已闭合的单阶段缩容、局部结构或静态路由器相乘，直接推断一般实数据费用流的近线性总时间。
