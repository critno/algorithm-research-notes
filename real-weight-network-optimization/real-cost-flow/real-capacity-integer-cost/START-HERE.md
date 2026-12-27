# 确定性、任意实容量最小费用流（研究证明包）

## 目标定理

在 (N=n+m+64) 的有向网络中，容量和点需求/供给可为任意实数（有限非负容量），边费用为多项式范围的整数 (|c_e|\le N^{O(1)})。候选算法确定性、精确返回 primal 最优流与 dual 最优势能；若不可行则检测不可行。时间 (N^{1+o(1)}) 次实数 field 算术运算和比较，对实数大小、精度、最小非零容量没有依赖。不是任意独立实费用结果，也不是仅加减比较模型。

核心推进点：此前 Song–Yue 2026 年的任意实容量随机最大流算法已经含有 bounded-integer-cost 随机 support-recovery 核心。本包在这个框架上明确给出确定性方向与 primal 恢复的替代方案，不冒称随机情形首解。

## 两份证明

- `DETERMINISTIC-DYNAMIC-ROUTING-HRG-DEBT.md`（主稿）：由 Chen 等人已公开的确定性动态 sparse neighborhood cover、flat forest min-ratio cycle 数据结构出发。我们构造确定性的 terminal metric graph（仅活动层和虚树）、静态加权 signed routing transfer 经边编辑后保留低费用保证、跨层 debt reporter 及全步 deterministic support 势能法。主稿详细写明正/负量抵消、递归开期预算、历史路径修改时的 preflush 与低拥塞反向索引、min-ratio paid-length refinement。依赖宋–岳 §7 势能框架及上述公开确定性图算法；这是独立研究候选，完整集成仍建议独立论证审阅。
- `DUAL-TO-PRIMAL-CYCLE-KERNEL.md`：即使最优解不唯一，支持并集的 strict reduced slack 仍成立，先求 optimal dual 而非假设正支持是森林。给定任意 real-demand integer-cost dual oracle，用有限域 Vandermonde cycle tests + cycle kernel girth 的方法每轮缩小环秩，(O(log^2 N)) 次 bounded-integer dual calls 后成为森林，再精确叶消，完全避免随机隔离或额外的任意实 max-flow 恢复。

## 文献

- Chen et al., *Almost-Linear Time Algorithms for Incremental Graphs: Cycle Detection, SCCs, s-t Shortest Path, and Minimum-Cost Flow*, arXiv:2311.18295, Thm. 4.1/3.5 及 §4–5.
- Song and Yue, Hexagon 2612.05937v1, §7–8，随机任意实数容量最大流，显式 real-demand transshipment support oracle.
- Alon–Hoory–Linial, *The Moore bound for irregular graphs*, Graphs and Combinatorics (2002).
- *Deterministic Padded Decompositions and Negative-Weight Shortest Paths*, arXiv:2511.07859，整数负权确定性 shortest-path 作为最终 dual 势能恢复。

## 后续强化

- `DIRECT-TERMINAL-SUBPOLY-COST.md`：重要简化，terminal graph 不再使用 HRG 多层 upward activation；每一尺度直接给终点标记并维护虚树，任意点对被合适尺度同一 cluster 覆盖。保留精确 low-congestion lift 与逆索引。配合 dyadic min-ratio 单尺度实例和自适应递归 shrink，扩展至整数费用位长 \(\log(2+C)=N^{o(1)}\)（不是任意独立实数费用）。
- `LOW-RANK-REAL-COST.md`：实费用提供低秩整数特征表示时，Frank–Tardos 压缩同时保全 signed simple cycles 和简单路径比较，代理整数算法给 exact primal，代理残量最短路树恢复原实数 dual。固定维数、poly-bounded features 的完整推论；上一个强化进一步支持特征维数与位长都为 \(N^{o(1)}\)。
- [实费用隐藏共同整数单位的识别](HIDDEN-COMMON-UNIT.md)：通过生成森林点势消去梯度，再用有界欧几里得算法恢复整数费用；无须提供缩放单位。

## 固定额外约束的独立路线与最终更宽推论

- `REAL-MCF-FIXED-INTEGER-SIDE-DIRECTION.md`：固定维整数额外等式，容量/顶点需求/额外等式 RHS 任意实数，整数费用。动态向量 min-ratio cycle、精确侧列消去、严格 reduced slack、支持收缩、多 prime Vandermonde 环秩缩减的独立主定理候选。
- `REAL-MCF-LOW-RANK-REAL-SIDE-CIRCUITS.md`：更宽的 supplied fixed integer feature 模型，允许真正任意实系数的固定维 side 等式和有限不等式、实数容量与 RHS、同特征空间的任意实费用。以 ordinary low-rank cost solver 为唯一方向 backend，不依赖额外向量 MRC。按最后一个标量乘子递归 exact straddle，signed network circuits 的固定维 Cauchy–Binet minors 构造所有比率断点，不要求原始 primal 顶点整数。给出真正 primal+dual 及可选线性近似额外时间的极点恢复。
- `INTEGER-PREFIX-COST-EXTENSION.md`：较简单的 bounded cost prefix 扩展，费用位长为次多项式时不必 retune 所有动态结构；每一步安全删除大 slack 边，把剩余下一位费用规约到 O(N)。
## 任意多实线性不等式的固定特征维推论

`MANY-INEQUALITIES-FIXED-FEATURE.md`：不要求 side 不等式条数为常数。固定 supplied integer feature 维数 k，任意实参数/容量/RHS，s 条任意实线性不等式；用 Helly lex-optimum basis、明确的确定性带权 merge-reduce 半空间近似和 Clarkson reweighting，仅 O(log s) 轮 polylog-size subsystem 求解，得到 (N+s)^{1+o(1)} 的精确 primal/dual。依赖前面的 fixed-row oracle，不能推广到独立任意实 feature 维数随 N 增长。
## 核心算术模型强化

`COMPARISON-ADDITION-CORE.md`：ordinary 任意实容量/顶点 RHS、bounded integer cost 定理的比较-加法模型候选实现，不再需要任意实寄存器之间乘除。固定 dyadic transfer probability、root balance reference epochs、两 epoch 未 materialize rate 的绝对误差控制、persistent unvisited deadline view。累计所有 MRC 步骤的潜能误差有界而非每次新规模全图重置。仅针对 ordinary core；独立任意实 feature/side 等式的 field 模型推广仍用之前证明。
## 实费用的 primal-support margin 条件结果

`SMOOTHED-BOUNDS-PRIMAL-MARGIN.md`：若实费用、实容量、实 RHS 的某个最优输运流全部正坐标至少为 Δ，且总量/Δ 为多项式，则一次可行整数 proxy 优化即可转移 exact dual，随后实数最大流恢复 primal。无需多轮尺度扫描。只随机化每条弧的上下界（条件密度有界），通过单坐标固定其余参数的凸最优面论证，以高概率获得上述 margin；费用和 RHS 可以任意固定。这是有明确 margin 承诺或 smoothed-input 分布的结果，不是一般任意实费用最小费用流。依赖既有 bounded-integer RHS/real-cost 优化候选和 Song–Yue 2026-12-25 实容量确定性最大流。