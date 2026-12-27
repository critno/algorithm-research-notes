# 任意实数边权的确定性强多项式近线性网络优化

[English overview](ENGLISH.md) · [主证明（第二阶段）](proofs/phase2/MAIN_PROOF.md) · [证明导航](proofs/phase2/START_HERE.md)

## 摘要

在 Kazuki Matoya 的实权二分匹配过滤和二进制隔离技术基础上，我们研究如何让任意实费用的精确网络优化达到确定性的、统一的强多项式近线性运算界，并将过滤器进一步推广到带附加整数线性约束的网络。

令 \(N=n+m+2\)，\(L=\log_2 N\)。本研究稿给出统一候选运算界

\[
T(N)=N\,2^{O(L^{3/4}(\log(L+2))^{1/4})}=N^{1+o(1)}.
\]

以下结论均以确定性精确算法为目标，费用参与加、减、比较，不依赖费用的大小、精度或最小正差。固定多项式整数界的指数可以进入运行时间常数。主证明与实现接口的完整推导如下；这是 AI 辅助研究稿，尚未独立复现或扩展原作者的 Lean 验证。

| 问题 | 范围和结果 | 证明 |
|---|---|---|
| 二分图最小费用完美匹配、最大权匹配 | 任意实权，确定性精确 \(T(N)\) | [主证明](proofs/phase2/MAIN_PROOF.md) |
| 有向单源最短路 | 任意实弧长，精确有限距离，标记不可达及负无穷；确定性 \(T(N)\) | [两次费用流规约](proofs/FLOW_AND_SSSP.md)、[新指数，第 6 节](proofs/phase2/MAIN_PROOF.md) |
| 有向最大/最小平均权环 | 任意实费用，确定性精确 \(T(N)\)；最大化取反 | [一列扩展](proofs/phase2/SIDE_CONSTRAINT.md)、[圈恢复](proofs/phase2/alternative/RATIO.md) |
| 最小费用/时间比率环 | 时间为正且多项式有界整数；非负整数时间时要求无负费用零时间圈，返回最优简单圈与精确分子/分母 | [比率环](proofs/phase2/alternative/RATIO.md) |
| 最小费用流 | 任意实费用，整数上下界和供需绝对值多项式有界；确定性精确整数解或判不可行 | [运输规约与过滤](proofs/FLOW_AND_SSSP.md)、[新指数，第 6 节](proofs/phase2/MAIN_PROOF.md) |
| 附加一条线性等式的最小费用流 | 同上，附加列和右端均为多项式有界整数；确定性精确**分数**极点或判不可行 | [一列扩展](proofs/phase2/SIDE_CONSTRAINT.md) |

## 引言与重要性

整数权算法的复杂度常依赖权值范围；这里研究输入权重可以是任意实数时，仍只以图的规模控制算术操作数。强多项式算法本身不是新概念，关键是把确定性的精确实权优化推进到 \(N^{1+o(1)}\)，同时保持对不可行、负环和最优解恢复的处理。

Matoya 的原始算法使用动态价格拟合、边过滤和二进制隔离，而不是逐步缩放原始输入费用。我们的主要额外机制是将连续分划放在同一组原点上，让组内误差相加、只在组间进行多层递归乘法；其次，把价格拟合推广为 \(c-Bp-\lambda t\)，新增一个全局标量通道而不逐边重写所有费用。归一化环流的最优极点与最优比率环对应，这便将平均环从单纯的匹配黑盒外推变成共同框架直接处理的优化问题。

关于 SSSP 的已有近线性结果，Hair、George Z. Li、Jason Li 和 Zhang 在 [Bellman-Ford in Almost-Linear Time](https://arxiv.org/abs/2607.19346)（2026 年 7 月，定理 1.1）已经给出任意实权有向图的 Las Vegas 随机化精确近线性算法。因此这里的主要区别是确定性操作界及费用流归约中的负无穷标记，而非首次实现实权 SSSP 的精确近线性时间。

## 证明路线

1. [第一阶段主证明](proofs/MAIN_PROOF.md)、[局部切割游戏](proofs/GAME_PRICE.md)、[修复](proofs/01_local/REPAIR.md)、[动态提升与保存割](proofs/DYNAMIC.md)、[受限算术](proofs/ARITHMETIC.md)、[联合进展](proofs/04_isolation/JOINT_PROGRESS.md)。
2. [分组窗口引理](proofs/phase2/WINDOWS.md)与[第二阶段主证明](proofs/phase2/MAIN_PROOF.md)：替换旧的 \(4/5\) 指数，后者为当前统一参数。
3. [运输与 SSSP](proofs/FLOW_AND_SSSP.md)及[附加等式](proofs/phase2/SIDE_CONSTRAINT.md)：后者依赖[同时投影](proofs/phase2/local/VECTOR.md)、[联合保护价格](proofs/phase2/JOINT_PRICE.md)、[动态提升](proofs/phase2/isolate/EXTRA_COLUMN.md)、[标量报告](proofs/phase2/report/EXTRA_WIRE.md)。
4. [障碍](proofs/phase2/OBSTACLES.md)及[实容量与实费用同时处理](proofs/phase2/MIXED_FLOW.md)：一般任意实容量费用流与 \(N\operatorname{polylog}N\) 仍未闭合，部分推广依赖外部原语；不属于上表已提出的统一主界。附加等式一般破坏整数性，不是整数 exact matching 的解法。

## 来源与贡献

- Kazuki Matoya, [Strongly Polynomial Weighted Bipartite Matching in Oε(m^(1+ε)) Operations by Binary Isolation](https://hexagonmath.org/2612.06996v1), 2026-12-24；[原始实现与 Lean 工程](https://github.com/tomabou/weighted_bipartite_matching_near_linear)。
- Kazuki Matoya, [前驱算法及其证明源](https://github.com/tomabou/bi_matching_strong)。
- 此目录在上述工作基础上记录陈翔乐的 AI 辅助研究与推导。原论文技术明确归于原作者；新增分组窗口与附加线性列的推导在相应证明中注明依赖。相关较早的随机化平均环路线保存在 [minimum-mean-cycle](../minimum-mean-cycle/README.md)。
