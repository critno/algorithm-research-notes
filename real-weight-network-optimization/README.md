# 任意实数权网络优化：确定性强多项式算法

这里关注实数权重下的网络优化。希望算法不依赖权值大小或精度，只依赖图的规模，并能精确求出最优解。匹配、费用流和最短路之间共享不少技术，例如费用过滤、图收缩、割和动态路由。

## 最强结果概览

令 \(N\) 为图及扩展模型的规模。以实 RAM/精确算术运算和比较为主；需要整数边界或更强算术模型的位置在各证明中明确。

| 问题 | 最新结论 | 完整研究入口 |
| --- | --- | --- |
| 一般图任意实数费用、容量与供需 | 确定性强多项式 \(O_\varepsilon(N^{9/5+\varepsilon})\) 研究稿（混合模型子程序推广见证明） | [突破平方界](real-cost-flow/subquadratic-all-real/README.md) |
| 实数费用、多项式有界整数容量和供需的费用流；实权二分匹配 | 确定性强多项式 \(N2^{O((\log N)^{2/3}(\log\log N)^{1/3})}\)；任意实数 SSSP 同阶 | [Matoya 2/3 指数与完整推导](real-cost-flow/matoya-two-thirds/00_研究结论.md) |
| 任意实数容量、供需，多项式有界整数费用 | 确定性精确 \(N^{1+o(1)}\)；与 Song–Yue 的流与支撑恢复技术相衔接 | [实数容量及整数费用](real-cost-flow/real-capacity-integer-cost/START-HERE.md) |
| 平面图任意实数成本、容量、供需的费用流 | 最新完整确定性强多项式数学稿 \(N^{11/7+o(1)}\)，尚待独立审读 | [平面流与动态 Monge](planar-flow/README.md) |
| 森林模调、附加约束及进一步实费用流 | 给定森林模调集合 \(K\)，\(O(N(|K|+3)^3\log^3N)\)；另有附加实等式与低秩结构的精确算法 | [实费用流](real-cost-flow/README.md) |
| 最小/最大平均环、实数比率环、全局最小割与割树 | 平均环与比率环的强多项式推导；单位容量有向全局割及有界整数容量的确定性算法；一般 Gomory–Hu 的结构归约 | [割与比率优化](cuts-and-ratio/README.md) |
| 一般图实权匹配 | 奇集支撑发现、最优面、动态及结构自适应算法；一般近线性界尚未闭合 | [实权匹配](real-matching/README.md) |

现在的目标是把[一般实数费用流的次二次算法](real-cost-flow/subquadratic-all-real/README.md)进一步推进到确定性强多项式近线性。此前的阶段性技术见 [一般实数费用流](real-cost-flow/general-exactification/README.md)。

## 共同技术与旧版证明

- [原始第二阶段 Matoya 改进（3/4 指数）](proofs/phase2/MAIN_PROOF.md)，[证明导航](proofs/phase2/START_HERE.md)。
- [运输与负权 SSSP](proofs/FLOW_AND_SSSP.md)、[附加等式](proofs/phase2/SIDE_CONSTRAINT.md)；[早期中文首页](PREVIOUS-README.md)、[早期英文概述](ENGLISH.md)。

这部分研究的主要参考文献包括 Kazuki Matoya 的 [实权二分匹配](https://hexagonmath.org/2612.06996v1)、Song–Yue 的 [实容量强多项式最大流](https://hexagonmath.org/2612.06531v1)，以及 Hair、George Z. Li、Jason Li 和 Zhang 的 [任意实权 Las Vegas 近线性 Bellman–Ford](https://arxiv.org/abs/2607.19346)。

[返回首页](../README.md)
