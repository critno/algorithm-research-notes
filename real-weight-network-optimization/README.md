# 任意实数权网络优化：确定性强多项式算法

这里研究实数权网络上的优化问题。输入是一张图：边上有费用和容量，点上有供给或需求，这些数都可以是任意实数。目标是精确求出最优的匹配、流或最短路。

我们希望算法是强多项式的，也就是运行时间只取决于图的规模，与权值的大小和精度无关。许多经典的快速算法依赖整数权值的二进制位，逐位缩放求解，所以运行时间里会出现最大权值的对数。如果费用是 \(\sqrt2\)、\(\pi\) 这样的实数，就没有可以逐位处理的位数，这类方法也就不再适用。匹配、费用流和最短路在这方面共享不少技术，例如费用过滤、图收缩、割和动态路由。

## 最强结果概览

令 \(N\) 为图及扩展模型的规模。计算模型以实 RAM 上的精确算术运算和比较为主；需要整数边界或更强算术模型的地方，各证明中都有明确说明。

- **一般图上的任意实数费用、容量与供需**：公开预印本给出确定性强多项式 \(O_\varepsilon(N^{34/19+\varepsilon})\) 算法，混合模型子程序的推广见证明。入口：[突破平方界](real-cost-flow/subquadratic-all-real/README.md)
- **实数费用、多项式有界整数容量和供需的费用流；实权二分匹配**：确定性强多项式 \(N2^{O((\log N)^{2/3}(\log\log N)^{1/3})}\)。任意实数权的单源最短路（SSSP）也达到同阶。入口：[Matoya 2/3 指数与完整推导](real-cost-flow/matoya-two-thirds/00_研究结论.md)
- **任意实数容量、供需，多项式有界整数费用**：确定性精确 \(N^{1+o(1)}\)，与 Song–Yue 的流与支撑恢复技术相衔接。入口：[实数容量及整数费用](real-cost-flow/real-capacity-integer-cost/START-HERE.md)
- **平面图上任意实数成本、容量、供需的费用流**：最新的完整数学稿给出确定性强多项式 \(N^{11/7+o(1)}\)，属于研究稿，尚待独立审读。入口：[平面流与动态 Monge](planar-flow/README.md)
- **森林模调、附加约束及更多实费用流问题**：给定森林模调集合 \(K\) 时，时间为 \(O(N(|K|+3)^3\log^3N)\)；另有附加实等式约束与低秩结构下的精确算法。入口：[实费用流](real-cost-flow/README.md)
- **最小/最大平均环、实数比率环、全局最小割与割树**：包括平均环与比率环的强多项式推导，单位容量有向全局割及有界整数容量的确定性算法，以及一般 Gomory–Hu 树的结构归约。入口：[割与比率优化](cuts-and-ratio/README.md)
- **一般图实权匹配**：包括奇集支撑发现、最优面、动态算法及结构自适应算法。一般情形的近线性界尚未得到。入口：[实权匹配](real-matching/README.md)

下一步的目标是把[一般实数费用流的次二次算法](real-cost-flow/subquadratic-all-real/README.md)推进到确定性强多项式近线性；这目前只是目标，尚无结果。此前的阶段性技术见[一般实数费用流](real-cost-flow/general-exactification/README.md)。

## 共同技术与旧版证明

- 早期版本把 Matoya 算法的子指数额外因子改进到 3/4 指数：[原始第二阶段 Matoya 改进（3/4 指数）](proofs/phase2/MAIN_PROOF.md)，[证明导航](proofs/phase2/START_HERE.md)。
- [运输与负权 SSSP](proofs/FLOW_AND_SSSP.md)、[附加等式](proofs/phase2/SIDE_CONSTRAINT.md)；[早期中文首页](PREVIOUS-README.md)、[早期英文概述](ENGLISH.md)。

这部分研究的主要参考文献包括 Kazuki Matoya 的[实权二分匹配](https://hexagonmath.org/2612.06996v1)、Song–Yue 的[实容量强多项式最大流](https://hexagonmath.org/2612.06531v1)，以及 Hair、George Z. Li、Jason Li 和 Zhang 的[任意实权 Las Vegas 近线性 Bellman–Ford](https://arxiv.org/abs/2607.19346)。

[返回首页](../README.md)
