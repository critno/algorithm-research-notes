# β-无环超图的实权极小横截集

## 摘要

本文给出 β-无环超图上任意实权最大（或最小）权极小横截集的确定性强多项式算法，关联数为 L 时，时间 O(L² α(n+p))，并给出多项式大小的扩展表述。

## 引言与重要性

超图 `H = (V, E)` 的横截集是与每条超边都有交集的顶点集合；若删去其中任意顶点便不再是横截集，则称其为包含意义下的极小横截集。这里顶点权值可以是任意实数，目标是在所有极小横截集中最大化权值和。对 β-无环超图（等价于顶点—超边关联矩阵 totally balanced），除上界横截集外，这也统一涵盖强弦图的最大权极小团横截集、最大权极小支配集等问题。极小性要求保留每个选择顶点的私人超边，不能直接用普通最小权 hitting set 的算法。

## 结果

令 `L = ∑_{e∈E}|e|`，`n = |V|`，`p = |E|`。处理空超边及孤立顶点等平凡情形后：

- 任意实权最大权极小横截集：确定性强多项式 `O(L² α(n+p))` 时间、`O(L²)` 空间，输出具体最优集合。这里 `α` 是并查集的反 Ackermann 因子。取负权亦可最小化所有极小横截集的权值和。
- 对强弦图，极大团超图的 `L ≤ n+m`，因而最大权 Upper Clique Transversal 的时间为 `O((n+m)² α(n+m))`。
- 极小横截集多面体具有 `O(L² log²(L+2))` 大小的扩展表述；还构造相同规模的正向可分解集合族电路。该结论也适用于强弦图的极小支配集多面体。

核心是枚举一个已选顶点的实际私人超边，禁止该超边内的其他点，并证明残余连通分量不会在其最高允许点之前包含任何被禁止点。由此所有残余问题仍落入原始 β-消去次序的标准子问题，而无需任意禁止集合状态。双并查集扫描共享同一顶点及私人超边的所有 DP 状态。

## 证明文件

1. [proof-canonical-decomposition.md](proof-canonical-decomposition.md)：正向 DP、私人超边分解引理及基础强多项式算法。
2. [proof-dsu-sweep.md](proof-dsu-sweep.md)：二次关联规模时间、β-消去序构造及最优解恢复。
3. [proof-extended-formulation.md](proof-extended-formulation.md)：可分解电路和扩展表述。

## 与已有结果的关系及状态

Capelli (LICS 2017) 提供了 β-无环超图的标准连通分量引理；Bergougnoux、Capelli、Kanté (JCSS 2019) 用它配合带减法的阻挡横截集计数递推实现多项式规模计数。我们使用 Capelli 原始的 colex 次序（对称差中最大顶点属于较大超边），通过新的私人超边分解消除减法与消去集合状态，从而适用于任意实权。无权可解性本身也可由旧计数定理加克隆插值得到，因此不把无权可解性归为独创。下列论文为 prior；本文给出完整研究证明，尚未经过正式同行评审。

- [Capelli, LICS 2017](https://arxiv.org/abs/1701.01461)
- [Bergougnoux–Capelli–Kanté, JCSS 2019](https://arxiv.org/abs/1808.05017)
- [Farber, Characterizations of strongly chordal graphs, 1983](https://doi.org/10.1016/0012-365X(83)90154-1)
- [Jaffke–de Lima–Nikabadi, MFCS 2026](https://doi.org/10.4230/LIPIcs.MFCS.2026.99)
