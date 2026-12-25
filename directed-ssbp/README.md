# Directed Single-Source Bottleneck Paths (SSBP)

## Abstract / 摘要

给定有向图、源点 \(s\) 与任意可比较容量，求每个顶点的 \(\max_{P:s\leadsto v}\min_{e\in P}w(e)\)。研究稿通过动态块合并、最大出口链和随机阈值调度，提出期望 \(O(n+m+m'\log\log(n+2))\) 时间、\(O(n+m)\) 字空间的候选算法；\(m'\) 为去重后的边数。带权序列的全局摊还分析仍是关键待核验部分。

## Introduction / 引言

最宽路是最短路的 max–min 对应问题，刻画一条路上最弱环节所能达到的最大容量。它不仅用于网络的瓶颈优化，也是研究传统优先队列、排序障碍与图结构的经典模型。[Duan–Lyu–Wu–Xie（ICALP 2018）](https://arxiv.org/abs/1808.10658) 的随机算法打破了经典 Dijkstra 式界，稀疏有向图中进一步缩小对数因子是自然的算法设计目标。这里研究的是单源到所有点、任意实数容量的精确问题，而非单个源汇对。

本研究尝试避免全局逐点排序，让请求沿动态出口链批量传播，并维护结构变化与阈值恢复。进一步的三重对数路线保留为条件归约；尚无一般图线性时间结论。

## 原研究稿与详细资料

有向图单源最宽路的研究稿与核验材料。给定一个源点和任意可比较的实数容量，输出每个顶点的最宽路径值。

**状态：研究候选，不是已独立验证的定理。** 随机合并稿的候选界为期望 $O(n+m+m'\log\log(n+2))$、空间 $O(n+m)$ 字；$m'$ 为去同向平行弧后的边数。带权序列实现及其摊还分析（第 6–8 节）仍待独立核验。没有完整的候选算法实现，不主张一般图线性时间。

- [OI 题解](EDITORIAL-ZH.md) · [PDF](EDITORIAL-ZH.pdf)
- [随机双 log 证明稿](PROOF-RANDOMIZED.md) · [守卫](APPENDIX-GUARDS.md) · [带权序列](APPENDIX-WEIGHTED-SEQUENCES.md) · [随机时钟](APPENDIX-CLOCKS.md)
- [确定性封组候选](PROOF-DETERMINISTIC.md) · [偏置追赶候选](PROOF-DETERMINISTIC-BIASED.md)
- [三重 log 条件归约](CONDITIONAL-TRIPLE-LOG.md) · [分量内收费](CONDITIONAL-COMPONENTS.md) · [两轮组查询](CONDITIONAL-BATCH-QUERIES.md)
- [调度反例](COUNTEREXAMPLES.md) · [局部森林证书](LOCAL-FOREST-CERTIFICATE.md) · [研究状态及核验范围](STATUS.md)

三重 log 的推导尚缺首批真实阈值构造和实际批量判定；调度反例也不是原问题的下界。公开基准见 [Duan–Lyu–Wu–Xie](https://arxiv.org/abs/1808.10658)。
