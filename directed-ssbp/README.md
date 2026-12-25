# Directed Single-Source Bottleneck Paths (SSBP)

**Formal English manuscript:** [PDF (44 pages)](paper/main.pdf) | [LaTeX source and rebuild notes](paper/README.md). Research provenance and implementation scope are documented in the paper directory.

## Abstract / 摘要

给定有向图、源点 \(s\) 与任意可比较容量，求每个顶点的 \(\max_{P:s\leadsto v}\min_{e\in P}w(e)\)。研究稿通过动态块合并、最大出口链和随机阈值调度，给出期望 \(O(n+m+m'\log\log(n+2))\) 时间、\(O(n+m)\) 字空间的算法；\(m'\) 为去重后的边数。其中的关键接口是带权序列的切拼与摊还计费（证明稿第 6–8 节及[完整补证](proof-support/WEIGHTED-SEQUENCE-COMPLETION.md)）。

## Introduction / 引言

最宽路是最短路的 max–min 对应问题，刻画一条路上最弱环节所能达到的最大容量。它不仅用于网络的瓶颈优化，也是研究传统优先队列、排序障碍与图结构的经典模型。[Duan–Lyu–Wu–Xie（ICALP 2018）](https://arxiv.org/abs/1808.10658) 的随机算法打破了经典 Dijkstra 式界，稀疏有向图中进一步缩小对数因子是自然的算法设计目标。这里研究的是单源到所有点、任意实数容量的精确问题，而非单个源汇对。

本研究避免全局逐点排序，让请求沿动态出口链批量传播，并维护结构变化与阈值恢复。

## 主证明

- [随机双对数证明](PROOF-RANDOMIZED.md)
- [确定性偏置追赶证明](PROOF-DETERMINISTIC-BIASED.md)
- [带权序列、守卫与随机时钟](proof-support/README.md)
- [条件归约、反例和技术进展](research-notes/README.md)

## 研究资料

- [OI 题解](exposition/EDITORIAL-ZH.md) · [PDF](exposition/EDITORIAL-ZH.pdf)
- [随机双 log 算法](PROOF-RANDOMIZED.md) · [守卫](proof-support/APPENDIX-GUARDS.md) · [带权序列](proof-support/APPENDIX-WEIGHTED-SEQUENCES.md) · [随机时钟](proof-support/APPENDIX-CLOCKS.md)
- [确定性封组方案](proof-support/PROOF-DETERMINISTIC.md) · [偏置追赶方案](PROOF-DETERMINISTIC-BIASED.md)
- [调度反例](research-notes/COUNTEREXAMPLES.md) · [局部森林证书](research-notes/LOCAL-FOREST-CERTIFICATE.md) · [技术进展与实现接口](research-notes/STATUS.md)

公开基准见 [Duan–Lyu–Wu–Xie](https://arxiv.org/abs/1808.10658)。
