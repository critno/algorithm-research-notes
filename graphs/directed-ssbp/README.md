# 有向单源最宽路（SSBP）

**正式英文论文：** [PDF（44 页）](paper/main.pdf) · [LaTeX 源码及编译说明](paper/README.md)。研究来源和实现范围见论文目录。

## 问题

输入是一个有向图、一个源点 \(s\)，以及边上任意可比较的容量。对每个顶点 \(v\)，求

\[
\max_{P:s\leadsto v}\min_{e\in P}w(e),
\]

也就是从 \(s\) 到 \(v\) 的所有路中，最弱一环的容量最大能有多大。

例如有三条边：\(s\to a\) 容量 5，\(a\to v\) 容量 3，\(s\to v\) 容量 2。

- 经过 \(a\) 的路，瓶颈是 \(\min(5,3)=3\)；
- 直达的路，瓶颈是 \(2\)。

所以 \(v\) 的答案是 \(3\)。

## 为什么有趣

最宽路是最短路的 max–min 对应问题，刻画一条路上最弱环节所能达到的最大容量。它不仅用于网络的瓶颈优化，也是研究传统优先队列、排序障碍与图结构的经典模型。

[Duan–Lyu–Wu–Xie（ICALP 2018）](https://arxiv.org/abs/1808.10658) 的随机算法打破了经典 Dijkstra 式的界。在稀疏有向图中进一步缩小对数因子，是一个自然的算法设计目标。

这里研究的是单源到所有点、任意实数容量的精确问题，而不是单个源汇对。

## 主要结果

研究稿给出一个随机算法：

- 期望时间 \(O(n+m+m'\log\log n)\)；
- 空间 \(O(n+m)\) 字。

其中 \(m'\) 为去重后的边数。

## 关键想法

算法不对顶点做全局逐点排序，而是让请求沿动态出口链批量传播，同时维护结构变化与阈值恢复。用到的手段有三项：

- 动态块合并；
- 最大出口链；
- 随机阈值调度。

关键接口是带权序列的切拼与摊还计费，见证明稿第 6–8 节及[完整补证](proof-support/WEIGHTED-SEQUENCE-COMPLETION.md)。

## 主证明

- [随机双对数证明](PROOF-RANDOMIZED.md)
- [确定性偏置追赶证明](PROOF-DETERMINISTIC-BIASED.md)
- [带权序列、守卫与随机时钟](proof-support/README.md)
- [条件归约、反例和技术进展](research-notes/README.md)

## 研究资料

- 题解：[OI 题解](exposition/EDITORIAL-ZH.md) · [PDF](exposition/EDITORIAL-ZH.pdf)
- 随机算法及其附录：[随机双 log 算法](PROOF-RANDOMIZED.md) · [守卫](proof-support/APPENDIX-GUARDS.md) · [带权序列](proof-support/APPENDIX-WEIGHTED-SEQUENCES.md) · [随机时钟](proof-support/APPENDIX-CLOCKS.md)
- 确定性方案：[确定性封组方案](proof-support/PROOF-DETERMINISTIC.md) · [偏置追赶方案](PROOF-DETERMINISTIC-BIASED.md)
- 研究笔记：[调度反例](research-notes/COUNTEREXAMPLES.md) · [局部森林证书](research-notes/LOCAL-FOREST-CERTIFICATE.md) · [技术进展与实现接口](research-notes/STATUS.md)

公开基准见 [Duan–Lyu–Wu–Xie](https://arxiv.org/abs/1808.10658)。
