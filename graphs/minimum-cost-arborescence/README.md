# 更快的实数权最小代价树形图

[详细中文导读：例子、关键想法与复杂度](GUIDE-cn.md)

[公开论文（Hexagon v1）](https://hexagonmath.org/2612.11904v1) · [论文源码](hexagon-v1/main.tex)

## 问题

给定一个有向图（\(n\) 个点、\(m\) 条弧）和一个根 \(r\)，弧的代价是任意实数。

以 \(r\) 为根的生成树形图满足两个条件：

- 除根以外，每个点恰好选一条进入它的弧；
- 从根出发，沿选中的弧能到达每个点。

目标是精确求出总代价最小的生成树形图。

例如，根为 \(r\)，另有两点 \(a,b\)，弧及代价为：\(r\to a\) 5，\(r\to b\) 1，\(b\to a\) 2，\(a\to b\) 3。可行的树形图有三棵：

- \(\{r\to a,\ r\to b\}\)，代价 6；
- \(\{r\to b,\ b\to a\}\)，代价 3；
- \(\{r\to a,\ a\to b\}\)，代价 8。

所以最优代价是 3。注意，单看 \(a\) 最便宜的入弧是 \(b\to a\)，单看 \(b\) 最便宜的入弧是 \(r\to b\)，两者恰好组成最优解。但一般情况下，各点各选最便宜的入弧可能形成环，这正是问题的难点。

这里研究的是最小代价优化问题。另一个 directed-arborescence 目录研究的是树形图的 Gray Code 枚举，不是优化。

## 为什么有趣

经典的最小代价树形图已有 O(m+n log n) 算法，适用于实数权。其中 n log n 一项与排序同阶。

近期的有向最短路结果突破了排序障碍。Hajiaghayi 和 Mittal（[Hexagon 2612.03177v1](https://hexagonmath.org/2612.03177v1)）为整数权开发了球收缩框架。自然的问题是：实数权的树形图能否也突破排序障碍？

## 主要结果

计算模型允许精确的实数加减与比较，以及在组合元数据上的普通字操作。本稿给出两个确定性算法：

- 使用局部打包前缀搜索引擎：O(n + m sqrt(log n) (log log n)^(1/4))；
- 较简单的版本：O(n + m sqrt(log n log log n))。

当 m 与 n 同阶时，这两个界都小于 n log n。

**现状。** 较强的指数依赖局部打包引擎，这一引擎的完整整合仍是研究证明。本稿不主张一般 word-RAM 上的线性算法。

## 关键想法

算法分三步：

1. 把问题归约到零权覆盖终端的隐式度量上；
2. 在同一个持久的真实反向图中实现度量球收缩；
3. 用惰性左偏堆维护待选弧的代价。

要把整数权的球收缩推广到实数权，本稿依靠以下几点：

- 零覆盖度量闭包；
- 已永久确定的真实顶点，在不等的对偶平移下保持稳定；
- 惰性二叉堆访问；
- [Duan 等](https://doi.org/10.4230/LIPIcs.ICALP.2026.81) 和 [Hu、Song](https://arxiv.org/abs/2611.36521v1) 的局部前缀技术。

## 论文与主证明

- [论文 PDF](paper/main.pdf)
- [LaTeX 源码](paper/main.tex)
- [度量球、共享图和堆计费的证明](METRIC-BALL-LEFTIST-PROOF.md)
- [局部打包前缀引擎](PACKED-PREFIX-APPENDIX.md)

建议先读 [论文](paper/main.pdf) 和上面两篇主证明。

## 进一步结果与证明（2026 年 12 月 26 日）

- [原始实数权球收缩证明](REAL-ARBORESCENCE-PROOF.md)：较简单的确定性界、显式的原始—对偶证书和原始前缀计费。
- [密度敏感推广](DENSITY-IMPROVEMENT.md)：针对依赖密度的前缀代价，是一份独立的证明稿，尚待核查。
- [与单源最短路的精确关系](ARBORESCENCE-SSSP-EQUIVALENCE.md)：
  - 正向：经过对数轮调用，归约到完整的非负 SSSP；
  - 反向：用所有根的树形图代价向量归约回来。

  这并不是一次普通固定根树形图调用与 SSSP 的等时等价。
- [边敏感性与交换环](ARBORESCENCE-EDGE-SENSITIVITY-EXCHANGE.md)：把最优树的单边稳定性精确归约为稀疏非负交换图中的最短环，并利用维护的分割证书处理单边修改。
- [有界整数残量代价](BOUNDED-INTEGER-LINEAR.md)：一个独立的受限结果，不是一般整数树形图的线性时间算法。

这些扩展各自保留精确的模型假设与证明状态。突破排序因子，不等于证明了任意字长整数上的线性界。

## 补充证明与整数权推进（2026-12-26）

- [确定性线性的小残量整数权](WORD-RAM-SMALL-WEIGHT-LINEAR.md)：适用于归一化残量为固定多对数或字长的固定次幂的情形，含线性并查集与打包稀疏组的证明。后续各节另外讨论受限的任意字长情形，以及尚未完成的探索。
- [任意字长的大权弧尾参数](ASTRA63-ARBITRARY-WORD-LINEAR-20261226.md)：按大权弧尾的数量及实际搜索轨迹收费，对部分输入是线性的。不主张任意字长下无条件线性。
- [零覆盖终端度量闭包](ZERO-COVER-ADAPTIVE.md) 与 [线性可检验最优性证书](METRIC-TREE-CERTIFICATE.md)：补充主算法的结构与对偶证书。
- [层状链故障敏感性](LAMINAR-CHAIN-ARBORESCENCE-SENSITIVITY.md)、[所有根的代价](ALL-ROOT-COSTS.md) 和 [给定树的最优性证书](CANDIDATE-TREE-CERTIFICATION.md)：各自附完整的结构定义及证明。

## 动态重优化与结构化输入（新增）

### [局部动态树形图与权值分拆](LOCAL-DYNAMIC-ARBORESCENCE-WEIGHT-SPLIT.md)

维护同一根的最优树，以及 graphic/partition matroid 权值分拆。

- **支持的修改**：单弧改权、插入、删除（动态序列需保持可行）。
- **局部界**：更新由局部逆向 Dijkstra 前缀 p 控制。top-tree 版本的最坏更新时间为 O((p+1) log(2(m+n)))，线性空间，查询费用为常数。
- **注意**：在坏情况下 p 可达 Θ(m+n)，所以不能把局部界写成无条件的 polylog 更新时间。
- **其他内容**：同一入边行的批量修改、一般分区块、单单位 quota transfer，以及一个基于快速 SSSP 的独立全图次排序更新界。
- **前提**：局部与全图混合使用时，需要原稿注明的线性 top-tree 初始化前提。

### 结构化隐式权值

[对齐 Monge 和树度量的动态/静态树形图](../../combinatorial-optimization/monge-matrices/graph-applications/README.md)：这些结果需要结构化的隐式权值输入，统一放在 Monge 目录。
