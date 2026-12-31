# 更快的实数权最小代价树形图

[公开论文（Hexagon v1）](https://hexagonmath.org/2612.11904v1) · [论文源码](hexagon-v1/main.tex)

## 摘要

研究任意实数弧代价的有向图上精确最小代价生成树形图。算法将问题归约到零权覆盖终端的隐式度量上，在同一持久的真实反向图中实现度量球收缩，并用惰性左偏堆维护候选代价。使用局部打包前缀搜索引擎时，确定性运行时间为 O(n + m sqrt(log n) (log log n)^(1/4))；较简单版本为 O(n + m sqrt(log n log log n))。计算模型允许精确实数加减、比较及组合元数据上的普通字操作。

## 引言与重要性

经典最小代价树形图已有 O(m+n log n) 算法，适用于实数权。近期有向最短路结果突破了排序障碍；Hajiaghayi 和 Mittal（[Hexagon 2612.03177v1](https://hexagonmath.org/2612.03177v1)）为整数权开发了球收缩框架。本稿利用零覆盖度量闭包、已永久确定的真实顶点在不等对偶平移下的稳定性及惰性二叉堆访问，将其推广到实数权，并使用 [Duan 等](https://doi.org/10.4230/LIPIcs.ICALP.2026.81) 和 [Hu、Song](https://arxiv.org/abs/2611.36521v1) 的局部前缀技术。

- [论文 PDF](paper/main.pdf)
- [LaTeX 源码](paper/main.tex)
- [度量球、共享图和堆计费的证明](METRIC-BALL-LEFTIST-PROOF.md)
- [局部打包前缀引擎](PACKED-PREFIX-APPENDIX.md)

这里研究的是最小代价优化问题；另一个 directed-arborescence 目录研究树形图 Gray Code 枚举，不是优化。本稿给出实数权时间界，更强的指数依赖局部打包引擎，其完整整合仍是研究证明；不主张一般 word-RAM 线性算法。

## 进一步结果与证明（2026 年 12 月 26 日）

- [原始实数权球收缩证明](REAL-ARBORESCENCE-PROOF.md)：较简单的确定性界、显式原始—对偶证书和原始前缀计费。
- [密度敏感推广](DENSITY-IMPROVEMENT.md)：针对密度依赖的前缀代价的独立候选证明。
- [与单源最短路的精确关系](ARBORESCENCE-SSSP-EQUIVALENCE.md)：经过对数轮调用归约到完整非负 SSSP，并用所有根的树形图代价向量作反向归约。这并不是一次普通固定根树形图调用与 SSSP 的等时等价。
- [边敏感性与交换环](ARBORESCENCE-EDGE-SENSITIVITY-EXCHANGE.md)：把最优树的单边稳定性精确归约为稀疏非负交换图中的最短环，并利用维护的分割证书进行单边修改。
- [有界整数残量代价](BOUNDED-INTEGER-LINEAR.md)：独立的受限结果，而非一般整数树形图线性时间算法。

建议先读 [论文](paper/main.pdf) 和上方两篇主证明。扩展保留各自精确的模型假设与证明状态；突破排序因子不等同于证明任意字长整数上的线性界。

## 补充证明与整数权推进（2026-12-26）

- [确定性线性的小残量整数权](WORD-RAM-SMALL-WEIGHT-LINEAR.md)：固定多对数或字长固定次幂的归一化残量，含线性并查集与打包稀疏组的证明。后续各节另讨论受限任意字长及未闭合的探索。
- [任意字长的大权弧尾参数](ASTRA63-ARBITRARY-WORD-LINEAR-20261226.md)：按大权弧尾数量及实际搜索轨迹收费，部分输入线性；不主张任意字长无条件线性。
- [零覆盖终端度量闭包](ZERO-COVER-ADAPTIVE.md) 与 [线性可检验最优性证书](METRIC-TREE-CERTIFICATE.md)：提供主算法的结构与对偶证书补充。
- [层状链故障敏感性](LAMINAR-CHAIN-ARBORESCENCE-SENSITIVITY.md)、[所有根的代价](ALL-ROOT-COSTS.md) 和 [候选树证书](CANDIDATE-TREE-CERTIFICATION.md)：各自附完整结构定义及证明。

## 动态重优化与结构化输入（新增）

- [局部动态树形图与权值分拆](LOCAL-DYNAMIC-ARBORESCENCE-WEIGHT-SPLIT.md)：维护同一根的最优树及 graphic/partition matroid 权值分拆，单弧改权、插入、删除（动态序列保持可行）；局部逆向 Dijkstra 前缀 p 控制更新，top-tree 版最坏 O((p+1) log(2(m+n)))、线性空间、常数费用查询，p 在坏情况下可达 Θ(m+n)。另有同一入边行的批改、一般分区块、单单位 quota transfer，以及基于快速 SSSP 的独立全图次排序更新界；不把局部界写成无条件 polylog 更新时间。局部/全图混合需要原稿注明的线性 top-tree 初始化前提。
- [对齐 Monge 和树度量的动态/静态树形图](../../combinatorial-optimization/monge-matrices/graph-applications/README.md)：这些需结构化隐式权值输入，统一放在 Monge 目录。
