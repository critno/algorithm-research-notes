# 图论算法

本目录主要研究两类问题。第一类是动态图：边不断插入、删除，希望每次修改后不必从头计算，就能维护全局最小割、极大匹配等答案。第二类是有向图上的经典问题，如最宽路、树形图和故障下的可达性。每条结果都注明了模型和限制。

## 专题

- **[离线动态三边连通分量及二边割统计](offline-3edge-connectivity-aggregates/README.md)**：一般无向图，给定整条修改序列，确定性总时间 \(O((n+m_0+q)\log(q+1))\)、线性空间，统计三边连通分量、桥与极小二边割。
- **[动态菱形及全部四顶点诱导子图计数](dynamic-four-vertex-induced-counting/README.md)**：确定性最坏 \( \widetilde O(m^{2/3})\) 更新非诱导菱形，\(\widetilde O(m^{0.940})\) 同时维护全部 11 类四顶点诱导子图，均为常数时间全图查询。

- **[全动态全局最小割](dynamic-global-mincut/README.md)**：更新为确定性最坏 \(n^{2/3+o(1)}\)，割值查询为常数时间；另有随图密度变化的界。
- **[全动态极大匹配](dynamic-maximal-matching/README.md)**：隐式维护为确定性根号级最坏时间，显式维护为 \(\widetilde O(n^{3/4})\)。两者都有随图密度变化的改进。
- **[有向树形图 Gray Code](directed-arborescence/README.md)**：把有向图的全部根树形图排成一个序列，相邻两棵只有一条父边不同。线性总输出时间的方案目前单独列出，尚未作为已确立的结果。Lean 形式化覆盖的范围见专题说明。
- **[单源最宽路径 SSBP](directed-ssbp/README.md)**：从一个源点出发，求到各点的路径，使路径上的最小边权尽量大。边权为任意实数，只允许比较。随机期望算法和确定性偏置方案见完整论文和带权序列证明；两者都与完整的工程实现分开说明。
- **[固定点对故障 oracle](fixed-pair-fault-oracles/README.md)**：对一对固定的点，询问若干条边失效后它们是否仍然可达。故障数 k 固定时，预处理为线性时间，空间为线性，查询为常数时间。最小割方向的扩展还要求原图的单位容量最小割值固定。
- **[最小费用有向树形图](minimum-cost-arborescence/README.md)**：包括任意实数权下的结构化算法、word-RAM 上受限整数权的界，以及根敏感性；新增了局部动态算法。
- **[广义最短推导](generalized-shortest-derivations/README.md)**：在严格因果的 AND–OR 超图上，给出确定性次排序时间算法。弱因果情形需要额外的近似条件或有理表达式条件。
- **[稀疏图树宽与路径宽](extremal-width/README.md)**：研究稀疏图的树宽与路径宽关于边数的渐近系数。每边树宽下界为 \(23/250=0.092\)，路径宽下界为 \(0.100055\)，两者的共同上界为 \(0.125893425504\)（均为渐近系数）。极值常数尚未确定。
- **[动态区间图与一维集合覆盖](dynamic-interval-graphs/README.md)**：可以任意插入、删除闭区间，包括互相包含和重复的区间。更新为确定性摊还 \(O(\log^6 n)\)，距离查询为最坏 \(O(\log^3 n)\)。动态最小支配集和精确一维集合覆盖也能用多对数时间维护，最优值查询是常数时间。
- **[全动态精确四元环计数](dynamic-four-cycle-counting/README.md)**：一般无向简单图任意边插删，确定性最坏 \(\widetilde O((m+1)^{0.589})\) 更新，维护整个图的四元环总数。 此界依赖 [Uznański 2026 预印本](https://arxiv.org/html/2610.10494v2) 的矩形乘法界；原 \(0.603\) 版本只用 2025 年上界。
- **[动态四元团精确计数](dynamic-four-clique-counting/README.md)**：一般无向图，插入或删除一条边后，维护四个顶点两两相连的四元团总数。确定性最坏更新 \(\widetilde O(m^{0.940})\)，查询 \(O(1)\)。此前组合算法的线性条件下界不限制这里使用的快速矩阵乘法。指数仅使用 SODA 2025 的矩形乘法界。
- **[动态公共邻居与局部子图计数](dynamic-local-subgraph-counting/README.md)**：带动态点权的公共邻居和，确定性最坏更新、查询 \(\widetilde O(m^{0.570})\)；指定顶点的三角形数，两者均为 \(\widetilde O(m^{0.603})\)；全图非诱导 paw、三边简单路径计数，分别为 \(\widetilde O(m^{0.603})\)、\(\widetilde O(\sqrt m)\) 最坏更新和常数查询。
- **[动态桥与双边连通分量统计](dynamic-bridge-aggregates/README.md)**：已有的动态图双边连通算法上增加精确聚合；维护桥数、分量最大大小、点对数及桥距离总和，随机多对数最坏更新或确定性 \(n^{o(1)}\)，全局查询 \(O(1)\)。
- **[线性空间精确四元环计数](all-edge-four-cycle-counting/README.md)**：在无向简单图上，确定性 \(O(n+m^{579/400+\varepsilon})\) 时间，\(O(n+m)\) 字空间。输出四元环总数，以及每条边所在的四元环数。

## 交叉主题

- [Monge 矩阵与隐式图算法](../combinatorial-optimization/monge-matrices/README.md)：对齐 Monge、anti-Monge、树路径核、动态树形图及稀疏核转移的共用证明，集中放在矩阵目录下，不在图论目录重复。
- [多资源优化](../multi-resource-optimization/README.md) 与 [MinNorm Path 历史入口](../minnorm-path/README.md)：原有目录与链接保持不变。
- [最小平均环](../minimum-mean-cycle/README.md)：原专题保留；Monge 特例放在矩阵目录。
