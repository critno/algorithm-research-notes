# 对齐 Monge、树路径核及其图算法

这里集中保留较广的 Monge 图算法系列，不误把紧迫的结构化结果当作一般任意图结果。输入通常为已给定的索引顺序、常数时间权值 oracle 或显式稀疏核；参数和负权前提以各证明为准。

## 最短路、环及核模拟

- [对齐 Monge 单调区间负权 SSSP](LINEAR-ALIGNED-MONGE-NEGATIVE-SSSP.md)、[anti-Monge 完全图](LINEAR-ANTI-MONGE-NEGATIVE-SSSP.md)、[单调区间基础结构](MONOTONE-INTERVAL-MONGE-EXTENSION.md)、[兼容分块顺序](BLOCK-COMPATIBLE-MONGE-SSSP.md)。
- [最小平均环期望线性](LINEAR-EXPECTED-MONGE-MINMEAN.md)、[anti-Monge 完全图确定线性](DETERMINISTIC-ANTI-MONGE-MINMEAN-DYNAMIC.md)、[基础确定性版本](ALIGNED-MONGE-MEAN-SSSP.md)。
- [全局分块距离与有向 gate](BLOCK-GLOBAL-DISTANCES-AND-DIRECTED-GATES.md)、[稀疏核输出敏感分块距离](CORE-SPARSE-BLOCK-DISTANCES.md)、[独立 Monge 排列的稀疏图等价](INDEPENDENT-MONGE-ORDERS-SPARSE-EQUIVALENCE.md)。
- [有向树路径核](DYNAMIC-TREE-PATH-KERNEL-SHORTEST-PATHS.md)、[树路径核最小 ratio/mean](TREE-PATH-KERNEL-MIN-RATIO-CYCLE.md)、[线形路径核动态 ratio](DYNAMIC-LINE-PATH-KERNEL-MIN-RATIO.md)、[圆 split 核最小 ratio](CIRCULAR-SPLIT-KERNEL-MIN-RATIO-CYCLE.md)、[ratio 环及三违例障碍](MONGE-RATIO-CYCLES-AND-THREE-VIOLATIONS.md)。

## 树形图、Steiner 与组合优化

- [Monge 完全图实时权线性树形图](LINEAR-ALIGNED-MONGE-ARBORESCENCE.md)、[anti-Monge 版](LINEAR-ANTI-MONGE-ARBORESCENCE.md)、[所有根费用](LINEAR-ALL-ROOT-MONGE-ARBORESCENCE.md)、[线性原始对偶证书](LINEAR-MONGE-ARBO-DUAL-CERTIFICATE.md)、[少异常顶点](ROBUST-MONGE-EXCEPTIONAL-ARBORESCENCE.md)。
- [精确 k 根 branching forest](EXACT-K-MONGE-BRANCHING-FOREST.md)：值 O(n log²n)，近线性见证有整数卷积接口要求，否则保留较慢见证。
- [线度量动态完整树形图](DYNAMIC-LINE-METRIC-ARBORESCENCE-COST.md)、[树度量动态完整树形图](DYNAMIC-TREE-METRIC-ARBORESCENCE-AGGREGATE.md)：固定全选点集，维护费用而非逐条物理父边，根可变；分别 O(log²n) 更新与 O(√n log³n) 更新的保证，模型详见原稿。
- [树度量有向 Steiner - O(n log n) 批量](LINEARITHMIC-TREE-METRIC-STEINER-BATCHING.md)、[原 UFL 归约](NEARLINEAR-TREE-METRIC-DIRECTED-STEINER-UFL.md)、[cut balance 证明](TREE-METRIC-DIRECTED-STEINER-CUT-BALANCE.md)。
- [Kalmanson MST/SSSP](KALMANSON-MST-AND-SHORTEST-PATHS.md)、[Kalmanson Steiner 非交叉](KALMANSON-DIRECTED-STEINER-NONCROSSING.md)、[Monge Steiner 屏障](MONGE-DIRECTED-STEINER-TERMINAL-BARRIERS.md)、[少 additive types](MONGE-DIRECTED-STEINER-FEW-ADDITIVE-TYPES.md)、[零 hull 结构与障碍](MONGE-STEINER-ZERO-HULL-BARRIERS.md)。
- [Monge 二部 MST 敏感性](MONGE-BIPARTITE-MST-SENSITIVITY.md)、[可选单位点容量循环 pack](MONGE-OPTIONAL-CYCLE-PACKING.md)、[对称 Monge 基数割与 DKS](MONGE-CARDINALITY-CUTS-DKS.md)。

## 路径预算与非 Monge 稀疏核推广

- [一般符号稀疏混合差分路径模拟](SPARSE-CORE-EMULATORS-AND-MULTIRESOURCE.md)。
- [非负多资源路径保持](DENSE-MULTIRESOURCE-PATH-SPARSE-CORE-TRANSFER.md)、[固定目标 budget 价格](MONGE-PRICE-FIXED-TARGET-BUDGETS.md)：依赖原多预算 theorem A 的相应模型与保证。不是新的通用精确费用流或树形图/容量共享模拟。

