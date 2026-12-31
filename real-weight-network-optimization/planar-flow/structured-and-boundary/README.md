# 平面结构流、边界距离与动态割

## 本页内容

本页收录平面图上一系列结构受限的流、距离与可达性问题，图都带有固定的平面嵌入。

多数结果要求源、汇或询问点落在指定的少数几个面的边界上；“共面”指这些点都在同一个面上。边界点之间的距离有可利用的结构，所以能做到比一般图快得多。

以下按数学接口整理，编号保留原有证明之间的交叉引用。

## 静态实费用流

- [16 共面与星形实流](16-PLANAR-STAR-COFACIAL-FLOW.md)
- [17 词典序 curl](17-PLANAR-LEX-FLOW-CURL-FILTER.md)
- [18 安全分层](18-PLANAR-REAL-CURL-SAFE-LAYERING.md)
- [20 原平面 MCF](20-PLANAR-REAL-MCF-SUBQUADRATIC.md)
- [21 统一历史证明](21-PLANAR-REAL-MCF-UNIFIED.md)
- [22 增量 DDG 接口](22-PLANAR-INCREMENTAL-DDG-INTERFACE.md)
- [23 分隔反例](23-PLANAR-SEPARATOR-CONQUER-OBSTRUCTION.md)
- [24 稀疏旋度](24-PLANAR-STATIC-DDG-SPARSE-CURL.md)

## 边界距离、可达性与共面流

### 障碍、距离敏感性与顶点开关

- [25 DDG 黑盒障碍](25-DECREMENTAL-DDG-BLACKBOX-OBSTRUCTIONS.md)
- [26 共面距离敏感性](26-COFACIAL-TERMINAL-SENSITIVITY.md)
- [27 增量顶点 toll](27-INCREMENTAL-PLANAR-VERTEX-TOLLS.md)
- [28 离线开关](28-OFFLINE-PLANAR-VERTEX-TOGGLES.md)

### 共面可达性

- [29 在线共面可达性](29-COFACIAL-ONLINE-REACHABILITY.md)：近线性预处理，每个事件 \(O(\log^2 N)\)。
- [30 VC 维说明](30-COFACIAL-REACHABILITY-VC.md)：结构上的推广，不替换 29。

### 共面与少面最大流

- [31 在线共面最大流](31-COFACIAL-DYNAMIC-MAXFLOW.md)
- [32 离线共面最大流](32-COFACIAL-OFFLINE-MAXFLOW.md)
- [33 离线 Monge 应用](33-MONGE-OFFLINE-TWO-OFFSETS.md)
- [34 少面](34-FEW-FACE-DYNAMIC-FLOW.md)
- [35 跨面阈值](35-CROSS-FACE-THRESHOLD-FLOW.md)

### 多个指定面

- [36 连通指定边界面](36-CONNECTED-FACE-EXACT-MAXFLOW.md)：\(\widetilde O(g^4N)\) 预处理，\(\widetilde O(g^3)\) 更新，\(\widetilde O(g^5)\) 查询。
- [37 小边界参数非连通面](37-DISCONNECTED-FACE-SMALL-BOUNDARY-EXACT.md)
- [38 任意指定面无向精确流](38-PARITY-COVER-UNDIRECTED-EXACT.md)：\(\widetilde O(g^4N)\) 预处理，每个事件 \(\widetilde O(g^3)\)。对一般有向图，它只给出两个方向的最小值；Eulerian 图例外。

### 两个面上的一般有向精确流

- [39 周期 Monge 结构](39-MONGE-PERIODIC-TWO-OFFSETS.md)
- [40 两面一般有向](40-TWO-DISCONNECTED-FACES-DIRECTED-EXACT.md)
- [41 固定 anchor winding](41-FIXED-ANCHOR-WINDING-ORACLE.md)
- [42 分隔 tradeoff](42-TWO-FACE-SEPARATOR-DYNAMIC-EXACT.md)
- [43 更新优化](43-TWO-FACE-POLYLOG-UPDATE.md)：\(\widetilde O(N^{3/2})\) 预处理，polylog 更新，\(\widetilde O(\sqrt N)\) 查询。这是一种独立的权衡，至今仍然有效。
- **[44 周期核与 polylog 事件](44-PERIODIC-CORE-TWO-FACE-POLYLOG-EVENTS.md)**（最新）：\(\widetilde O(N^{5/3})\) 预处理与空间，每个事件 polylog。

### 结构附录

- [45 凸化 winding split](45-CONVEXIFIED-WINDING-SPLIT.md)
- [46 同边界 three-tilt oracle](46-SAME-BOUNDARY-THREE-TILT-ORACLE.md)

### 动态结果的适用范围

所有动态定理都固定平面宿主图，更新区域限于声明的指定面。这里不宣称支持对任意内部点或边的更新。

## 无上容量实费用运输

弧没有容量上界，费用为实数，供需点位于指定面的边界上：

- [48 两面纯源汇](48-PURE-CROSS-TWO-FACE-TRANSPORT.md)：\(O(N\log^4 N)\)，精确输出完整的流。
- [49 一个例外需求](49-ONE-EXCEPTIONAL-DEMAND.md)：已被 [50 同面连续需求块](50-CONTIGUOUS-LOCAL-DEMAND-BLOCK.md) 推广，后者为 \(O(N\log^5 N)\)。
- [51 三面一供两需](51-THREE-FACE-PURE-TRANSPORT.md)：\(O(N\log^8 N)\)。

这些结果保持原始的真实余额与费用，允许任意尺度；它们不是整数流，也不是只输出最优值。

一般的混合符号多面情形，以及带容量的版本，仍未覆盖。
