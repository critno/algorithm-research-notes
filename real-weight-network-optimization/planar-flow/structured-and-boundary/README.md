# 平面结构流、边界距离与动态割

以下按数学接口整理，编号保留原有证明间的交叉引用。

## 静态实费用流

[16 共面与星形实流](16-PLANAR-STAR-COFACIAL-FLOW.md) · [17 词典序 curl](17-PLANAR-LEX-FLOW-CURL-FILTER.md) · [18 安全分层](18-PLANAR-REAL-CURL-SAFE-LAYERING.md) · [20 原平面 MCF](20-PLANAR-REAL-MCF-SUBQUADRATIC.md) · [21 统一历史证明](21-PLANAR-REAL-MCF-UNIFIED.md) · [22 增量 DDG 接口](22-PLANAR-INCREMENTAL-DDG-INTERFACE.md) · [23 分隔反例](23-PLANAR-SEPARATOR-CONQUER-OBSTRUCTION.md) · [24 稀疏旋度](24-PLANAR-STATIC-DDG-SPARSE-CURL.md)。

## 边界距离、可达性与共面流

- [25 DDG 黑盒障碍](25-DECREMENTAL-DDG-BLACKBOX-OBSTRUCTIONS.md)、[26 共面距离敏感性](26-COFACIAL-TERMINAL-SENSITIVITY.md)、[27 增量顶点 toll](27-INCREMENTAL-PLANAR-VERTEX-TOLLS.md)、[28 离线开关](28-OFFLINE-PLANAR-VERTEX-TOGGLES.md)。
- [29 在线共面可达性](29-COFACIAL-ONLINE-REACHABILITY.md)、[30 VC 维说明](30-COFACIAL-REACHABILITY-VC.md)：29 近线性预处理和 \(O(\log^2 N)\) 事件，30 是结构推广，不替换 29。
- [31 在线共面最大流](31-COFACIAL-DYNAMIC-MAXFLOW.md)、[32 离线共面最大流](32-COFACIAL-OFFLINE-MAXFLOW.md)、[33 离线 Monge 应用](33-MONGE-OFFLINE-TWO-OFFSETS.md)、[34 少面](34-FEW-FACE-DYNAMIC-FLOW.md)、[35 跨面阈值](35-CROSS-FACE-THRESHOLD-FLOW.md)。
- [36 连通指定边界面](36-CONNECTED-FACE-EXACT-MAXFLOW.md)：\(\widetilde O(g^4N)\) 预处理，\(\widetilde O(g^3)\) 更新，\(\widetilde O(g^5)\) 查询；[37 小边界参数非连通面](37-DISCONNECTED-FACE-SMALL-BOUNDARY-EXACT.md)。
- [38 任意指定面无向精确流](38-PARITY-COVER-UNDIRECTED-EXACT.md)：\(\widetilde O(g^4N)\) 预处理，\(\widetilde O(g^3)\) 事件；一般有向只给两个方向的最小值，Eulerian 例外。
- [39 周期 Monge 结构](39-MONGE-PERIODIC-TWO-OFFSETS.md)、[40 两面一般有向](40-TWO-DISCONNECTED-FACES-DIRECTED-EXACT.md)、[41 固定 anchor winding](41-FIXED-ANCHOR-WINDING-ORACLE.md)、[42 分隔 tradeoff](42-TWO-FACE-SEPARATOR-DYNAMIC-EXACT.md)、[43 更新优化](43-TWO-FACE-POLYLOG-UPDATE.md)、**[44 周期核与 polylog 事件](44-PERIODIC-CORE-TWO-FACE-POLYLOG-EVENTS.md)** 最新：\(\widetilde O(N^{5/3})\) 预处理/空间，事件 polylog；43 仍有 \(\widetilde O(N^{3/2})\) 预处理、polylog 更新、\(\widetilde O(\sqrt N)\) 查询的独立 tradeoff。
- [45 凸化 winding split](45-CONVEXIFIED-WINDING-SPLIT.md)、[46 同边界 three-tilt oracle](46-SAME-BOUNDARY-THREE-TILT-ORACLE.md)：结构附录。

所有动态定理均固定平面宿主，更新区域受声明的指定面限制；不宣称任意内部点边更新。

## 无上容量实费用运输

- [48 两面纯源汇](48-PURE-CROSS-TWO-FACE-TRANSPORT.md)，\(O(N\log^4 N)\)，精确输出完整流。
- [49 一个例外需求](49-ONE-EXCEPTIONAL-DEMAND.md)，被[50 同面连续需求块](50-CONTIGUOUS-LOCAL-DEMAND-BLOCK.md)推广，\(O(N\log^5 N)\)。
- [51 三面一供两需](51-THREE-FACE-PURE-TRANSPORT.md)，\(O(N\log^8 N)\)。

它们保持原始真实余额、费用、任意尺度，而非整数 flow 或仅输出值。一般混合符号多面和带容量版本仍未覆盖。
