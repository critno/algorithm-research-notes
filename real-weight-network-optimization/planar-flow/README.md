# 平面实数流与边界结构

## 摘要

研究给定平面嵌入、有向多重图的任意实费用、容量及余额的精确最小费用流，以及固定面边界上动态最大流和可达性。主流算法恢复原始物理弧流，不只是值；动态最大流专题则明确只维护值。

## 主要结论

| 模型 | 时间 | 证明 |
|---|---|---|
| **一般平面实权 MCF** | **\(N^{11/7+o(1)}\)**，确定性强多项式；完整数学稿不假定未证的任意实费用/容量 MCF 后端 | [最新主文及技术附录](general-11-7/README.md)，[主证明](general-11-7/03-main.md)。使用公开平面/整数算法定理，研究稿尚未独立审定，无一般实数 (3/2) 已证主张。 |
| 简化及历史算法 | (8/5) 简化退路、(7/4) 全整数后端退路；以前版本 (9/5)、(17/9) 等 | [11/7稿的退路](general-11-7/README.md) · [9/5历史证明](history/real-mcf-9-5/README.md) · [17/9历史证明](structured-and-boundary/21-PLANAR-REAL-MCF-UNIFIED.md) |
| 无上容量实成本、边界运输 | 两面纯源/汇 \(O(N\log^4 N)\)；同面连续局部需求块 \(O(N\log^5 N)\)；三面一供两需 \(O(N\log^8 N)\) | [两面](structured-and-boundary/48-PURE-CROSS-TWO-FACE-TRANSPORT.md) · [连续块](structured-and-boundary/50-CONTIGUOUS-LOCAL-DEMAND-BLOCK.md) · [三面](structured-and-boundary/51-THREE-FACE-PURE-TRANSPORT.md)。未处理任意交错的混合需求。 |
| 稀疏面费用旋度 | \(\widetilde O(N+\sqrt N k^{3/2})\) 精确实 MCF | [稀疏 curl](structured-and-boundary/24-PLANAR-STATIC-DDG-SPARSE-CURL.md) |
| 动态指定面边界 | 两个任意指定面一般有向精确流值，\(\widetilde O(N^{5/3})\) 预处理/空间，事件 polylog；另有 \(\widetilde O(N^{3/2})\) 预处理、polylog 更新、\(\widetilde O(\sqrt N)\) 查询 | [最新 polylog 事件定理](structured-and-boundary/44-PERIODIC-CORE-TWO-FACE-POLYLOG-EVENTS.md) · [较小预处理版本](structured-and-boundary/43-TWO-FACE-POLYLOG-UPDATE.md) |
| 任意指定多面 | g面无向在线精确最大流，\(\widetilde O(g^4N)\) 预处理、\(\widetilde O(g^3)\) 事件；一般有向只对连通边界族或规定的其它参数有对应精确界 | [任意面无向](structured-and-boundary/38-PARITY-COVER-UNDIRECTED-EXACT.md) · [连通面有向](structured-and-boundary/36-CONNECTED-FACE-EXACT-MAXFLOW.md) |
| 共面可达性及平面距离结构 | 共面顶点开关/查询 \(O(\log^2 N)\)，近线性预处理等；指定边界及边权编辑假设见每篇证明 | [结构及边界应用索引](structured-and-boundary/README.md) |

通用在线双侧偏移 Monge 数据结构见[组合优化 / Monge 矩阵](../../combinatorial-optimization/monge-matrices/)。本目录只收其平面应用、[在线共面应用说明](online-monge/cofacial-online.md)及对应完整平面流证明。

## 重要性

平面结构允许在小规模骨架和边界距离上执行费用优化，同时必须保证真实残量修改、缩点和最优流恢复的正确性。研究稿中同时保留已证明退路与有关 DDG、Monge 和跨面绕数表示的反例；没有将表示方式的障碍当成一般平面流算法下界。
