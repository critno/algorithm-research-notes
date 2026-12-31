# 平面实数流与边界结构

## 问题

本目录研究给定平面嵌入的有向多重图上的两类问题。平面嵌入是指图画在平面上没有交叉，面的结构已知。

- **精确最小费用流（MCF）**：每条弧有任意实数费用和容量，每个点有任意实数余额（净流出）。要求满足全部约束、总费用最小的流。这里的算法恢复每条原始物理弧上的流量，不只给出最优值。
- **固定面边界上的动态问题**：源汇点或询问点限定在指定面的边界上，在图变化时维护最大流或可达性。动态最大流部分只维护流值。

## 为什么有趣

平面结构允许把费用优化放到小规模的骨架和边界距离上进行。但这样做时，必须保证真实残量的修改、缩点和最优流的恢复都正确。

研究稿同时保留了两类材料：

- 已证明的退路算法；
- 关于 DDG、Monge 和跨面绕数表示的反例。

这些反例只说明某些表示方式有障碍，没有被当成一般平面流算法的下界。

## 主要结论

### 一般平面实权 MCF

**\(N^{11/7+o(1)}\)**，确定性强多项式。

- 完整的数学稿不把任何未经证明的任意实费用/容量 MCF 算法当作前提，只使用公开的平面/整数算法定理。
- 研究稿尚未经独立审定。
- 不主张一般实数情形下已证明的 \(3/2\) 界。

证明：[最新主文及技术附录](general-11-7/README.md)，[主证明](general-11-7/03-main.md)。

### 简化版本与历史版本

- 简化退路：\(8/5\)；
- 改用全整数求解器的退路：\(7/4\)；
- 以前的版本：\(9/5\)、\(17/9\) 等。

见 [11/7稿的退路](general-11-7/README.md) · [9/5历史证明](history/real-mcf-9-5/README.md) · [17/9历史证明](structured-and-boundary/21-PLANAR-REAL-MCF-UNIFIED.md)。

### 无上容量实成本：边界运输

弧没有容量上界，费用为实数，供需点位于面的边界上：

- 两个面，一面纯源、一面纯汇：\(O(N\log^4 N)\)。[两面](structured-and-boundary/48-PURE-CROSS-TWO-FACE-TRANSPORT.md)
- 同一面上的连续局部需求块：\(O(N\log^5 N)\)。[连续块](structured-and-boundary/50-CONTIGUOUS-LOCAL-DEMAND-BLOCK.md)
- 三个面，一面供给、两面需求：\(O(N\log^8 N)\)。[三面](structured-and-boundary/51-THREE-FACE-PURE-TRANSPORT.md)

任意交错的混合需求尚未处理。

### 稀疏面费用旋度

精确实 MCF，用时 \(\widetilde O(N+\sqrt N k^{3/2})\)，参数 \(k\) 的含义见原文。[稀疏 curl](structured-and-boundary/24-PLANAR-STATIC-DDG-SPARSE-CURL.md)

### 动态：两个指定面

对两个任意指定的面，在一般有向图中维护精确流值，有两种权衡：

- \(\widetilde O(N^{5/3})\) 预处理与空间，每个事件 polylog。[最新 polylog 事件定理](structured-and-boundary/44-PERIODIC-CORE-TWO-FACE-POLYLOG-EVENTS.md)
- \(\widetilde O(N^{3/2})\) 预处理，polylog 更新，\(\widetilde O(\sqrt N)\) 查询。[较小预处理版本](structured-and-boundary/43-TWO-FACE-POLYLOG-UPDATE.md)

### 动态：任意指定多面

- **无向图**：g 个面上的在线精确最大流，\(\widetilde O(g^4N)\) 预处理，每个事件 \(\widetilde O(g^3)\)。[任意面无向](structured-and-boundary/38-PARITY-COVER-UNDIRECTED-EXACT.md)
- **一般有向图**：只在边界族连通，或满足规定的其他参数时，才有相应的精确界。[连通面有向](structured-and-boundary/36-CONNECTED-FACE-EXACT-MAXFLOW.md)

### 共面可达性及平面距离结构

共面顶点的开关与查询为 \(O(\log^2 N)\)，预处理近线性，另有其他结构。对指定边界及边权编辑的假设，见各篇证明。[结构及边界应用索引](structured-and-boundary/README.md)

## 相关目录

通用的在线双侧偏移 Monge 数据结构见[组合优化 / Monge 矩阵](../../combinatorial-optimization/monge-matrices/)。本目录只收录：

- 它的平面应用；
- [在线共面应用说明](online-monge/cofacial-online.md)；
- 对应的完整平面流证明。
