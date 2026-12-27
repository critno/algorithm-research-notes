# 实权匹配与相关网络结构

## 摘要

本目录研究任意实费用下的一般图匹配、全部删根费用、最优奇集证书、匹配的精确边界压缩以及拟阵交和有向树的局部重优化。核心目标是把传统逐次增广、数值缩放中的代价改为可计费的结构增量，且恢复精确解而非仅目标值。

## 主要结果

| 问题 | 结论 | 证明位置与范围 |
|---|---|---|
| 一般实权完美匹配 | 任取 \(1\le K\le n\)，由批量发现奇集的归约得到 \(O((1+n/K)(F(N)+C(N)+N\log N)+(1+K)(m+n\log n))\)；若实费用有界整数流与无权一般匹配均为确定性几乎线性，则 \(N^{3/2+o(1)}\)，经典 \(C=\widetilde O(N\sqrt n)\) 时为 \(N^{7/4+o(1)}\) | [完整批次发现稿](general-solver/batched-support/EXPOSURE-CREDITS-BATCHED-LAMINAR-DISCOVERY.md)。(F,C) 为明确的调用代价；一般近线性仍未得到。 |
| 隐藏层级的小分叉 | 自行发现花的参数化界 \(O_\varepsilon(N^{1+\varepsilon}+b^*(m+n\log n))\)，不输入最优值或隐藏层级；\(b^*\) 可达 \(n\) | [研究总览](general-solver/adaptive-width/研究总览.md) · [自适应宽度定理](general-solver/adaptive-width/自适应宽度定理.md)。 |
| 分数缺陷、自适应增广、全根敏感性 | 最优 degree-price 的缺陷 \(r^*\) 精确控制剩余增广次数；已有完整双证书时，删除 \(k\) 点或覆盖失效边的 \(k\) 点后，\(O((k+1)(m+n\log n))\) 全根重优化；单边更新 \(O(m+n\log n)\) | [匹配结构与证书](matching-structure/README.md)。 |
| 精确 matching mimicking | 任意实权四终端至多十点；宽度二图 \(O(k)\) 点边、线性构造；圆盘平面二分图 \(O(k^2)\) 点边；固定秩等子类进一步压缩 | [Mimicking 网络](mimicking/README.md)。 |
| 一次精确拟阵交改进、缺陷与权值更新 | 两 graphic matroid：近线性 Las Vegas 最优性核验或一次严格改善；给初始独立最优基的缺陷 \(d\)，\(\widetilde O((m+n)(1+d))\) 精确优化 | [拟阵交和动态有向树](matroid-reoptimization/README.md)。 |
| 最短正则路与保守无向最短简单路 | 按 light/heavy 切换数自适应的 sub-sorting 正则路；保守无向权图精确动态 SSSP 单更新 \(O(m+n\log n)\) | [广义最短路](regular-shortest-path/README.md)。 |

实权二分匹配的确定性 (2/3) 子指数构造单独见 [实费用流 / Matoya 两三分之二指数](../real-cost-flow/matoya-two-thirds/)。任意实独立边权的一般图匹配不等同于二分匹配；表中没有宣称无条件一般图近线性。

上述为完整研究证明或明确列出调用条件的数学稿；其中批次发现与自适应宽度算法的整体实现尚未独立复现。各证明保留原始文献归属、算术模型及反例。
