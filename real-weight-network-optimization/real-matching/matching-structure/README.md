# 匹配结构、奇集证书和全根重优化

## 共同设定

这里的稿件处理同一组对象：

- 任意实费用下的完美匹配；
- 有奇数个顶点的 critical 图的全部删根最优值，也就是对每个顶点 \(v\)，删去 \(v\) 后的最优完美匹配值；
- 结构化的最优对偶（dual）。

全部删根值一次给出许多个子问题的最优值。结构化的对偶证书让人可以检查一个解是否最优，或者在局部修改后修复最优解，而不必从头求解。

## 算法

- [最优 degree-price warm start](OPTIMAL-DEGREE-WARMSTART-MATCHING.md)：从分数最优价出发，构造一个最大的 tight matching。之后还需要的搜索次数，恰好由一个可计算的缺陷 \(r^*\) 控制。
- [奇圈 packing 的全根匹配](ODD-CYCLE-PACKING-ALL-ROOT.md)、[任意基数匹配](ODD-PACKING-WEIGHTED-MATCHING-ANY-CARDINALITY.md)、[b-matching 与 f-factor](ODD-EULER-WARMSTART-WEIGHTED-FACTORS.md)：这三篇稿件写明了所调用的实费用二部运输和结构化搜索，以及对整数数据的约束。它们不是一般情形下的无条件近线性算法。
- [给定正确 critical laminar 支撑的精确化](CRITICAL-LAMINAR-SUPPORT-EXACTIFICATION.md)：只要给出这一集合族，就能恢复数值对偶、最优匹配和局部全根值；每层商图的总边数是线性的。支撑未知的情形，由上一层目录中的算法处理。
- [与花深度无关的全根重优化](DEPTH-INDEPENDENT-ALL-ROOT-MATCHING-REOPTIMIZATION.md)：在旧的完整证书下，可以删除 \(k\) 个顶点，或者更新一批失效边的权值，只要这些边能被 \(k\) 个顶点覆盖。用时为 \(O((k+1)(m+n\log n))\)，与花的嵌套深度无关。单边改权、单边插入或删除都是它的特例。非 critical 的情形还需要额外的可行性测试。
- [加权全根 cycle-rank kernel](WEIGHTED-ALL-ROOT-MATCHING-CYCLE-RANK-KERNEL.md)：线性地把问题压缩到 \(O(r+1)\) 规模，并给出每个根的加性偏移。再用经典方法求解，总时间为 \(O(m+n+r^2\log(r+2))\)。

## 证书与多面体

- [三正则图完美匹配仿射包络](CUBIC-PERFECT-MATCHING-AFFINE-HULL.md)：给出 \(O(N\log N)\) 的紧凑仿射方程，并能判定任意实权目标在所有完美匹配上是否恒定。
- [给定 laminar active-cut 家族的最优性检测](LAMINAR-ACTIVE-CUT-MATCHING-OPTIMALITY.md)：输入是一个严格正的可行分数点。若总切分图体积为 \(V\)，用时为 \(O(V+n)\)。算法要么确认最优，要么给出下降方向，并恢复最优面的仿射包络。它不会自行寻找任意图的最优面。
- [共饱和奇集闭包和分离](ALL-ROOT-WITNESS-SATURATED-CLOSURE.md)：在结构化的全根见证下，求出最细的不交违反块，用时为 \(O(m+n\log^2 n)\)。另见[子树见证重用](SATURATED-WITNESS-TREE-SPLIT-REUSE.md)。目前还没有一般情况下累计发现最优支撑的界。
- [Kruskal 奇偶差额证书](PARITY-KRUSKAL-UPPER-PROFILE-CERTIFICATE.md)、[积分解释](ALL-VERTEX-DELETED-PARITY-KRUSKAL-INTEGRALS.md)、[近似全根值到精确化](EXACT-FROM-APPROXIMATE-ALL-ROOT.md)：这几篇稿件区分了两类内容：一类是已知的全根 MST 表示，另一类是本稿给出的非均匀误差/稳定性证书和归约。稿件没有假定近线性的近似值 oracle 已经可用。
- [固定点价的 laminar 对偶补全](FIXED-VERTEX-PRICE-LAMINAR-COMPLETION.md)、[集体上升](COLLECTIVE-ASCENT-ODD-DUAL.md)、[负花边界平坦化](NEGATIVE-BOUNDARY-LAMINAR-FLATTENING.md)：这几篇稿件与目录中的其他结构证明一起，提供独立的局部工具和反例。

## 阅读提示

本目录保留了各篇数学证明。局部的、参数化的、依赖给定证书的定理，都不能直接理解为一般实权最小匹配的近线性算法。
