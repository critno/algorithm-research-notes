# 匹配结构、奇集证书和全根重优化

这些稿件的共同接口是任意实费用的完美匹配、奇点 critical 图的全部删根最优值，以及结构化最优 dual。

## 算法

- [最优 degree-price warm start](OPTIMAL-DEGREE-WARMSTART-MATCHING.md)：从分数最优价构造最大 tight matching，剩余搜索次数恰由可计算缺陷 \(r^*\) 控制。
- [奇圈 packing 的全根匹配](ODD-CYCLE-PACKING-ALL-ROOT.md)、[任意基数匹配](ODD-PACKING-WEIGHTED-MATCHING-ANY-CARDINALITY.md)、[b-matching 与 f-factor](ODD-EULER-WARMSTART-WEIGHTED-FACTORS.md)：保留实费用两部运输和结构化搜索的确切调用与整数数据约束；非一般无条件近线性。
- [给定正确 critical laminar 支撑的精确化](CRITICAL-LAMINAR-SUPPORT-EXACTIFICATION.md)：只给集合族即可恢复数值 dual、最优匹配和局部全根值；每层商图总边数线性。未知支撑由上一层目录的算法处理。
- [与花深度无关的全根重优化](DEPTH-INDEPENDENT-ALL-ROOT-MATCHING-REOPTIMIZATION.md)：旧完整证书下删除 \(k\) 顶点或由 \(k\) 顶点覆盖失效边的权更新，\(O((k+1)(m+n\log n))\)；单边改权、插删为特例，非 critical 情况另需可行性测试。
- [加权全根 cycle-rank kernel](WEIGHTED-ALL-ROOT-MATCHING-CYCLE-RANK-KERNEL.md)：线性压缩至 \(O(r+1)\) 规模，另有每根加性偏移；经典求解为 \(O(m+n+r^2\log(r+2))\)。

## 证书与多面体

- [三正则图完美匹配仿射包络](CUBIC-PERFECT-MATCHING-AFFINE-HULL.md)：\(O(N\log N)\) 紧凑仿射方程与任意实权目标是否恒定的判定。
- [给定 laminar active-cut 家族的最优性检测](LAMINAR-ACTIVE-CUT-MATCHING-OPTIMALITY.md)：严格正可行分数点，按总切分图体积 \(V\) 计 \(O(V+n)\)；检查最优或给下降方向，恢复最优面仿射包络，不是自行寻找任意图最优面。
- [共饱和奇集闭包和分离](ALL-ROOT-WITNESS-SATURATED-CLOSURE.md)：结构化全根见证下，最细不交违反块 \(O(m+n\log^2 n)\)。参见[子树见证重用](SATURATED-WITNESS-TREE-SPLIT-REUSE.md)；尚无一般累计最优支撑发现界。
- [Kruskal 奇偶差额证书](PARITY-KRUSKAL-UPPER-PROFILE-CERTIFICATE.md)、[积分解释](ALL-VERTEX-DELETED-PARITY-KRUSKAL-INTEGRALS.md)、[近似全根值到精确化](EXACT-FROM-APPROXIMATE-ALL-ROOT.md)：区分已知全根 MST 表示与本稿的非均匀误差/稳定性证书及归约；没有假定近线性近似值 oracle 已经可用。
- [固定点价的 laminar 对偶补全](FIXED-VERTEX-PRICE-LAMINAR-COMPLETION.md)、[集体上升](COLLECTIVE-ASCENT-ODD-DUAL.md)、[负花边界平坦化](NEGATIVE-BOUNDARY-LAMINAR-FLATTENING.md) 与目录中的其他结构证明提供独立局部工具及反例。

目录保留各数学证明。局部、参数化和依赖给定证书的定理均不可直接解读为一般实权最小匹配的近线性算法。
