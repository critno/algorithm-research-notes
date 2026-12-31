# Monge 矩阵、稀疏核与隐式图

## 背景

如果对任意 \(i<i'\)、\(j<j'\) 都有 \(A[i,j]+A[i',j']\le A[i,j']+A[i',j]\)，就称矩阵 \(A\) 为 Monge 矩阵。只检查相邻的行和列就够了，即 \(A[i,j]+A[i+1,j+1]-A[i,j+1]-A[i+1,j]\le 0\)。

例如，取数轴上的点 \(x_1<\cdots<x_n\) 和 \(y_1<\cdots<y_m\)，令 \(A[i,j]=(x_i-y_j)^2\)，得到的就是 Monge 矩阵。很多动态规划、序列比对和最短路问题都会产生这种结构，因而可以加速。

相邻差值组成一个矩阵，其中非零元素所在的位置称为 \(A\) 的核。知道核和首行首列，就能还原整个矩阵。所以核很稀疏时，可以用远少于 \(n^2\) 的信息描述 \(A\)。

两个矩阵的 \((\min,+)\) 乘积定义为 \((A\otimes B)[i,k]=\min_j(A[i,j]+B[j,k])\)，它对应经过中间一层的最短路。Monge 矩阵的乘积仍是 Monge 矩阵。这里要回答一个核心问题：乘积的核会比因子的核大多少？本页的结果围绕这个问题，以及矩阵链、在线查询和图论应用展开。

## 最强核心结果

- **一般实数 Monge 矩阵乘积的稀疏核：系数 2 是紧的。** [完整下界](proofs/MONGE-PRODUCT-FACTOR-TWO-TIGHT.md)用多项式大小的整数权构造反例。它说明，任何系数 `c<2` 再加 `o(n²)` 的普适界都不成立。更早得到的 27/23 系数下界作为[中间结果](proofs/MONGE-PRODUCT-ASYMPTOTIC-LOWER.md)保留，不再单列为独立主定理。
- **加权区间 LIS 的 Monge 核：最坏为 `Θ(n log n)`。** [上界和构造](proofs/WEIGHTED-MONGE-CORE.md)对任意正实权给出 `O(n log² n)` 时间的构造。[匹配下界](proofs/WEIGHTED-MONGE-CORE-TIGHT-BOUND.md)借助 bit-reversal 排列和多项式整数权实现。这部分与[原加权 range LIS 专题](weighted-range-lis/README.md)互为补充，不复制那里的原论文。
- **双侧在线偏移下的任意矩形最小值。** [统一完整证明](proofs/ONLINE-TWO-SIDED-OFFSET-RECTANGLE-MIN.md)
  - 输入：一个固定的有限实数 Monge 矩阵，通过 oracle 读取元素，单次查询时间为 `τ`。
  - 操作：每一行、每一列可以任意加偏移，也可以启用或停用。
  - 查询：任意矩形内的精确最小值，以及取到最小值的位置。
  - 复杂度：记 `R=1+⌈log₂r⌉`、`C=1+⌈log₂c⌉`，时间为确定性最坏 `O(RC(R+C+τ))`，额外空间为线性。
  - 另有[验证脚本](reproduction/verify_monge.py)。旧的动态包络算法只能求全局最值，这一结果与之不同。
- **任意有限实矩阵链的全乘积与区间元素。** [完整文章和证明](monge-matrix-chains/README.md)
  - 全乘积：直接用持久包络，得到 `O(T log T)` 大小的核，构造时间为 `O(D+T log² T)`。其中 D 为各维数之和，T 为核记录数与因子数的规模。
  - 区间元素：可以询问任意一段连续因子之积的任意元素，预处理为近线性指数，查询为 `log³ T`。混合 RAM 模型下 log-star 或常数查询的权衡见原证明。
- **所有跳数与端点。** [Monge DAG all-hop](monge-all-hop-paths/README.md)：处理的是在 Monge 权的有向无环图上，求恰好走若干步的最短路。输入可以是压缩形式，支持对跳数值和见证的隐式查询。这里不声称以显式的任意端点–跳数矩阵表示时，其核也很小。

## 结构扩展与证明归并

矩阵链论文及旧的完整证明原样保存在 [monge-matrix-chains](monge-matrix-chains/README.md) 和 [monge-all-hop-paths](monge-all-hop-paths/README.md)。新增的专门证明如下：

- [限制中间区间的前后缀乘积](proofs/MONGE-PREFIX-SUFFIX-RESTRICTED-PRODUCT-HISTORIES.md)、[固定层数盒族](proofs/DYNAMIC-BOUNDED-LENGTH-MONGE-BOX-FAMILIES.md)、[动态应用](proofs/BOUNDED-LENGTH-MONGE-DYNAMIC-APPLICATIONS.md)。
- [顶点权的动态编辑](proofs/DYNAMIC-MONGE-VERTEX-WEIGHTS-SPARSE-EVENTS.md)：编辑位置单调在线出现，或者在预先知道的 epoch 中出现；在这些编辑位置上可以任意修改。这里不声称支持完全在线、任意密度的变更。
- [早期全乘积网格实现](proofs/MONGE-WHOLE-PRODUCT-CONDENSED.md)、[早期区间元素 oracle](proofs/MONGE-INTERVAL-PRODUCT-ORACLE.md)、[动态全局最值](proofs/DYNAMIC-MONGE-ROW-COLUMN-EXTREMA.md)：这些作为证明支撑和适用面较宽的模型保留。实际使用时，优先选上面的直接包络算法和双侧任意矩形算法。

## 图论应用

这些应用共用同一套 Monge 结构，因此不另建论文目录，详见 [graph-applications](graph-applications/README.md)。对齐、anti-Monge、独立行列排列、单调合法区间、稀疏核、树路径核是不同的输入模型，结果不能互相套用。

- **负权单源最短路与负环**：在对齐 Monge 单调区间有向图上，任意实数负权的 SSSP 和负环检测可以[确定性线性](graph-applications/LINEAR-ALIGNED-MONGE-NEGATIVE-SSSP.md)完成。完整对齐 anti-Monge 的情形见[结构证明](graph-applications/LINEAR-ANTI-MONGE-NEGATIVE-SSSP.md)。
- **最小平均环**：对齐 Monge 情形为 [Las Vegas 期望线性](graph-applications/LINEAR-EXPECTED-MONGE-MINMEAN.md)，完整 anti-Monge 情形为[确定性线性](graph-applications/DETERMINISTIC-ANTI-MONGE-MINMEAN-DYNAMIC.md)。各自的限制条件见证明，不能省略。
- **最小有向树形图**：包括完整对齐 Monge / anti-Monge 最小有向树形图与[全部根的费用](graph-applications/LINEAR-ALL-ROOT-MONGE-ARBORESCENCE.md)。在树度量上，有[动态完整树形图](graph-applications/DYNAMIC-TREE-METRIC-ARBORESCENCE-AGGREGATE.md)和[近线性有向 Steiner 批量结构](graph-applications/LINEARITHMIC-TREE-METRIC-STEINER-BATCHING.md)。
- **稀疏核路径模拟**：[任意符号稀疏混合差分图的精确路径模拟](graph-applications/SPARSE-CORE-EMULATORS-AND-MULTIRESOURCE.md)，以及[非负资源预算保持](graph-applications/DENSE-MULTIRESOURCE-PATH-SPARSE-CORE-TRANSFER.md)。后者的近似界以多资源主定理的适用模型为条件，不写成新的无条件主定理。

近似、随机期望、固定参数、带条件的模型与最坏确定性，都按各证明中的说明标注。主要先例是 Gawrychowski–Gorbachev–Kociumaka 的 ESA 2025 论文（[arXiv:2408.04613v2](https://arxiv.org/abs/2408.04613v2)），逐篇文献见相应证明。
