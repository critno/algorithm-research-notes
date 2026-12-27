# Monge 矩阵、稀疏核与隐式图

## 最强核心结果

- **一般实数 Monge 矩阵乘积稀疏核系数 2 紧。** [完整下界](proofs/MONGE-PRODUCT-FACTOR-TWO-TIGHT.md) 构造多项式大小整数权，否定任何普适系数 `c<2` 加 `o(n²)` 的界；更早的 27/23 系数下界保留为 [中间结果](proofs/MONGE-PRODUCT-ASYMPTOTIC-LOWER.md)，不重复列为独立主定理。
- **加权区间 LIS 的 Monge 核最坏 `Θ(n log n)`。** [上界和构造](proofs/WEIGHTED-MONGE-CORE.md) 对任意正实权给出 `O(n log² n)` 构造，[匹配下界](proofs/WEIGHTED-MONGE-CORE-TIGHT-BOUND.md) 用 bit-reversal 和多项式整数权实现。与 [原加权 range LIS 专题](weighted-range-lis/README.md) 互补，不复制其原论文。
- **双侧在线偏移、任意矩形最小值。** [统一完整证明](proofs/ONLINE-TWO-SIDED-OFFSET-RECTANGLE-MIN.md)：给定固定有限实 Monge 项目 oracle（查询时间 `τ`），任意行列偏移及启停、精确矩形最小值/见证，`R=1+⌈log₂r⌉`、`C=1+⌈log₂c⌉` 时确定性最坏 `O(RC(R+C+τ))`，额外线性空间；[验证脚本](reproduction/verify_monge.py)。不同于仅全局最值的旧动态包络算法。
- **任意有限实矩阵链全乘积和区间 entry。** [完整文章和证明](monge-matrix-chains/README.md)：直接持久包络全乘积 `O(T log T)` 核、`O(D+T log² T)` 构造（D 为维数总和，T 为核记录及因子数规模）；任意区间 entry 近线性指数预处理和 `log³ T` 查询，混合 RAM 的 log-star/常数查询权衡见原证明。
- **所有跳数与端点。** [Monge DAG all-hop](monge-all-hop-paths/README.md)：压缩输入和隐式跳数值/见证查询；不声称显式任意端点–跳数矩阵核心也小。

## 结构扩展与证明归并

矩阵链论文及旧完整证明原样保存在 [monge-matrix-chains](monge-matrix-chains/README.md)、[monge-all-hop-paths](monge-all-hop-paths/README.md)。新增专门证明：

- [限制中间区间的前后缀产品](proofs/MONGE-PREFIX-SUFFIX-RESTRICTED-PRODUCT-HISTORIES.md)、[固定层数盒族](proofs/DYNAMIC-BOUNDED-LENGTH-MONGE-BOX-FAMILIES.md)、[动态应用](proofs/BOUNDED-LENGTH-MONGE-DYNAMIC-APPLICATIONS.md)。
- [顶点权动态编辑](proofs/DYNAMIC-MONGE-VERTEX-WEIGHTS-SPARSE-EVENTS.md)：单调在线或预知 epoch 中编辑位置的任意修改；不声称完全在线任意密度变更。
- [早期全乘积网格实现](proofs/MONGE-WHOLE-PRODUCT-CONDENSED.md)、[早期区间 entry oracle](proofs/MONGE-INTERVAL-PRODUCT-ORACLE.md)、[动态全局最值](proofs/DYNAMIC-MONGE-ROW-COLUMN-EXTREMA.md)：作为证明支撑与较宽模型保留，首选上面的直接包络与双侧任意矩形算法。

## 图论应用：共同的 Monge 结构，不重复另建论文目录

详见 [graph-applications](graph-applications/README.md)。对齐、anti-Monge、独立行列排列、单调合法区间、稀疏核、树路径核是不同输入模型：

- 对齐 Monge 单调区间有向图任意实负权 SSSP/负环 [确定性线性](graph-applications/LINEAR-ALIGNED-MONGE-NEGATIVE-SSSP.md)，完整对齐 anti-Monge 另见 [结构证明](graph-applications/LINEAR-ANTI-MONGE-NEGATIVE-SSSP.md)。
- 最小平均环 aligned Monge [Las Vegas 期望线性](graph-applications/LINEAR-EXPECTED-MONGE-MINMEAN.md)，完整 anti-Monge [确定性线性](graph-applications/DETERMINISTIC-ANTI-MONGE-MINMEAN-DYNAMIC.md)，限制条件不省略。
- 完整对齐 Monge / anti-Monge 最小有向树形图与 [全部根费用](graph-applications/LINEAR-ALL-ROOT-MONGE-ARBORESCENCE.md)；树度量 [动态完整树形图](graph-applications/DYNAMIC-TREE-METRIC-ARBORESCENCE-AGGREGATE.md) 与 [近线性有向 Steiner 批量结构](graph-applications/LINEARITHMIC-TREE-METRIC-STEINER-BATCHING.md)。
- [任意符号稀疏混合差分图的精确路径模拟](graph-applications/SPARSE-CORE-EMULATORS-AND-MULTIRESOURCE.md) 与 [非负资源预算保持](graph-applications/DENSE-MULTIRESOURCE-PATH-SPARSE-CORE-TRANSFER.md)：后者近似界以多资源主定理适用模型为条件，不将其写为新无条件主定理。

近似、随机期望、固定参数、带条件模型与最坏确定性均按证明标注。主要先例 Gawrychowski–Gorbachev–Kociumaka ESA 2025（[arXiv:2408.04613v2](https://arxiv.org/abs/2408.04613v2)），逐篇文献见相应证明。

