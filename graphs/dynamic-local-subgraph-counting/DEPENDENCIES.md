# 模型、依赖与文献说明

## 证明之间的关系

- [PROOF.md](PROOF.md) 自足地证明动态带权公共邻居结构；不依赖本仓库的动态四元环、四元团算法或未给出的动态矩阵数据结构。普通公共邻居数是所有点权固定为 1 时的特例，此时不需要批量矩阵乘法。
- [TRIANGLE-PAW-P3.md](TRIANGLE-PAW-P3.md) 以该普通公共邻居结构计算每个实际边编辑的三角形增量，建立独立的指定顶点三角形计数结构；再用带权公共邻居结构与计数恒等式维护 paw。三边路径只需普通公共邻居结构和独立的邻居度数和维护，不需要矩阵乘法。
- 两个证明都给出从空图出发、任意合法单边在线插删、按当前边数计费的阶段调度。指定顶点的三角形查询与带权公共邻居查询允许每次重新选择顶点。没有预知未来修改、随机图模型、特殊图类或只执行插入的限制。
- 确定性持久化字典用于保存邻接与权值历史；矩阵算法使用有限块的精确有理双线性算术，在整数模型下可选择固定素数及适当素数幂来保留准确的有符号整数输出。实数版按精确域算术操作计费。所有权值的位长、空间以及释放旧状态的调度都在原证明中说明。

## 2025 年矩形乘法依赖（主版本）

Alman, Duan, Vassilevska Williams, Xu, Xu, Zhou,
[More Asymmetry Yields Faster Matrix Multiplication](https://arxiv.org/html/2404.16349v2),
SODA 2025, Table 1（[会议论文](https://doi.org/10.1137/1.9781611978322.63)）。

采用下列已发表的指数上界：

\[
\omega(1,1,1)\le 2.371339,\quad
\omega(1,1.5,1)\le 2.794633,\quad
\omega(1,2,1)\le 3.250035.
\]

分别在适用矩形长宽比区间内做张量积插值。

- 带权公共邻居：给定目标指数 \(x\)，条件是 \(\omega(1-x,x,1-x)<2x\)；使用 1 至 1.5 区间的插值，得到极限 \(x=1.524751/2.678163\approx0.5693271843424\)。取 \(x=0.570\)，矩阵指数为 \(1.13819809<1.140\)。
- 指定顶点三角形与 paw：条件是 \(\omega(1-x/2,1-x,1-x)<2x\)；使用 1.5 至 2 区间的插值，得到极限 \(x=2.339231/3.883829\approx0.602300204\)。取 \(x=0.603\)，矩阵指数为 \(1.203282113<1.206\)。

这些严格不等式给矩阵乘法指数中任意固定的小正误差留出余量。三边路径和普通公共邻居数的根号级维护不使用上述矩阵指数。

## 可选的 2026 年预印本依赖（不是主版本）

Uznański, [Rectangular matrix multiplication from polynomial products](https://arxiv.org/html/2610.10494v2), arXiv:2610.10494v2，Corollary 1.2。若采用其中的

\[
\omega(1,r,1)\le 1+r+\frac{1}{4r},\qquad r\ge \frac12,
\]

则：

- 带权公共邻居的极限为 \((1+2\sqrt2)/7\approx0.5469181607\)，取 \(x=0.547\)；
- 指定顶点三角形与 paw 的极限为 \((5-\sqrt7)/4\approx0.5885621722\)，取 \(x=0.589\)。

这是对该**尚未验证同行审查或正式发表状态的预印本**的明确数学依赖，不将其当作 SODA 2025 已发表界，也不宣称我们独立验证了该预印本的矩阵乘法证明。主版本 \(0.570/0.603\) 不需要此依赖。

## 相关动态图文献

1. Kara, Ngo, Nikolic, Olteanu, Zhang, [Counting Triangles under Updates in Worst-Case Optimal Time](https://arxiv.org/abs/1804.02780), ICDT 2019/TODS 2020。动态全局三角形计数的根号级结果。
2. Hanauer, Henzinger, Hua, [Fully Dynamic Four-Vertex Subgraph Counting](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.SAND.2022.18), SAND 2022（[扩展版](https://arxiv.org/abs/2106.15524)）。三边路径和 paw 的历史摊还界，以及 OMv 条件下界的适用范围。
3. Hanauer, Heck, Henzinger, Sidl, [Fully Dynamic Triangle and 4-Vertex Subgraph Counting: From Theory to Practice and Back Again](https://arxiv.org/abs/2610.29776)。Table A.2 列出该工作的晚重平衡方案的最坏界。本文只与这些已查证界比较，不声称完成了全部先前成果的优先权检索。
4. Assadi, Shah, [An Improved Fully Dynamic Algorithm for Counting 4-Cycles in General Graphs using Fast Matrix Multiplication](https://arxiv.org/abs/2504.10748), 2025。其讨论明确区分三角形计数的 OMv 根号指数条件下界和四元环问题。

全局三角形计数的 \(m^{1/2-\varepsilon}\) 条件下界不等于本文带权结构的无条件下界。本文不声称证明带权公共邻居、指定顶点三角形或 paw 的最优指数，也不将非诱导 paw/路径的算法直接用于诱导子图计数。

## 测试范围

[test_weighted.py](test_weighted.py) 与 [test_motifs.py](test_motifs.py) 使用 Python 标准库和精确整数循环，无第三方包依赖。前者核对带权公共邻居的动态修正与标签建立时序；后者核对真正的易/困难边分类、批量第三顶点变化、出生后计费、paw 增量、三边路径恒等式以及全状态切换。对应原始日志见 [TESTS.log](TESTS.log) 和 [MOTIF-TESTS.log](MOTIF-TESTS.log)。这是小图精确对照和数学证明的复验资料，不是快乘实现性能测试或 Lean 内核证明。
