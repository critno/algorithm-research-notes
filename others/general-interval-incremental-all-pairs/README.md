# 一般区间图的增量任意点对边连通度

## 摘要

给定一组逐次插入的闭区间，其交图可能十分稠密，但输入只以区间形式给出。本文研究直接维护任意两个当前顶点之间的精确边连通度（最小割边数）。对于 \(N\) 次插入和 \(Q\) 次询问，算法的确定性总时间为 \(\widetilde O(N^{3/2}+Q)\)，数据结构空间为 \(\widetilde O(N)\)。插入端点坐标须预先登记，询问则可以按时间顺序在线回答。允许任意区间包含关系、相同端点及点区间，并不要求是真区间图。

## 引言

一般区间图的结构比任意图简单得多，然而它并不像真区间图那样可以仅靠端点间的公共间隙直接判定局部最小割。朴素地构造交图，边数可达二次；每次修改重新计算最小割则更加昂贵。因此，我们希望充分利用区间表示，避免显式构图，同时支持任意点对询问而不局限于全局最小割。

方法从一个静态的一维 score 最小割公式出发。插入新区间相当于复制一个旧的数组位置，再对两侧分别施加非负单调增量。算法精确维护较小的增量，暂时略去较大的增量，得到始终有效的下界。核心改进是：在任何较小的 cut-score 附近，能够影响它的顶点数很少，因此可一次恢复整个根号大小的数组块。利用块内最小下界的单调性，昂贵的整块恢复总次数只有线性量级；相较此前的 \(\widetilde O(N^{5/3}+QN^{1/3})\) 结果，同时改善预处理/更新时间和询问项。

需要区分总时间界与逐操作最坏时间界。一次询问可能触发多次整块恢复，故上述结果并非最坏 \(\operatorname{polylog}N\) 查询。参考 C++ 实现已通过 35,588 个独立原图最小割答案、56,437 次内部不变量检查；在双团加通用区间的敌手上，5 万次插入及近 5 万次询问耗时约 2.10 秒，峰值内存 31.6 MiB。一般随机图同规模耗时约 35.7 秒、41.0 MiB，说明复杂度已有实质改进，但常数仍不适合宣称能在紧时限下处理十万级竞赛数据。以下保留英文完整证明、源代码与原始实测表。


## 后续加强：完全在线的固定阈值边连通度

给定阈值 k，支持一般闭区间任意顺序在线插入，询问两点之间的边连通度是否至少为 k。端点无需预知。确定性直接算法总时间为 \(2^{O(k)}(N+Q)\operatorname{polylog}N\)；利用阈值保割稀疏化网络可进一步降为随机高概率 \(k^{O(1)}(N+Q)\operatorname{polylog}(N+Q)\)。另有明确使用 Sheng–Xiao（2026 年 12 月 14 日）预印本定理的确定性多项式参数版本。固定 K 时可以精确维护 \(\min(\lambda(s,t),K)\)，但不意味着任意大的 K 都有多对数时间。

核心是小于 k 的割在高度数顶点的起点顺序中存在一个前缀分割；低度数相关边的显式出现次数总共只有 O(kN)。将高度数稠密边的跨缝隙数放到一条骨架链中，借助平衡树节点的边界保割摘要得到真正在线的算法。

- [确定性直接 DP 完整证明](ONLINE-FIXED-THRESHOLD-FACTOR-DP.md)
- [多项式参数骨架与保割摘要](ONLINE-POLYNOMIAL-THRESHOLD-BACKBONE-MIMIC.md)
- 独立小规模测试：[直接 DP](verify_fixed_threshold.py) 49,605 次点对阈值询问、419,900 次证书割检查、4,720 次局部表与重建对拍；[骨架](verify_backbone_threshold.py) 19,620 次点对割对拍、15,775 次动态缝隙计数检查。完全在线 AVL 和保割摘要构造主要依靠证明，未提供大规模性能实测。

# Incremental all-pairs edge connectivity of interval graphs

## Abstract

Given an incrementally growing family of arbitrary closed intervals, its (possibly dense) intersection graph is represented implicitly. We obtain a deterministic total time of \(\widetilde O(N^{3/2}+Q)\) for N vertex insertions and Q exact arbitrary-pair edge-connectivity queries, with \(\widetilde O(N)\) structure space. The insertion endpoint coordinates are registered in advance, but queries can be answered in chronological order and need not be known in advance. Intervals may contain one another, have identical endpoints, or be points. This is not restricted to proper interval graphs.

The key reduction starts with the all-pairs score formula for interval-order incomparability graphs. An inserted interval duplicates one cell of the univariate score-hinge function h; old-to-new values only increase on either side. Maintaining small increments exactly and omitting large increments permits a lower-bound oracle. Our main new improvement is a density bound on the scores near any low h value, and a block-refresh amortization on the **minimum lower bound per block**. These replace a potentially quadratic number of single-cell corrections by only linearly many square-root-size block refreshes.

## Files

- GENERAL-INTERVAL-ALL-PAIRS-BLOCK-REFRESH-3-2.md: complete main proof, including density, equality-safe band reporting, dynamic block flags and minimum-based amortization.
- GENERAL-INTERVAL-INCREMENTAL-ALL-PAIRS-SCORE-LAZY.md: preceding score-array monotonicity, exact hinge update, endpoint grid and extreme event extraction proof (the earlier bound \(\widetilde O(N^{5/3}+Q N^{1/3})\)); the main theorem uses these subroutines.
- ALL-PAIRS-SCORE-MINCUT-ORACLE.md: self-contained static score formula and cut-ideal structural proof on unit incomparability graphs.
- DEGREE-VISIBILITY-AND-SPARSE-THRESHOLD.md: optional independent structural supplement. At threshold k, k-edge-connected components are contiguous in the start order after filtering out low-degree vertices; degree-visibility edges give a sparse value-tree certificate. Also an incremental O(kN)-edge threshold certificate.
- solver.cpp: full C++17 implementation of the 3/2 algorithm, including direct band reporting and AVL block sequence. Uses integer endpoints in the implementation (the mathematical theorem needs comparisons). In default mode reads q commands: "1 l r" inserts a closed interval with next insertion ID; "2 s t" queries two distinct existing IDs.
- baseline-5-3.cpp: prior full prototype of single-cell lazy correction; provided for reproducibility, not primary result.
- bench_block_refresh.csv, bench_5_3.csv: measured tests of the two algorithms. Test generators/verification live in the source files; no large synthetic graphs stored.

## Main proof ideas and precise guarantees

The structural formula is for **local edge connectivity on arbitrary interval graphs**, not induced-subgraph edge connectivity or vertex connectivity. All graph edges have unit capacity; no explicit dense graph is generated. Four main mechanisms:

1. Scores \(x_v=\#\mathrm{finish}<\mathrm{start}(v)+\#\mathrm{start}\le\mathrm{finish}(v)\) reduce local cuts to a 1D hinge minimum and two terminal degree caps.
2. An insertion duplicates one score-array cell: every new value is its old mapped value plus a nonnegative monotone ramp on the relevant side.
3. If \(h(z)\le N\), the number of scores within \(O(\sqrt N)\) of \(2z\) is \(O(\sqrt N)\), by symmetric second differences and global nonnegativity. This allows one entire rank block to be refreshed in \(\widetilde O(\sqrt N)\); a dense band instead certifies that the block's h-values exceed N and are irrelevant.
4. If a whole block has an omitted increment of at least \(\sqrt N\), refreshing increases its minimum lower bound by at least \(\sqrt N\), or caps it permanently. Copying a cell in its source block cannot decrease this minimum; block splits create only \(O(\sqrt N)\) block identities. Partial dirty events are charged separately to the \(O(N)\) boundary-block updates.

With endpoint grid block size, omission threshold and h-block size all \(\lceil\sqrt{N+1}\rceil\), these yield the advertised total bound. A single query may trigger multiple refreshes; this is a total/amortized theorem, not worst-case polylog per update or per individual query. It supports arbitrary nesting, but does not claim general interval full online unknown endpoints, deletions, or weighted edges. Proper interval graphs still admit a stronger O(log² N) exact online algorithm by a different formula.

## Implementation verification and adversarial measurements

Compile on Linux: g++ -std=c++17 -O3 solver.cpp -o solver (on MinGW add -lpsapi only for peak-memory reporting). Execute ./solver verify for randomized small exhaustive original graph cuts, including arbitrary containment, duplicate and point intervals; grid thresholds and block sizes varied. Actual run: **56,437 exact score/h/lower-bound/full-dirty checks and 35,588 independent original-cut answers**, all passed. Baseline implementation separately passed 54,591 invariants and 34,568 original cuts. This is empirical validation of the code, not a replacement for the proofs.

Reproduce benchmark via ./solver bench N B T seed mode; W=B. There is one local query after each insertion except first. Timing includes solving but not random input generation/printing. Cases:

- two-clique: alternating two far disjoint cliques followed by universal containing intervals inserted one by one. Query fixed representatives of the two cliques. Before bridges connectivity0; after k>=1 universal vertices connectivity k+min(old clique sizes)-1. Independent explicit path construction/degree cap verifies each expected value. This forces true stale-bound corrections, both full and partial block refreshes, and dense-band cap events.
- random, nested, ties, unit: arbitrary nesting and endpoint equality coverage.
- gadget: repeated independent five-interval nested separator gadget whose pair mincut differs from min terminal degrees/common-prefix-only formula.

Observed results on one MinGW O3 implementation:

| n inserts + n-1 queries | family | 3/2 total s | block refreshes | peak RSS MiB |
|---:|---|---:|---:|---:|
| 10,000 | two-clique | 0.151 | 88 (35 full, 53 partial) | 15.7 |
| 50,000 | two-clique | 2.098 | 197 (82 full,115 partial) | 31.6 |
| 10,000 | random | 1.447 | 0 | 18.7 |
| 10,000 | unit | 0.874 | 0 | 16.4 |
| 10,000 | nested | 0.162 | 1 (dense cap) | 15.7 |
| 10,000 | ties | 0.496 | 0 | 16.4 |
| 50,000 | random | 35.704 | 0 | 41.0 |

The arbitrary random case shows substantial constant factors in repeated top-score extraction, even without refreshes. We do not claim practical polylogarithmic operations or suitability for very tight contest limits at N=100,000. These are algorithmic research results with a reference implementation. The two-clique adversary shows the block refresh noticeably reduces work compared with 7,736 single-cell exact evaluations of the older prototype at N=10,000.
