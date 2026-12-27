# 带权二维区间 LIS 与动态版本：研究入口

## 问题

序列元素有可比较的键值和非负实权。要求严格递增子序列的最大总权值，只输出数值。二维静态查询同时限制位置区间和键值区间；动态一维查询允许任意位置区间，修改可改变键值或权值。

## 最强已得到的结论

| 问题 | 预处理/空间 | 更新 | 查询 | 状态 |
|---|---|---|---|---|
| 任意实权静态二维 LIS 精确数值 | n·2^{O(√log n)} polylog n | — | 2^{O(√log n)} polylog n | 确定性，完整证明 |
| 同上，另一参数选择 | n·2^{O(log n/loglog n)} polylog n | — | polylog n | 确定性，完整证明；空间同预处理 |
| 一维区间，未来每批 B 次修改的位置事先已知（键/权仍可在线）；或纯插入；或固定键只增权 | n^{1+o(1)} | 摊还 n^{1+o(1)}/B | B²n^{o(1)} | 确定性，精确；B=ceil(n^{1/3}) 得平衡 n^{2/3+o(1)} |
| 任意在线点赋值、任意精确区间查询的数据结构 | 任意固定多项式 | N^a | N^b | APSP 假设下 a+b>=1，即使只改非负整数权且键固定 |

**注意：一般在线的删除、减权和任意替换仍未得到亚线性上界。** 不能把批内修改位置预知的离线算法写成一般在线动态算法。第三行可从第二行取得真正 polylog 查询因子，但摊还重建仍为 n^{1+o(1)}。下界不依赖近线性预处理，允许任意固定多项式预处理；它是有权整数实例的条件下界，无权版本使用不同 OMv 假设。

## 完整证明

- [静态二维精确近线性索引、离线动态上界](WEIGHTED-2D-NEARLINEAR-AND-OFFLINE-DYNAMIC.md)
- [APSP 动态带权区间 LIS trade-off](APSP-WEIGHTED-INTERVAL-LIS-TRADEOFF.md)
- [独立有限验证：弱活动区间和方向引理](verify_weak_activity.py)，4,000 随机加权排列、969,595 次相关比较，全部通过。
- [独立有限验证：矩形 max-plus gadget](verify_rectangular_lower.py)，8,000 随机 R×C 实例、36,014 次查询，全部通过。

验证用于辅助数学证明，不是实际运行时间测试。

## 新静态算法的核心

沿位置分治切开区间，左右子序列通过最后一个左侧值 t 拼接，目标是两个值域限制最优权重的和最大。Akiba 的 2026 无权二维算法已有一棵 guide 树，可以用“某块候选分割点是否在某行赢过、以及最后一次赢的时候的见证”把搜索递归压到两条路。

我们保留该框架，但任意实权时，原算法关键的 Lemma 4.2 不再直接成立：将下界值域向右移动一个点，原文利用所有 score 只增加 0 或 1；实权下分量增量不统一、并列情况更复杂。新证明改动如下：

1. 用全局权值前缀和替代单位值的 continued profile，用持久化 jump array 保存并合并值段，保持同一绝对坐标上的存储共享。
2. 把被移除的一个点的权值按可选实数份额分成两个相邻点，得到中间 floor 的 max-of-two-endpoints 公式。于是如果一整个候选块在连续两列均非弱最优，却从右侧 winner 跳到左侧，则在两侧 winner 交接的虚拟时刻，块内每点严格输给两侧；weighted valley 引理保证它之后永远不能成为弱最优。
3. 用弱最优见证而非强行选择最小下标。方向测试只需要保证被抛弃一边若有最优值，见证自身也必然最优。查找活动区间用已有子 solver 的前缀/子块最大值，构建多一个 log 因子，子树仍只递归两次。
4. 固定 stride；height H=Theta(log n)，每层 group 大小 h，则构建 n·2^{O(h+H/h)}polylog n，查询 2^{O(H/h)}polylog n。取 h≈√H 或 H/log H 得表中两种界。用确定性比较字典对实权 jump 精确 interning，不依赖整数权值打包或随机哈希。

这里的实权 extension 是新增的数学内容；Akiba 基础 guide/行活动/见证搜索属于 prior。未宣称无权论文中 O(log* n) 的字打包优化也支持实权，未宣称新的输出敏感 reporting。

动态上界利用**静态清洁点索引**：一个 epoch 内有 B 个修改位置，把它们从静态索引中去掉。查询时在当前 dirty points 上做 DAG DP，每对可比较的 dirty point 之间用一个静态二维矩形查询确定完全清洁的中间最优链。这样每次 query O(B²) 次静态查询，每 B 次 update 重建一次。Akiba/Andersson 已在无权场景提到这个 dirty-point trick；新的贡献是任意实权也有足够便宜的精确二维索引。

动态下界将 Gawrychowski–Janczewski 的方形 max-plus gadget 扩到 R×C；使用 K>(R+C)M 的递减/递增列基权，任何非规范路线损失的基权压过全部额外奖励，使输出公式直接可证。N=Theta(RC)，每个向量 C 次点权修改、R 次区间查询。对 n×n 的矩阵乘积按行和内积维分块，总更新 n³/R、总查询 n³/C。R,C 取不同固定多项式规模，即得 a+b>=1；缩小两者总指数即可吸收任意固定多项式预处理。

## 文献与准确比较

- **Takuya Akiba**, [Exact two-dimensional range LIS lengths in almost-linear time](https://hexagonmath.org/2612.06589v1), Hexagon 2612.06589v1, 2026-12-23，§§2–6。无权二维、n^{1+o(1)} 构建及更快的 O(log* n) 查询，基础 guide。
- **Keisuke Korogi**, [Near-Linear Preprocessing for Range Weighted Longest Increasing Subsequence Queries](https://arxiv.org/abs/2610.20983), 2026-10-14, Thm 1.1。任意正实权**一维** O(n log²n) 构建和 O(log n) 数值查询。
- **Filippo di Gravina, Francesco Damiano Di Gregorio**, [Deterministic algorithms for range LIS and its relatives](https://arxiv.org/abs/2611.40031), 2026-11-29。Thm 5.2 任意实权二维含 colored，总时间 ~O(n√Q+Q)（Q 个查询），Thm 6.1 近线性预处理的近似二维，§9 weighted fragment queries 的 3SUM 难度。新静态无色精确数值界不同。
- **Paweł Gawrychowski, Wojciech Janczewski**, [Conditional Lower Bounds for Variants of Dynamic LIS](https://arxiv.org/abs/2102.11797), 2021-02-23, Thm 8。带权 APSP balanced √n 下界；新的矩形 gadget 给出完整 a+b>=1。
- **Joshua Andersson**, [Exact Range-LIS under Updates: Algorithms and Conditional Lower Bounds](https://hexagonmath.org/2612.07732v1), 2026-12-25。无权在线区间 LIS，随机平衡 ~O(n^{3/4})、OMv trade-off 2a+b>=1 和 a+2b>=1；§1 已指出对纯插入或批内已知位置可用静态二维索引重建。
- **Takuya Akiba**, [Fully dynamic longest increasing subsequences with near-square-root update time](https://hexagonmath.org/2612.05433v1), 2026-12-21。无权且全序列 LIS，O(√n log²n) 更新；不是任意区间，也非带权。参见 Andersson §4.2 对单位尾集修改的解释。
- **P. Gawrychowski, E. Gorbachev, T. Kociumaka**, [Core-Sparse Monge Matrix Multiplication: Improved Algorithm and Applications](https://doi.org/10.4230/LIPIcs.ESA.2025.74), ESA 2025；arXiv:2408.04613v2 Appendix B.1。静态带权区间 Monge 实权 core 问题；本研究的静态二维 guide 可复用 weighted single-crossing 与持久化 jump 表示。
