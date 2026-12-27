# 精确实权匹配 Mimicking 网络

对 \(k\) 个终端、任意实费用，保留每个覆盖终端子集的最优匹配费用（不可行值为无穷），允许统一加性常数，且可恢复相应原始见证。

- [四终端与 rank-two](WEIGHTED-MATCHING-MIMICKING-FOUR-AND-RANK-TWO.md)：一般图四终端至多十点；twist 后只允许空集与二元素集合的情形为 \(O(k)\) 点边。
- [树宽二的精确压缩](TREEWIDTH-TWO-WEIGHTED-MATCHING-MIMICKING.md)：给定分解，任意 \(k\) 终端 \(O(k+1)\) 点边，构造线性时间。
- [圆盘平面二分图](PLANAR-BIPARTITE-WEIGHTED-MATCHING-MIMICKING.md)：\(O(k^2)\) 顶点及边，保留终端循环顺序与原二分颜色。
- [平面 rank-two 与四终端](PLANAR-RANK-TWO-AND-FOUR-MATCHING-MIMICKING.md)、[固定秩及局部块](PLANAR-FIXED-RANK-AND-BLOCK-MATCHING-MIMICKING.md)、[不交叉弦分解](PLANAR-UNCROSSED-CHORD-TROPICAL-MATCHING-SPLIT.md)：后一构造的最坏见证查找仍需指数次状态 oracle。
- [平面正性障碍](PLANAR-MATCHING-POSITIVITY-OBSTRUCTIONS.md) 与 [pair-clone 障碍](MATCHING-MIMICKING-PAIR-CLONE-OBSTRUCTION.md)：限制简单代理结构，非一般算法下界。

一般非二分平面图及一般图的多项式大小精确 weighted mimicking 问题没有在这些稿件中解决。
