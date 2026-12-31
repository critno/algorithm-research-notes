# 精确实权匹配 Mimicking 网络

## 问题

输入是一张图，边费用可以是任意实数，其中 \(k\) 个顶点被指定为终端。目标是换一张尽量小的图（mimicking 网络），使得从终端看，两张图的匹配行为完全一致。具体要求有三条：

- 对终端的每个子集，保留覆盖该子集的最优匹配费用；不可行时，费用记为无穷。
- 所有费用允许整体相差同一个加性常数。
- 在小图上得到的解，可以还原成原图中相应的匹配见证。

## 为什么值得研究

终端可以看作一块子图与外界相连的接口。如果把这块子图换成只保留接口行为的小图，所有最优值都不会改变，问题却变小了。

难点在于要求是精确的。\(k\) 个终端有 \(2^k\) 个子集，每个子集对应的最优费用都必须准确保留，只允许整体相差一个统一的常数。例如，四个终端共有 16 个子集；下面第一个结果表明，一般图在这种情形下至多用十个点就够了。

## 结果

### 一般图：四终端与 rank-two

- 一般图中有四个终端时，压缩后至多十个点。
- 经过 twist 之后，如果只允许空集和二元素集合，压缩后的点数和边数为 \(O(k)\)。

详见[四终端与 rank-two](WEIGHTED-MATCHING-MIMICKING-FOUR-AND-RANK-TWO.md)。

### 树宽二

给定树分解时，任意 \(k\) 个终端都能压缩到 \(O(k+1)\) 个点和边，构造只需线性时间。

详见[树宽二的精确压缩](TREEWIDTH-TWO-WEIGHTED-MATCHING-MIMICKING.md)。

### 圆盘平面二分图

压缩后有 \(O(k^2)\) 个顶点和边，并且保留终端的循环顺序和原来的二分着色。

详见[圆盘平面二分图](PLANAR-BIPARTITE-WEIGHTED-MATCHING-MIMICKING.md)。

### 平面图上的其他构造

- [平面 rank-two 与四终端](PLANAR-RANK-TWO-AND-FOUR-MATCHING-MIMICKING.md)
- [固定秩及局部块](PLANAR-FIXED-RANK-AND-BLOCK-MATCHING-MIMICKING.md)
- [不交叉弦分解](PLANAR-UNCROSSED-CHORD-TROPICAL-MATCHING-SPLIT.md)：这一构造在最坏情况下，查找见证仍需要指数次状态 oracle。

### 障碍

[平面正性障碍](PLANAR-MATCHING-POSITIVITY-OBSTRUCTIONS.md)和 [pair-clone 障碍](MATCHING-MIMICKING-PAIR-CLONE-OBSTRUCTION.md)说明，某些简单的代理结构行不通。它们只限制这些特定的结构，不是一般算法的下界。

## 尚未解决的问题

对于一般的非二分平面图和一般图，是否存在多项式大小的精确加权 mimicking 网络？这些稿件没有解决这个问题。
