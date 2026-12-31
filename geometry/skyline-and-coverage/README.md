# 动态 Skyline 与点覆盖统计

## 问题

### Skyline 计数

Skyline 是没有被其他点在所有坐标上同时支配的点，即极大点集合。

下面以坐标越大越好为例。二维点 \((1,3)\)、\((2,2)\)、\((3,1)\)、\((1,1)\) 中，\((1,1)\) 被 \((2,2)\) 支配，所以 Skyline 是前三个点。

- 插入 \((4,4)\) 后，它支配其余所有点，Skyline 只剩它一个。
- 再删去 \((4,4)\)，原来的三个极大点又同时出现。

可见在线插删会使大量极大点同时出现或消失，显式维护全部 Skyline 点不一定合适。本页维护的是 Skyline 的点数。

### 点覆盖统计

另一个相关问题如下：

- 红点带权，可以插入、删除；
- 蓝盒也可以插入、删除；
- 要维护被蓝盒覆盖的红点权重和。

难点有两处：两侧都会修改；一个红点可能同时被多个蓝盒覆盖，必须正确处理这种重复覆盖。

## 最强结果

| 模型 | 确切复杂度 |
|---|---|
| 奇数维 \(d=2k-1\) 全在线 Skyline 计数 | 确定性 \(\widetilde O(N^{1-1/k})\) 摊还更新，\(O(1)\) 查询，近线性空间。匹配 Jin–Xu 对应的条件下界。见 [证明](DETERMINISTIC-FULLY-ONLINE-SKYLINE-COUNTING.md)、[中文导读](DETERMINISTIC-FULLY-ONLINE-SKYLINE-COUNTING-CN.md)。 |
| 偶数维 \(d=2k\) 全在线 Skyline 计数 | 确定性 \(\widetilde O(N^{1-1/k})\) 摊还更新，\(O(1)\) 查询，近线性空间；\(d=4\) 时为根号。见 [独立完整证明](EVEN-SKYLINE.md)。这份证明仍待核查。 |
| 偶数维同向正交锥的离散加权覆盖 | 动态红点数为 \(m\)。蓝方 \(\widetilde O(m^{1-1/k})\) 摊还更新，红方 polylog，常数查询。依赖上一项（偶数维 Skyline）的相位引理。[证明](DYNAMIC-ORTHANT-WEIGHTED-RED-AGE-GROUPS.md)。 |
| 固定维、可比尺寸盒子的混向离散覆盖 | 蓝方 \(\widetilde O(m^{(d-1)/(d+1)})\)，红方 polylog，常数查询。[全维证明](DYNAMIC-DISCRETE-KLEE-CONGRUENT-BOXES-ALL-D.md)。统计的是红点覆盖权重，不是连续并的体积。 |
| 二维可比尺寸矩形覆盖（含同尺寸正方形） | 红点带权、可任意动态修改，蓝矩形也动态。确定性 polylog 摊还更新，\(O(1)\) 查询，近线性空间。[证明](DYNAMIC-PLANAR-COMPARABLE-SQUARE-KLEE-POLYLOG.md)。 |
| 可比尺寸平面矩形的浅深度直方图 | 阈值为 \(T\)。更新 \(\widetilde O((T+1)^4)\)，空间 \(\widetilde O((T+1)^2N)\)，单项查询 \(O(1)\)。[证明](DYNAMIC-PLANAR-SHALLOW-DEPTH-HISTOGRAM.md)。 |

## 不在本页范围内的问题

以下问题须与上面的结果区别开：

- 普通矩形盒的最大覆盖深度；
- 随机出现盒子的期望并量；
- 连续三维立方体并。

见 [补充模型与条件下界](../research-notes/additional-geometry/README.md)。这里不宣称解决一般三维连续立方体并。
