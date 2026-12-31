# 欧氏圆盘与球的动态覆盖

## 问题是什么

平面上有一组固定的红点，另有一组可以动态插入、删除的蓝色圆盘（三维时为球）。我们关心红点被蓝色圆盘覆盖的情况，例如覆盖计数，或者是否全部被覆盖。

与之相关的是 Hausdorff 距离。从红点到蓝点的 Hausdorff 距离，就是最小的半径 r，使得以每个蓝点为圆心、半径为 r 的圆盘能盖住全部红点。所以求数值 Hausdorff 距离，相当于做阈值可变的全覆盖判定。

## 主要结果

**二维同半径圆盘的覆盖计数**

- [条件下界](PLANAR-CONGRUENT-DISK-COVERAGE-COUNT-LOWER.md)：红点固定、蓝圆盘动态变化时，在普通 OMv 假设下，更新与查询有根号量级的条件下界。
- [平方根更新、常数查询](PLANAR-DISK-COVERAGE-COUNT-UPPER.md)：这一上界是几何划分树的直接增广。

**二维精确 Hausdorff**

- [条件下界](PLANAR-EXACT-HAUSDORFF-LOWER.md)：红点固定、蓝点动态变化时，数值 Hausdorff（或可变阈值的全覆盖）有条件下界。
- 不声称二维固定半径的布尔全覆盖也有下界。

**三维固定半径球的覆盖与 Hausdorff**

- [条件下界](3D-DYNAMIC-HAUSDORFF-BALL-COVERAGE-LOWER.md)：同半径的全覆盖与计数，也有相应的 OMv 条件下界。
- 可变半径的连续并量推论，以及固定红点最大深度的近似下界，在主稿中分别注明。

**双侧动态的半在线二维 Hausdorff**

- [上界](PLANAR-SEMI-ONLINE-HAUSDORFF-UPPER.md)：对任意常数 \(\delta>0\)，精确求解的期望摊还时间为 \(O(N^{3/4+\delta})\)。
- 这是对已知同阶界的独立推导，不是新的渐近上界。

## 适用范围

这里讨论的是欧氏圆盘和球，不能与轴对齐、尺寸可比的正方形的离散覆盖模型混为一谈。

静态三维 Hausdorff 的近线性算法见 [三维阈值几何](../../3d-threshold-geometry/README.md)。
