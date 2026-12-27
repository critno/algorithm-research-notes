# 欧氏圆盘与球的动态覆盖

- [二维同半径圆盘的覆盖计数](PLANAR-CONGRUENT-DISK-COVERAGE-COUNT-LOWER.md)：固定红点、动态蓝圆盘，普通 OMv 的根号更新/查询条件下界；[平方根更新、常数查询](PLANAR-DISK-COVERAGE-COUNT-UPPER.md) 是几何划分树的直接增广。
- [二维精确 Hausdorff](PLANAR-EXACT-HAUSDORFF-LOWER.md)：固定红点与动态蓝点的数值 Hausdorff（或可变阈值全覆盖）的条件下界。不声称二维固定半径的布尔全覆盖下界。
- [三维固定半径球的覆盖与 Hausdorff](3D-DYNAMIC-HAUSDORFF-BALL-COVERAGE-LOWER.md)：同半径全覆盖/计数也有相应 OMv 条件下界；变半径连续并量推论和固定红点最大深度的近似下界在主稿中分别注明。
- [双侧动态半在线二维 Hausdorff](PLANAR-SEMI-ONLINE-HAUSDORFF-UPPER.md)：精确 \(O(N^{3/4+\delta})\) 期望摊还时间，对任意常数 \(\delta>0\)；这是已知同阶界的独立推导，而不是新渐近上界。

这些是欧氏盘/球，不能与轴对齐可比尺寸正方形的离散覆盖模型混同。静态三维 Hausdorff 的近线性算法见 [三维阈值几何](../../3d-threshold-geometry/README.md)。
