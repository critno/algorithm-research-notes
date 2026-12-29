# 计算几何与动态几何数据结构

这里讨论实数几何中的精确算法，尤其是点集和线段的动态维护、范围查询以及几何优化。其他特例和探索见 [研究笔记](research-notes/README.md)。

## 主要结果

| 问题族 | 当前最强结论 |
|---|---|
| [高维离线偏序计数](offline-dominance-counting/README.md) | 固定 \(d\ge3\)，确定性 \(O_d(n\log^{d-2+2^{-(d-1)}}n)\) 时间、精确逐点计数；三维 \(O(n\log^{5/4}n)\)，另有增长维度的统一界。 |
| [四维动态最大内积](4d-mips/README.md) | 任意实数坐标，确定性精确查询及摊还插删 \(O(N^{1/3-\epsilon})\)，空间 \(O(N^{4/3-\epsilon})\)；显式 \(\epsilon=2^{-(2^{80}+100)}\)，最新量化稿待独立复核。推出三维欧氏最近邻同样的界，以及三维异色最近点对同阶的摊还更新。 |
| [动态最近邻与异色最近点对](dynamic-nearest-neighbor/README.md) | 二维精确确定性最坏 polylog 更新，最近邻 \(O(\log^2N)\) 查询、异色最近点对 \(O(1)\) 查询，线性空间。 |
| [三维静态欧氏 MST 与双色最近点对](3d-emst-bcp/README.md) | 任意实坐标确定性 \(n\operatorname{polylog}n\) 最坏时间。几何基础归于 Cheng–Mo–Ding 的 2026 年 12 月结果，新增确定化优化。 |
| [动态矩形区间查询](range-geometry/README.md) | 精确最小包围圆、凸包面积/周长/极点数、最近点对；分别给出 polylog 界、传播条件和一般坐标权衡。 |
| [动态 Skyline 与覆盖](skyline-and-coverage/README.md) | 固定维度全在线 Skyline 计数；四维根号更新、常数查询；动态红点/蓝盒的离散覆盖、平面可比尺寸矩形与浅深度统计。 |
| [三维阈值几何与运输](3d-threshold-geometry/README.md) | 输出敏感近点对和最远点对报告，近线性精确 Hausdorff，隐式阈值图上的最大匹配、运输 FPTAS 和硬半径双准则费用近似。 |
| [动态线段上包络](dynamic-segments/README.md) | 任意在线实数闭线段；单对数更新和查询的研究方案、局部证明及全局摊还分析。 |
