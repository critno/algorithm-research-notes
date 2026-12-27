# 动态 Skyline 与点覆盖统计

## 摘要

Skyline 是没有被其他点在所有坐标上同时支配的极大点集合。在线点插删可使大量极大点同时出现或消失，因此显式维持所有输出不一定合适。另一个相关问题是维护动态红点中被动态蓝盒覆盖的权重和，它要求支持双侧修改与几何覆盖的重复计数。

## 最强结果

| 模型 | 确切复杂度 |
|---|---|
| 奇数维 \(d=2k-1\) 全在线 Skyline 计数 | 确定性 \(\widetilde O(N^{1-1/k})\) 摊还更新，\(O(1)\) 查询、近线性空间；匹配 Jin–Xu 对应的条件下界。见 [证明](DETERMINISTIC-FULLY-ONLINE-SKYLINE-COUNTING.md)、[中文导读](DETERMINISTIC-FULLY-ONLINE-SKYLINE-COUNTING-CN.md)。 |
| 偶数维 \(d=2k\) 全在线 Skyline 计数 | 确定性 \(\widetilde O(N^{1-1/k})\) 摊还更新、\(O(1)\) 查询、近线性空间，尤其 \(d=4\) 根号。见 [独立完整证明候选](EVEN-SKYLINE.md)。 |
| 偶数维同向正交锥离散加权覆盖 | 动态红点数 \(m\)，蓝方 \(\widetilde O(m^{1-1/k})\) 摊还更新、红方 polylog、常数查询，依赖上项的相位引理。[证明](DYNAMIC-ORTHANT-WEIGHTED-RED-AGE-GROUPS.md)。 |
| 固定维可比尺寸盒子的混向离散覆盖 | 蓝方 \(\widetilde O(m^{(d-1)/(d+1)})\)、红方 polylog，常数查询；[全维证明](DYNAMIC-DISCRETE-KLEE-CONGRUENT-BOXES-ALL-D.md)。是红点覆盖权重，不是连续并体积。 |
| 二维可比尺寸矩形覆盖（含同尺寸正方形） | 任意动态加权红点、动态蓝矩形，确定性 polylog 摊还更新、\(O(1)\) 查询、近线性空间；[证明](DYNAMIC-PLANAR-COMPARABLE-SQUARE-KLEE-POLYLOG.md)。 |
| 可比尺寸平面矩形的浅深度直方图 | 阈值 \(T\)，\(\widetilde O((T+1)^4)\) 更新、\(\widetilde O((T+1)^2N)\) 空间、单项 \(O(1)\) 查询；[证明](DYNAMIC-PLANAR-SHALLOW-DEPTH-HISTOGRAM.md)。 |

普通矩形盒的最大覆盖深度、随机出现盒子的期望并量与连续三维立方体并仍须区别。见 [补充模型与条件下界](../research-notes/additional-geometry/README.md)。这里不宣称解决一般三维连续立方体并。
