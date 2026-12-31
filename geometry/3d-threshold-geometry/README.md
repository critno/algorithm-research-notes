# 三维精确距离统计与隐式几何图优化

## 问题与意义

**输入。** 输入是三维空间中的一组红点和一组蓝点，坐标为任意实数，另给一个距离阈值。

**阈值图。** 若一对红蓝点的距离不超过阈值（闭阈值）或严格小于阈值（严格阈值），就在它们之间连一条边，得到双色阈值图。

**难点。** 这张图只由点集和阈值隐式给出，但边数可能多达 \(\Theta(n^2)\)。例如所有点都落在一个直径小于阈值的小球里时，每一对红蓝点都相连。

因此，即使能快速判定是否存在近点对，也不能自动做到下面几件事：

- 在近线性时间内报告所需的全部边；
- 为所有点求出阈值内的近邻；
- 在整张图上做优化。

**方法。** 本组工作以 Cheng–Mo–Ding 2026 年 12 月三维 BCP/EMST 的几何结构为基础，结合了稀疏抽样、单侧 witness、输出敏感计费与图优化。

**记号。** 下文 \(k\) 表示输出的点对数。“Las Vegas 期望”指答案总是正确，运行时间按期望计。

## 结果（按建议阅读顺序）

### 1. 近点对报告与最短 top-\(k\)

坐标为任意实数，在严格阈值或闭阈值下，报告全部双色近点对。

精确 capped reporting 和最短 \(k\) 对两个问题，都是 Las Vegas 期望 \(\widetilde O(n+k)\)。

相关文件：[报告主证明](3D-OUTPUT-SENSITIVE-NEAR-PAIR-REPORTING.md)、[中文导读](3D-OUTPUT-SENSITIVE-NEAR-PAIR-REPORTING-CN.md)、[top-k](3D-CAPPED-REPORTING-TOP-K-NEAREST.md)。

### 2. 最远 top-\(k\)

坐标为任意实数，可处理双色点对或单色无序对。算法是确定性的，精确求解，用时 \(\widetilde O(n+k)\)。

[证明](3D-DETERMINISTIC-TOP-K-FARTHEST-PAIRS.md)

### 3. Hausdorff 距离与阈值图连通性

给定共同半径，为每个红点找到一个合法的蓝点，或确认不存在。在此基础上可以精确求出：

- 单向、双向和 partial Hausdorff 距离；
- 双色阈值图的连通分量和生成森林；
- 瓶颈生成树和分量半径。

以上均为 Las Vegas 期望 \(\widetilde O(n)\)。

注意：这不是求出所有点各自精确最近邻的定理。

相关文件：[主证明](3D-ONE-SIDED-WITNESS-HAUSDORFF.md)、[中文导读](3D-ONE-SIDED-WITNESS-HAUSDORFF-CN.md)、[瓶颈优化](3D-BICHROMATIC-BOTTLENECK-OPTIMIZATION.md)。

### 4. 阈值图上的匹配

- [有序 witness 与极大匹配](3D-ORDERED-WITNESS-MAXIMAL-MATCHING.md)：期望近线性。
- [最大匹配 FPTAS](3D-THRESHOLD-MATCHING-FPTAS.md)：Las Vegas 期望 \(\widetilde O(n/\epsilon^4)\)，输出由真实合规边构成的 \((1-\epsilon)\) 近似匹配。
- 扩展与导读：[点权扩展](3D-THRESHOLD-MATCHING-WEIGHTED-RELATED.md)、[顶点覆盖证书](3D-THRESHOLD-MATCHING-PRIMAL-DUAL-COVER.md)、[中文导读](3D-THRESHOLD-MATCHING-FPTAS-CN.md)。

### 5. 任意实容量运输

[最大运输量 FPTAS](3D-CAPACITATED-TRANSPORTATION-FPTAS.md)：Las Vegas 期望 \(\widetilde O(n/\epsilon^4)\)。输出包括两部分：

- 一个 \((1-\epsilon)\) 最优的真实可行流；
- 一个 \((1+\epsilon)\) 覆盖证书。

另见：[中文导读](3D-CAPACITATED-TRANSPORTATION-FPTAS-CN.md)、[非负加性利润扩展](3D-CAPACITATED-PROFIT-TRANSPORTATION.md)。

### 6. 硬距离限制下的双准则最小费用运输

目标是完成指定流量 \(F\)，并且每条实际使用的边始终满足原半径。

输出的流量至少 \((1-\epsilon)F\)，且不超过 \(F\)；费用不超过 \((1+\epsilon)\operatorname{OPT}\)。这里 \(\operatorname{OPT}\) 是完成全部 \(F\) 的最优费用。

运行时间为 Las Vegas 期望 \(\widetilde O(n\operatorname{poly}(1/\epsilon))\)，适用于加性、欧氏及平方成本。

本结果未解决完整供需下的精确最小费用流。

相关文件：[主证明](3D-HARD-RADIUS-BICRITERIA-MINCOST.md)、[中文导读](3D-HARD-RADIUS-BICRITERIA-MINCOST-CN.md)。

## 范围说明

本目录的多个推论共用同一套 witness 与报告原语，相应的证明只保留一份。

这里未声称这些输出敏感结果都是确定性的，也未声称解决了一般的在线三维图优化。
