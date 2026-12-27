# 三维精确距离统计与隐式几何图优化

## 摘要与重要性

三维点集的双色阈值图可能稠密到 \(\Theta(n^2)\) 条边。即使只能快速判定是否有近点对，也不能自动做到近线性报告全部所需的边、求所有点的阈值近邻或优化整个图。本组工作以 Cheng–Mo–Ding 2026 年 12 月三维 BCP/EMST 的几何结构为基础，把稀疏抽样、单侧 witness、输出敏感计费与图优化组合起来。

## 定理及阅读顺序

1. **近点对报告与最短 top-\(k\)：** 任意实坐标，严格或闭阈值下的双色近点对全部报告；精确 capped reporting 及最短 \(k\) 对均为 Las Vegas 期望 \(\widetilde O(n+k)\)。[报告主证明](3D-OUTPUT-SENSITIVE-NEAR-PAIR-REPORTING.md)，[中文导读](3D-OUTPUT-SENSITIVE-NEAR-PAIR-REPORTING-CN.md)，[top-k](3D-CAPPED-REPORTING-TOP-K-NEAREST.md)。
2. **最远 top-\(k\)：** 任意实坐标、双色或单色无序对，确定性精确 \(\widetilde O(n+k)\)；[证明](3D-DETERMINISTIC-TOP-K-FARTHEST-PAIRS.md)。
3. **Hausdorff 和阈值图连通性：** 给定共同半径为每个红点找到一个合法蓝点或确认不存在，精确单向/双向/partial Hausdorff、双色阈值图的连通分量和生成森林，以及瓶颈生成树和分量半径，均为 Las Vegas 期望 \(\widetilde O(n)\)。[主证明](3D-ONE-SIDED-WITNESS-HAUSDORFF.md)、[中文导读](3D-ONE-SIDED-WITNESS-HAUSDORFF-CN.md)、[瓶颈优化](3D-BICHROMATIC-BOTTLENECK-OPTIMIZATION.md)。这不是求出所有点各自精确最近邻的定理。
4. **阈值图匹配：** [有序 witness 与极大匹配](3D-ORDERED-WITNESS-MAXIMAL-MATCHING.md) 期望近线性；[最大匹配 FPTAS](3D-THRESHOLD-MATCHING-FPTAS.md) Las Vegas 期望 \(\widetilde O(n/\epsilon^4)\)，真实合规边构成 \((1-\epsilon)\) 近似；[点权扩展](3D-THRESHOLD-MATCHING-WEIGHTED-RELATED.md)、[顶点覆盖证书](3D-THRESHOLD-MATCHING-PRIMAL-DUAL-COVER.md)、[中文导读](3D-THRESHOLD-MATCHING-FPTAS-CN.md)。
5. **任意实容量运输：** [最大运输量 FPTAS](3D-CAPACITATED-TRANSPORTATION-FPTAS.md)，Las Vegas 期望 \(\widetilde O(n/\epsilon^4)\)，\((1-\epsilon)\) 最优真实可行流及 \((1+\epsilon)\) 覆盖证书；[中文导读](3D-CAPACITATED-TRANSPORTATION-FPTAS-CN.md)，[非负加性利润扩展](3D-CAPACITATED-PROFIT-TRANSPORTATION.md)。
6. **硬距离限制的双准则最小费用运输：** 目标是完成指定流量 \(F\)，每条实际边始终满足原半径。输出流量至少 \((1-\epsilon)F\) 且不超过 \(F\)，费用不超过 \((1+\epsilon)\operatorname{OPT}\)，其中 \(\operatorname{OPT}\) 为完整 \(F\) 的最优费用。Las Vegas 期望 \(\widetilde O(n\operatorname{poly}(1/\epsilon))\)，适用加性、欧氏及平方成本。[主证明](3D-HARD-RADIUS-BICRITERIA-MINCOST.md)、[中文导读](3D-HARD-RADIUS-BICRITERIA-MINCOST-CN.md)。未解决完整供需的精确最小费用流。

本目录的多个推论共享同一 witness 和报告原语，所需证明仅保留一份。未声称这些输出敏感结果都是确定性的，亦未声称一般在线三维图优化。
