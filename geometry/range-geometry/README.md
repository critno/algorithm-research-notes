# 动态矩形区间几何查询

## 摘要

给定动态二维点集，每次查询一个轴对齐矩形，只使用其中的活跃点求几何最优值。该模型不能直接用全局最近点对、全局凸包或全局几何极值替代；矩形可覆盖多个动态 canonical blocks，且其合并常常不是一个标量运算。

## 主要定理

- **最小包围圆（SED）：** 任意实坐标精确确定性，近线性空间、polylog 摊还插删、最坏 \(O(\log^5N(\log\log N)^2)\) 查询。[基本证明](DYNAMIC-RANGE-SED-AFFINE-PARAMETRIC.md)，[并行参数搜索加强](DYNAMIC-RANGE-SED-PARALLEL-REFINEMENT.md)。
- **凸包面积、周长、严格极点数：** 任意实坐标，确定性 \(O(\log^4N)\) 摊还插删、\(O(\log^2N)\) 最坏 aggregate 查询、\(O(N\log^2N)\) 空间；输出 \(h\) 个严格极点的时间为 \(O(\log^2N+h)\)。[基本证明](DYNAMIC-RANGE-HULL-AGGREGATES.md)，[双对数查询加强](DYNAMIC-RANGE-HULL-LOG2-REFINEMENT.md)。
- **最近点对（无色）：** [多项式 spread](POLYNOMIAL-SPREAD-DYNAMIC-PLANAR-RCP.md) 下任意实坐标精确 polylog 更新查询、近线性空间；spread 无界时 [通用权衡](DYNAMIC-PLANAR-RANGE-CLOSEST-PAIR.md) 为确定性 \(\widetilde O(N/B)\) 最坏更新、\(\widetilde O(B)\) 查询、近线性空间。预先固定半径的精确存在/报告查询 [固定阈值结构](DYNAMIC-FIXED-THRESHOLD-PLANAR-RCP.md) 不需要 spread，polylog 摊还更新及 polylog 最坏查询，报告 \(k\) 对 \(\widetilde O(k+1)\)。
- **双色最近点对：** [精确动态权衡](DYNAMIC-PLANAR-COLORED-RANGE-CP-UPPER.md)，摊还更新 \(\widetilde O(N/B)\)、最坏查询 \(\widetilde O(B)\)、空间 \(\widetilde O(N^2/B)\)。\(B=\sqrt N\) 达到根号时间；空间超线性。
- **静态区间近点对报告及 top-\(k\)：** [完整证明](PLANAR-RANGE-PAIR-REPORTING-TOPK.md)，任意阈值精确报告、最短 \(k\) 对，\(\widetilde O(k+1)\) 查询。

以上都是精确算法，不要求数值近似。困难性（二维直径的 word RAM 改造、二维宽度与双色最近点对、三维无色最近点对的 min/max-plus 或 OMv 归约）独立整理于 [区间几何下界](../research-notes/range-lower-bounds/README.md)，不能当作无条件下界。各稿明确区分既有静态技术与动态推广。
