# 动态矩形区间几何查询

## 问题

维护平面上一个动态点集，支持在线插入和删除。每次查询给出一个轴对齐矩形，只用矩形内的活跃点，求一个几何最优值。例如：

- 最小包围圆；
- 凸包面积；
- 最近点对。

难点在于全局答案帮不上忙。比如全局最近点对的两点都在矩形外，它对这次查询就毫无用处。全局凸包、全局几何极值也是一样。

常规思路是把矩形拆成若干动态规范块（canonical blocks），一个矩形可能覆盖多个块。但各块的答案往往不能像求和或取最小值那样直接合并：

- 两块并起来的最近点对，可能一点在左块、一点在右块；
- 凸包面积也不是各块面积之和。

## 主要结果

以下都是精确算法，不需要数值近似。

### 最小包围圆（SED）

坐标可以是任意实数，算法精确、确定性：

- 近线性空间；
- polylog 摊还插入和删除；
- 最坏 \(O(\log^5N(\log\log N)^2)\) 查询。

证明：[基本证明](DYNAMIC-RANGE-SED-AFFINE-PARAMETRIC.md)，[并行参数搜索加强](DYNAMIC-RANGE-SED-PARALLEL-REFINEMENT.md)。

### 凸包面积、周长与严格极点数

坐标可以是任意实数，算法确定性：

- \(O(\log^4N)\) 摊还插删；
- 面积、周长、严格极点数等聚合量，最坏查询 \(O(\log^2N)\)；
- 空间 \(O(N\log^2N)\)；
- 输出 \(h\) 个严格极点，用时 \(O(\log^2N+h)\)。

证明：[基本证明](DYNAMIC-RANGE-HULL-AGGREGATES.md)，[双对数查询加强](DYNAMIC-RANGE-HULL-LOG2-REFINEMENT.md)。

### 最近点对（无色）

结果取决于点集的 spread，即点间最大距离与最小距离之比。这里 \(B\) 是可调的权衡参数。

- **多项式 spread。** 见[多项式 spread](POLYNOMIAL-SPREAD-DYNAMIC-PLANAR-RCP.md)。坐标可以是任意实数，精确求解，polylog 更新与查询，近线性空间。
- **spread 无界。** [通用权衡](DYNAMIC-PLANAR-RANGE-CLOSEST-PAIR.md)是确定性的：最坏更新 \(\widetilde O(N/B)\)，查询 \(\widetilde O(B)\)，近线性空间。
- **半径预先固定。** [固定阈值结构](DYNAMIC-FIXED-THRESHOLD-PLANAR-RCP.md)支持精确的存在性查询与报告查询，不需要 spread 假设：
  - polylog 摊还更新；
  - polylog 最坏查询；
  - 报告 \(k\) 对用时 \(\widetilde O(k+1)\)。

### 双色最近点对

点分红、蓝两色，查询矩形内最近的红蓝点对。[精确动态权衡](DYNAMIC-PLANAR-COLORED-RANGE-CP-UPPER.md)给出：

- 摊还更新 \(\widetilde O(N/B)\)；
- 最坏查询 \(\widetilde O(B)\)；
- 空间 \(\widetilde O(N^2/B)\)。

取 \(B=\sqrt N\) 时达到根号时间，但空间是超线性的。

### 静态区间近点对报告与 top-\(k\)

点集不变。[完整证明](PLANAR-RANGE-PAIR-REPORTING-TOPK.md)给出两种查询，用时都是 \(\widetilde O(k+1)\)：

- 对任意阈值，精确报告矩形内的近点对；
- 报告矩形内最短的 \(k\) 对。

## 条件困难性

困难性结果独立整理于[区间几何下界](../research-notes/range-lower-bounds/README.md)，包括：

- 二维直径的 word RAM 改造；
- 二维宽度与双色最近点对；
- 三维无色最近点对的 min/max-plus 或 OMv 归约。

这些都不能当作无条件下界。

各稿明确区分了既有的静态技术与动态推广。
