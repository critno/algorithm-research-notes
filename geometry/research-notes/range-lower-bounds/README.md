# 区间几何的精确计算归约

## 问题是什么

给定一个点集，每次查询给出一个范围，问落在范围内的点的某个几何量，例如直径、最小宽度或最近点对。动态版本还允许修改点集。

本目录给出这类问题的困难性：把精确的区间几何查询归约到已知的困难问题，例如集合相交、max-plus 或 min-plus 乘法，以及普通 OMv。

## 结果

- [平面区间直径的 word-RAM 归约](PLANAR-RANGE-DIAMETER-WORDRAM-MAXPLUS-OMV.md)：早期在实数 RAM 下使用指数半径的构造，这里改为多项式大小的整数坐标，从而得到集合相交、精确 max-plus 乘法和动态普通 OMv 的归约。这解决了早期论文提出的模型转换问题。
- [平面区间最小宽度](PLANAR-RANGE-WIDTH-MINPLUS-OMV.md)：对任意连续方向上的精确最小平行带宽，给出 min-plus 与动态 OMv 的归约。
- [平面双色区间最近点对](PLANAR-COLORED-RANGE-CP-MINPLUS-OMV.md)：精确的 min-plus 与动态 OMv 归约。
- [三维无色区间最近点对](3D-RANGE-CLOSEST-PAIR-LOWER.md)：同类的下界。

## 适用范围

- 所有动态结论都明确依赖普通 OMv 假设。
- 在指定模型下，它们限制的是更新指数与查询指数之和。
- 这些不是无条件下界，也不涉及一般的近似模型。

相应的上界见 [动态矩形区间几何](../../range-geometry/README.md)。
