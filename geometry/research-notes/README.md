# 几何补充结果与适用边界

本目录收录三类结果：

- 证明完整、但适用范围较窄的结论；
- 条件困难性结果；
- 与已知结果同阶的独立推导。

这些结果与主目录属于同一问题族，并保持对应关系。条件归约和已知工具的直接推论都不当作新的一般算法。

## 各专题

- [区间几何困难性](range-lower-bounds/README.md)：二维直径、宽度、双色最近点对，以及三维最近点对的精确模型归约。
- [欧氏圆盘/球覆盖与动态 Hausdorff 下界](euclidean-coverage/README.md)：分别注明固定红点、同半径和可变半径的情形；包含同阶上界的独立推导。
- [几何参数化与其他覆盖模型](additional-geometry/README.md)：固定全集的故障参数、固定凸面、最大深度、随机盒的并量，以及受限棱柱。
- [Hopcroft 结构化算法与固定嵌入障碍](hopcroft/README.md)：低次曲线、格点候选图，以及单次查询的维数限制。不声称在一般点线关联上突破 \(n^{4/3}\)。
- [动态一维任意覆盖长度](dynamic-arbitrary-radius-point-cover/README.md)
- [动态一维 Wasserstein 与秩配对代价](dynamic-wasserstein/README.md)
- [三维全局动态最小宽度](GLOBAL-WIDTH3-OMV.md)：即使坐标为整数、只做固定阈值的判定，在普通 OMv 假设下仍有平方根的条件下界；这一结果不需要区间过滤。
