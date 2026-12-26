# 动态有序范数路径（Dynamic Ordered-Norm Paths）

## 摘要

固定一个有向图与起点、终点，在线修改单条边的非负实权。对路径 \(P\)，将经过的边权从大到小排序为 \(w_{(1)},w_{(2)},\ldots\)。考虑 \(\operatorname{Top}_k(P)=\sum_{i=1}^k w_{(i)}\)，或更一般的固定有序权重范数 \(\Phi_\lambda(P)=\sum_i\lambda_iw_{(i)}\)，其中系数非负、单调不增，短路径补零。目标是动态维护所有路径中最小的目标值。另一个相关但不同的问题，是按整条排序序列的字典序选出最优路径。

## 引言与重要性

普通最短路（求和）和瓶颈路（求极值）有成熟的动态算法；一旦目标换成前若干大权值之和，局部答案不再能直接用一个标量合并。这个项目给出了精确算法、近似算法及条件困难性之间的分界，也提供了可推广到有限状态树形优化的工具。

## 主结论

1. **Top-2 精确算法与条件最优性。** 固定拓扑、常数树宽、给定分解、固定 \(s,t\)，确定性近线性空间预处理，更新 \(O_w(B\log(B+2))\)，标量查询 \(O_w((1+N/B)\log(B+2))\)。取 \(B=\Theta(\sqrt N)\) 得到平方根界。普通 OMv 猜想下，在固定有向两端串并联图、四边长路径、非负小整数权上，同时严格优于平方根指数不可能；固定 \(k\ge2\) 也继承下界。对于 \(B=N^\alpha\)、\(0<\alpha\le1/2\)，相应不对称权衡指数亦有 OMv 限定。
2. **固定有序加权范数的分类。** 纯求和与纯最大值可做多对数动态更新。其他固定非负单调有理系数序列，在普通 OMv 假设下具有上述平方根条件障碍。该分类不声称涵盖任意对称范数、依赖图规模的系数或不可计算实常数。
3. **任意 k 的确定性近似。** 对固定两端串并联图（也有固定有限状态树形 DP 推广），在线任意 \(k\) 查询支持 \((1+\varepsilon)\) 近似，更新多对数乘精度相关因子，标量查询为压缩轮廓的对数时间。没有数值范围或固定权值字母表假设；不等同于精确 Top-k。
4. **扩展。** 固定 \(k\ge3\) 的精确动态 Top-k 包含 min-plus 矩阵乘法的明确无条件归约；某些串联模块及并联独立链结构有更快精确算法。任意有界树宽图上固定 \(k\ge3\) 的平方根精确上界仍未闭合。另有字典序瓶颈问题：严格全序边键下可在多对数时间更新；真实数值并列需更细处理。全选中边集的 rank/select 查询有独立的完整 OMv 条件权衡。相关比值、最小均值及静态阈值轮廓作为技术配套。

## 完整证明

- [Top-2 主定理](DYNAMIC-TOP2-BOUNDED-TREEWIDTH-OMV.md)
- [有序范数分类](DYNAMIC-ORDERED-NORM-DICHOTOMY.md)
- [动态任意 k 近似](DYNAMIC-TOPK-APPROXIMATE-HINGE-PROFILE.md)
- [静态阈值与有限状态基础](BOUNDED-TREEWIDTH-TOPK-HINGE-PATH.md)
- [精确 Top-k 特殊结构](DYNAMIC-TOPK-SERIAL-COLORED-INTERVAL.md)
- [固定 k≥3 的 min-plus 归约](DYNAMIC-TOP3-MINPLUS-REDUCTION.md)
- [增长 k 与最小均值的 OMv 下界](DYNAMIC-TOPK-MINMEAN-OMV-LOWER.md)
- [比值路径与循环的精确轮廓](DYNAMIC-EXACT-RATIO-MACRO-PROFILES.md)
- [字典序瓶颈的动态维护](DYNAMIC-LEX-BOTTLENECK-BOUNDED-WIDTH.md)
- [字典序瓶颈 rank/select](DYNAMIC-LEX-BOTTLENECK-RANK-SELECT.md)
- [输出敏感的字典序瓶颈 SSSP 树](DYNAMIC-LEX-SSSP-OUTPUT-SENSITIVE.md)

## 精确限定

所有主上界中的拓扑、宽度分解和边归属固定，并非任意边插删或动态图重分解算法。\(N=|V|+|E|\)，隐藏常数或对数见各文。OMv 下界是条件结论，不是无条件下界；min-plus 归约不以传统 APSP 猜想为前提，与近期算法纪录的比较需看计算模型，涉及的新预印本声明在正文中区分。随机指纹的真实并列字典序算法是 Monte Carlo，不能与确定性严格键版本混淆。证明文本保留具体文献及计算模型说明。

