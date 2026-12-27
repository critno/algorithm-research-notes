# 加权拟阵交与动态有向树的重优化

- [两 graphic matroid 的一轮改善与验证](GRAPHIC-INTERSECTION-NEGATIVE-CYCLE-LEGALIZATION.md)：任意负交换环线性次数弦简化与合法化；结合 HLLZ 实权负长 SSSP 得 \(N^{1+o(1)}\) Las Vegas 最优性验证或一次严格改善，不承诺一般优化所需迭代次数。
- [缺陷自适应精确加权 graphic intersection](GRAPHIC-INTERSECTION-DEFECT-ADAPTIVE-WEIGHTED.md)：给独立最优基及 split，overlap defect \(d\)，时间 \(\widetilde O(N(1+d))\)；已知旧最优 split 的 \(t\) 权更新为同阶 \(t\)。适用于任意实权。
- [动态有向最小树与 quota tree](../../../graphs/minimum-cost-arborescence/LOCAL-DYNAMIC-ARBORESCENCE-WEIGHT-SPLIT.md)：可行序列上单弧修改、插删或单单位配额转移，一次截断反向 SSSP；top-tree 版本 \(O((p+1)\log(2N))\) worst-case，其中 \(p\) 是实际访问数，线性空间，值查询 \(O(1)\)。附独立 full-mode sub-sorting 版本、多弧单行更新与 rank-truncated graphic/partition 扩展；最坏 \(p\) 可线性。

[小实例检查](VERIFY-EXCHANGE-CYCLE.js) 与 [结果](TEST-RESULTS.txt) 不替代以上证明。普通静态最小有向树的其它研究仍见[原专题](../../../graphs/minimum-cost-arborescence/README.md)。
