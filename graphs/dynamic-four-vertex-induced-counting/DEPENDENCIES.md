# 依赖、文献与范围

## 本专题的两个结果

1. [PROOF.md](PROOF.md) 是动态非诱导菱形计数的独立数学证明：一般无向简单图、从空图开始、在线任意单边插删、确定性最坏 \(\widetilde O((m+1)^{2/3})\) 更新。支持指定现存边的菱形数查询，总数查询 \(O(1)\)。只用确定性稀疏字典、持久化节点、逐端口标签改变和实际的双缓冲调度。没有矩阵乘法依赖；没有要求两端标签相同，也没有将整行三元组一次删除的假设。
2. [INDUCED-FOUR-VERTEX.md](INDUCED-FOUR-VERTEX.md) 是依赖这些非诱导计数的常数大小转换定理。它没有重新证明四元团或四元环算法，也不把诱导菱形误当作非诱导菱形。四顶点数 \(n<4\) 时全部目标值为零。

整数计数按 \(O(\log n)\) 位字长的 word-RAM 或同等精确整数算术计费；\(\widetilde O\) 隐去相关多对数因子。菱形的空间和重建释放预算见完整证明。诱导计数同时维护常数个独立结构，空间为多项式；不宣称线性空间。图从空图开始，顶点集合固定，未预先提供边数上界。

## 诱导计数的确切仓库内依赖

| 非诱导模式 | 采用的证明与复杂度 |
|---|---|
| 三叉星，以及非连通模式 | 本专题的度数公式、三角形及指定边集计数恒等式；无需额外图算法 |
| 三角形、三边简单路径 | [动态局部子图计数](../dynamic-local-subgraph-counting/TRIANGLE-PAW-P3.md)，\(\widetilde O(\sqrt{m+1})\) 最坏更新 |
| paw | [同一证明](../dynamic-local-subgraph-counting/TRIANGLE-PAW-P3.md)，\(\widetilde O((m+1)^{0.603})\)；其公共邻居结构见 [PROOF](../dynamic-local-subgraph-counting/PROOF.md)，带动态点权为 \(0.570\) |
| 四元环 | [完整基础证明](../dynamic-four-cycle-counting/PROOF.md)，\(\widetilde O((m+1)^{0.603})\) 最坏更新，只用 2025 矩形乘法界 |
| 菱形 | [本专题证明](PROOF.md)，\(\widetilde O((m+1)^{2/3})\) 最坏更新 |
| 四元团 | [基础证明](../dynamic-four-clique-counting/PROOF.md) + [独立内部阈值改进](../dynamic-four-clique-counting/PIVOT-SPLIT-ADDENDUM.md)，\(\widetilde O((m+1)^{0.940})\) 最坏更新 |

全部上述全图计数查询为 \(O(1)\)。每个结构独立处理同一合法在线修改序列，不依赖跨结构内部标签一致。11 类诱导子图只附加固定上三角整数矩阵的转换；最坏更新时间取最大值 \(0.940\) 指数。

快乘依赖为 [Alman、Duan、Vassilevska Williams、Xu、Xu、Zhou，More Asymmetry Yields Faster Matrix Multiplication](https://arxiv.org/html/2404.16349v2)，SODA 2025，Table 1（[会议论文](https://doi.org/10.1137/1.9781611978322.63)）。矩形界 \(\omega(1,1,1)\le2.371339\)、\(\omega(1,1.5,1)\le2.794633\)、\(\omega(1,2,1)\le3.250035\) 及其插值已在相应的仓库内证明中使用。尽管另一些专题有依赖 Uznański 2026 预印本的 \(0.589\) 改进，**本专题 \(0.940\) 的全部依赖只用上述 2025 已发表界**。

## 相关文献与结论范围

- Hanauer, Henzinger, Hua, [Fully Dynamic Four-Vertex Subgraph Counting](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.SAND.2022.18), SAND 2022；[完整版本](https://arxiv.org/html/2106.15524)，Lemmas 16–17 给出非诱导菱形的 \(O(m^{2/3})\) 摊还更新和边局部查询，Theorem 21 给出相关诱导四顶点模式的组合算法条件下界。
- Hanauer, Heck, Henzinger, Sidl, [Fully Dynamic Triangle and 4-Vertex Subgraph Counting: From Theory to Practice and Back Again](https://arxiv.org/abs/2610.29776)；[作者机构 PDF](https://eprints.cs.univie.ac.at/8829/1/Fully_Dynamic_Triangle_ALENEX2027.pdf)，Appendix A.9, Table A.2, Corollary A.9。其 HHH 晚重平衡方法对菱形仍有 \(O(m)\) 的最坏更新界。本专题的 \(2/3\) 结果改进的是此最坏界，而不是声称优于 SAND 2022 的摊还指数。
- Assadi, Shah, [An Improved Fully Dynamic Algorithm for Counting 4-Cycles in General Graphs using Fast Matrix Multiplication](https://arxiv.org/abs/2504.10748)，2025；矩阵乘法突破四元环经典指数的背景与条件下界讨论。

诱导子图的 \(m^{1-\varepsilon}\) 条件下界只针对所述的组合算法模型；本专题的 \(0.940\) 上界通过代数四元团等算法获得，未声称推翻其组合条件下界。当前不声称菱形达到次 \(2/3\) 的摊还指数，或证明任意动态算法的下界。文献比较未声称穷尽所有先前研究。

## 测试

[test_diamond.py](test_diamond.py) 与 [test_induced.py](test_induced.py) 仅依赖 Python 标准库。前者用小图完整枚举对照每次菱形计数和三张端口计数表，覆盖端口晋升、重复角色去重、异步建表顺序及实际阶段回放；后者遍历所有 64 张有标号四顶点图、得到 11 个无标号类型，核对转换矩阵及随机变化图上的全部诱导计数。检查记录分别为 [TESTS.log](TESTS.log) 和 [INDUCED-TESTS.log](INDUCED-TESTS.log)。

测试用直接整数计算和逻辑保存的邻接快照代替了渐近数据结构的工程实现；最坏时间由数学证明中的实际步骤和预算给出。本文不是完整 Lean 证明或同行审查声明。
