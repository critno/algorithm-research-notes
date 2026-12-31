# 快速多项式和集合幂级数运算

[统一子集卷积](Uniform-Subset-Convolution.md)；[同素数幂边长多元截断乘法](Common-Prime-Power-Truncated-Multiplication.md)。不是任意域一般模复合近线性算法。

| 问题 | 主要结果 | 证明与参考测试 |
| --- | --- | --- |
| 任意域 Taylor shift | 确定性统一实际算法 \(O(n\log^{1/2+\varepsilon}n)\)，线性空间；区分已知电路界与程序构造。 | [证明](Uniform-Arbitrary-Field-Multiply-Taylor-Shift.md) · [测试](check_local_identities.py) · [日志](check_local_identities.log) |
| 小素域子集卷积 | \(p\le k^{O(1)}\)，标准 word-RAM 确定性 \(O_\varepsilon(2^k k^\varepsilon)\)，固定素域线性字空间。 | [证明](Near-Linear-Word-RAM-Subset-Convolution.md) · [测试](check_packed_subset.py) · [日志](check_packed_subset.log) |
| 集合幂级数复合与幂投影 | 同一小素域模型 \(O_\varepsilon(2^k k^\varepsilon+m)\)，固定元数多变量亦适用。 | [证明](Near-Linear-Set-Series-Composition-Projection.md) · [测试](check_set_series_composition_projection.py) · [日志](check_set_series_composition_projection.log) |

研究日期：2026 年 12 月 31 日。数学研究稿；参考代码仅验证构造和答案，不是已实现的快速数据结构或同行评审证明。

[返回分类](../README.md)
