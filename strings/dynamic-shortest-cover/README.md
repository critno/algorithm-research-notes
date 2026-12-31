# 完全动态最短覆盖串

[边界与全部覆盖长度复验](dynamic-cover-borders-test.py)。[此前文献](https://ir.cwi.nl/pub/34451/34451.pdf)讨论完全动态未解决版本与裸 PILLAR 下界。

| 问题 | 主要结果 | 证明与参考测试 |
| --- | --- | --- |
| 最短覆盖串（quasiperiod） | 单字符插删改，确定性最坏 \(\widetilde O(K)\) 更新，任意长 \(m\) 的当前子串查询 \(\widetilde O(1+m/K)\)，近线性空间；全部长度可用对数个等差数列表示。 | [证明](PROOF.md) · [测试](dynamic-cover-test.py) · [日志](dynamic-cover-test.log) |

研究日期：2026 年 12 月 31 日。数学研究稿；参考代码仅验证构造和答案，不是已实现的快速数据结构或同行评审证明。

[返回分类](../README.md)
