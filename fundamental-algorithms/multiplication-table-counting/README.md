# 乘法表的不同数值计数

[单值算法](multiplication-table-arrangement-proof.md) 保持 O(n) 字空间。

| 问题 | 主要结果 | 证明与参考测试 |
| --- | --- | --- |
| 全部乘法表前缀 | \(M(n)=|\{ij:1\le i,j\le n\}|\)，计算全部 \(M(1),\ldots,M(n)\)，确定性 \(O(n^2\exp(-\sqrt{\ln n}\ln\ln n/100))\)，\(n^{1+o(1)}\) 字空间。 | [证明](multiplication-table-tabulation-proof.md) · [测试](multiplication-table-tabulation-test.py) · [日志](multiplication-table-tabulation-test.log) |

研究日期：2026 年 12 月 31 日。数学研究稿；参考代码仅验证构造和答案，不是已实现的快速数据结构或同行评审证明。

[返回分类](../README.md)
