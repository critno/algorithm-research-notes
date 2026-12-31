# 乘法表的不同数值计数

研究日期：2026 年 12 月 31 日。

## 问题

把 \(1,\ldots,n\) 两两相乘，得到一张 \(n\times n\) 的乘法表。表中有很多重复的数。例如当 \(n\ge6\) 时，\(6\) 同时出现在 \(1\times6\)、\(2\times3\)、\(3\times2\)、\(6\times1\) 四个位置。表中不同数值的个数记为 \(M(n)=|\{ij:1\le i,j\le n\}|\)。

例如 \(n=3\) 时，表中出现的数是 \(1,2,3,4,6,9\)，所以 \(M(3)=6\)。同理，\(M(1)=1\)，\(M(2)=3\)。

难点在于去重。逐一列出所有乘积要处理约 \(n^2\) 个数对。要知道一个数是否已经出现过，就得判断它能否写成两个不超过 \(n\) 的因数之积。这里关心的是能否明显快于 \(n^2\)。

## 主要结果

一次算出全部 \(M(1),\ldots,M(n)\)。算法是确定性的，用时 \(O(n^2\exp(-\sqrt{\ln n}\ln\ln n/100))\)，使用 \(n^{1+o(1)}\) 字空间。

与 \(n^2\) 相比，节省的因子增长得比 \(\log n\) 的任何固定次幂都快，但比任何 \(n^{\varepsilon}\) 都慢。

[证明](multiplication-table-tabulation-proof.md) · [参考测试](multiplication-table-tabulation-test.py) · [测试日志](multiplication-table-tabulation-test.log)

另有只求单个值的[单值算法](multiplication-table-arrangement-proof.md)，它保持 \(O(n)\) 字空间。

## 现状

这是数学研究稿，证明尚未经同行评审。参考代码只用来验证构造和答案，不是快速数据结构的实现。

[返回分类](../README.md)
