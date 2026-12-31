# 动态不同回文串与频率统计

[块编辑证明](dynamic-distinct-palindromes-handle-dag.md)；[固定阈值证明](dynamic-palindrome-frequency.md)；[独立抽样阈值证明](variable-palindrome-threshold.md)。统计的是全串中不同回文词，长度条件不是任意位置区间条件。

| 问题 | 主要结果 | 证明与参考测试 |
| --- | --- | --- |
| 全串不同回文数量 | 点编辑最坏 \(\log^{2+o(1)} n\)，全串数量常数查询；另有块编辑摊还 \(\log^{3+o(1)} n\) 版本。 | [证明](dynamic-distinct-palindromes-scale-local.md) · [测试](dynamic-distinct-palindrome-scales.py) · [日志](dynamic-distinct-palindrome-scales.log) |
| 可变频率阈与长度区间 | 点编辑 \(\widetilde O(K)\)，小阈值常数总数查询，长度区间多对数；大阈值 \(k>K\) 查询 \(\widetilde O(n/k+1)\)，取根号得双方根号界。 | [证明](variable-palindrome-threshold-batched.md) · [测试](variable-palindrome-threshold-batch-test.py) · [日志](variable-palindrome-threshold-batch-test.log) |

研究日期：2026 年 12 月 31 日。数学研究稿；参考代码仅验证构造和答案，不是已实现的快速数据结构或同行评审证明。

[返回分类](../README.md)
