# 动态不同回文串与频率统计

[详细中文导读：例子、关键想法与复杂度](GUIDE-cn.md)

## 问题

维护一个会被修改的字符串，并随时回答：整个字符串中有多少个**不同的**回文串？同一个回文词无论出现多少次，都只计一次。

例如 `abba` 中的回文串有 `a`、`b`、`bb`、`abba`，共 4 个。

本页还研究带频率条件的版本：只统计出现至少 \(k\) 次的不同回文串。例如在 `aaa` 中，`a` 出现 3 次，`aa` 出现 2 次，`aaa` 出现 1 次；取 \(k=2\) 时，答案是 2。

需要注意，这里统计的始终是全串中的不同回文词。下文的「长度区间」只限制回文词的长度，而不是限制它出现在哪一段位置上。

## 为什么值得研究

改动一个字符，可能同时破坏和产生许多回文串。一个回文词是否真的消失，还要看它在别处是否仍有出现。频率版本更难：一次修改可能让许多回文词的出现次数越过阈值。

## 结果

### 全串不同回文数量

- 点编辑：最坏 \(\log^{2+o(1)} n\)。
- 查询全串数量：常数时间。
- 另有块编辑版本：摊还 \(\log^{3+o(1)} n\)。

点编辑的证明见[证明](dynamic-distinct-palindromes-scale-local.md)，参考测试见[测试](dynamic-distinct-palindrome-scales.py)和[日志](dynamic-distinct-palindrome-scales.log)。块编辑版本见[块编辑证明](dynamic-distinct-palindromes-handle-dag.md)。

### 可变频率阈值与长度区间

阈值 \(k\) 在查询时给出。设有参数 \(K\)：

- 点编辑：\(\widetilde O(K)\)。
- 小阈值：查询总数用常数时间，按长度区间查询用多对数时间。
- 大阈值 \(k>K\)：查询用 \(\widetilde O(n/k+1)\)。
- 取 \(K\) 为根号量级，更新和查询都得到根号界。

证明见[证明](variable-palindrome-threshold-batched.md)，参考测试见[测试](variable-palindrome-threshold-batch-test.py)和[日志](variable-palindrome-threshold-batch-test.log)。

### 其他证明

- 固定阈值的版本：[固定阈值证明](dynamic-palindrome-frequency.md)。
- 基于抽样的阈值版本：[独立抽样阈值证明](variable-palindrome-threshold.md)。

## 汇总

| 问题 | 主要结果 | 证明与参考测试 |
| --- | --- | --- |
| 全串不同回文数量 | 点编辑最坏 \(\log^{2+o(1)} n\)，全串数量常数查询；另有块编辑摊还 \(\log^{3+o(1)} n\) 版本。 | [证明](dynamic-distinct-palindromes-scale-local.md) · [测试](dynamic-distinct-palindrome-scales.py) · [日志](dynamic-distinct-palindrome-scales.log) |
| 可变频率阈与长度区间 | 点编辑 \(\widetilde O(K)\)，小阈值常数总数查询，长度区间多对数；大阈值 \(k>K\) 查询 \(\widetilde O(n/k+1)\)，取根号得双方根号界。 | [证明](variable-palindrome-threshold-batched.md) · [测试](variable-palindrome-threshold-batch-test.py) · [日志](variable-palindrome-threshold-batch-test.log) |

## 研究状态

研究日期：2026 年 12 月 31 日。

这是数学研究稿，尚未经同行审查。参考代码只用于检查构造和答案，不是已经实现的快速数据结构，也不能代替证明。

[返回分类](../README.md)
