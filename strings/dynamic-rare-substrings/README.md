# 动态最短低频子串

[最短唯一子串独立证明](dynamic-shortest-unique-substring.md)。固定长度 \(\ell\) 求最小频次的复杂度为 \(\widetilde O(1+\min\{\ell,n/\ell\})\)。

| 问题 | 主要结果 | 证明与参考测试 |
| --- | --- | --- |
| 任意频率阈值 | 给定区间与任意 \(k\)，求最短覆盖该区间且全局出现次数至多 \(k\) 的子串，点编辑多对数、确定性最坏 \(\widetilde O(\sqrt n)\) 查询。 | [证明](dynamic-shortest-rare-substring.md) · [测试](dynamic-sus-frequency-test.py) · [日志](dynamic-sus-frequency-test.log) |

研究日期：2026 年 12 月 31 日。数学研究稿；参考代码仅验证构造和答案，不是已实现的快速数据结构或同行评审证明。

[返回分类](../README.md)
