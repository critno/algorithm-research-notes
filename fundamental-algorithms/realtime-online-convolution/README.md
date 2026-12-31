# 真正实时的在线卷积

| 问题 | 主要结果 | 证明与参考测试 |
| --- | --- | --- |
| 两输入零延迟在线卷积 | 小素域 \(p\le\operatorname{poly}(\log n)\) word-RAM，每次输入后立即输出，确定性最坏 \(O((1+\log p)\exp(O(\sqrt{\log\log n})))\)，线性空间。 | [证明](PROOF.md) · [测试](check_realtime_convolution.py) · [日志](check_realtime_convolution.log) |

研究日期：2026 年 12 月 31 日。数学研究稿；参考代码仅验证构造和答案，不是已实现的快速数据结构或同行评审证明。

[返回分类](../README.md)
