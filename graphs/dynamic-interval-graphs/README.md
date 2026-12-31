# 动态区间图与一维集合覆盖

三项均近线性多对数空间。新的固定分界、历史桥表和时间批次维护技术依次从单相贪心推广到交替贪心。历史版本：[旧距离证明](DYNAMIC-INTERVAL-DISTANCE.md)，[之前的复杂度改进](FASTER-OVERLAY-AND-AUDIT.md)。

| 问题 | 主要结果 | 证明与参考测试 |
| --- | --- | --- |
| 任意区间图精确距离 | 确定性摊还 \(O(\log^6 n)\) 更新、最坏 \(O(\log^3 n)\) 距离查询；任意闭区间插删，包括包含与重复。 | [证明](Fixed-Fence-Interval-Oracle-reviewed.md) · [测试](check_fixed_fence.py) · [日志](CHECK-FIXED-FENCE.log) |
| 精确最小支配集 | 摊还 \(O(\log^6 n)\) 更新、常数最优基数查询；支持任意区间图。 | [证明](Domination-bridge-proof.md) · [测试](check_domination.py) · [日志](CHECK-DOMINATION.log) |
| 动态一维集合覆盖 | 点和供给闭区间任意插删，摊还 \(O(\log^6 n)\) 更新，\(O(1)\) 可行性和最优值、\(O(\log^3 n)\) 成员询问、\(O((k+1)\log n)\) 输出最优解；相比 [SODA 2022 的近似算法](https://arxiv.org/abs/2111.01196) 去掉近似。 | [证明](Marked-Pivot-Set-Cover.md) · [测试](check_set_cover.py) · [日志](CHECK-SET-COVER.log) |
| 周期单调贪心与距离支配集 | 固定半径 \(r\) 的距离支配集，确定性摊还 \(O(r^4\log^6 n)\) 更新；支持指定需求点。连通支配集另有摊还 \(O(\log^6 n)\) 更新。 | [证明](Periodic-Marked-Greedy.md) · [测试](check_periodic.py) · [日志](CHECK-PERIODIC.log) |

研究日期：2026 年 12 月 31 日。数学研究稿；参考代码仅验证构造和答案，不是已实现的快速数据结构或同行评审证明。

[返回分类](../README.md)
