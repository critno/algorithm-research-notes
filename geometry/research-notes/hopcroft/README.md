# 平面点线关联：结构化情形与固定嵌入障碍

本目录仅保留能明确陈述的局部结论，未获得一般 Hopcroft 点线关联的严格 \(n^{4/3-\delta}\) 时间算法。

- [低次隐式曲线上的精确 Hopcroft](LOW-DEGREE-IMPLICIT-CURVE-HOPCROFT.md)：若已供应穿过全部点的 \(d\) 次曲线，确定性 \(\widetilde O((n+m)d+d^2)\)；另有从矩阵矩计算寻找消失多项式的界，适用低次结构。
- [格点候选图的加权 gap-promise 精确判定](GRID-WEIGHTED-GAP-DECISION.md)：给定候选索引关系及尺度间隙时，使用任意域多项式乘积实现批量权值变换；不处理全部任意实数实例。
- [五维单查询固定嵌入的秩障碍](5D-SINGLE-QUERY-RANK-OBSTRUCTION.md)：对所有平面点和直线，精确关联零值、非关联严格正值的双线性表示秩至少 6；含阈值的固定点嵌入需至少五维，不要求连续性。这是表示模型障碍，不是对五维 MIPS 或一般点线算法的复杂度下界。
- [已有四维 BCP 归约](../../3d-emst-bcp/HOPCROFT-TO-4D-BCP.md)。

