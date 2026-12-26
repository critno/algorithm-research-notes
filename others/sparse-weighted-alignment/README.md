# 稀疏带权对齐：半局部核心与矩形查询

## 摘要

给定单调对齐网格，n 列、m 行、M 条显式带权对角弧及 K 个水平收益带描述，令 N=2+n+m+M+K。无水平收益时，四种自然的半局部得分矩阵都有 O(n+m+M log N) 个非零混合差分；压缩表示在 O(N log² N) 时间内构造。对收益带模型，确定性 N^{1+o(1)} 预处理时间及空间可支持精确的可比角点矩形得分查询，时间 O(log^7 N)。势能变换同时处理稀疏竖直收益修改与稀疏障碍。

## 引言与重要性

半局部对齐推广了带权 LCS 及稀疏递增链优化，压缩的边界矩阵有助于组合动态规划。[Koo、Moschetti](https://arxiv.org/abs/2611.37563v1) 给出双颜色支配问题的单交点性质和压缩轮廓更新。这里将递推推广至同时含稀疏对角弧和水平带的情况，计算带权核心大小，并把 [Akiba（Hexagon 2612.06589v1）](https://hexagonmath.org/2612.06589v1) 的引导策略推广至一般稀疏带权网格。输入稀疏性是明确前提，不主张稠密带权对齐的次二次时间界。

- [论文 PDF](paper/main.pdf)
- [LaTeX 源码](paper/main.tex)
- [半局部证明](SPARSE-WEIGHTED-SEMILOCAL-ALIGNMENT.md)
- [矩形查询证明](SPARSE-WEIGHTED-RECTANGLE-ALIGNMENT.md)
- [竖直收益与障碍推广](SPARSE-VERTICAL-AND-OBSTACLE-ALIGNMENT.md)
