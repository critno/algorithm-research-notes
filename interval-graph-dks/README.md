# 区间图 Densest k-Subgraph 的准多项式时间精确算法

## 摘要

给定 n 个区间和整数 k，恰好选择 k 个区间，使两两相交的对数最大。确定性精确算法的时间为 n^{O(log n / log log n)}。若最大团大小为 ω，记 a=min(ω,n-k)，时间为 n^{O(1)}(ω+1)^{O(1+log(a+2)/loglog(a+4))}。特别地，当最大团大小为 exp(O(sqrt(log n log log n))) 时，此算法为多项式时间。

## 引言与重要性

一般区间图上该问题的精确复杂性长期未定；[Nonner](https://doi.org/10.1007/s00453-014-9956-7) 已给出 PTAS。[Alimi、Mömke、Popa 和 Ruderer](https://arxiv.org/abs/2611.04889v1) 的 2026 年有界窗口端点交错方法处理相关的区间优化问题。这里使用最优选集的规范锚点表示，借助不对称的空间容差重建中心族，并用在线秩比特替代多数端点修正标签。通过全局交换界把昂贵的少数错误修正分摊到所有中心上，最后用精确的边界 DP 拼接重建的中心族。结论是精确准多项式算法，不是一般的多项式时间算法。

- [论文 PDF](paper/main.pdf)
- [LaTeX 源码](paper/main.tex)
- [完整证明](proof-notes.md)
