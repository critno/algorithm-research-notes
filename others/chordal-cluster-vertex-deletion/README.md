# 弦图上的加权簇顶点删除

## 摘要

基于弦图团树上的闭包网络，改进加权簇顶点删除的精确时间界，并进一步研究动态秩更新实现。输入规模由团点关联数 I 控制。

## 引言与重要性

给定弦图及非负顶点权值，删除最小权值的顶点集合，使保留的诱导图成为若干互不相邻的完全图（cluster graph）。等价地，最大化保留顶点的权值和。与允许编辑边的 Cluster Editing 不同，本问题只允许删除顶点。弦图版本长期是开放的复杂性问题，Cao–Li 在 2026 年给出了首个多项式算法。

## 结果

令 `I = ∑_Q |Q|` 为所有极大团的顶点关联数，`I ≤ n+m`。以下为完整算法上界，均构造具体最优解：

- 任意非负实权：确定性强多项式 `O(min{nI², I·n^(ω+o(1))})` 算术时间，稠密图最坏 `n^(ω+2+o(1))`。
- 多项式有界非负整数权：确定性 `I^(2+o(1))` 时间，调用精确整数容量流算法。
- 无权：确定性 `O(I²)` 时间及 `O(n+m)` 空间。
- 无权：进一步以 Las Vegas 算法达到 `O(n^(ω−1+o(1))·I)` 期望时间，稠密图最坏 `n^(ω+1+o(1))`；稀疏时直接采用确定性匹配算法。

实权界是强多项式算术界；整数几乎线性流的界并不自动适用于任意实容量。Las Vegas 版本使用动态 rank，最终通过 Hall 流证书与真实保留解确认最优性。

核心在团树上定义局部增益 `L_K ≥ 0`，利用望远镜求和将选择一个保留完全图后的剩余最优值转化为覆盖的团树节点惩罚之和。由此 Cao–Li 的逐锚点子模优化可以改为最大权闭包，并消除锚点枚举。无权时可共享逐步激活的容量匹配结构；代数版本利用两条单调列更新流的 look-ahead dynamic rank。

## 证明文件

- [proof-maximum-closure.md](proof-maximum-closure.md)：团树分解、最大闭包、实权/整数界、增量匹配及全局证书。
- [proof-lookahead-rank.md](proof-lookahead-rank.md)：更强的无权 Las Vegas 算法和精度无关的 rank 结构。

## 与已有结果的关系及状态

[Cao–Li, Cluster Vertex Deletion on Chordal Graphs, arXiv:2604.20457](https://arxiv.org/abs/2604.20457) 的原算法为 `O(n⁷)`，使用团树 DP 与子模函数最小化。本目录保存对其 DP 的新闭包转化、锚点消除及速度改进的完整研究证明，尚未经过正式同行评审。所用流和动态秩算法独立引用：

- [Orlin, STOC 2013](https://dspace.mit.edu/entities/publication/a8e3de96-c2b5-46ed-9ca3-0411c8549317)
- [Dadush–Orlin–Sidford–Végh, arXiv:2510.20368](https://arxiv.org/abs/2510.20368)
- [Deterministic exact integer flow, arXiv:2309.16629](https://arxiv.org/abs/2309.16629)
- [van den Brand–Nanongkai–Saranurak, FOCS 2019](https://arxiv.org/abs/1905.05067)
