# 区间图及根有向路径图的 Upper Clique Transversal

## 摘要

本文将区间图的任意实权极小团横截集最大化优化至显式输入线性时间，并给出给定根团树时的根有向路径图近线性算法。

## 引言与重要性

团横截集（clique transversal）是与图中每个极大团都有交集的顶点集合。Upper Clique Transversal 寻找权值最大的包含意义下极小团横截集。不同于最小团横截集，这个目标刻画了只做局部删除、无法再缩小解的算法可能产生多大的集合。每个选中顶点必须存在至少一个只包含它这一选中顶点的私人极大团。

## 结果

- 区间图：对显式给出的 `n` 点 `m` 边图，任意实权下确定性 `O(n+m)` 时间和空间，构造具体最优解。若输入仅为 `n` 个几何区间而非边表，本结果仍为 `O(n+m)` 量级，不声称对稠密隐式图实现 `O(n log n)`。
- 根有向路径图（rooted directed path graph）：给定以极大团为节点、每个顶点对应一条向下路径的根团树，任意实权下确定性 `O((n+m) log(n+2))` 时间和空间。若给定任意路径表示的宿主树 `T`，可先在 `O(|T|+n)` 时间归一为极大团树，因此总界为 `O(|T|+(n+m) log(n+2))`。只给图而未给表示时，需另计根有向路径表示的识别与构造时间。

区间图中将顶点视为覆盖离散极大团序列的区间。极小覆盖恰具有严格递增端点、相邻区间覆盖无缝，以及每个中间区间存在私人整数点三个条件。按相邻区间对建 DP，通过双指针前缀最大值线性转移；相邻极大团之间不相交的额外可行对也只占 `O(n+m)`。

根有向路径图中使用已见证路径的最高端点与唯一待见证路径作为边界，基于稀疏列线段树实现合并。跨子树的活跃路径对只能在底端的最近公共祖先相遇一次，故状态操作可摊还到原图边。

## 证明文件

- [proof-interval.md](proof-interval.md)：离散私人点、相邻对动态规划及线性规模证明。
- [proof-rooted-directed-path.md](proof-rooted-directed-path.md)：边界状态、稀疏线段树、合并计费及表示归一。

## 与已有结果的关系及状态

Milanič–Uno (WG 2023) 提出了该问题并询问区间图情形；Jaffke–de Lima–Nikabadi (MFCS 2026) 给出了区间图 `O(n³)` 与根有向路径图 `O(n⁵)` 的算法。本目录给出其速度改进及任意实权版本的完整研究证明，尚未经过正式同行评审。根有向路径图的“两边界身份”性质属于 MFCS 2026 的原思想；贡献为新的近线性状态维护与摊还证明。并未解决一般置换图或 mim-width 1 的开放问题。

- [Milanič–Uno, The Upper Clique Transversal Problem](https://arxiv.org/abs/2309.14103)
- [Jaffke–de Lima–Nikabadi, Upper Clique Transversal on Interval Graphs and Beyond, MFCS 2026](https://doi.org/10.4230/LIPIcs.MFCS.2026.99)
- [Biedl–Gokhale, Finding maximum matchings in RDV graphs efficiently](https://www.cgt-journal.org/index.php/cgt/article/view/72)（表示构造背景）
