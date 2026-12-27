# 高维动态 skyline：确定性真正在线，达到条件最优指数

**最新结论比随机 witness 版本更强：不需要随机。**

维护一批不断插删的点，统计有多少个点未被其他点在所有坐标上同时压住。例如三维里，点 \((x,y,z)\) 如果存在另一个点 \((x',y',z')\)，三个坐标分别都不小于它，则前者不是 skyline 点。

设最多有 \(N\) 个点，维数 \(d=2k-1\) 为固定常数。我们得到：

- **确定性精确**、完全在线的插入/删除；
- \(\widetilde O(N^{1-1/k})\) 摊还更新，\(\widetilde O(N^{1-1/k})\) 最坏查询；
- \(\widetilde O(N)\) 预处理和空间。任意实坐标，不需要提前知道任何删除时间。

三维就是根号 \(N\) 的界。相比此前 [Chan, SoCG 2019, Theorem 5](https://arxiv.org/abs/1903.08387) 的 \(\widetilde O(N^{2/3})\) 完全动态算法，指数从 \(2/3\) 降到 \(1/2\)。[Jin–Xu, STOC 2022](https://arxiv.org/abs/2202.11250) 的 Proposition 5.4 已做到奇数维对应的 **semi-online** 复杂度，但要求插入点时就知道未来何时删除；Theorem 1.10 给出匹配的 OuMv_k 条件下界。这次将它升级为完全在线、确定性算法；三维是普通 OMv 的条件根号前沿。

## 为什么这个算法其实非常简单？

**第一步：如果只允许删除，怎样快速维护 skyline？**

开始时建立一个普通的高维 range tree。对每个点 \(p\)，把所有可能支配它的点（右上方的 orthant）拆成 \(O(\operatorname{polylog} N)\) 个 canonical subsets，都是 range tree 里已经有名字的节点集合。它们合起来覆盖了 \(p\) 所有支配者，但绝不需要把这些支配者逐个枚举出来。

举例：p 的支配者都在三个节点 A、B、C 中。只要三者至少一个还有活点，p 就不是 skyline；三者全空了，p 就变成 skyline。

因此做两件事：

1. 每个节点维护当前还剩几个点，并登记“哪些 p 的支配者分解引用了这个节点”。
2. 每个 p 维护“我的多少个支配节点还非空”。

删一个点只更新它属于的 polylog 个节点。某个节点从非空变空时，才通知引用过它的 p，让对应 p 的计数减一。如果 p 的计数变为零，它新成为 skyline。

关键是：**只删除的时候，每个节点至多变空一次。** 每点登记的引用数本来就是 polylog，因此从开始到任意多个删除以后，总通知量至多 \(N\operatorname{polylog}N\)。大量点在某次删除突然暴露出来没有关系，因为所有类似事件的总计费已经算完。无需随机，也不需要知道删除顺序。

这一步得到一个几乎线性的仅删除总时间，动态维护准确的 base skyline 以及这些点在任意范围内的计数。

**第二步：分块，把新插入的点单独处理。**

每 \(B\) 次更新重建一次。阶段最初存在的点构成旧点集，允许它们删除；阶段中新插入的点放在集合 A 中，最多 B 个。旧点集用第一步维护。

整个点集的 skyline 就是：

- 旧 skyline 中没有被 A 支配的那些点；
- A 中在整个点集中也是 skyline 的那些点。

每个 A 点遮挡一个向下 orthant。根据 [Kaplan–Rubin–Sharir–Verbin, 2008, Theorem 2.1](https://doi.org/10.1137/070684483)，在 \(2k-1\) 维，B 个这种 orthant 的并集可以拆成 \(O(B^{k-1})\) 个不交盒。Jin–Xu 的 semi-online 算法已用到这条几何定理；我们不把它当作新技术。

旧 skyline 的 range tree 能逐盒计数，直接算出它被新点遮住了多少，不用枚举旧 skyline 的所有点。A 自己的每个点再查是否被旧点或其他 A 点支配即可。

于是：

\[
\text{update}=\widetilde O(N/B),\qquad
\text{query}=\widetilde O(B^{k-1}).
\]

令 \(B=N^{1/k}\)，这就是 \(\widetilde O(N^{1-1/k})\)。

**真正贡献**是第一次用“共享的 canonical block 一生只空一次”，把静态／semi-online 算法的 base 按未知任意删除顺序维护起来。已有空间几何分解直接复用，整个算法不需要浅切分、复杂动态几何结构或随机删点。

偶数维也能用同样算法，指数为 \(\lfloor d/2\rfloor/(1+\lfloor d/2\rfloor)\)；只在奇数维主张与已知 OuMv_k 的匹配前沿。另有加权 skyline、统计某个 box 中的**全局** skyline 点、双集合红点未被蓝 orthant 覆盖数等直接推广。不声称解决了高维 union volume，也不等同“先限制点集到 query box 再重新求局部 skyline”。

完整证明：[确定性完整证明](DETERMINISTIC-FULLY-ONLINE-SKYLINE-COUNTING.md)。此前的 [随机化初稿](intermediate/FULLY-ONLINE-SKYLINE-COUNTING.md)可作为中间过程／另一种空间权衡方案保留。
