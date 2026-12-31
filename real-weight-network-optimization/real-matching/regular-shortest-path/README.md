# 最短正则路与保守无向最短简单路

本页包含两类路径问题。它们都不能直接套用普通的最短路算法。

## 最短正则路

### 输入与问题

输入是一张 skew-symmetric 图，弧长是非负、对称的实数。任务是求最短正则路，并恢复路径本身。

### 结果

算法运行中出现的事件分为 light 和 heavy 两类，定义见研究稿。算法把只含 light 事件或只含 heavy 事件的阶段，作为一个整体做精确的静态批处理，并能恢复路径。

记第 \(i\) 个阶段的规模为 \(m_i\)、\(n_i\)。总时间是各阶段 \(O((m_i+n_i\log^*n_i)\log^{2/3}n_i)\) 之和。

### 适用范围

- 当图稀疏、light 与 heavy 只交替常数次时，这个界打破排序界。
- 对任意输入，交替次数不一定少。

详见[Shortest regular path 冻结阶段批处理](SHORTEST-REGULAR-PATH-FROZEN-PHASE-BATCHING.md)。

## 保守无向图上的最短简单路

### 输入与问题

输入是一张无向图，允许有负边，但每个简单无向环的总权都非负，这样的权称为保守的。源点固定，要求的是从源点出发的最短**简单**路。

### 为什么要强调「简单」

在无向图中，负边可以来回走。比如边 \(uv\) 的权为 \(-1\)，那么沿 \(u\to v\to u\) 走一圈，总权是 \(-2\)；一直重复下去，总权没有下界。因此这里研究的不是允许沿负边往返的 walk 问题，而是只允许简单路的版本。

### 动态版本

- 单边改权、单边插入、单边删除：\(O(m+n\log n)\)。
- 距离查询：\(O(1)\)。
- 报告路径：\(O((\ell+1)\log^2 n)\)。\(\ell\) 的含义见研究稿。

详见[动态保守无向最短简单路](DYNAMIC-CONSERVATIVE-UNDIRECTED-SSSP.md)。

### 负边较少时的静态参数算法

负边构成一个森林。若这个森林有 \(k\) 个非平凡组件，静态问题可以在 \(O(2^k(m+n\log n))\) 时间内求解。

详见[少负权树参数算法](CONSERVATIVE-UNDIRECTED-SSSP-NEGATIVE-TREES.md)。

### 重根与翻转

[T-join 重根及翻转解释](CONSERVATIVE-REROOT-SHORTEST-PATH-FLIP.md)。

## 相关页面

通用超图上最短推导的结果，另见[广义图算法分类](../../../graphs/generalized-shortest-derivations/README.md)。
