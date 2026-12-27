# 加权区间 LIS 的近线性 Monge 核心

**[二维静态与动态带权 LIS 新结果](two-dimensional-and-dynamic/START_HERE.md)**：静态二维限制的精确查询支持近线性预处理、多对数查询；批内修改位置预知或单调更新下可得平衡 n^(2/3+o(1))。任意点权赋值的 APSP 条件下界为更新与查询的指数和至少 1。

## 摘要

考虑一个序列（任意正实权）所有连续子区间的最大权递增子序列值组成的矩阵。作标准反向线性延拓后，它的 Monge 核心（非零相邻混合差分的位置）只有 O(n log n) 个元素。精确实数运算模型下，我们在确定性 O(n log² n) 时间和空间内构造整个压缩矩阵。

## 引言与重要性

加权区间 LIS 数据结构可以访问单个矩阵元素，但这本身不能限制核心稀疏 Monge 合成所需的完整矩阵大小。Gawrychowski、Gorbachev、Kociumaka 在 [ESA 2025 论文](https://arxiv.org/abs/2408.04613) 的附录 B.1 明确提出了其核心大小问题。Korogi 的[加权区间 LIS 数据结构](https://arxiv.org/abs/2610.20983) 给出重要的单交点性质。2026 年 11 月 [Koo、Moschetti 的论文](https://arxiv.org/abs/2611.37563v1) 提出近线性带权查询算法，并强调更强的线性核心大小问题。这里表示持久化跳点，而不是所有原始值；一次包络拼接至多建立一个新叶，单调性保证每个非零混合差分可计费给绝对位置上的不同叶值。

- [论文 PDF](paper/main.pdf)
- [LaTeX 源码](paper/main.tex)
- [详细证明](proof-notes.md)

主论文只讨论静态核心大小及构造，与动态加权 LIS 和二维查询算法是不同结果。

## 与 Monge 稀疏核结果合并阅读

区间加权 LIS 的值矩阵在任意正实权下具有 O(n log n) 个非零混合差分，可在 O(n log² n) 时间构造；[上界证明](../proofs/WEIGHTED-MONGE-CORE.md)。[匹配的 Ω(n log n) 显式构造](../proofs/WEIGHTED-MONGE-CORE-TIGHT-BOUND.md) 采用 bit reversal 与多项式大小正整数权，给出最坏情形 Θ(n log n)，否定一般线性核。此前加权区间 LIS 查询数据结构与论文完整保留；新核结论和更广 Monge 乘积统一见 [Monge 主目录](../README.md)，避免两份重复正文。

