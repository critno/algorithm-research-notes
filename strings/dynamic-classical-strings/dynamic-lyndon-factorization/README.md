# 完全动态 Lyndon 分解

给定长度上限 \(N\) 的字符串，支持对文本的动态修改，并查询 Lyndon 分解。修订后的论文（12 月 26 日，第 9 节）给出确定性最坏 \(O(\log^{2+o(1)}N)\) 的块修改与内部查询，空间为 \(O(N\operatorname{polylog}N)\)。

在此前的单字符修改模型中，任意插入、删除、替换的确定性最坏更新时间为 \(O(\log^3 N\log^* N)\)，活跃 Lyndon 因子记录数为 \(O(n)\)。最长 Lyndon 因子及因子数可 \(O(1)\) 查询，按秩选择用时 \(O(\log N)\)。任意子串的内部 Lyndon 分解用 \(O(\log^3 N\log^* N)\) 时间，再按输出规模报告。这些界与新版的空间保证不同。

论文还处理了规范循环移位、原根、区间完整后缀最小值、隐式 Lyndon 树导航和不超过子串长度一半的最小周期。对于二元字母表，全局 Lyndon 因子计数的 cell-probe 摊还下界为 \(\Omega(\log N/\log\log N)\)。

## 做法

分组 Lyndon 因子的合并引理来自 [Urabe 等，CPM 2018](https://doi.org/10.4230/LIPIcs.CPM.2018.19)；[Amir 等](https://arxiv.org/abs/1804.08731) 用它得到了完全动态的平方根时间算法。

这里将 Lyndon 分解表示为持久化平衡列表，只记录相对长度和重复次数。在平衡字符串 Rope 上，每次修改只更新对数个摘要，并通过精确动态 LCE 比较字符串。空间按当前活跃的树节点计费，而不是按修改历史计费。新版使用完整字符串顺序比较和确定性字典，以换取更快的时间界。

## 论文与代码

- [论文 PDF](paper/main.pdf)
- [LaTeX 源码](paper/main.tex)
- [详细证明及扩展](proof-notes/)；[新版证明](proofs/)
- [C++ 参考原型](dynamic_lyndon_demo.cpp)：字符串比较采用 Monte Carlo 哈希。
