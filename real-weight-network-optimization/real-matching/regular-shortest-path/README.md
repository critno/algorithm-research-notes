# 最短正则路与保守无向最短简单路

- [Shortest regular path 冻结阶段批处理](SHORTEST-REGULAR-PATH-FROZEN-PHASE-BATCHING.md)：在非负对称实弧长的 skew-symmetric 图上，对每个只含 light 或只含 heavy 事件的阶段作精确静态批处理，含路径恢复；总时间为各阶段 \(O((m_i+n_i\log^*n_i)\log^{2/3}n_i)\) 的和，稀疏、常数次交替时打破排序界。不保证任意输入的交替次数少。
- [动态保守无向最短简单路](DYNAMIC-CONSERVATIVE-UNDIRECTED-SSSP.md)：负边可存在而每个简单无向环非负，固定源；单边改权及插删 \(O(m+n\log n)\)，距离查询 \(O(1)\)，报告路径 \(O((\ell+1)\log^2 n)\)。不是包含直接沿负边往返的 walk 问题。
- [少负权树参数算法](CONSERVATIVE-UNDIRECTED-SSSP-NEGATIVE-TREES.md)：\(k\) 个负边非平凡森林组件的静态 \(O(2^k(m+n\log n))\)。
- [T-join 重根及翻转解释](CONSERVATIVE-REROOT-SHORTEST-PATH-FLIP.md)。

通用超图最短推导结果另见[广义图算法分类](../../../graphs/generalized-shortest-derivations/README.md)。
