# 实容量 Gomory–Hu 树

[最新主证明](REAL-GH.md) · [中文导读](导读.md) · [依赖与算术模型](backend.md) · [验证脚本说明](VERIFY.md)

任意非负实容量、不依赖最大与最小正容量比：

1. 真实单尺度 partial SSMC 及全点对近似**割值树**，[历史及起点证明](REAL-CUT-TREE-SCALE-GUIDES-AND-REFINEMENT.md)。割值树不一定为割等价树。
2. 最新去尺度平衡 pivot 总体积 \(\widetilde O(N)\)；确定性平衡 refine 的 exact 归约总图体积 \(\widetilde O(\sum_J N_J(1+H_J))\)，\(\sum_J N_J=O(N\log n)\)。若 \(H_J\) 多对数则近线性。
3. 另一 exact 上扫归约体积 \(\widetilde O(N+\sum_C(d_C+p_C))\le\widetilde O(N+nD^2)\)；代理图 arboricity 有界时 \(\widetilde O(N+nD)\)。

这些归约本身明确证明，实际时间另计真实最大流调用（采用 Song–Yue 实容量定理）。一般输入中上述体积可能达二次，尚未证明任意实容量全尺度 exact GH 的近线性界。另见 [插入判据](candidate.md)。
