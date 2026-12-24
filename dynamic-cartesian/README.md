# 动态区间笛卡尔树研究

## 最新：单线网逐缝换形（2026-12-24）

[完整研究包](online-frontier/README.md) · [本版结论及验证范围](online-frontier/docs/12-验收与研究结论.md)。

固定位置、键互异、任意单点换键或载荷，在线区间查询常数大小可有序复合的单孔树 DP。记 K = ceil(log2(n+2))。

- 新版使用[单线网逐缝换形](online-frontier/docs/09-单线网逐缝换形.md)、[实时调度与严格空间](online-frontier/docs/10-实时调度与严格空间.md)、[普通修改定位与闭包](online-frontier/docs/11-普通修改的定位与闭包.md)：在固定形态的单线网逐项最坏预算成立的前提下，条件最坏 O(K²) 更新、最坏 O(K) 查询、O(nK) 工作字、O(nK²) 初装。
- 原相遇区间方案为均摊 O(K²) 更新目标。新稿把在线比较树拆分的均摊和额外空间对数去除；格内邻对分类、批量定位和偏置目录的完整审计仍待完成。
- [原三 log 基线](online-frontier/baseline/00-README-zh.txt) 与 [高度 C++](online-frontier/height/cartesian_height.cpp) 可直接复验：最坏 O(K³) 更新、最坏 O(K) 查询、O(nK) 空间。新版 Python 是局部验证模型，不是全量严格双 log C++ 实装。
- [新增测试](online-frontier/docs/12-验收与研究结论.md#新测试) 记录了逐缝换形、脏格定位及跨盒定位。源文件、结果及 SHA256SUMS 原样保存。

## 旧版：完全动态序列与 MIS（含秩插删）

[原理论证明](PROOF.md)、[接缝和守卫](SEAM-AND-GUARDS.md)、[早期摊还后端](AMORTIZED-BACKEND.md)、[C++ 参考实现](cartesian-mis-amortized.cpp)。与固定槽位版的问题模型不同。
