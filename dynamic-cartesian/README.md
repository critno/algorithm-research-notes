# 动态区间笛卡尔树研究

## 摘要

维护一个键互异的序列，在任意单点修改键或载荷之后，在线回答给定区间诱导的笛卡尔树上的可复合树 DP。固定槽位模型已有 \(O(\log^3 n)\) 最坏修改、\(O(\log n)\) 最坏查询的可复验基线；最新补充证明给出的界为 \(O(\log^2 n)\) 最坏修改与 \(O(\log n)\) 最坏查询，其复杂度要求常数字段的可复合单孔作用代数；补充稿证明固定形态的局部接口与在线调整。

## 引言

笛卡尔树把序列中的区间最值与树结构联系起来，在区间 DP 和树形信息维护中很自然。单次改变键可能改变很长的祖先链，普通动态树也不直接支持任意子区间重新诱导的树。因此核心问题是如何把静态区间结构和动态几何修改同时维护，而不显式重构整棵树。

这里区分固定位置的一般常数大小可组合信息，以及允许按秩插删的旧 MIS 模型。最新方案以位置中缝和跨值域线网组织变化；完整理论、验证性 C++ 基线和增量 Python 局部模型分别保留。

## 2026-12-26 严格双 log 补充证明

[定理及完整证明索引](proof-support/strict-log2/THEOREM-PROOF-INDEX.md) 连接原有单线网证明和新补上的 [原始邻对局部化](proof-support/strict-log2/RAW-GATE-COUNT-AND-LOCALIZATION.md)、[标记与片段及实时在线接口](proof-support/strict-log2/MARKERS-FRAGMENTS-ONLINE-AUDIT.md)。这补齐原稿中明确指出的局部分类和标记定位缺口。另附 [原始事件下界](proof-support/strict-log2/RAW-STAGE-EVENT-LOWER-BOUND.md) 与 [模型验证程序](proof-support/strict-log2/gate_batch.py)。现有完整 C++ 基线仍为三 log，而非双 log 性能实现。

## 主证明

- [固定槽位在线版的主证明及依赖章节](PROOF-ONLINE.md)
- [完全动态序列和 MIS 的理论证明](PROOF.md)
- [接缝与守卫](proof-support/SEAM-AND-GUARDS.md)
- [早期摊还算法和参考实现](research-notes/early-amortized/AMORTIZED-BACKEND.md)

## 详细算法与实现

## 最新：单线网逐缝换形（2026-12-24）

[完整研究包](online-frontier/README.md) · [本版结论及验证范围](online-frontier/docs/12-验收与研究结论.md)。

固定位置、键互异、任意单点换键或载荷，在线区间查询常数大小可有序复合的单孔树 DP。记 K = ceil(log2(n+2))。

- 新版使用[单线网逐缝换形](online-frontier/docs/09-单线网逐缝换形.md)、[实时调度与严格空间](online-frontier/docs/10-实时调度与严格空间.md)、[普通修改定位与闭包](online-frontier/docs/11-普通修改的定位与闭包.md)：在固定形态的单线网逐项最坏预算成立的前提下，条件最坏 O(K²) 更新、最坏 O(K) 查询、O(nK) 工作字、O(nK²) 初装。
- 原相遇区间方案为均摊 O(K²) 更新目标。新稿把在线比较树拆分的均摊和额外空间对数去除；格内邻对分类和批量定位是剩余的关键接口。[严格偏置栈补证](proof-support/BIASED-STACK-STRICT.md)已经给出最坏常数压弹、按权定位和线性栈空间，并补强祖先闭包计数。
- [原三 log 基线](online-frontier/baseline/00-README-zh.txt) 与 [高度 C++](online-frontier/height/cartesian_height.cpp) 可直接复验：最坏 O(K³) 更新、最坏 O(K) 查询、O(nK) 空间。新版 Python 模型用于局部几何与计费验证，C++ 基线保留三对数修改。
- [新增测试](online-frontier/docs/12-验收与研究结论.md#新测试) 记录了逐缝换形、脏格定位及跨盒定位。源文件、结果及 SHA256SUMS 原样保存。

## 旧版：完全动态序列与 MIS（含秩插删）

[原理论证明](PROOF.md)、[接缝和守卫](proof-support/SEAM-AND-GUARDS.md)、[早期摊还后端](research-notes/early-amortized/AMORTIZED-BACKEND.md)、[C++ 参考实现](research-notes/early-amortized/cartesian-mis-amortized.cpp)。与固定槽位版的问题模型不同。
