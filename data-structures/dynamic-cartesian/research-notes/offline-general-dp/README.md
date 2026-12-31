# 一般笛卡尔树 DP：离线单对数

[详细中文导读：例子、关键想法与复杂度](GUIDE-cn.md)

已知完整的修改、查询序列，允许按时间窗离线处理。点优先级与载荷可任意替换，查询任意区间诱导的笛卡尔树 DP。单孔作用必须支持常数大小、常数时间的生成、求值和有序复合，不要求交换或可逆。

利用整窗固定原子、冠军树和已知的后代切口，得到确定性离线总时间 \(O((n+q)\log n)\)、线性活空间；适用于一般满足上述单孔接口的树 DP，而不局限于最大独立集。证明另给出固定位置缝的不同异色相邻对 \(O(n+q\log n)\) 计数。

**严格在线的任意键赋值单对数尚未解决。** 此处必须事先知道每个时间窗内会改动的坐标与后代键阈值。在线第一次挖洞和恢复混色交错仍缺算法；不能把离线事件数或不同相邻对数量直接当作在线更新成本。

- [离线算法、计费与在线障碍](proofs/PROOF.md)
- [宏树与单孔作用归约](proofs/Cartesian-side-actions-macro-skeleton.md)
- [混色路径的受限模型障碍](proofs/Cartesian-chronological-mixed-braid.md)
- [小例语义核验](tests/check_cartesian_window_braids.py)（[结果](tests/check-results.txt)）

证明依赖的标记前驱原语见同仓库 [纪录链几何后端](../../../dynamic-record-monoid/geometry-reference/README.md)。现有线上算法及证明保持不变。
