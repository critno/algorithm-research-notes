# 算法研究稿与复验材料

本仓库收录动态数据结构、图算法及组合优化的研究稿。各条目说明计算模型、结论状态与复验范围。

| 方向 | 稿件 | 状态 |
| --- | --- | --- |
| 动态区间笛卡尔树（一般信息 / MIS） | [最新固定槽位在线研究](dynamic-cartesian/online-frontier/README.md) · [严格双 log 归约及验收](dynamic-cartesian/online-frontier/docs/12-验收与研究结论.md) · [旧完全动态证明](dynamic-cartesian/PROOF.md) · [早期 C++ 摊还后端](dynamic-cartesian/AMORTIZED-BACKEND.md) | 单线网逐缝换形给出条件最坏更新 `O(log^2 n)`、最坏查询 `O(log n)`、空间 `O(n log n)` 字；固定形态线网预算仍待完整审计。可执行基线最坏更新 `O(log^3 n)`、查询 `O(log n)`。旧含秩插删的模型保留。 |
| 有向树形图的 Gray 路 | [摘要及引言](directed-arborescence/README.md) · [组合证明稿](directed-arborescence/PROOF.md) · [小例复验](directed-arborescence/REPRODUCE.md) · [线性总时间候选](directed-arborescence/LINEAR-TOTAL-TIME-CANDIDATE.md) | 组合结论为候选证明。小例程序显式保存各层排列。线性总时间候选允许首个输出前预生成事件，采用 `O(n+m+T)` 工作字。 |
| 无向生成树的严格共端点换边 | [Hamilton 环与核验说明](undirected-strict-pivot/README.md) | 计算机辅助证明稿。程序核对有限证书，一般归纳和第 7.6 节的接缝仍待独立审阅。 |
| 完全动态闭线段上包络 | [摘要及引言](dynamic-segments/README.md) · [单对数候选概述](dynamic-segments/OVERVIEW.md) | 精确 real RAM 上候选界为摊还更新 `O(log(n+2))`、最坏查询 `O(log(n+2))`，完整证明和七项依赖待复核。 |
| 有向单源最宽路（SSBP） | [摘要及引言](directed-ssbp/README.md) · [随机证明稿](directed-ssbp/PROOF-RANDOMIZED.md) · [研究状态](directed-ssbp/STATUS.md) | 候选期望时间 O(n+m+m′ log log(n+2))、线性空间；带权序列摊还分析待核验，三重对数仅条件归约。 |
| 多资源组合优化与最小范数路径 | [摘要及引言](multi-resource-optimization/README.md) · [最新结果](multi-resource-optimization/DEC25-RESEARCH-UPDATE.md) · [范数归约](multi-resource-optimization/RANK-SLOT.md) | 确定性全目标精确保价；普通 RSP 双准则强多项式近线性；任意单调对称物理边权范数 PTAS。均为研究稿，各模型的范围与复杂度见更新。 |
