# 算法研究稿与复验材料

本仓库收录四项关于动态数据结构与生成树换边遍历的研究稿。各条目说明计算模型、结论状态与复验范围。

| 方向 | 稿件 | 状态 |
| --- | --- | --- |
| 完全动态区间笛卡尔树最大独立集 | [证明稿](dynamic-cartesian/PROOF.md) · [接缝与守卫附录](dynamic-cartesian/SEAM-AND-GUARDS.md) · [C++ 摊还后端](dynamic-cartesian/AMORTIZED-BACKEND.md) | 理论最坏界。无权及常数有界整数点权更新 `O(log^3 n)`，一般点权更新 `O(log^4 n)`，查询均为最坏 `O(log n)`。C++ 源码采用早期摊还后端。 |
| 有向树形图的 Gray 路 | [组合证明稿](directed-arborescence/PROOF.md) · [小例复验](directed-arborescence/REPRODUCE.md) · [线性总时间候选](directed-arborescence/LINEAR-TOTAL-TIME-CANDIDATE.md) | 组合结论为候选证明。小例程序显式保存各层排列。线性总时间候选允许首个输出前预生成事件，采用 `O(n+m+T)` 工作字。 |
| 无向生成树的严格共端点换边 | [Hamilton 环与核验说明](undirected-strict-pivot/README.md) | 计算机辅助证明稿。程序核对有限证书，一般归纳和第 7.6 节的接缝仍待独立审阅。 |
| 完全动态闭线段上包络 | [单对数候选概述](dynamic-segments/OVERVIEW.md) | 精确 real RAM 上候选界为摊还更新 `O(log(n+2))`、最坏查询 `O(log(n+2))`，完整证明和七项依赖待复核。 |
