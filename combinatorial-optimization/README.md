# 组合优化与矩阵数据结构

这里收集几类组合优化问题：带资源约束的拟阵优化，树上的设施选址与二次优化，以及 Monge 矩阵和区间 LIS 等矩阵上的问题。

- **带权精确 matroid 优化**：[weighted-exact-matroid](weighted-exact-matroid/README.md)。内容包括带界权值的统计、邻近性及核。精确的输入模型和参数以原稿为准。
- **带权树 k-center**：[weighted-tree-k-center](weighted-tree-k-center/README.md)。在带点权的树上选 \(k\) 个中心，使各点到最近中心的加权距离的最大值尽量小。连续版本允许中心放在边上任意位置，离散版本只允许放在顶点上。这里给出两种版本及改进证明。
- **树稀疏二次优化与离散有限模式**：[tree-quadratic-indicators](tree-quadratic-indicators/README.md)。目标函数的 Hessian 是对称正定矩阵，其非零结构构成森林，也就是变量之间的耦合呈树状。线性项可以取任意实数，离散部分为有限全域上的凸二次或单点模式。理论时间为确定性 O(P log P)，计算模型为固定维数下的精确代数/QE 模型。
- **Monge 矩阵统一专题**：[monge-matrices](monge-matrices/README.md)。如果对任意 \(i<i'\)、\(j<j'\) 都有 \(A[i,j]+A[i',j']\le A[i,j']+A[i',j]\)，就称矩阵 \(A\) 为 Monge 矩阵。很多动态规划和最短路问题都具有这种结构，因而可以加速。内容包括任意实有限矩阵链、稀疏核紧界、双侧在线子矩阵最小值、加权 LIS 核紧界，以及对齐 Monge 图算法。

更一般的树形图、单源瓶颈路径及固定点对故障数据结构见 [graphs](../graphs/README.md)；已公开的[多资源优化](../multi-resource-optimization/README.md)保持原 URL。
