# 树稀疏二次优化：有限局部模式

## 最强定理

给定实对称正定矩阵 Q，非零非对角支撑图为森林。每个顶点可选择任意有限个全定义域凸二次函数（或线性/常数特例），也可选择只在指定实数点可用的固定代价模式。最小化二次能量、线性项与各局部最便宜可用模式之和，输出全局最优实向量、最优模式及最优值。

令 P 为顶点数加局部模式总数。理论算法确定性 `O(P log(P+1))` 时间与持久空间，使用实域运算、比较及固定次数精确代数根/QE 接口；不依赖对角占优 margin 或条件数。更直接的小并大区域实现为 `O(P log²(P+1))`。这是对非凸离散指示选择的特殊森林结构算法，不是普通凸 QP，也不是一般支撑图；树宽 2 即有相关 NP-hard 障碍，见证明。

## 阅读顺序

1. [有限模式统一定理](FINITE-UNARY-MODES.md)：一般局部模型、复杂度及树宽边界。
2. [批量区域实现](BATCHED-REGIONS.md)：从两阶 log 优化到一阶 log 的删除、Huffman 合并、分裂及边界证书计费。
3. [区域动力学基础证明](BASE-REGIONAL-PROOF.md)：原始指示变量模型，Schur/Möbius 变换、局部删枝与全局恢复。
4. [路径特例和在线尾部追加](path/README.md)：离散指示变量路径算法，固定维数精确代数接口；在线追加的前缀维护另见附录。
5. [基础树算法数值参考测试](reproduction/tree_reference_test.py) 与 [结果](reproduction/TEST-RESULTS.txt)：穷举支持集合核对的是基础逻辑，不宣称已实现最强批量复杂度或完整有限模式算法。路径参考测试独立保留于 path/。

与 Bhathena、Fattahi、Gómez、Küçükyavuz, *A parametric approach for solving convex quadratic optimization with indicators over trees*（[arXiv:2404.08178](https://arxiv.org/abs/2404.08178)）及其 [2026 结构图扩展](https://arxiv.org/abs/2603.02103) 的关系见原证明。 

