# 带权树上的 2-median：需求量敏感的最优复杂度与动态维护

## 摘要

给定一棵 \(n\) 点树，边长为非负实数（静态主结果使用正边长），每个点有非负实需求量 \(w_v\)。选择两个设施位置 \(a,b\)，最小化

\[
\sum_v w_v \min\{d(v,a),d(v,b)\}.
\]

设施允许位于边的内部，但存在顶点最优解。最优的两个设施的服务区域可由删除一条边分开。因此问题等价于在所有切边中选择两个连通分量的 1-median 代价和最小者。

## 主要结果

令 \(W=\sum_v w_v\)，\(\mu\) 为最小正需求量，\(D=W/(n\mu)\)（全零需求单独处理）。

* **静态精确算法：** 确定性 \(O(n\log(2+\min\{n,D\}))\) 时间，\(O(n)\) 空间。任意实数需求、正实边长，无需整数排序。均匀需求或平均需求仅为最小正需求常数倍时，界为线性。
* **匹配下界：** 对上述需求量参数的最坏情形，代数计算树模型中有相应的 \(\Omega(n\log(2+\min\{n,D\}))\) 下界。构造的图甚至最大度为 3、固定多项式大小正整数边长，只有需求量随输入实数变化。另有 Las Vegas 零错误随机算法下界。
* **动态边长：** 在拓扑、需求量固定时，任意单条边长增减（保持非负）可确定性 \(\widetilde O(\sqrt n)\) 最坏时间维护精确 2-median，\(O(1)\) 查询最优值及两个设施位置。存在更易实现的 \(\widetilde O(n^{2/3})\) 分块版本。
* **敏感性查询：** 固定基础实例，近线性预处理后，任意一次正需求增量可在 \(O(\log^2 n)\) 查询；单条边长任意符号改变量可在 \(O(\log^3 n)\) 查询。另有少量边长同时变化及少叶子树的特化。

## 引言与重要性

一般实权树 2-median 的经典 \(O(n\log n)\) 算法已存在。需求量敏感的上界揭示何时可以绕过排序量级；匹配下界说明不能在任意实需求下无条件推广为线性算法。动态结果利用关键性质：**固定需求时，每个切边两侧的加权 median 只依赖拓扑与需求，不依赖边长**。因此每个候选切边的代价是边长的线性函数，可转为维护具有特殊区间结构的仿射增量。

## 完整证明

- [静态上界与参数下界](PROOF-STATIC.md)
- [Las Vegas 随机下界](PROOF-LAS-VEGAS.md)
- [动态边长算法](PROOF-DYNAMIC-EDGE-LENGTH.md)
- [单点正需求敏感性](PROOF-POSITIVE-DEMAND-SENSITIVITY.md)
- [多边长敏感性与结构参数](PROOF-BATCH-AND-STRUCTURAL.md)

均为理论证明稿；动态结果不支持任意需求量在线累积变化，也不宣称一般 \(p\)-median 的同一需求量敏感界。

## 参考文献

- B. Gavish, S. Sridhar, *Computing the 2-median on tree networks in O(n lg n) time*, Networks, [DOI](https://doi.org/10.1002/net.3230260413).
- A. Oudjit, M. Stallmann, *Efficient algorithms for finding 2-medians of a tree*, Networks (2020), [DOI](https://doi.org/10.1002/net.21978).
- M. Overmars, J. van Leeuwen, *Maintenance of configurations in the plane*, JCSS (1981), [DOI](https://doi.org/10.1016/0022-0000(81)90012-X).

