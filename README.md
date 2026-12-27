# 算法研究稿与复验材料

AI 辅助算法研究。主页只列核心里程碑；各专题提供问题、最强定理、完整证明与复验材料。日期为北京时间，记录实质进展而非仓库上传时间。复杂度中的对数按通常的渐近约定截断为至少 1。

## 核心研究进展

### 2026 年 12 月 27 日

- **[最小文法 SGP](strings/smallest-grammar-approximation/README.md)**：确定性线性时间的 \(O(R/\log R)\) 近似；另有与多目标加法链的双向近似关系。详见[论文](strings/smallest-grammar-approximation/latest-approximation/main.pdf)。
- **[四维动态精确最大内积](geometry/4d-mips/README.md)**：任意实数输入，最坏查询及摊还更新 \(O(N^{1/3-\epsilon})\)，推出三维欧氏最近邻改进；显式指数的量化稿待独立核验。
- **[平面实数费用流](real-weight-network-optimization/planar-flow/README.md)**：任意实费用、容量和供需，确定性强多项式 \(N^{11/7+o(1)}\) 完整研究稿；一般图的全实数次二次界仍未闭合。

### 12 月 26 日

- **[实权网络优化](real-weight-network-optimization/README.md)**：Matoya 路线的子指数额外因子从 \(3/4\) 降至 \(2/3\)，适用于实费用与多项式有界整数容量、供需；另有实数比率环及最短路等迁移。
- **[统一动态字符串结构](strings/dynamic-classical-strings/README.md)**：确定性摊还多对数动态隐式自动机统计，统一 AC、SAM、CDAWG、Lyndon 与重复串相关技术；[动态 LZ77](strings/dynamic-lz77/README.md) 最坏软 \(n^{2/3}\) 时间更新、多对数查询、软 \(z\) 字空间。
- **[带权树 \(k\)-center](combinatorial-optimization/weighted-tree-k-center/README.md)**：连续、离散两种模型，任意 \(k\) 与点权下的确定性 \(O(n)\) 研究证明。
- **[实权最小树形图](graphs/minimum-cost-arborescence/README.md)**：确定性 \(O(n+m\sqrt{\log n}(\log\log n)^{1/4})\) 的次排序研究稿。
- **[固定点对多边失效可达性](graphs/fixed-pair-fault-oracles/README.md)**：任意固定故障数 \(k\)，确定性 \(O_k(n+m)\) 预处理、\(O_k(n)\) 字空间、\(O_k(1)\) 最坏查询。

### 12 月 25 日

- **[多资源路径与 MinNorm](multi-resource-optimization/README.md)**：确定性精确保价、各资源预算允许 \(1+\varepsilon\) 放宽，图规模近线性、资源维度单指数；并推出 MinNorm 近似方案。另给出强多项式双准则 RSP。
- **[有向单源最宽路 SSBP](graphs/directed-ssbp/README.md)**：完成带权序列计费的主要证明，随机期望 \(O(n+m\log\log n)\)。

### 12 月 24 日

- **[动态区间笛卡尔树](data-structures/dynamic-cartesian/README.md)**：固定槽位一般优先级替换，最坏 \(O(\log^2 n)\) 更新、\(O(\log n)\) 区间查询的严格理论稿。

### 12 月 17 日

- **[Knuth 有向树形图 Gray code](graphs/directed-arborescence/README.md)**：一般有向图中恰好一次枚举所有树形图，相邻两棵只换一个父弧，存在性定理通过 [Lean 形式化](https://github.com/critno/arborescence-gray-code-lean)。线性总时间另列为纸笔研究方案。

### 12 月 12 日

- **[完全动态闭线段上包络](geometry/dynamic-segments/README.md)**：任意在线实数线段插入、删除和最高点查询的单对数时间、线性空间研究方案；全局迁移计费见专题。

### 12 月 2–3 日

- **[确定性素数枚举](fundamental-algorithms/prime-enumeration/README.md)**：word RAM 上输出前 \(k\) 个素数，最坏 \(O(k)\) 总时间。[arXiv:2612.05929](https://arxiv.org/abs/2612.05929)。

### 11 月 25 日

- **[确定性实数矩阵乘积验证](fundamental-algorithms/matrix-product-verification/README.md)**：在精确实数算术与符号判断模型下，将验证复杂度与矩阵乘法指数联系起来；[arXiv:2611.34814](https://arxiv.org/abs/2611.34814)。

### 10 月 27 日

- **[最小文法精确算法](https://arxiv.org/abs/2610.32298v2)**：任意字母表的亚指数时间、多项式空间算法（此前 10 月 23 日提交第一版）。

具体模型、文献归属、依赖和证明状态以各专题首页为准。

## 研究方向

| 方向 | 主要研究 |
| --- | --- |
| **[字符串算法与压缩](strings/README.md)** | 动态经典字符串统一结构（AC、SAM、CDAWG、Lyndon、重复串）；最小文法 SGP；动态 LZ77；BBWT 与压缩索引。 |
| **[实数权网络优化](real-weight-network-optimization/README.md)** | 确定性强多项式任意实权匹配、费用流、最短路、平均环、比率环、割与平面图。 |
| **[计算几何](geometry/README.md)** | 动态精确最大内积、欧氏最近邻与异色最近点对、动态线段上包络、矩形查询、Skyline。 |
| [图算法](graphs/README.md) | 有向最宽路、实权最小树形图、固定点对故障可达性、树形图枚举和广义最短推导。 |
| [组合优化](combinatorial-optimization/README.md) | 带权树 k-center、树上精确二次优化、精确拟阵接近性、Monge 矩阵及区间 LIS。 |
| [多资源组合优化与 MinNorm 路径](multi-resource-optimization/README.md) | 多资源路径精确保价与放宽资源约束、强多项式 RSP、MinNorm Shortest Path。 |
| [动态数据结构](data-structures/README.md) · [基础算法、数论与代数](fundamental-algorithms/README.md) | 动态区间笛卡尔树；确定性线性素数枚举、实矩阵乘法检验。 |

[其他研究结果与中间方向](others/README.md)。各专题的历史版本、完整证明及复验材料仍保留。历史入口：[MinNorm 路径](minnorm-path/README.md)。
