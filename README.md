# 算法研究稿与复验材料

陈翔乐的 AI 辅助算法研究。按研究主题组织：每个方向首先给出问题、重要性、最强精确定理及完整证明；重复的改进和历史版本合并到同一个专题，保留独立证明、复验材料和 Git 历史。

## 研究方向

| 方向 | 主要研究 |
| --- | --- |
| **[字符串算法与压缩](strings/README.md)** | 动态经典字符串统一结构（AC、SAM、CDAWG、Lyndon、重复串）；最小文法 SGP；动态 LZ77；Suffixient set、BBWT 与压缩索引。 |
| **[实数权网络优化](real-weight-network-optimization/README.md)** | 确定性强多项式任意实权匹配、费用流、最短路、平均环、比率环、割与平面图。 |
| **[计算几何](geometry/README.md)** | 动态精确最大内积、欧氏最近邻与异色最近点对、动态线段上包络、矩形查询、Skyline。 |
| [图算法](graphs/README.md) | 有向最宽路、实权最小树形图、固定点对故障可达性、树形图枚举和广义最短推导。 |
| [组合优化](combinatorial-optimization/README.md) | 带权树 k-center、树上精确二次优化、精确拟阵接近性、Monge 矩阵及区间 LIS。 |
| [多资源组合优化与 MinNorm 路径](multi-resource-optimization/README.md) | 多资源路径精确保价与放宽资源约束、强多项式 RSP、MinNorm Shortest Path。 |
| [动态数据结构](data-structures/README.md) · [基础算法、数论与代数](fundamental-algorithms/README.md) | 动态区间笛卡尔树；确定性线性素数枚举、实矩阵乘法检验。 |

## 近期重点结果（12 月 27 日）

| 结果 | 最新主界 |
| --- | --- |
| [统一动态字符串结构](strings/dynamic-classical-strings/README.md) | 双侧上下文与隐式自动机统计：确定性摊还 \(O(\log^5N\,\mathrm{polyloglog}\,N)\) 单字符修改，块操作多一重对数；全局统计 \(O(1)\)。 |
| [最小文法 SGP](strings/smallest-grammar-approximation/README.md) | 确定性 \(O(n)\) 时间 \(O(R/\log(2+R))\) 近似，另有 \(O^*(1.5975^n)\) 时间、线性字空间精确算法。 |
| [任意实费用的精确网络优化](real-weight-network-optimization/real-cost-flow/README.md) | 确定性子指数额外因子从 \(3/4\) 降到 \(2/3\)；费用、容量、供需三者同时任意实数的一般图问题仍未闭合。 |
| [平面任意实数费用流](real-weight-network-optimization/planar-flow/README.md) | 最新确定性强多项式完整研究稿 \(N^{11/7+o(1)}\)，尚待独立审读。 |
| [四维动态精确最大内积](geometry/4d-mips/README.md) | 确定性、最坏查询及摊还更新 \(O(N^{1/3-\epsilon})\)，推出三维欧氏最近邻改进；显式常数证明见专题。 |
| [Suffixient set](strings/suffixient-sets/README.md) | 紧的平方根加性敏感性；确定性最坏动态更新。 |
| [动态 LZ77](strings/dynamic-lz77/README.md) | 确定性最坏软 \(n^{2/3}\) 更新、多对数查询、软 \(z\) 字空间。 |

这些为理论研究稿；各证明明确区分已证明的模型、公开结果、尚未解决的接口和工程实现。具体条件及最新完整证明以专题首页为准。

[其他研究结果与中间方向](others/README.md)。归档不等于撤销；独立成果及旧证明均保留。历史入口：[MinNorm 路径](minnorm-path/README.md)。