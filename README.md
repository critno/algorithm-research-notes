# 算法研究稿与复验材料

各研究方向的首页介绍问题、重要性及主要结果。主证明放在目录入口，证明所需引理按依赖归档，早期路线和重要中间过程放在 research-notes 中。

## 本轮重点研究（2026 年 12 月 26 日）

本轮新成果以五个课题为主：最小语法、动态 LZ77、带权树 k-center、CDAWG 编辑敏感度和动态区间重复结构。每个课题提供精确定理、研究背景、适用范围和完整证明；其他本轮成果收录于 [others](others/README.md)。原有研究方向、论文和历史链接继续保留。

| 重点方向 | 摘要与完整证明 |
| --- | --- |
| 最小语法 SGP 的次对数近似 | [摘要与引言](smallest-grammar-approximation/README.md) · [主证明](smallest-grammar-approximation/PROOF.md) · [中文导读](smallest-grammar-approximation/CHINESE-GUIDE.md) |
| 动态 LZ77 的压缩空间算法 | [摘要与引言](dynamic-lz77/README.md) · [最早出现与 LPF](dynamic-lz77/COMPRESSED-LEFTMOST-LPF.md) · [次线性虚树算法](dynamic-lz77/SAMPLED-LPF-TREE.md) |
| 带权树 k-center | [摘要与引言](weighted-tree-k-center/README.md) · [连续线性候选](weighted-tree-k-center/PROOF-CONTINUOUS.md) · [离散 log*](weighted-tree-k-center/PROOF-DISCRETE-LOGSTAR.md) |
| CDAWG 单次及多次编辑敏感度 | [摘要与引言](cdawg-edit-sensitivity/README.md) · [单编辑证明](cdawg-edit-sensitivity/SINGLE-EDIT.md) · [多编辑证明](cdawg-edit-sensitivity/MULTI-EDIT.md) |
| 动态区间重复结构：不同回文、不同平方串及最长重复子串 | [摘要与引言](dynamic-internal-repetition/README.md) · [论文 PDF](dynamic-internal-repetition/paper/main.pdf) · [完整证明](dynamic-internal-repetition/proofs/) |

## 其他已有重点研究

| 方向 | 首页 | 主证明 |
| --- | --- | --- |
| 多资源组合优化与最小范数路径 | [摘要与引言](multi-resource-optimization/README.md) | [A 精确保价](multi-resource-optimization/PROOF-A-EXACT-PRICE.md) · [B 强多项式 RSP](multi-resource-optimization/PROOF-B-STRONG-RSP.md) · [MinNorm](multi-resource-optimization/PROOF-MINNORM.md) · [匹配修复](multi-resource-optimization/PROOF-MATCHING-REPAIR.md) |
| 有向单源最宽路 | [摘要与引言](directed-ssbp/README.md) | [随机双 log](directed-ssbp/PROOF-RANDOMIZED.md) · [确定性偏置追赶](directed-ssbp/PROOF-DETERMINISTIC-BIASED.md) |
| 动态区间笛卡尔树 | [摘要与引言](dynamic-cartesian/README.md) | [固定槽位在线版](dynamic-cartesian/PROOF-ONLINE.md) · [完全动态版](dynamic-cartesian/PROOF.md) |
| 有向树形图 Gray Code | [摘要与引言](directed-arborescence/README.md) | [组合证明](directed-arborescence/PROOF.md) · [线性总时间](directed-arborescence/LINEAR-TOTAL-TIME-CANDIDATE.md) |
| 实数权最小代价树形图 | [摘要与引言](minimum-cost-arborescence/README.md) | [论文](minimum-cost-arborescence/paper/main.pdf) · [主证明](minimum-cost-arborescence/METRIC-BALL-LEFTIST-PROOF.md) · [加速引擎](minimum-cost-arborescence/PACKED-PREFIX-APPENDIX.md) |
| 带权树 k-center（连续与离散） | [摘要与引言](weighted-tree-k-center/README.md) | [连续线性候选完整证明](weighted-tree-k-center/PROOF-CONTINUOUS.md) · [离散 log* 证明](weighted-tree-k-center/PROOF-DISCRETE-LOGSTAR.md) |
| 固定点对有向图故障可达性与剩余最小割 | [摘要与引言](fixed-pair-fault-oracles/README.md) | [统一证明](fixed-pair-fault-oracles/PROOF.md) · [中文导读](fixed-pair-fault-oracles/GUIDE-zh.md) |
| 无向生成树严格共端点换边 | [摘要与构造概述](undirected-strict-pivot/README.md) | [完整证明](undirected-strict-pivot/PROOF.md) · [复验](undirected-strict-pivot/reproduction/README.md) |
| 动态本质不同子串数量 | [摘要与引言](dynamic-distinct-substrings/README.md) | [论文](dynamic-distinct-substrings/paper/main.pdf) · [完整证明](dynamic-distinct-substrings/proofs/) |
| 完全动态 Lyndon 分解 | [摘要与引言](dynamic-lyndon-factorization/README.md) | [论文](dynamic-lyndon-factorization/paper/main.pdf) · [证明](dynamic-lyndon-factorization/proof-notes/) |
| 动态森林上的固定基数最大权匹配 | [摘要与引言](dynamic-forest-exact-k-matching/README.md) | [论文](dynamic-forest-exact-k-matching/paper/main.pdf) · [完整证明](dynamic-forest-exact-k-matching/proofs/) · [代码](dynamic-forest-exact-k-matching/code/) |
| 完全动态闭线段上包络 | [摘要与引言](dynamic-segments/README.md) | [单对数证明及技术依赖](dynamic-segments/proof/README.md) |
| 确定性线性时间素数枚举 | [摘要与引言](prime-enumeration/README.md) | [arXiv:2612.05929](https://arxiv.org/abs/2612.05929) |
| 确定性实矩阵乘法检验 | [摘要与引言](matrix-product-verification/README.md) | [arXiv:2611.34814](https://arxiv.org/abs/2611.34814) |

历史链接入口：[minnorm-path](minnorm-path/README.md)。

- [其他研究结果](others/README.md)
