# 算法研究稿与复验材料

各研究方向的首页介绍问题、重要性及主要结果。主证明放在目录入口，证明所需引理按依赖归档，早期路线和重要中间过程放在 research-notes 中。

## 本轮重点研究（2026 年 12 月 26 日）

本轮新成果以六个课题为主：最小语法、动态 LZ77、带权树 k-center、CDAWG 编辑敏感度、动态区间重复结构和确定性最坏时间的动态几何最近邻。每个课题提供精确定理、研究背景、适用范围和完整证明；其他本轮成果收录于 [others](others/README.md)。未列为主要展示的研究方向统一迁入 others，原论文、证明与 Git 历史继续保留。

| 重点方向 | 摘要与完整证明 |
| --- | --- |
| 最小语法 SGP 的次对数近似 | [摘要与引言](smallest-grammar-approximation/README.md) · [主证明](smallest-grammar-approximation/PROOF.md) · [中文导读](smallest-grammar-approximation/CHINESE-GUIDE.md) |
| 动态 LZ77：最坏 Õ(n^(2/3)) 更新、压缩空间 | [摘要与引言](dynamic-lz77/README.md) · [最新完整证明](dynamic-lz77/proofs-worst-case/START_HERE.md) · [旧版虚树算法](dynamic-lz77/SAMPLED-LPF-TREE.md) |
| 带权树 k-center（连续与离散线性） | [摘要与引言](weighted-tree-k-center/README.md) · [统一完整证明](weighted-tree-k-center/PROOF.md) |
| CDAWG 单次及多次编辑敏感度 | [摘要与引言](cdawg-edit-sensitivity/README.md) · [单编辑证明](cdawg-edit-sensitivity/SINGLE-EDIT.md) · [多编辑证明](cdawg-edit-sensitivity/MULTI-EDIT.md) |
| 动态区间重复结构：不同回文、不同平方串及最长重复子串 | [摘要与引言](dynamic-internal-repetition/README.md) · [论文 PDF](dynamic-internal-repetition/paper/main.pdf) · [完整证明](dynamic-internal-repetition/proofs/) · [全串平方与 Runs](dynamic-internal-repetition/global-runs/README.md) |
| 完全动态二维最近邻与异色最近点对：确定性最坏多对数更新 | [摘要与引言](dynamic-nearest-neighbor/README.md) · [完整证明](dynamic-nearest-neighbor/PROOF.md) |

## 其他已有重点研究

| 方向 | 首页 | 主证明 |
| --- | --- | --- |
| 精确拟阵优化中的带权接近性与敏感性 | [摘要与引言](weighted-exact-matroid/README.md) | [论文](weighted-exact-matroid/paper/main.pdf) · [完整证明](weighted-exact-matroid/proofs/) |
| 多资源组合优化与最小范数路径 | [摘要与引言](multi-resource-optimization/README.md) | [A 精确保价](multi-resource-optimization/PROOF-A-EXACT-PRICE.md) · [B 强多项式 RSP](multi-resource-optimization/PROOF-B-STRONG-RSP.md) · [MinNorm](multi-resource-optimization/PROOF-MINNORM.md) · [匹配修复](multi-resource-optimization/PROOF-MATCHING-REPAIR.md) |
| 有向单源最宽路 | [摘要与引言](directed-ssbp/README.md) | [随机双 log](directed-ssbp/PROOF-RANDOMIZED.md) · [确定性偏置追赶](directed-ssbp/PROOF-DETERMINISTIC-BIASED.md) |
| 任意实数边权的确定性强多项式近线性网络优化 | [摘要与引言](real-weight-network-optimization/README.md) | [匹配主证明](real-weight-network-optimization/proofs/phase2/MAIN_PROOF.md) · [SSSP/费用流](real-weight-network-optimization/proofs/FLOW_AND_SSSP.md) · [平均/比率环及附加约束](real-weight-network-optimization/proofs/phase2/SIDE_CONSTRAINT.md) |
| 实数权最小/最大平均权环（依赖实权匹配定理） | [摘要与引言](minimum-mean-cycle/README.md) | [论文](minimum-mean-cycle/paper/main.pdf) · [完整证明](minimum-mean-cycle/proofs/) |
| 实数权最小代价树形图 | [摘要与引言](minimum-cost-arborescence/README.md) | [论文](minimum-cost-arborescence/paper/main.pdf) · [主证明](minimum-cost-arborescence/METRIC-BALL-LEFTIST-PROOF.md) · [前缀引擎](minimum-cost-arborescence/PACKED-PREFIX-APPENDIX.md) |
| 有向树形图 Gray Code | [摘要与引言](directed-arborescence/README.md) | [组合证明](directed-arborescence/PROOF.md) · [线性总时间](directed-arborescence/LINEAR-TOTAL-TIME-CANDIDATE.md) |
| 固定点对有向图故障可达性与剩余最小割 | [摘要与引言](fixed-pair-fault-oracles/README.md) | [统一证明](fixed-pair-fault-oracles/PROOF.md) · [中文导读](fixed-pair-fault-oracles/GUIDE-zh.md) |
| 动态区间笛卡尔树 | [摘要与引言](dynamic-cartesian/README.md) | [主证明](dynamic-cartesian/PROOF-ONLINE.md) · [最新研究包](dynamic-cartesian/online-frontier/README.md) |
| 完全动态闭线段上包络 | [摘要与引言](dynamic-segments/README.md) | [机制概述](dynamic-segments/OVERVIEW.md) · [主证明](dynamic-segments/proof/README.md) |
| 动态本质不同子串数量 | [摘要与引言](dynamic-distinct-substrings/README.md) | [论文](dynamic-distinct-substrings/paper/main.pdf) · [完整证明](dynamic-distinct-substrings/proofs/) |
| 完全动态 Lyndon 分解 | [摘要与引言](dynamic-lyndon-factorization/README.md) | [论文](dynamic-lyndon-factorization/paper/main.pdf) · [证明](dynamic-lyndon-factorization/proof-notes/) |
| 确定性线性时间素数枚举 | [摘要与引言](prime-enumeration/README.md) | [arXiv:2612.05929](https://arxiv.org/abs/2612.05929) |
| 确定性实矩阵乘法检验 | [摘要与引言](matrix-product-verification/README.md) | [arXiv:2611.34814](https://arxiv.org/abs/2611.34814) |

历史链接入口：[minnorm-path](minnorm-path/README.md)。

- [其他研究结果](others/README.md)
