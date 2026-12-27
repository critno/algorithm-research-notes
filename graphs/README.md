# 图论算法

这里主要研究有向图上几个经典问题：最宽路、最小代价树形图、故障可达性，以及所有树形图的枚举。

| 主题 | 主要结果及限制 | 入口 |
| --- | --- | --- |
| 有向树形图 Gray Code | 单父边变化的枚举构造；线性总输出时间仍单列为候选，Lean 形式化范围见项目说明。 | [directed-arborescence](directed-arborescence/README.md) |
| 单源最宽路径 SSBP | 任意实权比较模型；随机期望与确定性偏置方案见完整论文和加权序列证明，均与完整工程实现区分。 | [directed-ssbp](directed-ssbp/README.md) |
| 固定点对故障 oracle | 固定故障数 k 的线性预处理、线性空间、常数查询；最小割扩展另要求固定原单位容量最小割值。 | [fixed-pair-fault-oracles](fixed-pair-fault-oracles/README.md) |
| 最小费用有向树形图 | 任意实数权结构化算法、word-RAM 受限整数界、根敏感性；新增局部动态算法。 | [minimum-cost-arborescence](minimum-cost-arborescence/README.md) |
| 广义最短推导 | 严格因果 AND–OR 超图的确定性次排序时间；弱因果需额外近似/有理表达式条件。 | [generalized-shortest-derivations](generalized-shortest-derivations/README.md) |

## 交叉主题

- [Monge 矩阵与隐式图算法](../combinatorial-optimization/monge-matrices/README.md)：共享的对齐 Monge、anti-Monge、树路径核、动态树形图及稀疏核转移证明集中在矩阵主目录，避免同一证明在图论目录再复制。
- [多资源优化](../multi-resource-optimization/README.md) 与 [MinNorm Path 历史入口](../minnorm-path/README.md)：保留原有目录与链接。
- [最小平均环](../minimum-mean-cycle/README.md)：保留原专题；Monge 特例在矩阵主目录。

- [全动态一般区间图精确距离](dynamic-interval-graphs/README.md)：确定性多对数更新与任意点对查询。
