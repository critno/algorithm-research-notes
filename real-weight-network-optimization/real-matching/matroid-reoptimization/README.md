# 加权拟阵交与动态有向树的重优化

## 问题与动机

这里的两个问题有一个共同点：已经有了最优解或者它的结构信息，在做了修改之后，要多快才能恢复最优。

- **加权拟阵交**：输入是同一地面集上的两个拟阵和任意实权，目标是找权最优的公共独立集。本页的两个拟阵都是 graphic matroid，其独立集是图中的无圈边集。
- **最小有向树**：在有向图中，找从根出发的最小费用有向生成树（arborescence）。quota tree 是它的带配额版本。

从头求解的代价很高。如果修改很小，或者旧解与新解差别不大，我们希望代价只随这种差别增长。

## 两个 graphic matroid：一轮改善或验证

- 任意一个负交换环，都能经过线性次的弦简化，变成合法的交换环。
- 结合 HLLZ 的实权负长 SSSP，可以得到一个 \(N^{1+o(1)}\) 的 Las Vegas 算法。这个算法要么验证当前解最优，要么做一次严格改善。
- 稿件不对一般优化所需的迭代次数作承诺。

详见[两 graphic matroid 的一轮改善与验证](GRAPHIC-INTERSECTION-NEGATIVE-CYCLE-LEGALIZATION.md)。

## 缺陷自适应的精确加权 graphic intersection

- 给定一个独立最优基及其 split，若 overlap defect 为 \(d\)，用时为 \(\widetilde O(N(1+d))\)。
- 若已知旧的最优 split，更新 \(t\) 个权值的代价同阶，以 \(t\) 计。
- 适用于任意实权。

详见[缺陷自适应精确加权 graphic intersection](GRAPHIC-INTERSECTION-DEFECT-ADAPTIVE-WEIGHTED.md)。

## 动态有向最小树与 quota tree

- 在可行的修改序列上，支持三类修改：单条弧的修改、弧的插入或删除、单个单位的配额转移。每次修改只做一次截断的反向 SSSP。
- top-tree 版本：每次修改用时 \(O((p+1)\log(2N))\)，这是最坏情况的界，其中 \(p\) 是实际访问的数量。它使用线性空间，值查询用时 \(O(1)\)。
- 稿件另附一个独立的 full-mode sub-sorting 版本、多弧单行更新，以及 rank-truncated graphic/partition 扩展。
- 代价随实际受影响的部分伸缩：\(p\) 小，更新就快。但在最坏情况下，\(p\) 可以是线性的。

详见[动态有向最小树与 quota tree](../../../graphs/minimum-cost-arborescence/LOCAL-DYNAMIC-ARBORESCENCE-WEIGHT-SPLIT.md)。

## 检查脚本与相关页面

[小实例检查](VERIFY-EXCHANGE-CYCLE.js) 与[结果](TEST-RESULTS.txt)只覆盖小实例，不能替代以上证明。普通静态最小有向树的其他研究仍见[原专题](../../../graphs/minimum-cost-arborescence/README.md)。
