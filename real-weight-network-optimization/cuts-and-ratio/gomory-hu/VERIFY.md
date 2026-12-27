# 复跑与证据范围 · Reproduction and scope

在本目录执行下面的命令。使用 Python 3.10 或更高版本及标准库。这里实际使用 CPython 3.11.9。启用断言，不要加 `-O`。无需网络、第三方最大流库或原始论文文件。

```text
python -B run_checks.py
python -B run_checks.py --seed 607121
```

The entry point runs every script in a separate process and fails on a nonzero exit code. The suite is self-contained. It tests the new combinatorial reductions by exact enumeration or by deliberately simpler reference implementations. It does not benchmark a near-linear maxflow solver or implement the full PGY guide construction.

| Default test | What was checked | Result |
|---|---|---|
| [Pivot](check_pivot.py) | All four-vertex labelled graphs with edge weights in \(\{0,99,100\}\), all terminal subsets of size at least two there, additional random and 17-vertex instances. Exact inclusion-minimal sides and all pivots in the critical class | 8,258 terminal sets, 20,926 balanced choices checked |
| Pivot on long paths | Seven simulations on 32,771 vertices with a covering family of path cuts. Threshold decisions, equality, deletions, halvings and final scores | 12 below, 19 equal, 3 finite above, 3 infinite prices |
| [Block heights](check_height.py) | All connected four-vertex graphs in the indicated grid and 200 random connected graphs, all sources, both parities. Compare sequential and layered heights, support containment, disjoint bucket isolations, optimal costs and secondary counts | 4,034 connected graphs, 54,942 target checks, 1,944 batches with multiple target buckets |
| [Upward sweep](check_sweep.py) | All \(4^6\) four-vertex graphs on \(\{0,1,3,17\}\) and 320 random graphs, including rational capacities. Compare light scans to complete scans, proxy-pair tables to the original graph, every threshold class and every edge witness to enumerated minimum cuts | 4,416 graphs, 12,149 active events. Also a separate 11-vertex cyclic stress case |
| [Single-center decomposition](check_cells.py) | All four-vertex graphs on \(\{0,1,2\}\) at every center and 48 larger samples. Enumerate partitions, compare the greedy output with all partitions passing the row test. For every accepted nontrivial partition, glue local trees and test all pair values and all fundamental cuts | 19,427 partitions, 3,080 nontrivial accepted, 18,500 oriented edge certificates. Of the accepted partitions, 364 fail the simpler row test |
| [Separation](check_separation.py) | Section 6.1, four graphs with 66 to 1,206 vertices. For every center, union every zero-spoke row with all its neighbors. For the proposed cells, enumerate all subsets and check (2) directly | In every graph tested, zero-spoke rows alone force a cell of size \(n-1\) under (3), but (2) accepts a partition of maximum size 2 |

## 解释

- [默认原始日志](default.txt) 与 [备用种子日志](alternate.txt) 均以全部通过结束。各脚本默认种子见日志。输入用有标号无向图，“四点穷举”只覆盖表中指定的有限权重集。不同脚本的输入有重合，不应把总数相加当成互不相同的图数。
- 枢轴小图检查也包含阈值零的退化输入。主算法会先拆分正支撑分量。大路径只模拟价格判定和减半，不实际构造命中族。路径所需割是前后缀，取 \(Q=1\) 针对这些割。路径得分由滑动窗口和独立的单源行互相核对。
- 高度测试把外界二标签小流换成枚举所有块内子集，按原始边界代价严格比较。测试近似值来自真实源值的独立向下扰动，这比要求它们同时来自某一棵近似树更宽松。升序测试另从扰动后完全图取最大最小闭包，验证所有对的近似保证。
- 升序脚本每步重新走部分树取得正确分支标号，按路径直接计算子表。它检验跳过最大组扫描时的剩余量恢复公式、重接和路径方向，未实现快速并查集别名或 LCA 差分的数据结构。脚本用穷举割的顺序 Steiner GH 替代窗口例程。记录数的理论分析见英文第 4 节。
- 标作 analytic 的输出为第 5 节公式，不能视为大图完整求解。共同反例脚本实际生成图，检查每行的星形证书、估计取真值时的块分隔和高度下界见证。简单环族 \(r=5\) 还实际运行了完整的参考升序算法。第 6.1 节的分离脚本无随机性，统一改种子时仍使用相同的四个图。
- 全部脚本使用整数、有理数或作为哨兵的正无穷。有限计算没有验证预印本的全部结论、所有实数情形、渐近工作量或适应轮数，也没有独立验证逐点插入附录中的全部实现细节。后者的正确性依据是证明。

## Internal consistency checks

The first sweep prototype incorrectly counted at most \(n-1\) strong-group splits. A true threshold partition can stay unchanged after an approximate split. The corrected two-step inclusion gives \(2(n-1)\) and at most \(4m\lfloor\log_2 n\rfloor\) light-side incidence scans in a connected component. The scripts enforce the corrected inequalities as well as comparing the actual witnesses. If an assertion fails, rerun the named file with the same seed and the default sample count.
