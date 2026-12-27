# 严格因果 AND–OR 超图最短推导

## 问题与主要定理

Knuth 1977 年已经提出广义 Dijkstra 算法：一个节点由多个可选规则组成，规则需要若干前驱全部可用，头节点取所有可行规则中的最小值。本项目在定长尾元数、严格坐标单调性和严格有序键因果性下，将 Duan–Mao–Mao–Shu–Yin 2025 的 BMSSP 技术推广到真实超图依赖，确定性地在 `O((n+m) log^(2/3)(n+2))` 时间计算所有最优推导值及紧凑见证 DAG；可以通过恒等复制树处理高尾元出现次数。

## 证明与模型区别

- [严格因果主证明](STRICT-CAUSAL-AND-HYPERGRAPH-BMSSP.md)：常数元数、真实函数常数时间评估、严格单调/因果；不声称任意 AND–OR 规则都适用。
- [增量更新](INCREMENTAL-AND-HYPERGRAPH-BMSSP.md)：插入、函数下降及源值下降，受实际变小标签集合及其尾元出现次数控制；不支持任意删除或增加。
- [弱因果近似](WEAK-CAUSAL-AND-HYPERGRAPH-APPROXIMATION.md)：非负、坐标非降、弱因果、次齐次规则的同时 `1+ε` 近似，算术计数独立于精度。
- [显式有理数精确版本](RATIONAL-WEAK-CAUSAL-AND-HYPERGRAPH-EXACT.md)：常数大小非负有理 min/max/加法/数乘表达式，确定性同阶有理算术次数、位长多项式；非普通 word-RAM 同时间，也非任意不透明实值 oracle。
- [瓶颈 AND–OR](BOTTLENECK-AND-HYPERGRAPH-SPLIT.md)：不同模型（规则阈值最大值），Las Vegas 精确次排序期望时间，见文中完整复杂度。
- [弱 BMSSP 反例](WEAK-BMSSP-PIVOT-COUNTEREXAMPLE.md)：直接取消严格单调为何不成立。

以上为数学证明及独立模型限制，非一般 min–max 博弈或随机非终止回报的算法。

