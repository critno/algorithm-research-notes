# 割、比率环与参数网络优化

## 摘要

研究精确有向全局割、实容量 cut-equivalent tree、任意实通行时间的比率环，以及连续实数参数的网络可行性与单调最小割。这里的强多项式界按精确运算与比较计数；不同模型的数值条件明确分开。

| 主题 | 最强结论 | 证明入口 |
|---|---|---|
| 有向全局最小割 | 非负多项式有界整数容量：确定性 \(m^{3/2+o(1)}\)；单位容量、显式平行弧：\(m^{1+o(1)}\) | [有向全局最小割](directed-global-mincut/README.md)。不宣称压缩一般实容量已有同界。 |
| 实容量 Gomory–Hu 树 | 与数值比无关的 exact partial SSMC、平衡 pivot、值近似树和带结构参数的 exact GH：\(\widetilde O(\sum_J N_J(1+H_J))\) 归约体积，或 \(\widetilde O(N+\sum_C(d_C+p_C))\)。一般 near-linear/subquadratic 仍未解决 | [实容量 GH](gomory-hu/README.md)。 |
| 实权实时间最小比率环 | 非负任意实 transit、任意实费用：\(N2^{O((\log N)^{3/4}(\log\log N)^{1/4})}\) 确定性强多项式算法（[公开预印本](https://hexagonmath.org/2612.11893v1)）；有符号实 transit 的完整可行参数区间另有推广 | [比率环](real-ratio/README.md)。动态实现依赖在稿中明列。 |
| 最小平均环、整数时间及有界实尺度 | 保留 Las Vegas \(3/2+\varepsilon\) 指数论文及其全部历史证明 | [最小平均环完整论文](mean-cycle/README.md)。 |
| 精确参数割 | 有界树宽、低维实数特征、平面共面、一般图参数自适应等 | [参数最小割](parametric-mincut/README.md)。 |
| 动态固定端口流量 | 指定端口图的压缩流见证、有界树宽动态流值/随机访问见证 | [端口流量 oracle](terminal-flow-oracles/README.md)。 |

普通真实容量 MCF 见[实费用流](../real-cost-flow/)，平面专门算法见[平面网络优化](../planar-flow/)。本目录不将尚未闭合的通用任意实输入算法当作已完成结果。
