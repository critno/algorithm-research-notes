# 早期密度流与范数归约

**多资源路径的多项式密度流（研究稿）**

本页是 2026-12-25 01:34 的密度流研究稿，整合了多条 AI 辅助数学探索路线的核心推导。它作为研究历史保留。

## 问题是什么

输入是一个有向图，每条边有 \(d\) 个非负有理权值 \(a_{e,i}\)，表示它对 \(d\) 种资源的消耗；每种资源有预算 \(B_i\)。我们要找一条 \(s\)-\(t\) 路径，使每种资源的总消耗都不超过预算，或者只超出一点点。

**例子。** 设 \(d=2\)，两种资源是时间和费用，预算都是 10，并且确实存在一条两项都不超过 10 的路径。取 \(\varepsilon=0.1\)，下面的定理保证算法返回的路径，两项消耗都不超过 11。

## 为什么有趣

传统 DP 为每种资源记录一个数值。维数一高，状态数就爆炸。本研究换了一种表示：用一个低维的概率密度来描述资源状态。

Chen, Li, Rabani, Zhang, [New Results on a General Class of Minimum Norm Optimization Problems](https://doi.org/10.4230/LIPIcs.ICALP.2025.50), ICALP 2025，给出了 MinNorm 与对数个预算约束之间的等价框架，以及路径问题的 \(O(\log\log m)\) 多项式时间近似，并把常数近似列为开放问题。本研究采用概率密度运输的技术，进一步讨论预算放宽和范数近似。

## 基础预算定理

若存在一条 \(s\)-\(t\) 路径，使每种资源的消耗都不超过预算，那么对任意 \(0<\varepsilon\le 1\)，算法返回一条路径，满足

$$\sum_{e\in P}a_{e,i}\le (1+\varepsilon)B_i,\qquad i=1,\ldots,d.$$

- 期望时间为 \(\operatorname{poly}(|I|)(C/\varepsilon)^{O(d)}\)，其中 \(|I|\) 是有理数的二进制输入长度。返回的路径可以直接验算。
- 对应的 gap decision 可以确定性求解。
- 若每一维有不同的精度 \(\varepsilon_i\)，用加权总次数截断，时间依赖变为 \(\operatorname{poly}(|I|)2^{O(d)}\prod_i\varepsilon_i^{-O(1)}\)。

当 \(d=O(\log m)\) 时，每个固定精度下都是多项式时间。通过 rank-slot 归约，对任意单调对称范数的 MinNorm Path 得到随机 PTAS，而不只是常数近似。

## 后续结果

- [BOX-FLOW.md](BOX-FLOW.md)：纯组合的直接盒流算法。用小偏差集合确定性地验证矩形计数，再用乘法权重找近似守恒流；不需要正交多项式、求积公式、SDP 或 LP 黑盒。对资源维数的单指数依赖不变。路径恢复为 Las Vegas。
- [OPTIMAL-MENU.md](OPTIMAL-MENU.md)：原始 MinNorm Path 的最优精度指数。设 \(p=1/\sqrt\varepsilon\)，时间和通用路径表的大小为 `exp(O(p log(1+m/p))) poly(input)`。对未知的单调对称范数，黑盒查询复杂度有匹配的无条件下界。还包括最优值的确定性近似，以及显式范数的条件困难性。
- [MATCHING-AND-FLOW.md](MATCHING-AND-FLOW.md)：对二分图完美匹配和整数容量单商品转运，给出真可行的多预算近似归约，放宽为 \(O(\log d)\)。不能直接声称一般非二分图匹配已经解决。
- [DISCRETE-TRANSPORT.md](DISCRETE-TRANSPORT.md)、[HYPERBOLIC-KERNELS.md](HYPERBOLIC-KERNELS.md)：保留解析版本和有限 Fourier 版本，支持高置信度、正负权的全前缀约束，以及几何区域上的推广。
- [MARKOV-EXTRACTION.md](MARKOV-EXTRACTION.md)：若给定一个可行概率足够大的有限状态 Markov 路径分布，可以确定性地恢复路径。这不是一般情形下的完全去随机化。

## 直观思路

**把状态换成分布。** 把每个资源状态换成由很小的随机偏移形成的分布。通过 Legendre 正交多项式的低总次数投影，整个分布可以用 \(2^{O(d)}\) 个系数编码。沿一条边移动时，分布只是平移。

**用约束刻画流。** 用平方和保证流密度非负，用线性系数约束保证流守恒，用首次越界的通量衡量失败。

**误差不随路径变长而放大。** 任何真正可行的路径都给出一组平移后的可行密度。各资源的累加是单调的，所以一个起始偏移沿整条路径最多首次越界一次。因此误差不会随路径长度多乘一个因子。

**提取路径。** 解出 SDP 后，按照密度随机地沿实际的边走，再验算原始的资源消耗。

**普通 LP 变体。** 构造版本还有一个只用普通有理 LP 的变体：随机选取格点施加非负限制，借助 VC ε-net 界控制整个盒上的负质量；裁掉负部后仍能随机提取路径。这样不需要对 SDP 做数值近似。

**确定性 LP 判定。** 后来进一步得到了确定性的普通有理 LP 判定构造，既不需要随机的非负性抽样，也不需要 SDP。两种证明分别使用有限格点上的正 cubature 与卷积，以及 Fourier 周期正 cubature。路径提取仍为 Las Vegas。具体见下面的 RATIONAL-LP.md 和 FOURIER-LP.md。

## 限制

- SDP 的确定性判定是 gap 判定，不是精确的可行性判定。
- 构造路径目前依赖随机采样。
- 近似比不等于精确最优。
- 资源数任意时，算法不是多项式时间。
- 负资源、一般匹配和树形组合不能直接套用这些结果。

## 文件

- [EXPLAIN-CN.md](EXPLAIN-CN.md)：中文的直观讲解。
- [RANDOM-LP.md](RANDOM-LP.md)：随机普通 LP 版本的完整证明。
- [PROOF.md](PROOF.md)：从头证明直接密度流定理，包括有限格点、有理数位复杂度、首次退出通量和路径提取。
- [RANK-SLOT.md](RANK-SLOT.md)：一般 MinNorm Path 的 PTAS 归约。
- [RATIONAL-LP.md](RATIONAL-LP.md)：基于非周期有理多项式与正 cubature 的确定性 LP 版本。
- [FOURIER-LP.md](FOURIER-LP.md)：独立的有理 Fourier LP 版本。
- [EXTENSIONS.md](EXTENSIONS.md)：有限状态树 DP 与表面嵌入割的推广。
- [APPLICATIONS.md](APPLICATIONS.md)：直接推论，以及尚未解决的推广方向。
