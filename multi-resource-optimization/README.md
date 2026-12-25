# 多资源组合优化与最小范数路径

## Abstract / 摘要

研究同时具有多个加性资源限制的组合优化问题，以及由资源向量或选中元素权值列表定义的范数目标。针对一般有向图，最新候选定理给出确定性单源全目标算法：在每个预算允许 \(1+\varepsilon\) 倍放宽时，价格不超过严格可行的原最优值，时间为 \(C^d\varepsilon^{-2d-O(1)}(m+n\log n)\operatorname{poly}(d,L)\)。另一条双准则算法取消对权值数量级的算术运算次数依赖；普通单预算 RSP 的时间为 \(\widetilde O((m+n)/\varepsilon^2)\)。此外，任意单调对称的物理边权范数取得匹配的黑盒查询精度指数。

## Introduction / 引言

经典最短路只优化一个加性代价。若同时约束耗时、价格、能耗等多个资源，最优路径需要在多个坐标间权衡；即使一个预算，Restricted Shortest Path（RSP）已是 NP-hard。传统舍入 DP 容易在资源维数、精度或数值范围上产生很大的开销。另一方面，[Chen、Li、Rabani、Zhang（ICALP 2025）](https://doi.org/10.4230/LIPIcs.ICALP.2025.50) 将一般最小范数优化与若干预算约束联系起来，使多预算算法成为处理范数问题的通用工具。

[Ashvinkumar（2026 年 10 月，v2）](https://arxiv.org/abs/2610.18337v2) 已给出确定性近线性时间的多资源双准则 RSP，并在单源全目标情形提出强多项式次 \(mn\) 时间的开放方向。因此本研究并不以首次确定性近线性为卖点，而是进一步研究精确保价、算术强多项式性、精度指数及其他组合对象上的推广。双准则主定理对不同资源精度的完整因子为 \(2^{O(d)}\prod_i\lceil C\varepsilon_i^{-2}\log(2+(d+1)/\varepsilon_p)\rceil\)，乘近线性图时间及普通多对数因子。两条定理的保证和模型应分别理解。

建议从 [12 月 25 日研究更新](DEC25-RESEARCH-UPDATE.md) 开始；以下保留早期密度流、范数归约与匹配推广的详细研究稿。

## 原研究稿与详细资料

# 多资源路径的多项式密度流（研究稿）

**2026-12-25 01:34，研究稿更新。** 这是理论算法稿，尚未进行完整的工程实现或外部同行评审。原始结果来自多路线 AI 辅助数学探索，当前稿合并核心推导，并保留已知限制。

## 最新主结果

- [BOX-FLOW.md](BOX-FLOW.md)：纯组合直接盒流算法，通过小偏差集合确定性验证矩形计数，再用乘法权重找近似守恒流；无需正交多项式、求积公式、SDP 或 LP 黑盒。单指数资源维数依赖不变。路径恢复为 Las Vegas。
- [OPTIMAL-MENU.md](OPTIMAL-MENU.md)：原始 MinNorm Path 的最优精度指数，设 \(p=1/\sqrt\varepsilon\)，时间和通用候选路径表大小为 `exp(O(p log(1+m/p))) poly(input)`；未知单调对称范数的黑盒查询复杂度有匹配无条件下界。还包括确定性最优值近似和显式范数的条件困难性。
- [MATCHING-AND-FLOW.md](MATCHING-AND-FLOW.md)：二分图完美匹配、整数容量单商品转运的真可行多预算近似归约，具有 \(O(\log d)\) 放宽；不能直接声称一般非二分图匹配已解决。
- [DISCRETE-TRANSPORT.md](DISCRETE-TRANSPORT.md)、[HYPERBOLIC-KERNELS.md](HYPERBOLIC-KERNELS.md)：保留解析与有限 Fourier 版本，支持高置信度、正负权全前缀约束与几何区域的推广。
- [MARKOV-EXTRACTION.md](MARKOV-EXTRACTION.md)：给定有足够可行概率的有限状态 Markov 路径分布时，确定性恢复；不是一般情况下的完全去随机化。

## 基础预算定理

给定有向图，每条边有 \(d\) 个非负有理权值 \(a_{e,i}\)，每一维有预算 \(B_i\)。若存在一条 \(s\)-\(t\) 路径使每个资源消耗都不超过预算，那么对于任意 \(0<\varepsilon\le 1\)，算法返回一条路径满足

$$\sum_{e\in P}a_{e,i}\le (1+\varepsilon)B_i,\qquad i=1,\ldots,d.$$

期望时间 \(\operatorname{poly}(|I|)(C/\varepsilon)^{O(d)}\)，其中 \(|I|\) 是有理数二进制输入长度；返回的路径可直接验算。对应的 gap decision 可以确定性求解。若每维有不同精度 \(\varepsilon_i\)，加权总次数截断将时间依赖改为 \(\operatorname{poly}(|I|)2^{O(d)}\prod_i\varepsilon_i^{-O(1)}\)。

当 \(d=O(\log m)\) 时，每个固定精度下均为多项式时间。通过 rank-slot 归约，对任意单调对称范数的 MinNorm Path 得到随机 PTAS，而不仅仅是常数近似。

## 直观思路

传统 DP 对每个资源记录一个数值，维度一高，状态就爆炸。我们把一个资源状态换成很小的随机偏移形成的分布；通过 Legendre 正交多项式的低总次数投影，把整个分布编码为 \(2^{O(d)}\) 个系数。沿边移动时，分布只发生平移。使用平方和保证流密度非负，用线性系数约束保证流守恒，用首次越界的通量衡量失败。

任何真正可行路径提供一组平移后的密度可行解。由于各资源累加单调，一个起始偏移在整个路径上最多首次越界一次，所以误差不随路径长度乘上额外因子。解出 SDP 后，可根据密度随机顺着实际边走，并验算原始资源消耗。

构造版本还有一个只使用普通有理 LP 的变体：随机取格点限制非负，借助 VC ε-net 界控制整个盒上的负质量；裁掉负部后仍能随机提取路径。无须对 SDP 做数值近似。

更新：进一步得到无需随机非负性抽样、也无需 SDP 的确定性普通有理 LP 判定构造。两种证明分别使用有限格点的正 cubature 和卷积、以及 Fourier 周期正 cubature。路径提取仍为 Las Vegas。具体见下方两个补充稿。

## 文件
- [EXPLAIN-CN.md](EXPLAIN-CN.md)：中文直观讲解。
- [RANDOM-LP.md](RANDOM-LP.md)：随机普通 LP 版本的完整证明。
- [PROOF.md](PROOF.md)：从头证明直接密度流定理，含有限格点、有理数位复杂度、首次退出通量、提取。
- [RANK-SLOT.md](RANK-SLOT.md)：一般 MinNorm Path 的 PTAS 归约。
- [RATIONAL-LP.md](RATIONAL-LP.md)：非周期有理多项式与正 cubature 的确定性 LP 版本。
- [FOURIER-LP.md](FOURIER-LP.md)：独立的有理 Fourier LP 版本。
- [EXTENSIONS.md](EXTENSIONS.md)：有限状态树 DP 与表面嵌入割的推广。
- [APPLICATIONS.md](APPLICATIONS.md)：直接推论与尚未解决的推广方向。

## 与前人工作的关系

Chen, Li, Rabani, Zhang, [New Results on a General Class of Minimum Norm Optimization Problems](https://doi.org/10.4230/LIPIcs.ICALP.2025.50), ICALP 2025, 给出 MinNorm 和对数个预算约束的等价框架、路径问题的 \(O(\log\log m)\) 多项式时间近似，并将常数近似列为开放问题。本文研究稿使用不同的概率密度运输技术，得到更强的预算放宽和范数近似候选。不声称已有独立同行评审或正式发表。

**限制：** SDP 确定性判定是 gap 判定，不是精确可行性判定；构造路径目前依赖随机采样；近似比不等于精确最优；任意数量的资源不是多项式；负资源、一般匹配与树形组合不能直接套用。
