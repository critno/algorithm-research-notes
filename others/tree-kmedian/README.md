# 树上精确 k-median：任意 k 的新算法

## 问题是什么

给定一棵有 n 个顶点的树 T。每条边有正长度 \(\ell_e\)，每个顶点有非负需求 \(w_v\)。我们要选出 k 个设施，使所有顶点到最近设施的加权距离之和最小：
\[
F(k)=\min_{|S|=k}\sum_{v\in V(T)}w_v\,d(v,S).
\]

模型的几点约定：

- **客户只在顶点上。** 即使允许设施放在边的内部，最优值也与设施只能放在顶点上的离散模型相同。原因是：按最优设施把客户分组后，每组的加权一中位点都可以移到顶点上。这里讨论的不是需求连续分布在边上的那种模型。
- **全 profile** 指求出全部 n 个值 F(k)。如果还要求同时显式输出每个 k 的设施集合，输出量可达 n²。这里只保证任意指定 k 的最优方案可以恢复。

## 为什么有趣

在一般图上，k-median 是 NP-hard 的；在树上则可以多项式求解（Kariv–Hakimi 1979）。对一般加权树和任意 k，经典算法是 Tamir 1996 的 \(\mathcal O(kn^2)\)。k 固定时已有近线性算法；在路径上，任意 k 也已有 \(n^{1+o(1)}\) 的做法。树上任意 k 能否明显快于经典界，是本页关心的问题。

常见的“加罚值”技巧（标量罚值/WQS）在这里不能直接套用。在真实距离模型下，F(k) 关于 k 不一定是凸的；文档中给出了严格的小反例。

## 主要结果

下面按模型分别列出。除最后一类外，其余结果都依赖距离取值落在有限的格点字母表上，这是真实的限制。

**1. 正整数需求，需求与边长有常数上界（最强结果）**

这一类包括单位边长、单位需求的特例。

- 对任意树（度数不限），可以对全部 k 同时求出精确值，确定性时间为 \(n^{13/7+o(1)}\)，指数约 1.857。
- 单个 k 也可以这样求。k 较小时，可以用 \(\widetilde O(nk)\) 的宏树算法。

**2. 正实数需求，需求比值有界**

条件：需求为任意正实数，但比值 \(\rho=w_{\max}/w_{\min}\) 有常数上界；边长为有常数上界的正整数。

- 同一个宏树算法，对任意 k 给出精确的 \(\widetilde O(nk)\) 算法。
- 借助 2026 年的实数 min-plus product/conv，整个 cardinality profile 可在确定性 \(n^{2-\eta/(2+\eta)+o(1)}\) 时间内求出，其中 \(\eta=0.00015\)（指数约 1.999925）。
- 若用 Las Vegas 算法，可在期望意义下取 \(\eta=0.001\)（指数约 1.99950025）。
- 这一指数优势在理论上很小，并且依赖上述模型与多项式黑盒。

**3. 任意非负实数需求（较弱版本）**

条件：需求为任意非负实数（可以为 0，大小比不限）；边长为有常数上界的正整数。

- 我们用加权密度锚点消除权重大小的差距。对指定的 k，精确求解时间为 \(\widetilde O(n k^{2-\eta})\)；若用朴素卷积，则为 \(\widetilde O(nk^2)\)。
- 整个 profile 的时间为 \(\widetilde O(n^{3-\eta})\)。
- 这是不依赖需求比值（无 spread）的版本，结果明确较弱。其中只有边界转移达到 \(\widetilde O(nk)\)；合并子树设施计数时，可变标签字母表带来的额外 k 因子尚未消除。
- 不依赖需求比值的 \(\widetilde O(nk)\) 仍是未完成的路线，不能当作定理。

**4. 任意正实数边长，任意非负实数需求，k 接近 n**

- 对 k=n−d，有确定性 \(\mathcal O(n(d+1)(\min(k,d)+1))\) 算法。因此 k 较大时，时间为 \(\mathcal O(n(d+1)^2)\)。
- 在实数边长不加限制、k 任意的完全一般模型中，目前仍没有完整的加速。

## 任意实数边长下的参数化结果

设树任意，边长为任意正实数，总需求 W 为整数，设施数 K 给定。我们可以在确定性 \(2^{O(K \log(K+2))}(n+W)\,\mathrm{polylog}(n+W+2)\) 时间内精确求解。

- 单位需求时 W=n。
- 对树的高度没有限制。
- 若允许 h 个任意实数需求作为例外，时间多一个 2^h 因子。

详见[完整证明](06-real-length-fpt-integer-demand.md)和[附录及边界](07-real-profile-addendum.md)。

利用 Naor–Schulman–Srinivasan 的确定性完美哈希族，参数部分还可以改成真正的单指数：\(2^{O(K)+h}(n+W)\operatorname{polylog}(n+W+2)\)。见[单指数补充](08-single-exponential.md)。

对一般的任意实数需求（不带例外），FPT 界尚未证明。

## 关键想法

核心是一个几何事实：在最优解中，**每个** Voronoi 单元都很大，而不只是平均很大。理由如下。

- 删去一个设施时，它通往最近的另一个设施的路径，前半段全部属于它自己的 Voronoi 单元。
- 如果这个单元太小，删去该设施的代价就很低。
- 如果有一个很远的点没有被就近服务，新增一个设施的收益就很大。
- 两者合起来，就能做一次有利的交换，与最优性矛盾。

既然每个单元都大，就可以用少量锚点命中所有单元。切掉锚点后剩下的是一些小树，其中每个内部设施都必须服务某个边界锚点，而边界锚点最多两个。

沿这两个锚点之间的主干，两个相邻代表的成本可以写成凹函数 \(G(L_A+R_B)\) 加上可拆分的项。这类成本构成 Monge 矩阵，因此即使每次转移带有任意子树偏移，也能在近线性时间内完成。

## 证明的建议阅读顺序

1. [补参数与 Bellman 标签 DP](01-complement-label-dp.md)：局部距离见证、滑动最小、截断树背包。
2. [交换半径与有限状态树收缩](02-radius-and-finite-state.md)：**每个**最优 Voronoi 单元至少有多少顶点，以及半径上界；固定半径下的 top-tree + monotone convolution。
3. [锚点压缩与 Monge 间隙核](03-anchor-macro-monge.md)：主结构。
   - 每个较大的 Voronoi 单元都必定包含锚点；小组件至多有两个边界锚点。
   - 虚/实代表中心的间隙成本是一个 Monge 核；把合法的支配区域分成矩形后，用 SMAWK 求解。
   - 证明 \(\widetilde O(nk)\) 以及早期的 15/8 版本。
4. [局部 cell-count cap](04-local-cell-cap.md)：在 top-tree 的每个 cluster 中，维护树单元计数的 owner-edge 不变量，把最强的整数版本改进到 13/7。本文件的复杂度取代第 3 篇中的早期复杂度。
5. [消除需求比值假设](05-demand-adaptive-anchors.md)：加权密度锚点的尺度猜测、距离半径的 Lipschitz 性、加权质心构造、合并瓶颈，以及已证明的较弱版本。

## 与已有工作的关系

- Kariv–Hakimi 1979：一般图上的 k-median 是 NP-hard 的；树上可多项式求解。
- Tamir 1996, “An O(pn²) algorithm for the p-median and related problems on tree graphs”：一般加权树、任意 k 的经典 \(\mathcal O(kn^2)\) 算法。
- Benkoczi–Bhattacharya：基于 spine decomposition，给出固定 k 的近线性（\(n\log^{k+2}n\)）算法，参见[原博士论文 Theorem 3.5](https://www.cs.uleth.ca/~benkoczi/files/main-full-oneside.pdf)。固定 k 的结果与这里任意 k 的结果不同。
- 路径上的任意 k 已有基于 Monge k-link path 的 \(n^{1+o(1)}\) 做法，参见 [ESA 2026 Unimodal-Cost k-Median on a Line](https://drops.dagstuhl.de/storage/00lipics/lipics-vol388-esa2026/html/LIPIcs.ESA.2026.79/LIPIcs.ESA.2026.79.html) 中的相关工作与推广。路径上的速度不是本文的贡献。
- 标量罚值/WQS 在真实距离模型下不是普适的办法。文档中给出了严格的非凸 k-profile 小反例，即使是双无权树也会出现。这个反例只排除直接使用离散凸性，并不是计算下界。
- 用到的黑盒：
  - [Jin–Park–Saha–Xu, ICALP 2026 Thm 3](https://drops.dagstuhl.de/storage/00lipics/lipics-vol374-icalp2026/html/LIPIcs.ICALP.2026.119/LIPIcs.ICALP.2026.119.html)：确定性 bounded monotone minplus convolution；
  - [Alman–Vassilevska Williams Thm 35](https://arxiv.org/html/2610.06783v1)：Real MinPlus product，Las Vegas \(n^{2.998}\)；
  - [Chan–Itakura–Ma–Yu Cor 4.9](https://arxiv.org/html/2610.42012v2)：deterministic Real APSP \(n^{2.9997}\)。

  文档严格区分整数与任意实数，绝不把任意实数输入有界整数黑盒。

## 优先权与状态

我们查阅了经典和近期论文，但尚未做穷尽的数学优先权检索与全文重复性查重。因此，这些结果可以称为本研究得到、有待确认的新定理，并附完整证明存档；不能称为已经独立审计的结果，也不能称为首个公认的结果。

## 说明

本目录是完整的数学证明和模型边界说明，不是产品化代码。所有证明都不依赖非公开文件，参考文献均为公开论文。较早文件中的复杂度已被第 04 篇的后续独立上界改进，但旧稿仍保留，作为更易读的中间证明。
