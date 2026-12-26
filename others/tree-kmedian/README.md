# 树上精确 k-median：任意 k 的新算法

## 模型
树 T 有 n 个顶点，每边正长度 \(\ell_e\)，每顶点非负需求 \(w_v\)。选择 k 个设施，最小化
\[
F(k)=\min_{|S|=k}\sum_{v\in V(T)}w_v\,d(v,S).
\]
客户只在顶点；设施允许在任意树边内部时与顶点离散模型具有相同最优值（按最优设施分组，每组加权一中位点可移至顶点）。不是连续边需求的另一种模型。全 profile 指给出全部 n 个 F(k) 值；若要求同时显式输出所有设施集合，输出量可达 n²，这里只保证任意指定 k 的最优方案可恢复。

## 最强已闭合结果
**需求均为正整数且需求、边长上界均为常数**（单位边、单位需求特例）：任意树，不限度数，对于全部 k 同时求精确值，确定性 \(n^{13/7+o(1)}\) 时间，约1.857指数。单个 k 同样可求；较小 k 可用 \(\widetilde O(nk)\) 宏树算法。

**需求为任意正实数但比值 \(\rho=w_{\max}/w_{\min}\) 有常数上界，边长为上界常数的正整数：** 同一个宏树算法给任意 k 精确 \(\widetilde O(nk)\)；使用 2026 年真实数 min-plus product/conv 时，整个 cardinality profile 可以达到确定性 \(n^{2-\eta/(2+\eta)+o(1)}\)，\(\eta=0.00015\)（指数约1.999925），或 Las Vegas 期望 \(\eta=0.001\)（约1.99950025）。这一很小的理论指数优势承认依赖上述模型与多项式黑盒。

**需求任意非负实数（可为0且无大小比限制），边长为上界常数的正整数：** 用加权密度锚点消除权重大小差，得到确切 \(\widetilde O(n k^{2-\eta})\)（指定 k；使用朴素卷积为 \(\widetilde O(nk^2)\)），整 profile 为 \(\widetilde O(n^{3-\eta})\)。其中只有边界转移达 \(\widetilde O(nk)\)，合并子树设施计数时变量标签字母表的额外 k 尚未消除。明确是较弱的无 spread 版本，不可把未闭合的无 spread \(\widetilde O(nk)\) 作为定理。

**任意正实数边长、任意非负实需求：** 对于 k=n−d，deterministic \(\mathcal O(n(d+1)(\min(k,d)+1))\)，从而大 k 时 \(\mathcal O(n(d+1)^2)\)。全一般 arbitrary-k 无限制实边模型仍旧没有完整加速。距离格点的有限字母表是上述其余结果的真实限制。

## 任意实边长的参数化新结果

对于任意树、任意实数正边长、总整数需求 W，给定设施数 K，可在确定性 2^{O(K log(K+2))}(n+W) polylog(n+W+2) 时间精确求解；单位需求时 W=n，无树高度限制。允许 h 个任意实需求例外则多一个 2^h 因子。[完整证明](06-real-length-fpt-integer-demand.md) · [附录及边界](07-real-profile-addendum.md)。利用 Naor–Schulman–Srinivasan 的确定性完美哈希族，还可把参数改为真正的单指数 \(2^{O(K)+h}(n+W)\operatorname{polylog}(n+W+2)\)。见[单指数补充](08-single-exponential.md)。一般任意实需求的无例外 FPT 界尚未证明。

## 证明建议阅读顺序
1. [补参数与 Bellman 标签 DP](01-complement-label-dp.md)——局部距离见证、滑动最小、截断树背包。
2. [交换半径与有限状态树收缩](02-radius-and-finite-state.md)——**每个**最优 Voronoi 单元至少多少顶点、半径上界；固定半径下的 top-tree + monotone convolution。
3. [锚点压缩与 Monge 间隙核](03-anchor-macro-monge.md)——主结构：较大的每个 Voronoi 单元必见锚点，小组件至多有两个边界锚点；虛/实代表中心的间隙成本是一个 Monge 核，合法支配区域分成矩形做 SMAWK。证明 \(\widetilde O(nk)\) 及早期15/8版本。
4. [局部 cell-count cap](04-local-cell-cap.md)——在 top-tree 每个 cluster 中树单元计数的 owner-edge 不变量；把最强整数版改进至13/7。此文件优先于3中早期复杂度。
5. [消除需求比值假设](05-demand-adaptive-anchors.md)——加权密度锚点的尺度猜测、距离半径的 Lipschitz 性、加权质心构造、合并瓶颈与已闭合弱版。

核心几何的直观理由：删一个设施时，其前往最近其他设施的路径前半段全部属于它自己的 Voronoi 单元。若单元太小，删除代价低；若存在很远未服务点，新增设施收益大；这与最优交换矛盾。得到「每个单元都大」而非只是平均大。于是用少量锚点命中所有单元，剩下小树里每个内部设施必须服务一个边界锚点，最多两个。沿这两个锚点之间主干，两相邻代表的成本可化为凹函数 \(G(L_A+R_B)\) 加可拆项，Monge 矩阵使每次带任意子树偏移的转移近线性。

## 前人研究及边界
- Kariv–Hakimi 1979：一般图 k-median NP-hard；树上可多项式。
- Tamir 1996: “An O(pn²) algorithm for the p-median and related problems on tree graphs”，一般加权树任意 k 的经典 \(\mathcal O(kn^2)\)。
- Benkoczi–Bhattacharya：spine decomposition，固定 k 的近线性（\(n\log^{k+2}n\)）算法；参见[原博士论文 Theorem3.5](https://www.cs.uleth.ca/~benkoczi/files/main-full-oneside.pdf)。固定 k 与此处任意 k 结果不同。
- 路径上的任意 k 已有 Monge k-link path 的 \(n^{1+o(1)}\) 做法，参见[ESA2026 Unimodal-Cost k-Median on a Line](https://drops.dagstuhl.de/storage/00lipics/lipics-vol388-esa2026/html/LIPIcs.ESA.2026.79/LIPIcs.ESA.2026.79.html) 中相关工作与推广，不能把路径上的速度说成本文贡献。
- 真实距离模型的标量罚值/WQS 不是普适解决办法：文档中给了严格的非凸 k-profile 小反例，连双无权树也会出现。它仅排除直接使用离散凸性，非计算下界。
- [Jin–Park–Saha–Xu, ICALP2026 Thm3](https://drops.dagstuhl.de/storage/00lipics/lipics-vol374-icalp2026/html/LIPIcs.ICALP.2026.119/LIPIcs.ICALP.2026.119.html) 确定性 bounded monotone minplus convolution；[Alman–Vassilevska Williams Thm35](https://arxiv.org/html/2610.06783v1) Real MinPlus product Las Vegas \(n^{2.998}\)；[Chan–Itakura–Ma–Yu Cor4.9](https://arxiv.org/html/2610.42012v2) deterministic Real APSP \(n^{2.9997}\)。文档区分整数与任意实数，绝不向有界整数黑盒输入任意实数。
- 优先级：已查经典/近期论文，尚未作穷尽的数学优先权与全文重复性查重。因此可称研究得到的候选新定理、完整证明存档，不能称已独立审计或首个已公认结果。

## 说明
此包为完整数学证明和模型界限，非产品化代码。所有证明未依赖非公开文件；参考文献均为公开论文。文档中较早复杂度由04的后续独立上界改进，但保留旧稿作为易读中间证明。
