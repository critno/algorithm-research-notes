# 算法研究笔记

这里记录我和 AI 一起做的算法研究，涉及图论、字符串、组合优化和计算几何。部分结果已经整理成论文，其余以证明笔记的形式放在各个专题下。

不少问题的设定是这样的：输入是一张图、一个字符串、一组点或一个网络。它可能被不断插入、删除、修改，也可能带有任意实数权值。我们希望在这种情况下仍能快速、精确地回答一个经典问题。难点通常有三种：已知方法只能给出近似解，要求权值是有界整数，或者每次修改几乎都要重算一遍。



## 主要进展

### 2026 年 12 月 31 日

- **[素域根积与 Hermite 插值](fundamental-algorithms/dense-finite-field-polynomial-arithmetic/prime-field-hermite/README.md)**：任意重根的素域根积为 \(O((n+q)\sqrt{\log(n+q)})\) word-RAM 时间，\(q=O(n)\) 时为严格半对数；全域长度 \(h\le q\) 的 Hermite 正逆变换为 \(O(qh\sqrt{\log(qh)})\)。不含任意扩域。

- **[多项式乘法的严格半对数界](fundamental-algorithms/fast-polynomial-and-set-series/strict-half-log/README.md)**：在特征零或特征大于某个固定多对数阈值的域上，统一确定性 \(O(n\sqrt{\log n})\) 域运算与索引操作；对给定字大小整数模数 \(c\le n^D\)，通过辅助素域和 CRT 得同样的 word-RAM 时间。沿用 Alman 的新变换，补充了特征移植和统一执行证明；任意小特征域、线性空间仍未解决。

- **[动态四顶点诱导子图计数](graphs/dynamic-four-vertex-induced-counting/README.md)**：一般无向图同时维护全部 11 类四顶点诱导子图数量，确定性最坏 \(\widetilde O(m^{0.940})\) 更新、常数查询；其中非诱导菱形的经典摊还 \(2/3\) 指数也落实到了最坏更新时间。
- **[动态纪录链聚合](data-structures/dynamic-record-monoid/README.md)**：数组可任意单点修改，区间内从左到右只保留刷新最大值的位置，并对它们作有序、可非交换的聚合。确定性在线摊还 \(O(\log n)\)，线性空间；推广至动态三边 skyline。
- **[动态子串长度谱的条件下界](strings/dynamic-substring-profiles/length-spectrum-lower-bound/README.md)**：OMv 猜想下，即使只替换二元字符串中的单个字符，更新和任意长度的精确频率谱查询若分别为 \(O(n^\alpha)\)、\(O(n^\beta)\)，也须满足 \(2\alpha+\beta\ge1\)。多对数查询时，更新的根号指数条件最优。

- **[全动态精确四元环计数](graphs/dynamic-four-cycle-counting/README.md)**：一般无向简单图任意边插删，确定性最坏 \(\widetilde O((m+1)^{0.589})\) 更新，维护整个图的四元环总数；此前 [Assadi–Shah 2025](https://arxiv.org/abs/2504.10748) 的界为 \(O(m^{0.65686})\)。 此界依赖 [Uznański 2026 预印本](https://arxiv.org/html/2610.10494v2) 的矩形乘法界；原 \(0.603\) 版本只用 2025 年上界。
- **[动态四元团精确计数](graphs/dynamic-four-clique-counting/README.md)**：一般无向图，插入或删除一条边后，维护四个顶点两两相连的四元团总数。确定性最坏更新 \(\widetilde O(m^{0.940})\)，查询 \(O(1)\)。此前组合算法的线性条件下界不限制这里使用的快速矩阵乘法。指数仅使用 SODA 2025 的矩形乘法界。
- **[动态公共邻居与局部子图计数](graphs/dynamic-local-subgraph-counting/README.md)**：带动态点权的公共邻居和，确定性最坏更新、查询 \(\widetilde O(m^{0.570})\)；指定顶点的三角形数，两者均为 \(\widetilde O(m^{0.603})\)；全图非诱导 paw、三边简单路径计数，分别为 \(\widetilde O(m^{0.603})\)、\(\widetilde O(\sqrt m)\) 最坏更新和常数查询。
- **[动态一维集合覆盖与区间图算法](graphs/dynamic-interval-graphs/README.md)**：数轴上的点和闭区间都可以任意插入、删除。目标是始终维护精确的最优集合覆盖，也就是用最少的区间盖住全部点。例如，点为 1、4、6，区间为 \([0,2]\)、\([1,5]\)、\([4,7]\) 时，最优值是 2；再插入 \([0,7]\) 后，最优值变成 1。本结果的更新为确定性摊还 \(O(\log^6 n)\)，查询最优值为 \(O(1)\)，最优解成员询问为 \(O(\log^3 n)\)。在相同的查询模型下，此前的 [SODA 2022 算法](https://arxiv.org/abs/2111.01196) 给出的是 \((1+\varepsilon)\) 近似。方法从动态区间图的精确距离出发，给出一种动态维护周期单调贪心的方式。动态区间图距离、最小支配集和固定半径距离支配集也都是这一结构的应用。
- **[完全动态最短覆盖串](strings/dynamic-shortest-cover/README.md)**：如果字符串的每个位置都落在子串 \(C\) 的某次出现之内，就说 \(C\) 覆盖了这个字符串。例如 `aba` 覆盖 `abaaba`。本结果支持任意单字符插入、删除和修改，更新为最坏 \(\widetilde O(K)\)；对当前串中任意长为 \(m\) 的子串，查询时间为 \(\widetilde O(1+m/K)\)。更新与查询之间可以通过 \(K\) 权衡。此外，还能以压缩形式表示全部覆盖长度。
- **[动态最短低频子串](strings/dynamic-rare-substrings/README.md)**：支持多对数时间的点编辑。每次给定区间与阈值，找覆盖该区间且在全串中出现次数不超过阈值的最短子串。查询为确定性最坏 \(\widetilde O(\sqrt n)\)。另有[动态不同回文串与频次、长度统计](strings/dynamic-palindromes/README.md)。
- **[数字约束下的素数计数](fundamental-algorithms/prime-digit-counting/README.md)**：这里统计数位满足某种约束的素数个数，例如十进制写法中不含数字 7 的素数。约束可以是任意固定进制下的显式 DFA。当状态数 \(S\) 满足 \(\log S=o(\log N)\) 时，精确计数的核心时间为 \(N^{o(1)}\)。用线性规模布尔电路描述的数位约束同样适用。
- **[大光滑模数的素数乘积与 LCM](fundamental-algorithms/prime-products/README.md)**：这里求素数乘积与 LCM 对一个大模数的余数。当模数位长为 \(O(\log N)\)、最大素因子为 \(N^{o(1)}\) 时，可以确定性地在 \(N^{o(1)}\) 时间内求模，其中包括素数乘积模 \(2^{\Theta(\log N)}\)。算法不需要预先给定模数的分解。
- **[实时在线卷积](fundamental-algorithms/realtime-online-convolution/README.md)**：输入序列逐项给出，每读入一项，就要立刻输出下一个卷积系数。这里两个输入序列都可以依赖此前的输出。在固定小素域上的 word-RAM 中，每个系数的计算时间为确定性最坏 \(\log^{o(1)} n\)，空间为线性。
- **[快速子集卷积及集合幂级数](fundamental-algorithms/fast-polynomial-and-set-series/README.md)**：子集卷积要对 \(k\) 元集合的所有子集 \(S\) 计算 \(h(S)=\sum_{T\subseteq S} f(T)g(S\setminus T)\)。在小素域 word-RAM 上，子集卷积的时间为 \(O_\varepsilon(2^k k^\varepsilon)\)，集合幂级数复合及幂投影的时间为 \(O_\varepsilon(2^k k^\varepsilon+m)\)。另给出任意域上 Taylor shift 的统一实际算法。
- **[正特征环上的多项式乘法与 Taylor 平移](fundamental-algorithms/positive-characteristic-ring-arithmetic/README.md)**：系数环可以含零因子、幂零元，甚至不交换。对固定正特征 \(c\)，乘法与中心平移均为确定性 \(O_{c,\varepsilon}(n\log^{1/2+\varepsilon}n)\) 环运算、线性空间，不要求输入系数可逆。
- **[有限域上的多项式根积与插值](fundamental-algorithms/dense-finite-field-polynomial-arithmetic/README.md)**：任意有限域，域大小 \(q=\Theta(n)\) 时，从 \(n\) 个根（允许重复）恢复系数与任意互异点插值均达到确定性 \(O_\varepsilon(n\log^{1/2+\varepsilon}n)\) word-RAM 时间。利用加法群卷积计算乘法群的指数和，省掉乘积树的额外一层对数。

以上均为研究稿。各专题附有完整的数学证明和精确参考测试；这些测试并不代表完整复杂度实现，也不代表同行评审。

### 2026 年 12 月 30 日

- **[固定正特征的形式幂级数复合](fundamental-algorithms/power-series-composition/README.md)**：本结果计算两个形式幂级数的截断复合。在任意固定正特征的交换环上，算法为确定性 \(O_{c,\varepsilon}(n\log^{7/6+\varepsilon}n)\) 时间、线性空间。核心是两级张量编码与快速傅里叶变换。（研究稿）

- **[积性函数的精确与近似求和](fundamental-algorithms/multiplicative-function-summation/README.md)**：素数幂值由输入整系数多项式给出，且描述长度、次数与系数位长均为 \(\operatorname{poly}(\log n)\) 时，确定性精确求和为 \(2^{O(\log n/(\log\log n)^{1/6})}=n^{o(1)}\)。非负函数还有无条件 FPRAS，时间关于 \(\log n\)、输入大小和 \(1/\varepsilon\) 为多项式；带符号函数仅保证按绝对质量归一的加性误差。一般布尔电路的精确求和与 \(\#\mathrm{CircuitSAT}\) 的亚指数计数等价。（研究稿）
- **[区间限制下矩阵秩与行列式精确计数](fundamental-algorithms/matrix-rank-determinant-counting/README.md)**：每个矩阵元素可独立取整数区间，模素数秩分布与模素数幂行列式余数区间计数为 \(2^{O(k^2b/\sqrt{\log b})}\) 位时间（省略多项式因子，维数 \(k\le b^{O(1)}\)，\(b\) 是模数位长）。依赖 Ni 计数网络。

### 2026 年 12 月 29 日

- **[高维离线偏序计数](geometry/offline-dominance-counting/README.md)**：给定 \(d\) 维空间中的 \(n\) 个点，要对每个点精确数出它支配的点数。固定 \(d\ge3\) 时，算法为确定性 \(O_d(n\log^{d-2+2^{-(d-1)}}n)\) 时间；三维时为 \(O(n\log^{5/4}n)\)。关键是用稀疏进位事件实现多层字打包分块。另给出维度增长时的统一界。（研究稿）

### 2026 年 12 月 28 日

- **[全动态精确全局最小割](graphs/dynamic-global-mincut/README.md)**：这里处理一般无向无权简单图上的全动态问题。更新为确定性最坏 \(n^{2/3+o(1)}\)，割值查询为 \(O(1)\)。如果预先知道全程边数上界 \(M\)，时间界为 \(\min\{n^{2/3},\sqrt M\}n^{o(1)}\)（研究稿）。 [预印本](https://hexagonmath.org/2612.11899v1)
- **[全动态极大匹配](graphs/dynamic-maximal-matching/README.md)**：隐式维护为确定性最坏 \(\min\{n^{1/2+o(1)},(m+1)^{1/3+o(1)}\operatorname{polylog}n\}\)。如果要显式维护实际的匹配边集，时间为 \(\widetilde O(\min\{n^{3/4},M^{3/7}\})\)，其中 \(M\) 是全程边数上界（研究稿）。 [预印本](https://hexagonmath.org/2612.11900v1)

### 2026 年 12 月 27 日

- **[一般实数最小费用流](real-weight-network-optimization/real-cost-flow/subquadratic-all-real/README.md)**：费用、容量和供需都可以是任意实数。[公开预印本](https://hexagonmath.org/2612.11890v1) 给出确定性强多项式 \(O_\varepsilon(N^{34/19+\varepsilon})\) 算法。它依赖两类混合模型近线性子程序的推广，并给出完整的原始对偶求解及证明。
- **[最小文法（SGP）](strings/smallest-grammar-approximation/README.md)**：本结果给出确定性线性时间的 \(O(R/\log R)\) 近似算法，其中 \(R=1+\lceil\log(n/g)\rceil\)，\(g\) 为最优文法大小。另给出它与多目标加法链之间的双向近似规约。[论文](strings/smallest-grammar-approximation/latest-approximation/main.pdf)
- **[四维动态最大内积](geometry/4d-mips/README.md)**：坐标可以是任意实数。精确最坏查询和摊还更新均为 \(O(N^{1/3-\epsilon})\)。三维欧氏最近邻也有同样的界，异色最近点对的摊还更新时间同阶。显式指数的证明仍在核验。
- **[平面实数费用流](real-weight-network-optimization/planar-flow/README.md)**：允许实数费用、容量及供需，给出确定性强多项式 \(N^{11/7+o(1)}\) 算法（研究稿）。

### 12 月 26 日

- **[实权网络优化](real-weight-network-optimization/README.md)**：本结果将 Matoya 算法的时间改善到 \(N2^{O((\log N)^{2/3}(\log\log N)^{1/3})}\)，子指数额外因子从 \(3/4\) 降至 \(2/3\)。下面几个问题也都有相应改进：实费用、多项式有界整数容量与供需的费用流，实权二分匹配，以及任意实权最短路。
- **[最小平均权环与比率环](real-weight-network-optimization/cuts-and-ratio/mean-cycle/README.md)**：在 Matoya 实权匹配的基础上，得到期望 \(O_\epsilon((n+m)^{3/2+\epsilon})\) 的 Las Vegas 强多项式算法。如果进一步允许通行时间为任意非负实数，对应的[比率环](real-weight-network-optimization/cuts-and-ratio/real-ratio/README.md)问题有确定性强多项式 \(N2^{O((\log N)^{3/4}(\log\log N)^{1/4})}\) 的近线性确定性强多项式算法（[公开预印本](https://hexagonmath.org/2612.11893v1)，伴随证明见专题）。
- **[统一动态字符串结构](strings/dynamic-classical-strings/README.md)**：用同一套上下文、字符串顺序和周期结构，支持 AC、SAM、CDAWG、Lyndon 及重复串相关查询。修改为确定性摊还多对数时间。
  - **[动态本质不同子串数](strings/dynamic-classical-strings/dynamic-distinct-substrings/README.md)**：单字符修改为确定性摊还 \(O(\log^5 N\,\mathrm{polyloglog}\,N)\)，块修改多一重对数，查询为 \(O(1)\)。
  - **[动态 Lyndon 分解](strings/dynamic-classical-strings/dynamic-lyndon-factorization/README.md)**：块修改与内部查询均为确定性最坏 \(O(\log^{2+o(1)}N)\)。
- **[动态 LZ77](strings/dynamic-lz77/README.md)**：更新为确定性最坏 \(\widetilde O(n^{2/3})\)，查询为多对数时间，空间为 \(\widetilde O(z)\) 字。
- **[二维动态最近邻与异色最近点对](geometry/dynamic-nearest-neighbor/README.md)**：坐标可以是任意实数。精确更新为确定性最坏多对数时间；最近邻查询为 \(O(\log^2 N)\)，异色最近点对查询为 \(O(1)\)，空间为线性。
- **[带权树 \(k\)-center](combinatorial-optimization/weighted-tree-k-center/README.md)**：中心可以放在边上任意位置（连续模型），也可以只放在顶点上（离散模型）。在两种模型下，对任意 \(k\) 和任意点权，都有确定性 \(O(n)\) 算法。
- **[实权最小树形图](graphs/minimum-cost-arborescence/README.md)**：给出确定性 \(O(n+m\sqrt{\log n}(\log\log n)^{1/4})\) 算法，突破了排序界（研究稿）。 [预印本](https://hexagonmath.org/2612.11904v1)
- **[固定点对多边失效可达性](graphs/fixed-pair-fault-oracles/README.md)**：对一对固定的点，询问若干条边失效后它们是否仍然可达。对任意固定的故障数 \(k\)，预处理为确定性 \(O_k(n+m)\)，空间为 \(O_k(n)\) 字，查询为最坏 \(O_k(1)\)。

### 12 月 25 日

- **[多资源路径与 MinNorm](multi-resource-optimization/README.md)**：路径同时消耗多种资源，每种资源各有预算。确定性算法允许资源预算放宽 \(1+\varepsilon\) 倍，得到的路径费用不超过原预算下的最优值。运行时间关于图规模近线性，关于资源维度单指数。由此推出 MinNorm 最短路的近似方案，以及强多项式双准则 RSP。
- **[有向单源最宽路（SSBP）](graphs/directed-ssbp/README.md)**：最宽路指路径上最小边容量尽量大的路径。本结果是随机期望 \(O(n+m\log\log n)\) 算法，核心是带权序列的计费方法。

### 12 月 24 日

- **[动态区间笛卡尔树](data-structures/dynamic-cartesian/README.md)**：槽位固定，每个槽位的优先级可以任意替换。更新为最坏 \(O(\log^2 n)\)，区间查询为 \(O(\log n)\)。

### 12 月 17 日

- **[Knuth 有向树形图 Gray code](graphs/directed-arborescence/README.md)**：一般有向图的全部根树形图可以排成一个不重复的序列，其中相邻两棵只换一个父弧。[Lean 形式化证明](https://github.com/critno/arborescence-gray-code-lean)；另有线性总时间的纸笔方案。

### 12 月 12 日

- **[动态闭线段上包络](geometry/dynamic-segments/README.md)**：支持任意在线实数线段的插入、删除和最高点查询，给出单对数时间、线性空间的方案。

### 12 月 2–3 日

- **[完全动态不交区间](data-structures/dynamic-interval-scheduling/README.md)**：区间可以在线插入、删除，需要精确维护两两不交区间的最大数量。12 月 3 日得到确定性摊还 \(O(\log^4 n)\) 的方法。后来 Akiba 达到 \(O(\log^3 n)\)（固定容量）；这里保留早期研究和代码。
- **[确定性素数枚举](fundamental-algorithms/prime-enumeration/README.md)**：在 word RAM 上输出前 \(k\) 个素数，总时间为最坏 \(O(k)\)。[arXiv:2612.05929](https://arxiv.org/abs/2612.05929)

### 11 月 25 日

- **[确定性实数矩阵乘积验证](fundamental-algorithms/matrix-product-verification/README.md)**：在精确实数算术与符号判断模型下，矩阵乘积验证的复杂度与矩阵乘法指数等价。[arXiv:2611.34814](https://arxiv.org/abs/2611.34814)

### 10 月 27 日

- **[最小文法精确算法](https://arxiv.org/abs/2610.32298v2)**：任意字母表上的亚指数时间、多项式空间算法（10 月 23 日发布第一版）。

## 按领域查找

| 方向 | 主要内容 |
| --- | --- |
| [字符串与压缩](strings/README.md) | 经典字符串结构、动态 LZ77、最小文法、BBWT、压缩索引 |
| [实权网络优化](real-weight-network-optimization/README.md) | 匹配、费用流、最短路、平均环与比率环、割 |
| [计算几何](geometry/README.md) | 动态最大内积、最近邻、异色最近点对、线段上包络、矩形查询、Skyline、高维偏序计数 |
| [图算法](graphs/README.md) | 动态最小割和极大匹配、最宽路、最小树形图、故障可达性、树形图枚举 |
| [组合优化](combinatorial-optimization/README.md) | 带权树 k-center、树上二次优化、拟阵优化、Monge 矩阵和区间 LIS |
| [多资源组合优化与 MinNorm](multi-resource-optimization/README.md) | 多资源路径、RSP、MinNorm 最短路 |
| [动态数据结构](data-structures/README.md) | 动态区间笛卡尔树、完全动态不交区间 |
| [基础算法](fundamental-algorithms/README.md) | 素数枚举、积性函数求和、形式幂级数复合、矩阵乘积验证 |

[其他研究](others/README.md) · [MinNorm 路径旧入口](minnorm-path/README.md)
