# 算法研究笔记

这里记录我和 AI 一起做的算法研究，主要涉及图论、字符串、组合优化和计算几何。有些结果已经整理成论文，其余以证明笔记的形式放在各个专题下。

## 主要进展

### 2026 年 12 月 31 日

- **[动态一维集合覆盖与区间图算法](graphs/dynamic-interval-graphs/README.md)**：从动态区间图精确距离出发，建立周期单调贪心的动态维护方法。任意点和闭区间插删的精确集合覆盖，确定性摊还 \(O(\log^6 n)\) 更新、\(O(1)\) 最优值、\(O(\log^3 n)\) 最优解成员询问；此前相同查询模型的 [SODA 2022 算法](https://arxiv.org/abs/2111.01196) 需 \((1+\varepsilon)\) 近似。动态区间图距离、最小支配集及固定半径距离支配集也是这一结构的应用。
- **[完全动态最短覆盖串](strings/dynamic-shortest-cover/README.md)**：任意单字符插删改，最坏 \(\widetilde O(K)\) 更新，任意长 \(m\) 的当前子串 \(\widetilde O(1+m/K)\) 查询；还可压缩表示全部覆盖长度。
- **[动态最短低频子串](strings/dynamic-rare-substrings/README.md)**：任意区间和询问时指定的频率阈值，多对数点编辑、确定性最坏 \(\widetilde O(\sqrt n)\) 查询。另有[动态不同回文串与频次、长度统计](strings/dynamic-palindromes/README.md)。
- **[数字约束下的素数计数](fundamental-algorithms/prime-digit-counting/README.md)**：任意固定进制的显式 DFA，在状态数 \(S\) 满足 \(\log S=o(\log N)\) 时精确计数的核心时间为 \(N^{o(1)}\)；线性规模布尔电路的数位约束也适用。
- **[大光滑模数的素数乘积与 LCM](fundamental-algorithms/prime-products/README.md)**：模数位长 \(O(\log N)\)、最大素因子 \(N^{o(1)}\) 时，确定性 \(N^{o(1)}\) 求模，包含素数乘积模 \(2^{\Theta(\log N)}\)；无需预先给定模数分解。
- **[实时在线卷积](fundamental-algorithms/realtime-online-convolution/README.md)**：固定小素域 word-RAM，两个输入均可依赖此前输出；每个系数确定性最坏 \(\log^{o(1)} n\) 时间，线性空间。
- **[快速子集卷积及集合幂级数](fundamental-algorithms/fast-polynomial-and-set-series/README.md)**：小素域 word-RAM 子集卷积 \(O_\varepsilon(2^k k^\varepsilon)\)，集合幂级数复合及幂投影 \(O_\varepsilon(2^k k^\varepsilon+m)\)。另给出任意域 Taylor shift 的统一实际算法。

以上为研究稿，专题附完整数学证明及精确参考测试；测试不代表完整复杂度实现或同行评审。

### 2026 年 12 月 30 日

- **[固定正特征的形式幂级数复合](fundamental-algorithms/power-series-composition/README.md)**：任意固定正特征的交换环上，确定性 \(O_{c,\varepsilon}(n\log^{7/6+\varepsilon}n)\) 时间、线性空间的截断复合算法；核心是两级张量编码与快速傅里叶变换。（研究稿）

- **[积性函数的精确求和](fundamental-algorithms/multiplicative-function-summation/README.md)**：对素数幂取值由输入整系数多项式给定的积性函数，若描述长度、次数和系数位长均为 \(\operatorname{poly}(\log n)\)，则确定性 \(2^{O(\log n/(\log\log n)^{1/6})}=n^{o(1)}\) 时间精确求和；任意布尔电路局部规则则与一般 \(\#\mathrm{CircuitSAT}\) 亚指数精确计数等价。（研究稿）

### 2026 年 12 月 29 日

- **[高维离线偏序计数](geometry/offline-dominance-counting/README.md)**：固定 \(d\ge3\)，确定性 \(O_d(n\log^{d-2+2^{-(d-1)}}n)\) 时间精确逐点计数，三维为 \(O(n\log^{5/4}n)\)；用稀疏进位事件实现多层字打包分块。另给出增长维度的统一界。（研究稿）

### 2026 年 12 月 28 日

- **[全动态精确全局最小割](graphs/dynamic-global-mincut/README.md)**：一般无向无权简单图，确定性最坏 \(n^{2/3+o(1)}\) 更新、\(O(1)\) 割值查询；预知全程边数上界 \(M\) 时为 \(\min\{n^{2/3},\sqrt M\}n^{o(1)}\)（研究稿）。
- **[全动态极大匹配](graphs/dynamic-maximal-matching/README.md)**：确定性最坏 \(\min\{n^{1/2+o(1)},(m+1)^{1/3+o(1)}\operatorname{polylog}n\}\) 隐式维护；显式维护实际匹配边集为 \(\widetilde O(\min\{n^{3/4},M^{3/7}\})\)，其中 \(M\) 是全程边数上界（研究稿）。

### 2026 年 12 月 27 日

- **[一般实数最小费用流](real-weight-network-optimization/real-cost-flow/subquadratic-all-real/README.md)**：费用、容量和供需均为任意实数，确定性强多项式 \(O_\varepsilon(N^{9/5+\varepsilon})\) 的研究稿，依赖两类混合模型近线性子程序的推广，给出完整原始对偶求解及证明。
- **[最小文法（SGP）](strings/smallest-grammar-approximation/README.md)**：确定性线性时间的 \(O(R/\log R)\) 近似算法，其中 \(R=1+\lceil\log(n/g)\rceil\)，\(g\) 为最优文法大小。另给出与多目标加法链的双向近似规约。[论文](strings/smallest-grammar-approximation/latest-approximation/main.pdf)
- **[四维动态最大内积](geometry/4d-mips/README.md)**：任意实数坐标，精确最坏查询和摊还更新均为 \(O(N^{1/3-\epsilon})\)，三维欧氏最近邻也有同样的界，异色最近点对的摊还更新时间同阶。显式指数的证明仍在核验。
- **[平面实数费用流](real-weight-network-optimization/planar-flow/README.md)**：允许实数费用、容量及供需，确定性强多项式 \(N^{11/7+o(1)}\) 算法（研究稿）。

### 12 月 26 日

- **[实权网络优化](real-weight-network-optimization/README.md)**：将 Matoya 算法的时间改善到 \(N2^{O((\log N)^{2/3}(\log\log N)^{1/3})}\)，子指数额外因子从 \(3/4\) 降至 \(2/3\)。实费用、多项式有界整数容量与供需的费用流，实权二分匹配及任意实权最短路均有相应改进。
- **[最小平均权环与比率环](real-weight-network-optimization/cuts-and-ratio/mean-cycle/README.md)**：基于 Matoya 的实权匹配，得到期望 \(O_\epsilon((n+m)^{3/2+\epsilon})\) 的 Las Vegas 强多项式算法。进一步允许任意非负实数通行时间的[比率环](real-weight-network-optimization/cuts-and-ratio/real-ratio/README.md)，有确定性强多项式 \(N2^{O((\log N)^{3/4}(\log\log N)^{1/4})}\) 的研究方案（依赖动态实现引理）。
- **[统一动态字符串结构](strings/dynamic-classical-strings/README.md)**：用同一套上下文、字符串顺序和周期结构支持 AC、SAM、CDAWG、Lyndon 和重复串相关查询；确定性摊还多对数修改。
  - **[动态本质不同子串数](strings/dynamic-classical-strings/dynamic-distinct-substrings/README.md)**：确定性摊还 \(O(\log^5 N\,\mathrm{polyloglog}\,N)\) 单字符修改，块修改多一重对数，\(O(1)\) 查询。
  - **[动态 Lyndon 分解](strings/dynamic-classical-strings/dynamic-lyndon-factorization/README.md)**：确定性最坏 \(O(\log^{2+o(1)}N)\) 块修改与内部查询。
- **[动态 LZ77](strings/dynamic-lz77/README.md)**：确定性最坏 \(\widetilde O(n^{2/3})\) 更新、多对数查询，\(\widetilde O(z)\) 字空间。
- **[二维动态最近邻与异色最近点对](geometry/dynamic-nearest-neighbor/README.md)**：任意实坐标，精确确定性最坏多对数更新；最近邻查询 \(O(\log^2 N)\)，异色最近点对查询 \(O(1)\)，线性空间。
- **[带权树 \(k\)-center](combinatorial-optimization/weighted-tree-k-center/README.md)**：连续和离散模型下，任意 \(k\) 及点权，确定性 \(O(n)\) 算法。
- **[实权最小树形图](graphs/minimum-cost-arborescence/README.md)**：确定性 \(O(n+m\sqrt{\log n}(\log\log n)^{1/4})\) 算法，突破排序界（研究稿）。
- **[固定点对多边失效可达性](graphs/fixed-pair-fault-oracles/README.md)**：任意固定故障数 \(k\)，确定性 \(O_k(n+m)\) 预处理、\(O_k(n)\) 字空间、\(O_k(1)\) 最坏查询。

### 12 月 25 日

- **[多资源路径与 MinNorm](multi-resource-optimization/README.md)**：确定性算法允许资源预算放宽 \(1+\varepsilon\) 倍，路径费用不超过原预算下的最优值。图规模近线性、资源维度单指数；推出 MinNorm 最短路的近似方案及强多项式双准则 RSP。
- **[有向单源最宽路（SSBP）](graphs/directed-ssbp/README.md)**：随机期望 \(O(n+m\log\log n)\) 算法，核心是带权序列的计费方法。

### 12 月 24 日

- **[动态区间笛卡尔树](data-structures/dynamic-cartesian/README.md)**：固定槽位的任意优先级替换，最坏 \(O(\log^2 n)\) 更新，\(O(\log n)\) 区间查询。

### 12 月 17 日

- **[Knuth 有向树形图 Gray code](graphs/directed-arborescence/README.md)**：一般有向图的全部根树形图可以按相邻两棵只换一个父弧的顺序枚举，且不重复。[Lean 形式化证明](https://github.com/critno/arborescence-gray-code-lean)；另有线性总时间的纸笔方案。

### 12 月 12 日

- **[动态闭线段上包络](geometry/dynamic-segments/README.md)**：任意在线实数线段插删和最高点查询的单对数时间、线性空间方案。

### 12 月 2–3 日

- **[完全动态不交区间](data-structures/dynamic-interval-scheduling/README.md)**：12 月 3 日得到确定性摊还 \(O(\log^4 n)\) 在线插删与精确最大数量维护。后来 Akiba 达到 \(O(\log^3 n)\)（固定容量）；这里保留早期研究和代码。
- **[确定性素数枚举](fundamental-algorithms/prime-enumeration/README.md)**：word RAM 上输出前 \(k\) 个素数，最坏 \(O(k)\) 总时间。[arXiv:2612.05929](https://arxiv.org/abs/2612.05929)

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
