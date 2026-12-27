# 文献核对、计费和旧路线的边界

核对日期为 2026-12-27。只列实际用于定位问题、比较量级或支持推论的来源。以下“未找到”指本次检索范围，不作穷尽或优先权声明。

## 1. 同一个目标函数下比较

给定互异目标集合，初值 1 免费。删除目标 1，记剩余数目 \(p\)，最大值 \(N\)，\(R=\lceil\log_2 N\rceil\)，最少加法数 \(\ell\)。空实例费用 0，以下讨论 \(p\ge1\)。有
\[
   \max(p,R)\le\ell,\qquad \log N\le \log\sum S\le\log N+\log(p+1).
\]
二进制多项式时间指关于实际输入总位数多项式，等价于 \(\operatorname{poly}(p,R)\)。一元多项式时间允许 \(2^{O(R)}\operatorname{poly}(p,R)\)。

| 原文 | 已核内容 | 含义 |
|---|---|---|
| [Yao 1976，定理 4 及末页补注 A、B](https://cqi.tsinghua.edu.cn/__local/0/71/E2/E6DA062A7A52792B16A7793CF1C_294C8767_4FC22.pdf?e=.pdf#page=3) | 共享倍增，逐目标数位分组。末页还记录 Pippenger 的按位置制表与最坏绝对长度下界 | 可用二进制实现，费用 \(R+O(pR/\log(2+R))\)。由 \(\ell\ge p,R\) 得 \(O(R/\log(2+R))\) 近似 |
| [Pippenger 1980，摘要](https://doi.org/10.1137/0209022) 及 [Bernstein 对单底数情形的重述](https://cr-yp-to.viacache.net/papers/pippenger-20020118-retypeset20220327.pdf#page=18) | 取底数数目为 1，\(\log p=o(\log N)\) 时，最坏绝对长度为 \(\log N+(1+o(1))H/\log H\)，\(H=p\log(N+1)\) | 出版页摘要上标排版异常，单底数条件另由后者核对。取遍输入求最大值不能推出逐例近似下界 |
| [Downey、Leong、Sethi 1981](https://doi.org/10.1137/0210047) | 多目标精确判定的 NP 完全性，原出版页摘要和下列两篇文法论文交叉核对 | 二进制限定由后续论文明确说明。没有据此推出显式一元困难性或增长的乘性间隙 |
| [Lehman–Shelat，SODA 2002，§3 定理 3.2](https://shelat.khoury.northeastern.edu/dl/LehmanShelat-SODA02.pdf#page=3) 及 [Lehman 学位论文 §§3.2–3.3](https://compression.ru/download/articles/grammar/lehman_phd_2002_approximation_algorithms.pdf#page=30) | SODA 版按乘法数写常数比较，明确提及二进制精确困难与当时的一元近似问题 | 初值 1 的边界要单列。不能把“当时未见更优”改成硬度定理 |
| [Charikar 等 2005，§V.B 定理 2，pp.2558–2559](https://web.cs.ucla.edu/~sahai/work/web/2005%20Publications/TransOnInfoTheory2005.pdf#page=5) | 用唯一区分符连接一元游程，按含首项 1 的链项数比较，\(L_{\rm terms}\le g\le4L_{\rm terms}\) | 文法到链的读取可行，但从二进制目标写出该串要展开全部游程 |
| [Hucke 学位论文 §3.6.3，pp.43–45](https://dspace.ub.uni-siegen.de/bitstream/ubsi/1536/4/Dissertation_Danny_Hucke.pdf#page=53) | RePair 初段后的共享二进制块方法 | 对多目标仍为 \(O(R/\log R)\) 量级 |

短的二进制实现见[构造第 4 节](01_CONSTRUCTION.md)。另一旧表法对每个位置 \(j\) 预制 \(a2^{jw}\) 的所有非零 \(w\) 位数位，成本
\(O(R+(p+2^w)\lceil(R+1)/w\rceil)\)。例如 \(p\ge R\) 时可取 \(w\asymp\log p\)，总长 \(O(pR/\log p+R)\)。若 \(\log p=\omega(\log R)\)，这本已得到严格改阶的参数区间。\(p=R^B\) 恰好仍在原量级，所以本稿主攻此区间。

## 2. 准确的分隔符账目

为免混用链项数、加法数、任意元文法费用，取 \(r\) 个互异正整数，允许其中一个是 1。令 \(T=a^{n_1}\#_1a^{n_2}\cdots\#_{r-1}a^{n_r}\)，每个分隔符各用一次。按二元拼接门数有
\[
                 b_2(T)=\ell(\{n_i\})+2r-2 .
\]
上界由已有链加连接得到。下界中所有含分隔符的门只能使用一次，把它们展开成顶层树。若树的叶子共 \(t\) 项，其中 \(r-1\) 项是分隔符，另有 \(t-r+1\) 个纯一元片段。树本身用了 \(t-1\) 个门。把各游程内部的片段分别连接只需 \(t-2r+1\) 门，保留原来的纯一元门即得到所有目标的链。两者相差 \(2r-2\)。\(r=1\) 时直接取一元串。这个等式仅用于核算口径。

普通文法按 RHS 总长计有 \(\ell+2r-1\le g(T)\le 2\ell+2r-1\)。下界由把每条长度 \(j\) 的规则拆为 \(j-1\) 门且至少有一个规则得出，上界用二元加法规则和一个长 \(2r-1\) 的开始规则。即使输入写成二进制，展开的长度仍是 \(\sum n_i+r-1\)。

## 3. 近期枚举与专门问题

* [Clift，Crouton](https://additionchains.com/crouton.pdf#page=1) 的主优化对象是单个 \(n\) 的最短链。[Small Step Enumeration](https://www.additionchains.com/SmallStepEnumeration.html) 枚举固定小步数的结构类型。两者均不能直接控制任意目标集的联合最优值。
* [Bahig 等 2024](https://www.aimspress.com/aimspress-data/math/2024/5/PDF/math-09-05-540.pdf#page=1) 真正处理了多目标，评价的是模拟退火的链长和运行时间，未给出优于上表的一般最坏比率证明。
* [Masierak，2026 年预印本，定理 4.2、§6、补充 S3](https://arxiv.org/pdf/2611.37265) 的多目标部分给固定有限 \(T\) 的 \(\ell(2^t T)-t\) 最终稳定和有效界。转置给自由排列的计数向量对应费用。补充 S3 的困难性针对必须沿用一个已给前缀的扩展问题。各自的量词都不同于对任意二进制目标集从 1 开始的近似。
* [The Decompressed Tree Size of k-Ary Chains](https://link.springer.com/article/10.1007/s00026-026-00816-y) 中 Brauer 链与树计数的限制不能从一般最优链中自动得到。

## 4. 本轮证明的背景

* [Christiani–Pagh 2014，§3 前的引理 5](https://arxiv.org/pdf/1408.2157#page=8) 记录利用唯一邻点从独立种子生成有限阶独立变量的经典方法。此处附加的要求是由 1 生成全部数值、控制实际正加法数、并保持对中间形式的距离。
* [Schoenebeck 2008](https://schoeneb.people.si.umich.edu/papers/Lasserre.pdf) 是基于 XOR 型约束证明高层 Lasserre 障碍的背景。[SoS Lower Bounds for MCSP，CCC 2023](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.CCC.2023.31) 已有把局部约束伪解代入一般电路验证器的思想。这里独立证明针对模大素数、带截断进位和正整数选择位的版本。
* [Atserias–Hakoniemi，定理 1、推论 1](https://arxiv.org/pdf/1811.01351#page=7) 用于从次数推单项式大小。[Harsha–Srinivasan，推论 14](https://arxiv.org/pdf/1604.08121#page=8) 用于常深度电路。其余核心线性代数、计数和正加法编译已在正文给出证明。

## 5. 和本地旧稿的关系

