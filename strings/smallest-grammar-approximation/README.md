# 最小文法问题（Smallest Grammar Problem, SGP）

给定长度为 \(n\) 的字符串，寻找恰好生成该字符串的最小直线文法（SLP）。大小是所有产生式右侧的符号数之和，包含起始规则。这个 NP-hard 的问题研究的是字符串最简的无损描述方式，也是压缩算法和压缩文本数据结构的基础。

## 最新结果一：确定性线性时间次对数近似

设最优文法大小为 \(g\)，令 \(R=1+\lceil\log_2(n/g)\rceil\)。对多项式大小整数表，word RAM 上有确定性 \(O(n)\) 时间、\(O(n)\) 空间算法，输出一种大小为
\[
O\!\left(g\frac{R}{\log(2+R)}\right)
\]
的普通 SLP，不需要知道 \(g\)，没有额外的幂产生式。相对于经典 \(O(R)\) 近似因子，这改进了一个对数因子。

最新证明的实际做法只有三个核心操作：通过同步集合选取文字边界；用单一原始长度阈值，把相邻边界间的段分为短词或周期核心加短边缘；短词用前缀/后缀树上的正向贪心割批量共享，长幂按相邻指数差值共享普通倍增文法。确定性优先级通过精确条件期望计算，若干实际压缩过程采用一个局部费用测试，最终取生成的最小文法。最优文法仅用于正确性和大小分析。

- **[最新完整证明：原始长度阈值 + 正向字典割](latest-approximation/RAW-GAP-FORWARD-CUT-MAIN.md)**。
- **[最新英文论文 PDF（含双向规约附录）](latest-approximation/main.pdf)**；[LaTeX 正文](latest-approximation/sgp_raw_cut_body.tex)、[规约附录](latest-approximation/addition_chain_transfer.tex)、[可编译入口](latest-approximation/main.tex)。本次修订含参数和证明的进一步简化。
- [先前线性时间稿 PDF（旧版已审读排版）](previous-approximation-paper/SGP-deterministic-linear-sublogarithmic.pdf)；[对应源码入口](previous-approximation-paper/main.tex)；[对应完整证明](previous-approximation-paper/FINAL-ONE-TEST-MAIN.md)。这个版本已得到同样的主定理，但使用较复杂的指数阈值和字典，不是最新修订。
- [更早的次对数近似证明](PROOF.md)、[中文导读](CHINESE-GUIDE.md)、[历史首页](PREVIOUS-README.md)、[质量冻结中间过程](intermediate/MASS-FREEZE.md)。这些原有成果随目录保留。

## 最新结果二：精确指数时间算法

对一般字母表与任意嵌套的普通 SLP，给出确定性 \(O^*(1.5975^n)\) 时间、\(O(n)\) 个机器字空间的精确算法，输出最优文法。该结果不依赖字母表为常数，也不需要指数空间。核心是对中等长度词条的代表批量选取，并对后续分支成本加权计数。

- **[中文完整论文 PDF](exact-algorithm/SGP-15975.pdf)**、[LaTeX 源稿](exact-algorithm/SGP-15975.tex)。
- [数值证书、独立短串验证模型及复验说明](exact-algorithm/README.md)。已记录 84,684 项局部不等式检查和 7,167 项短串对照；有限验证并非正式证明。

## 与多目标加法链的双向关系

另见[双向规约研究稿](related-reductions/README.md)：经典的 SGP 算法到加法链算法方向，以及给定一元多项式加法链近似算法后传回一般 SGP 的较早多项式时间条件性结果。所述规约与最新确定性线性时间主定理独立。

## 可运行压缩原型

[单文件 C++17 源码](implementation/sgp_fastpath_certified.cpp)、[编译与复验说明](implementation/CLI_README.md)、[合成数据表](implementation/DELTA-CERTIFICATE-100K.csv)。

原型输出普通 SLP 并验证完整展开，采用精确优化的 RePair、候选后处理和确定性子串证书。证书通过时可以保证达到理论目标规模；不通过时尝试其他候选并明确标记。**尚未实现理论算法的完整确定性多历史后备流程**；不能把原型实测等同于最坏情形保证。此目录只提供源代码和实验记录。

以上为研究稿，尚未经过外部同行评审。文献及模型细节见完整证明。