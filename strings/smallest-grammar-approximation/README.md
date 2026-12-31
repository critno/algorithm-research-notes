# 最小文法问题（Smallest Grammar Problem, SGP）

[详细中文导读：例子、关键想法与复杂度](GUIDE-cn.md)

## 问题是什么

给定一个长度为 \(n\) 的字符串，要找一个恰好生成这个字符串的最小直线文法（SLP）。文法的大小是所有产生式右侧的符号数之和，包括起始规则。

例如，`abababab` 可以写成 \(X\to ab\)、\(Y\to XX\)、\(S\to YY\)。三条规则的右侧各有 2 个符号，大小为 6，比直接写出整个串的 8 要小。串越长、重复越多，节省就越明显。

SGP 研究的是字符串最简短的无损描述方式，也是压缩算法和压缩文本数据结构的基础。这个问题是 NP-hard 的，所以关注点在于近似算法能做到多好。

## 最新结果：确定性线性时间的次对数近似

设最优文法的大小为 \(g\)，令 \(R=1+\lceil\log_2(n/g)\rceil\)。在多项式大小整数表的 word RAM 上，有一个确定性 \(O(n)\) 时间、\(O(n)\) 空间的算法，输出一个大小为
\[
O\!\left(g\frac{R}{\log R}\right)
\]
的普通 SLP。算法不需要知道 \(g\)，也不使用额外的幂产生式。与经典的 \(O(R)\) 近似因子相比，这改进了一个对数因子。

## 算法怎样工作

最新证明中的实际做法只有三个核心操作：

1. 用同步集合选取文字边界。
2. 用单一的原始长度阈值，把相邻边界之间的段分成两类：短词，或者周期核心加上较短的边缘。
3. 短词借助前缀/后缀树上的正向贪心割批量共享；长幂按相邻指数的差值共享普通的倍增文法。

确定性的优先级通过精确计算条件期望得到。若干实际压缩过程采用同一个局部费用测试，最后取生成的文法中最小的一个。最优文法只用于正确性和大小的分析，算法本身不需要它。

## 证明与论文

- **[最新完整证明：原始长度阈值 + 正向字典割](latest-approximation/RAW-GAP-FORWARD-CUT-MAIN.md)**。
- **[最新英文论文 PDF（含双向规约附录）](latest-approximation/main.pdf)**；[LaTeX 正文](latest-approximation/sgp_raw_cut_body.tex)、[规约附录](latest-approximation/addition_chain_transfer.tex)、[可编译入口](latest-approximation/main.tex)。本次修订进一步简化了参数和证明。
- [先前线性时间稿 PDF（旧版，已审读排版）](previous-approximation-paper/SGP-deterministic-linear-sublogarithmic.pdf)；[对应源码入口](previous-approximation-paper/main.tex)；[对应完整证明](previous-approximation-paper/FINAL-ONE-TEST-MAIN.md)。这一版已经得到同样的主定理，但使用较复杂的指数阈值和字典，不是最新修订。
- [更早的次对数近似证明](PROOF.md)、[中文导读](CHINESE-GUIDE.md)、[历史首页](PREVIOUS-README.md)、[质量冻结中间过程](intermediate/MASS-FREEZE.md)。这些原有成果随目录保留。

## 与多目标加法链的双向关系

另见[双向规约研究稿](related-reductions/README.md)。其中包括两个方向：一是经典的从 SGP 算法到加法链算法的方向；二是一个较早的多项式时间条件性结果，即给定一元多项式加法链近似算法后，可以传回一般 SGP。这些规约与最新的确定性线性时间主定理相互独立。

## 可运行的压缩原型

[单文件 C++17 源码](implementation/sgp_fastpath_certified.cpp)、[编译与检验说明](implementation/CLI_README.md)、[合成数据表](implementation/DELTA-CERTIFICATE-100K.csv)。

原型输出普通 SLP，并检验其完整展开确实等于输入串。它采用精确优化的 RePair、对备选结果的后处理和确定性子串证书。证书通过时，可以保证达到理论目标规模；不通过时，改试其他备选结果，并明确标记。**原型尚未实现理论算法中完整的确定性多历史后备流程**，所以不能把原型的实测结果等同于最坏情形保证。此目录只提供源代码和实验记录。

以上为研究稿，尚未经过外部同行评审。文献及模型细节见完整证明。
