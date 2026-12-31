# 快速多项式和集合幂级数运算

[详细中文导读：例子、关键想法与复杂度](GUIDE-cn.md)

## 问题是什么

本页处理几种基本的代数运算，它们常作为其他算法的子程序。

- **Taylor shift**：给定多项式 \(f(x)\) 的系数和常数 \(c\)，求 \(f(x+c)\) 的系数。例如 \(f(x)=x^2\)、\(c=1\) 时，结果为 \(x^2+2x+1\)。
- **子集卷积**：对 \(k\) 元集合的所有子集 \(S\)，计算 \(h(S)=\sum_{T\subseteq S} f(T)g(S\setminus T)\)。它常用于集合划分、斯坦纳树等指数时间动态规划。直接计算需要枚举所有“子集的子集”，总量为 \(3^k\)；输入本身的规模只有 \(2^k\)。
- **集合幂级数的复合与幂投影**：把以子集为下标的函数看作集合幂级数，计算它与一元幂级数的复合，以及与复合相对的幂投影。

关注点是让运行时间尽量接近输入规模，也就是近线性。

## 主要结果

- **任意域 Taylor shift**：确定性统一实际算法，时间为 \(O(n\log^{1/2+\varepsilon}n)\)，空间为线性。证明中区分了已知的电路界与实际的程序构造。[证明](Uniform-Arbitrary-Field-Multiply-Taylor-Shift.md) · [测试](check_local_identities.py) · [日志](check_local_identities.log)
- **小素域子集卷积**：当 \(p\le k^{O(1)}\) 时，在标准 word-RAM 上确定性 \(O_\varepsilon(2^k k^\varepsilon)\)；固定素域上为线性字空间。[证明](Near-Linear-Word-RAM-Subset-Convolution.md) · [测试](check_packed_subset.py) · [日志](check_packed_subset.log)
- **集合幂级数复合与幂投影**：在同一小素域模型下，时间为 \(O_\varepsilon(2^k k^\varepsilon+m)\)（\(m\) 的含义见证明）；元数固定的多变量情形也适用。[证明](Near-Linear-Set-Series-Composition-Projection.md) · [测试](check_set_series_composition_projection.py) · [日志](check_set_series_composition_projection.log)

相关技术：[统一子集卷积](Uniform-Subset-Convolution.md)；[同素数幂边长多元截断乘法](Common-Prime-Power-Truncated-Multiplication.md)。

适用范围：这些结果不是任意域上一般模复合的近线性算法。

## 研究状态

研究日期：2026 年 12 月 31 日。这是数学研究稿，尚未经同行审查。参考代码只用来检验构造和答案，不是已经实现的快速数据结构，也不是经过同行评审的证明。

[返回分类](../README.md)

## 严格半对数的新进展

对特征零或特征 \(p>(1+\log n)^C\) 的域，沿用 Alman 的变换并分开计费大、小根坐标，得到统一确定性 \(O(n\sqrt{\log n})\) 多项式乘法。显式字大小整数模数也能通过辅助素域 CRT 达到该 word-RAM 界。这里的空间为 \(O(n\sqrt{\log n})\)，不直接取代任意域、小特征环及形式幂级数的原有界。见[证明及适用范围](strict-half-log/README.md)。
