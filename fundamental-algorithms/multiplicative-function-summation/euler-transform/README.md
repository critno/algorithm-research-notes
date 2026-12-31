# Euler 变换与积性函数求和：最终非负指数情形

设 \(b\) 为 \(N\) 的二进制位长。输入整系数多项式 \(P_e\)，指定积性函数的素数幂取值 \(f(p^e)=P_e(p)\)，并满足 \(\deg P_e\le Ce^s\)、\(\|P_e\|_1\le 2^{Ce^s}\)，其中 \(C,s\) 为固定正整数。

将 \(F(X,T)=1+\sum_eP_e(X)T^e\) 截断分解为 Euler 因子：

\[
F(X,T)=\prod_{d,j}(1-X^jT^d)^{-\alpha_{d,j}},\qquad \alpha_{d,j}\in\mathbb Z.
\]

若存在与输入规模无关的常数 \(d_0\)，使得 \(d>d_0\) 时全部 \(\alpha_{d,j}\ge0\)，则计算 \(\sum_{n\le N}f(n)\) 的确定性精确 Turing 时间为

\[
2^{O_{C,s,d_0}\left(b/(\log b)^{1/(2s)}\right)}\operatorname{poly}_{C,s,d_0}(b).
\]

例如 \(f(n)=z^{\Omega(n)}\)（固定正整数 \(z\)）符合条件，\(s=1\) 时得到 \(2^{O_z(b/\sqrt{\log b})}\)。\(s=2\) 时的指数分母为 \((\log b)^{1/4}\)，在该子类上优于[原一般多项式取值结果](../README.md)的 \((\log b)^{1/6}\)。此处不改写原更一般的输入模型和结论；不是任意符号 Euler 指数下的同一改进。

证明先用形式对数导数和 Möbius 反演计算整数 Euler 指数，然后按指数大小分组展开 Dirichlet 卷积。较大指数做有界枚举，较小指数用线性宽度的多指数乘积构造接入 [Ni 的精确计数算法](https://hexagonmath.org/2612.00123v1)。Euler 变换是经典技术；改进依赖对实际增长的描述规模和宽度的重新估计，不声称重新证明该计数引擎。

- [完整证明](PROOF.md)（含一般带符号的较慢独立备用界）
- [有限代数、枚举和宽度复验](euler-transform-multiplicative-summation-test.py)
- [实际测试记录](euler-transform-multiplicative-summation-test.log)

复验程序核对有限恒等式和参数账本，不实现外部精确计数引擎。
