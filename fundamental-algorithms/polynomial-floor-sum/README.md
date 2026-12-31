# 变量次数多项式的精确下取整求和

[详细中文导读：例子、关键想法与复杂度](GUIDE-cn.md)

给定整数 \(N\ge1,m\ge2\) 和任意有符号整数系数多项式 \(P\)，求

\[
\sum_{x=0}^{N-1}\left\lfloor \frac{P(x)}{m}\right\rfloor.
\]

设 \(b\) 是 \(\max(N,m)\) 的位长加常数，\(d=\deg P\le b^C\)（固定常数 \(C\)），\(A\) 为实际输入编码长度。确定性精确 Turing 时间为

\[
2^{O_C\left(b\sqrt{d+1}/\sqrt{\log b}\right)}\operatorname{poly}_C(A+b).
\]

同样的界可求最小非负余数和，以及余数位于任意指定区间的整数个数。系数位长进入输入的多项式开销，而非指数参数。当 \(\log m=O(\log N)\)、\(d=o(\log\log N)\)、输入长度为 \(N^{o(1)}\) 时，总时间为 \(N^{o(1)}\)。一次式的经典 Euclid floor_sum 仍然更快。

主要思想是使用共享比特布局将稠密固定矩阵的仿射计算放在频率域，一次读完整输入向量而不为每个乘法复制未知量的标签。因而可按算术电路中非标量乘法个数计费。结合 [Paterson–Stockmeyer](https://doi.org/10.1137/0202007) 的 \(O(\sqrt d)\) 次非标量乘法多项式求值，接入 [Ni 的精确计数引擎](https://hexagonmath.org/2612.00123v1)。这里的新贡献是可增长次数的编码与代价估计，不是重新证明外部计数引擎。

- [完整证明与更一般的算术电路编码](PROOF.md)
- [有限算术布局、求和与余数复验](floor-sum-multiplicative-complexity-test.py)
- [实际测试记录](floor-sum-multiplicative-complexity-test.log)

参考程序验证精确有限算术恒等式，不实现外部计数引擎。关于素数的扩展只求余数和或余数区间计数，不声称直接求素数上的全部多项式 floor sum。
