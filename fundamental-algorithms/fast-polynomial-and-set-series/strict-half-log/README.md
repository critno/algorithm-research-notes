# 多项式乘法的严格半对数界

[详细中文导读：例子、关键想法与复杂度](GUIDE-cn.md)

Josh Alman 的最新结果把 Walsh–Hadamard 和复数有限阿贝尔群 Fourier 变换的线性电路大小推进到了 \(O(N\sqrt{\log N})\)。这里将该技术推广到大特征域上的多项式乘法，并通过整数提升进一步得到显式模数下的卷积算法。

## 结果

| 问题 | 确定性最坏时间 |
|---|---|
| 特征零或特征 \(p>(1+\log n)^C\) 的任意域，长度 \(n\) 多项式乘法 | \(O(n\sqrt{\log n})\) 次域运算与索引字操作 |
| 给定整数模数 \(c\le n^D\)（固定 \(D\)），长度 \(n\) 的模 \(c\) 卷积 | \(O_D(n\sqrt{\log n})\) word-RAM 操作 |

\(C\) 为某个绝对常数。上述时间包括控制表、系数常量、地址调度等构造；保守空间为 \(O(n\sqrt{\log n})\) 个域寄存器和字，不声称线性空间。

第二条只要求模数系数有显式的整数余数编码（固定倍数的 \(\log n\) 位字），包括模素数和合数。它通过在常数个足够大的辅助素域计算真正的整数卷积，再用中国剩余定理还原，**不是**任意小特征域或一般环上无条件的严格半对数域运算界。

## 思路

直接将 Alman 的复数证明移植到所有域并不可行。其中的有限指数展开包含阶乘的逆，在小特征下可能不存在。这里把规模大的归约和规模极小的三角批次分开：前者的阶乘长度受控制，后者的稀疏插值和选择可以在足够大的域完成。得到真正可用的 Walsh–Hadamard 严格半对数界。

再做多项式乘法时，最重要的是避免重复支付大扩张域的运算代价：

- 外层只在常数轮的 Fourier 归约、坐标变换和变形过程中使用较大的根扩张。
- 内层使用很小阶数的二次幂 Fourier 变换，其非 Walsh 运算只涉及独立的小根坐标。将这部分算术按小坐标的实际代价计数，而不是按整个大扩张的乘法代价计数。
- 最终递归规模的对数为 \(O((\log n)^{4/5}\log\log n)\)，从而闭合 \(O(n\sqrt{\log n})\) 的原域算术递归，不需要再添加 \(\varepsilon\)。

## 证明、来源与复验

- [完整算术电路证明](CIRCUIT-PROOF.md)
- [统一构造及真实地址调度补充证明](UNIFORM-EXECUTION.md)，这部分给出包括构造时间的算法界，取代前一篇 §7 中仅凭电路大小尚不能保证统一性的限制。
- [局部恒等式检验](check_strict_half_log_local.py)，[记录](TESTS.log)。使用 Python 3 和 SymPy。

主要依赖 [Alman 的原论文](https://hexagonmath.org/pdf/2612.12732v1) 与 [The logarithmic exponent of finite Fourier transforms](https://raw.githubusercontent.com/openai/math/main/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/paper.pdf)。已有的 [任意域统一多项式乘法证明](../Uniform-Arbitrary-Field-Multiply-Taylor-Shift.md) 与 [特征环证明](../../positive-characteristic-ring-arithmetic/PROOF.md) 保留原专题，未重复复制。

[已核验的原 Alman 复数 DFT 程序端点](https://github.com/bigospeedrun/verifier/pull/454) 与这里的特征移植、扩张坐标计费和统一构造是不同的结论。本专题尚未实现完整的渐近快速程序；局部符号检验只复验恒等式和失败的形变，并非端到端运行或计时，也不声称已经解决一般小特征域上的严格半对数算法。
