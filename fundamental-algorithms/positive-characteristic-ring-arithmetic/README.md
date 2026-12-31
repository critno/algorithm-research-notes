# 正特征环上的多项式乘法与 Taylor 平移

[详细中文导读：例子、关键想法与复杂度](GUIDE-cn.md)

这里的系数可以来自含零因子、幂零元、甚至不交换的含幺结合环，而不要求构成域。多项式的变量与系数可交换。

## 结果

对于固定正特征 \(c>1\) 的任意此类环，以及任意常数 \(\varepsilon>0\)，以下两个任务均有确定性算法：

- 两个长度为 \(n\) 的多项式相乘。
- 给定多项式 \(f\) 与环中心中的元素 \(h\)，计算 \(f(X+h)\)。

时间为 \(O_{c,\varepsilon}(n\log^{1/2+\varepsilon}n)\)，空间为 \(O_{c,\varepsilon}(n)\)。时间以环运算与标准地址字运算计；无需对输入系数作除法或判零。平移量 \(h\) 甚至可以是零因子。

乘法还有一个均匀版本：若已知特征以素数幂 \(p^r\le n^C\) 给出，固定 \(C\) 时常数可独立于 \(p,r\) 与系数环；这一扩展不包括 \(r\) 随 \(n\) 增长时的 Taylor 平移，也不适用于任意特征零环。以上计费不是整数位复杂度。

## 为什么不是域上的原定理直接推广？

[OpenAI 2026 Fourier 变换论文](https://raw.githubusercontent.com/openai/math/main/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/paper.pdf) 已给出了域上的半对数指数。这里要处理的是不可逆元素：在中心扩环中构造并提升所需单位根，所有线性变换都只使用中心标量，从而允许非交换系数。

Taylor 平移另有一层困难：在特征 \(p^r\) 上，不能直接使用特征 \(p\) 的 Lucas 按位分解。不过越过较远数位的修正项被足够高的 \(p\) 次幂消去，只留下局部幂零扰动。将这些扰动按 \(p\)-进阶数重排，得到常数个可由快速张量变换计算的层。最后利用一个二次中心扩环，将非单位的平移量表示为两个单位的和。

- [完整证明](PROOF.md)
- [增长素数幂特征的递归均匀性说明](UNIFORMITY-NOTE.md)
- [单位根提升、非交换乘法与中心变换检验](check_prime_power_fourier.py)，[结果](check_prime_power_fourier.log)
- [局部 Taylor 公式、重排和非单位平移检验](check_prime_power_taylor_local.py)，[结果](check_prime_power_taylor_local.log)

这些验证程序检验具体代数恒等式与局部电路重排，不是大常数快速变换的性能实现。
