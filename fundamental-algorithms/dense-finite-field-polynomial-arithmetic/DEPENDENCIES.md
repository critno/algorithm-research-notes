# 算法依赖

这里使用以下已收录的证明，避免在两个专题中重复存放同一长篇材料。

1. [任意域上的统一快速多项式乘法与 Taylor shift](../fast-polynomial-and-set-series/Uniform-Arbitrary-Field-Multiply-Taylor-Shift.md)。使用确定性统一乘法算法及显式张量 shear 变换。证明文件对应 SHA-256：
   66a018ae479ef85f94d012275fbd3d1ca454a37afa7a3a42a00b6a69053331d9
2. [共同素数幂边长的截断乘法](../fast-polynomial-and-set-series/Common-Prime-Power-Truncated-Multiplication.md)，§§2–3。这里只使用非分裂循环代数的 CRT 和几何张量 Fourier 变换，不需要其按秩分层的投影与修补算法。证明文件对应 SHA-256：
   cc6b10ba2652bca919093de2b6b1da7710899a04a5baa9ee0b0f3e4eae9dd339
3. [正特征环上的快速多项式运算](../positive-characteristic-ring-arithmetic/PROOF.md)。完整证明中提及的中心有限域代数扩展使用该专题的相应算法；有限域 word-RAM 主定理不需要这一扩展。

主要外部来源及比较：

- [The logarithmic exponent of finite Fourier transforms](https://raw.githubusercontent.com/openai/math/main/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/paper.pdf)，Theorem 5.1、Lemmas 6.2–6.4、Theorems 7.1、8.1。
- [Moenck–Borodin/Fiduccia 的乘积树求值、插值算法（FLINT 维护者的算法说明）](https://flintlib.org/doc/algorithms/polynomials/subproduct-tree.html)。
- [Elliptic Curve Fast Fourier Transform (ECFFT), Part I](https://arxiv.org/abs/2107.08473)。
- [Fast Multivariate Multipoint Evaluation Over All Finite Fields](https://arxiv.org/abs/2205.00342)。

本专题的新增部分是有限域根积的整数加法群卷积归约、真实线性字时间建表、补集插值和任意重数的分层推进。未将上述已有 Fourier 或多项式乘法算法作为新结果，也未声称一般域的乘积树对数因子已经消除。
