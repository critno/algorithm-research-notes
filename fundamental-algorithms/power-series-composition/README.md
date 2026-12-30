# 固定正特征的形式幂级数复合

2026 年 12 月 30 日。

给定长为 \(n\) 的多项式 \(f,g\)，计算 \(f(g)\bmod x^n\)。在任意固定正特征 \(c\ge2\) 的非零含幺交换环上，对任意固定 \(\varepsilon>0\)，研究稿给出确定性

\[
O_{c,\varepsilon}(n\log^{7/6+\varepsilon} n)
\]

次环运算及字操作，工作空间为 \(O_{c,\varepsilon}(n)\)。不要求输入系数可除、可判等或环内存在单位根；允许 \(g(0)\) 任意。

核心是两级宽矩阵乘法构造：先用精确张量分解压低每个输出的乘法次数，再以单位置升阶合并线性编码。配合固定正特征的快速傅里叶变换，将复合的每层成本降到接近 \(n\sqrt{\log n}\)，层数降到 \(\log^{2/3+\varepsilon}n\)。

## 证明与复验

- [完整研究稿](Composition-Fixed-Characteristic-20261230.md)，主定理见第 6.3、8.4 节。
- [单高度构造与限制](switch.md)，主稿第 9 节所引的附录。
- [早期迭代推导](iteration.md)，以主稿的更强结果为准。
- [复验记录](verification.txt)：运行三个配套 Python 脚本，检查小规模精确恒等式、两级编码和卷积归约。

```sh
python3 -B check.py
python3 -B switch_check.py
python3 -B greedy_check.py
```

研究稿使用已注明的 Zhu 分层归约、快速有限傅里叶变换和 Ye 的剪切分解。已做符号推导及小例复验，未进行完整大规模端到端实现或同行评审。本结论不包括任意特征的模复合，也不声称达到 \(O(M(n))\)。

[返回基础算法](../README.md)
