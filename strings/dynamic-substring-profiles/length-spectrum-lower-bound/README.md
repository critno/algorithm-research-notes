# 动态子串长度与频率谱的条件下界

[详细中文导读：例子、关键想法与复杂度](GUIDE-cn.md)

对象是实际的**二元字符串**，长度 \(n\) 固定，只允许单字符替换。给定长度 \(\ell\)，查询不同的长度为 \(\ell\) 的子串中，出现次数恰好为或至少为固定正整数 \(q\) 的子串种类数；重叠出现也计入。

假设 [OMv 猜想](https://arxiv.org/abs/1511.06773) 成立，允许多项式预处理，则对于更新时间 \(O(n^\alpha\operatorname{polylog} n)\)、查询时间 \(O(n^\beta\operatorname{polylog}n)\) 的数据结构，必须满足

\[
2\alpha+\beta\ge1.
\]

即使放宽为摊还在线复杂度，这个条件仍然成立。因此，当查询为多对数时间时，固定指数意义下无法将更新时间从 \(\sqrt n\) 降到 \(n^{1/2-\varepsilon}\)。已有确定性最坏根号级更新、快速查询的上界在这个条件下达到最优指数。

证明依赖**矩形** online Boolean matrix-vector multiplication (OMv)，不仅是方阵。构造真正的二元字符串以及频率条件，并处理二进制编码后未对齐的所有窗口；不会把任意自由选择的几何矩形当作真实子串。证明另给出的抽象矩形接口的 \(\alpha+\beta\ge1\) 下界属于不同模型，不是字符串问题的结论。

这不是无条件下界，不排除对数级改进，也不适用于只询问所有长度的不同子串总数。

- [完整条件下界证明](length-spectrum-conditional-lower.md)
- [方阵验证程序](length-spectrum-omv-test.py)，[结果](length-spectrum-omv-test.log)
- [矩形验证程序](length-spectrum-omv-rect-test.py)，[简短复验入口](length-spectrum-omv-rect-quick.py)，[结果](length-spectrum-omv-rect-quick.log)

测试检验实际字符串构造与恢复矩阵乘向量结果的公式；下界依赖逻辑规约和 OMv 猜想，不由实验推出。
