# 路径图上的带指示变量凸二次优化：精确 \(O(n\log n)\)

## 问题与主结果

给定任意实数对称正定三对角矩阵 \(Q\)、实向量 \(c,\lambda\)，精确求解

\[
\min_{x\in\mathbb R^n,z\in\{0,1\}^n}
\frac12 x^\top Qx+c^\top x+\lambda^\top z,
\qquad x_i(1-z_i)=0.
\]

底层为路径（或若干路径的并）。连续变量 \(x\) 与二进制“是否使用”变量 \(z\) 共同优化，因此这是一个混合整数凸二次目标优化，并非普通连续 QP。

**新算法：确定性 \(O(n\log n)\) 次 real field 算术运算、比较和平方根，\(O(n\log n)\) 空间，输出精确全局最优 \(x,z\) 和目标值。** 不依赖权值大小、条件数或 margin。保守的线段树范围高斯变换版本为 \(O(n\log^2 n)\)。有理输入的最优解与目标值为有理数、位长多项式；中途折点比较只涉及常次数代数数。

已有 2025 Mathematical Programming 论文 Bhathena–Fattahi–Gómez–Küçükyavuz, [A parametric approach for solving convex quadratic optimization with indicators over trees](https://arxiv.org/abs/2404.08178)，其 Theorem 1/2 在路径和一般树上的 worst-case 界是 \(O(n^2)\)。2026 同作者 [Solving Convex Quadratic Optimization with Indicators Over Structured Graphs](https://arxiv.org/abs/2603.02103) 的近线性/线性结果依赖图宽度、体积增长和 margin；这里首先去掉路径上的 margin。一般树尚未推广。

## 新技术（人话）

旧做法把前缀最优共轭函数表示成许多二次曲线的上包络。每增加一个顶点，要做一次全局高斯变换，然后重新找包络；每步都可能扫 \(O(n)\) 曲线，所以是二次时间。

我们不再每一步重新扫描：

1. 相邻三段曲线 \(i,j,k\) 的左交界若跑过右交界，则中间曲线在整个实轴都被两邻居压住。
2. 后续的高斯变换保持“被压住”的性质（它是取 supremum 的保序算子，而且与 max 交换），所以可以二分**最早未来失效的整数阶段**，为每组三段写一个 heap event。
3. 关键正确性不是只有“删了没问题”：证明老 snapshot 的三段只要一直相邻存活，就能捕获之后必然失效的中间段；任何实际消失一定会产生 due event。新相邻组用上一个稳定版本的区间建证，避免中间状态扫描。
4. 新顶点的 \(x_i=0\) 选项只插入一条常值曲线，抢占旧凸上包络的一个区间；每步新增最多 3 个 occurrence，故整个算法只有 \(O(n)\) 次有意义的事件。
5. 连续高斯变换可写成保存导数与函数值的 7×7 可逆矩阵，前缀积支持任意一段变换 \(O(1)\)。持久平衡树保存每个稳定前缀，直接查询并反向恢复真正最优支持和实值解。

这不是已有单次线性 conjugate stack 的直接套用，而是跨前缀的 kinetic certificate 批量维护。旧 DP 和一致性二次函数结构明确归于原作者。

## 文件

- [PROOF.md](PROOF.md)：完整模型、范围高斯核及 7×7 lift、严格 crossing、证书失效单调性、soundness/completeness、数据结构复杂度、恢复、代数位长与文献。
- [reference_test.py](reference_test.py)：小规模数值参考测试；逻辑使用 kinetic event，但为清晰使用浮点二分交点、显式范围核和扫描列表，**不能据此实测所主张的优化时间界**。
- [range_lift_test.py](range_lift_test.py)：有理数精确核对前缀 lift 与直接 Schur 核合成。
- [TEST-RESULTS.txt](TEST-RESULTS.txt)：350 随机对角占优 +120 非对角占优 SPD 路径，和穷举支持、未剪枝二次函数 DP、证书 suffix 单调性、恢复 primal 对拍全部通过；精确核对 1271 个范围全部通过。

运行测试：`python reference_test.py`，`python range_lift_test.py`，只需 Python 标准库。

## 在线追加的新推论

新增 [ONLINE-APPEND.md](ONLINE-APPEND.md)：未来的 \(Q,c,\lambda\) 和路径长度均未知，只在末尾添加一个顶点（每个新增前缀仍 SPD）。维护精确前缀最优值的 **均摊 \(O(\log(n+2))\)** 更新、任意已存前缀价值查询 \(O(\log(n+2))\)、全部最优解恢复 \(O(r\log(n+2))\)（前缀长 \(r\)）。将离线“未来第几个 stage 失效”替换成连续 penalty 阈值 \(\theta\)，实际高斯核把尚未触发的阈值统一作严格单调 Möbius 变换 \(\theta\mapsto G+B^2/(A-\theta)\)，heap 相对次序不变；过阈值之前连失效的旧证书也先 pop，避免跨极点。**在线版需要固定次数代数根/固定规模半代数 QE oracle**，不声称仅平方根；离线主定理仍为 field+sqrt。测试覆盖二者共享的 kinetic 删除逻辑，但尚未实现在线 QE 阈值求解器。