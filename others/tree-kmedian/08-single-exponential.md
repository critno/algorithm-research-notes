# 单指数参数补充（配合 06、07）

06 的 proof 完全自包含，使用初等 perfect-hash family 得到 2^{O(k log(k+2))}(n+W)log^{O(1)}(n+W+2)；07 允许 h 个任意实数权重异常点。

如果采用标准完美哈希族工具，参数可直接改成真正单指数：

\[
2^{O(k)+h}(n+W)\log^{O(1)}(n+W+2).
\]

Naor, Schulman and Srinivasan, *Splitters and Near-Optimal Derandomization* (FOCS 1995), Theorem 3(iii), 给出从 [n] 到 [k] 的 globally explicit k-perfect hash family，大小 e^k k^{O(log k)} log n，生成并计算所有函数值总时间线性于输出大小，即 e^k k^{O(log k)} n log n。对于少于 k 个不同的包也适用（补足任意不同元素）。参考原论文 [PDF](https://users.cms.caltech.edu/~schulman/Papers/splitters.pdf)，其 §4.4；原链接直接读取间歇不可用，但搜索索引显示 Theorem 3(iii) 的声明，且后续文献复述完全相同的大小及构造时间，例如 [Tight Approximation and Kernelization Bounds for Vertex-Disjoint Shortest Paths, Algorithmica 2025](https://link.springer.com/article/10.1007/s00224-025-10252-9)。

因为 log² k = O(k)，e^k k^{O(log k)}=2^{O(k)}。06 第4节枚举每色非负预算向量总量≤k，共 binomial(2k,k)≤4^k，故完美哈希因子与其乘积仍为 2^{O(k)}，所有其他步骤只有 k 多项式及固定对数因子。07 的 h 异常点使外部 profile 斜率数增至≤2^h(W_B+1)，故得到上述新界。其余正确性、实数边长、动态桥、重链右向左生命周期、选点回溯完全不变。

这是整数需求总质量 W（或 h 稀有实数异常）的范围。无界的任意实数需求仍然没有完整 FPT 近线性算法；不要把这一参数优化误写成任意实数需求的解决。
