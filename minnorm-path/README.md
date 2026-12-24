# 多资源路径的多项式密度流（研究稿）

**2026-12-25，当前候选证明。** 理论算法稿，尚未进行完整工程实现或外部同行评审。成果来自多路线 AI 辅助研究。

## 结果

给定有向图，每条边有 d 个非负有理资源消耗。若存在一条路径满足所有预算，那么对于任意固定 ε>0，期望时间 (C/ε)^O(d)·poly(input) 内可以找到一条在所有维度上至多违反预算 (1+ε) 倍的路径，返回结果可直接验算。相应 gap decision 可以确定性求解。各维有不同精度时，依赖改为 2^O(d)·∏ ε_i^−O(1)·poly(input)。

当 d=O(log m) 时每个固定精度下均为多项式时间。通过 rank-slot 归约，对任意单调对称范数的 MinNorm Path 得到随机 PTAS。

## 核心想法

把原本离散的高维 DP 状态换成小随机偏移形成的概率密度，用正交多项式低总次数投影编码。沿图边仅发生精确平移；非负密度与运输守恒通过优化规划表达。非负资源的单调性让每个偏移至多首次越界一次，因此误差不随路径长度累积。另有两种普通有理 LP 认证方案，不依赖 SDP。

## 文件

- [中文讲解](EXPLAIN-CN.md)
- [直接密度流完整证明](PROOF.md)
- [随机普通 LP](RANDOM-LP.md)
- [非周期有理多项式与正 cubature 的确定性 LP](RATIONAL-LP.md)
- [有理 Fourier LP 独立构造](FOURIER-LP.md)
- [MinNorm 归约](RANK-SLOT.md)
- [应用和开放方向](APPLICATIONS.md)
- [树形 DP 与表面嵌入割推广](EXTENSIONS.md)

## 前人工作

Chen, Li, Rabani, Zhang, [New Results on a General Class of Minimum Norm Optimization Problems](https://doi.org/10.4230/LIPIcs.ICALP.2025.50), ICALP 2025，给出 MinNorm 与对数预算约束的框架及 O(log log m) 多项式时间路径近似，并将常数近似列为开放问题。

**限制：** 确定性 gap 判定不是精确可行性判定；当前构造路径仍用随机采样。一般匹配、任意数量资源和任意带负权资源不能直接套用。
