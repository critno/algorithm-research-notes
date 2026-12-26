# 双颜色支配问题的稀疏带权阶梯核心

## 摘要

Moschetti、Polak、Schmidt 的带权前缀矩阵和扩展跨边矩阵具有 O(n log n) 个非零混合差分，给定几何表示后可在 O(n log² n) 时间构造。本稿以持久化阈值轮廓展开计数和提取论证。

## 引言与已有工作的关系

[Koo、Moschetti（2026 年 11 月 27 日）](https://arxiv.org/abs/2611.37563v1) 已经证明 O(n log² n) 时间最大权圆弧图团算法以及更广泛的圆梯形图推广，使用的延迟轮廓技术与此处独立推导的核心一致。为自包含而保留团算法和双颜色象限算法，并不将它们列为新结论。本稿的核心大小和提取论证针对 [Moschetti、Polak、Schmidt](https://arxiv.org/abs/2610.24339v1) 第 8 节提出的带权矩阵问题。

- [论文 PDF](paper/main.pdf)
- [LaTeX 源码](paper/main.tex)
- [证明](proof-notes.md)
