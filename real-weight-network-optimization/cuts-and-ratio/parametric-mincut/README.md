# 参数最小割与实系数单调优化

## 问题

在参数最小割中，部分弧的容量随一个实数参数 \(\lambda\) 变化。最常见的是单调情形：

- 从源点出发的弧，容量随 \(\lambda\) 增大而不减；
- 进入汇点的弧，容量随 \(\lambda\) 增大而不增。

目标是对所有 \(\lambda\) 一次求出最小割。

例如，只有一个中间点 \(v\)，弧 \(s\to v\) 的容量为 \(\lambda\)，弧 \(v\to t\) 的容量为 \(2\)：

- 当 \(\lambda<2\) 时，切断 \(s\to v\) 更便宜，\(v\) 在汇点一侧；
- 当 \(\lambda>2\) 时，切断 \(v\to t\) 更便宜，\(v\) 移到源点一侧。

\(\lambda=2\) 就是一个断点。在单调情形下，随着 \(\lambda\) 增大，最小割的源点一侧只会扩大，各个最小割彼此嵌套。所以全部答案可以用一列断点和一串嵌套的割来描述。

难点在于系数是任意实数。我们希望运行时间与系数的数值范围无关，而不是随数值的大小或精度变慢。本目录还涉及 isotonic regression 等相关的单调优化问题。

## 主要结果

- **有界树宽**：[给定有界树宽](17B-PARAMETRIC-MONOTONE-MINCUT-TREEWIDTH.md)。单点项系数为实 affine 函数，用 \(2^{O(t)}N\log N\) 时间求出全部规范嵌套断点，与数值范围无关。
- **低维实系数**：[低维实截距](17C-PARAMETRIC-REAL-INTERCEPT-RANK.md)与[低维实斜率与截距](17D-PARAMETRIC-ALGEBRAIC-SURROGATE.md)。要求整数特征的维数固定且有界，系数可以是任意实数。后者通过代数压缩，只需调用确定性整数最大流，得到 \(N^{1+o(1)}\)。
- **共面平面图**：[共面平面参数割](17H-PARAMETRIC-PLANAR-COFACIAL.md)。源汇容量为实 affine 且单调，强多项式 \(\widetilde O(N^{9/8})\)。
- **非共面平面图**：[非共面平面推广](18A-PARAMETRIC-PLANAR-GENERAL.md)给出同量级的界，尚待核查。它依赖原文所述的实 affine transshipment 动态引擎。
- **一般图、实斜率**：[一般图实斜率自适应算法](weighted-pivot.md)及[动态路由接口](routing.md)。
  - 给出一次与尺度无关的精确分割接口，尚待核查。
  - 求全部参数序列的自适应界为 \(N^{1+o(1)}(1+\min(k,r_*))\)，其中相关参数可能很大。
  - 依赖 Song–Yue 的内部动态结构。
- **一般图、整数端点斜率**：[一般图整数端点斜率](19C-PARAMETRIC-CUT-INTEGRAL-SLOPES.md)。斜率为有界整数、截距为任意实数时，给出求全部断点的近线性算法，尚待核查。它依赖指定的双列 affine transshipment 动态引擎。

## 专门工具与边界

以下几篇是专门的结构工具，或说明方法的边界：

- [实截距结构发现](17E-HIDDEN-REAL-BASIS-DISCOVERY.md)
- [isotonic regression 紧支撑](17F-ISOTONIC-TIGHT-SUPPORT.md)
- [尺度障碍](scale-barrier.md)

## 尚未解决

对一般、无限制的实系数，目前没有证明能以确定性、几乎线性的时间求出全部参数序列。
