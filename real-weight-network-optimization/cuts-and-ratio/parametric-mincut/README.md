# 参数最小割与实系数单调优化

- [给定有界树宽](17B-PARAMETRIC-MONOTONE-MINCUT-TREEWIDTH.md)：实 affine unary coefficient，全部规范嵌套断点 \(2^{O(t)}N\log N\)，独立于数值范围。
- [低维实截距](17C-PARAMETRIC-REAL-INTERCEPT-RANK.md)、[低维实斜率与截距](17D-PARAMETRIC-ALGEBRAIC-SURROGATE.md)：固定有界整数特征维数、任意实系数，后者通过代数压缩只需确定性整数最大流得到 \(N^{1+o(1)}\)。
- [共面平面参数割](17H-PARAMETRIC-PLANAR-COFACIAL.md)：实 affine 源汇单调容量，强多项式 \(\widetilde O(N^{9/8})\)；[非共面平面推广](18A-PARAMETRIC-PLANAR-GENERAL.md) 同量级候选依赖检查实 affine transshipment 的动态引擎。
- [一般图实斜率自适应算法](weighted-pivot.md)及[动态路由接口](routing.md)：一次尺度无关精确分割的候选接口；全序列自适应 \(N^{1+o(1)}(1+\min(k,r_*))\)，相关参数可大；依赖 Song–Yue 内部动态结构。
- [一般图整数端点斜率](19C-PARAMETRIC-CUT-INTEGRAL-SLOPES.md)：有界积分斜率与任意实截距全部断点近线性候选，依赖指定双列 affine transshipment 动态引擎。
- [实截距结构发现](17E-HIDDEN-REAL-BASIS-DISCOVERY.md)、[isotonic regression 紧支撑](17F-ISOTONIC-TIGHT-SUPPORT.md)、[尺度障碍](scale-barrier.md) 是专门结构工具和边界。

没有证明一般无限制实系数的全参数序列确定性几乎线性算法。
