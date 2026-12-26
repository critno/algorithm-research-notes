# 以距宽度二的删除距离为参数的动态加权 LIS

## 摘要

令 k 为当前序列至少需删除多少个元素，才能把剩下的序列划分成两个严格递增子序列。我们支持任意位置插入、删除、替换和非负实数权值修改，表示结构的最坏更新时间为多对数。全序列或任意位置—数值矩形的精确加权 LIS 查询在 O((k+1) polylog n) 最坏时间内完成，使用近线性空间。k 不需要事先给定，可以随修改变化。

## 引言与方法

在宽度为二的点集上，加权链问题等价于二分不可比图的最小权顶点覆盖的补集。单调的带容量区间匹配可贪心求解，其状态只是一个标量累计需求位置，所以每块具有常数大小的可组合摘要。动态双链结构支持位置修改和矩形截取。通过不相交非递增三元组的装包，证明最多 3k 个异常元素已经足够；利用 CDQ 批量处理穿过干净核心的转移，避免枚举所有点对，即可求精确答案。此方法不依赖静态区间 LIS 的引导结构，也不需要提前知道 k。

- [论文 PDF](paper/main.pdf)
- [LaTeX 源码](paper/main.tex)
- [固定坐标加权匹配](proof-support/WIDTH-TWO-DYNAMIC-WLIS.md)
- [完全动态宽度二位置结构](proof-support/WIDTH-TWO-FULLY-DYNAMIC-POSITIONAL.md)
- [删除距离参数算法](proof-support/DELETION-DISTANCE-WIDTH-TWO-DYNAMIC-WLIS.md)
- [按输出规模恢复最优方案](proof-support/OUTPUT-SENSITIVE-WLIS-WITNESSES.md)
