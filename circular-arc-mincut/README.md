# Implicit Dynamic Edge Connectivity of Circular-Arc Graphs

[Paper PDF](paper/main.pdf) · [LaTeX](paper/main.tex) · [Complete proof notes](proofs/)

## Abstract / 摘要

用圆周上的弧端点隐式表示图，不展开可能有二次条边的显式邻接。对于 proper circular-arc graph，通过端点度数与圆周两个方向上的最小间隙负载求任意点对的精确边连通度，动态插删和查询均为 O(log² N)，空间 O(N)。一般允许嵌套的圆弧则给出全局最小割公式，处理递增、递减和离线混合更新；完全在线混合更新有 O(N^{3/4} log N) 摊还时间、O(N^{5/4}) 空间和 O(1) 全局查询。

## Introduction / 为什么重要

同一条弧更新可能改变 Θ(N) 条图边。直接维护一般图割会丧失隐式表示的优势。本文用两个圆周边界的 gap load、重复方向的交点修正以及快照局部窗口维护精确全局割。与伴随的 [interval graph 论文](../proper-interval-mincut/paper/main.pdf) 共享凸包序列维护技术。结果限于给定弧表示和单位边容量；一般嵌套时不主张全点对查询界。
