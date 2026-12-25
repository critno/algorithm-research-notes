# 有向树形图的 Gray Code

## Abstract / 摘要

给定有限有向图及能到达所有点的固定根，研究能否将全部向外生成树依次排列，使相邻两棵树只改变一个非根点的父弧。组合存在性定理已形式化为 Lean 4 的 explicit_listing，处理一般有向图，并加强为首树可包含任意给定根始简单路径。在此基础上线性总时间方案在允许预生成事件、使用 \(O(n+m+T)\) 工作字的 RAM 上，目标为 \(O(n+m+T)\) 总时间输出全部 \(T\) 棵树的变更流。

## Introduction / 引言

Gray Code 的目标是用最小变化遍历所有组合对象。对于有向树形图，状态图中每个顶点对应一棵树，每条边只改一个父弧；要求所有树恰好出现一次就是寻找 Hamilton 路，而不是仅证明翻转图连通。该问题见 Knuth《计算机程序设计艺术》§7.2.1.6 习题 102；[Behrooznia 与 Mütze（STACS 2025）](https://drops.dagstuhl.de/storage/00lipics/lipics-vol327-stacs2025/html/LIPIcs.STACS.2025.16/LIPIcs.STACS.2025.16.html) 提出相关问题，[Bonamy 等（2026）](https://arxiv.org/abs/2603.28614) 研究了锦标赛等情形。

本研究通过支配树分积、删根弧递归和局部接缝来构造指定端点的排列。相比只计算树的总数或允许多条弧同时变动的枚举，单父弧 Gray 路更强；线性总时间目标进一步要求每次输出只付常数级变更成本。证明稿给出组合构造与时间分析；构造程序及小规模实验见复验说明。

## 阅读入口

- [组合证明与指定端点](PROOF.md)
- [Lean 4 形式化存在性定理](https://github.com/critno/arborescence-gray-code-lean/blob/13eb987c4085cddf004b6a5a51aacb6daac4d592/Explicit.lean#L24)：一般图、恰好一次、同头换弧与指定首路径。线性总时间另见纸笔证明。
- [小规模构造、复验说明](reproduction/REPRODUCE.md)
- [线性总时间方案](LINEAR-TOTAL-TIME-CANDIDATE.md)
- [参考构造脚本](reproduction/arbo.js)
