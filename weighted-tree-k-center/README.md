# Weighted tree k-center: breaking the sorting bound

## 中文摘要

在带实数边长和点权的树上放置至多 k 个中心，最小化所有需求点到最近中心的最大加权距离。连续模型允许中心位于边内部，离散模型只允许选原树顶点。本稿给出连续版确定性线性时间、线性空间的候选证明，以及离散版 O(n log* n) 的完整研究证明。核心是连通球的刺穿—装包对偶、仿射区间比较、参数搜索及嵌套分块中的单调边界摊还。任意 k 的线性算法是经典公开问题；下文列出先前结果和具体证明。


## Abstract

For a tree with arbitrary nonnegative real edge lengths, positive real vertex demand weights, and an input integer k, the weighted k-center problem asks for at most k centers minimizing the maximum weighted distance from any demand to its nearest center. We give a candidate deterministic linear-time algorithm for continuous centers (any points of the tree), with linear space. A separate exact algorithm handles centers restricted to tree vertices in O(n log* n) time and linear space. Both algorithms handle arbitrary k as part of the input; neither assumes a bounded number of distinct weights.

The approach interprets a candidate radius through the packing–stabbing duality for tree balls. A canonical packing compresses a hanging subtree into at most one optional candidate and a fixed certain baseline; along a spine, candidate balls are affine intervals. Instead of constructing large intrinsically sorted weighted-distance matrices, the algorithm resolves work-efficient layers of affine comparisons using increasingly faster feasibility tests. The linear continuous refinement uses two monotone barriers to reuse only relevant affixes of nested fragments.

## Problem and prior results

The input is an n-vertex tree T, real nonnegative edge lengths, a positive weight w(v) for each demand vertex (zero-weight/non-demand vertices may be ignored as demands), and integer k>=1. Minimize max_v w(v) d(v,S) over center sets S of size at most k. In the continuous version a center is any geometric point of T; in the discrete version every center is an original tree vertex. Algorithms use exact real arithmetic and comparisons, and return the optimum and center locations.

* [Wang and Zhang, SoCG 2018](https://doi.org/10.4230/LIPIcs.SoCG.2018.72) gave O(n log n) for both versions. Their [paper, Section 1.2](https://arxiv.org/html/1705.02752) explicitly describes the difficulty of extending implicit sorted matrices to arbitrary vertex weights and suggests a sorting-type lower bound.
* [Bhattacharya, Das and Dev, ISAAC 2019 / TCS 2022](https://doi.org/10.4230/LIPIcs.ISAAC.2019.27) obtained linear time for fixed k; the arbitrary-k linear problem was still identified as open.
* The nested-fragment strategy builds on [Gawrychowski, Krasnopolsky, Mozes and Weimann, Dispersion on Trees, ESA 2017](https://doi.org/10.4230/LIPIcs.ESA.2017.40). Their linear unweighted dispersion algorithm is explicitly credited; the new arbitrary-weight approach relies on affine comparison layers and the two-barrier affix repair.

## Proof documents

- [PROOF-CONTINUOUS.md](PROOF-CONTINUOUS.md): self-contained continuous proof, including the simpler O(n log* n) baseline and the O(n) nested refinement. The final section describes the focused mathematical sanity tests.
- [PROOF-DISCRETE-LOGSTAR.md](PROOF-DISCRETE-LOGSTAR.md): discrete variant, complete modifications of the common packing/fragment framework in Part I of the continuous proof, yielding O(n log* n).

## Status

Research candidate, generated through AI-assisted theoretical exploration. The combinatorial primitives have been checked through focused exact finite tests (described in the proof), and complete mathematical arguments are provided. The full asymptotic proofs have not yet undergone independent peer review or a complete independent human verification. No production implementation or numerical benchmark is claimed.
