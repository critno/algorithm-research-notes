# 无向生成树的严格共端点换边

## Abstract / 摘要

研究无向连通简单图的所有生成树能否以严格共端点换边的方式组成一个 Gray 环：相邻两棵树只交换一条旧树边与一条非树边，并且两边必须共享端点。计算机辅助证明给出含环图的 Hamilton 环构造，并附有限证书。一般归纳与接缝见正文，归纳依赖顺序见第 11.1 节。

## Introduction / 引言

普通生成树交换允许删除、加入任意一对合法边，严格共端点的限制将每一步进一步局部化。这使得枚举不仅要求不重不漏，还要求每个输出只能做极小的改变；Hamilton 环还要求首尾能够自然闭合。这个问题连接组合 Gray Code、图的局部重构和低开销枚举。[Behrooznia 与 Mütze（STACS 2025）](https://drops.dagstuhl.de/storage/00lipics/lipics-vol327-stacs2025/html/LIPIcs.STACS.2025.16/LIPIcs.STACS.2025.16.html) 与 [Bonamy 等（2026）](https://arxiv.org/abs/2603.28614) 是相关研究线索，具体模型差异见下文与证明。

有向树形图 Gray 路能提供投影思路，但无向 Gray 环需要额外论证。一般阶数的归纳、拼接与链恢复由正文论证；附带程序负责第 3.4 节与第 10 节的有限前提。

## 主证明与复现

- [完整中文证明（Markdown）](PROOF.md)：指定支点的 Hamilton 路、一般图 Hamilton 环、归纳和接缝。
- [20 页中文证明（PDF）](exposition/strict-pivot-proof-zh.pdf)
- [复验代码与证书](reproduction/README.md)
- [文件校验值](SHA256SUMS)
