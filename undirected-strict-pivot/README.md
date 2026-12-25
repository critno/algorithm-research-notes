# 无向生成树的严格共端点换边

## Abstract / 摘要

研究无向连通简单图的所有生成树能否以严格共端点换边的方式组成一个 Gray 环：相邻两棵树只交换一条旧树边与一条非树边，并且两边必须共享端点。计算机辅助证明稿研究含环图的 Hamilton 环构造，并提供有限证书。主要技术点是一般归纳及两个接缝。

## Introduction / 引言

普通生成树交换允许删除、加入任意一对合法边，严格共端点的限制将每一步进一步局部化。这使得枚举不仅要求不重不漏，还要求每个输出只能做极小的改变；Hamilton 环还要求首尾能够自然闭合。这个问题连接组合 Gray Code、图的局部重构和低开销枚举。[Behrooznia 与 Mütze（STACS 2025）](https://drops.dagstuhl.de/storage/00lipics/lipics-vol327-stacs2025/html/LIPIcs.STACS.2025.16/LIPIcs.STACS.2025.16.html) 与 [Bonamy 等（2026）](https://arxiv.org/abs/2603.28614) 是相关研究线索，具体模型差异见下文与证明。

有向树形图 Gray 路能提供投影思路，但无向 Gray 环需要额外论证。这份材料侧重环的组合构造及有限基例、接缝检查，不把有限验证等同于一般证明。

## 构造与复验

每步删去一条树边，加入一条非树边，两条边在原图中须共享端点。计算机辅助证明稿主张，有限连通无向简单图只要含环，允许所有合法支点时，其生成树可组成 Hamilton 环。给每条无向边添上两个方向并固定根，可把有向版的 Hamilton 路投影为无向路，也可禁用选定的根作为支点。环需要额外证明。单环原图中，禁用一个支点会把状态环切成路。

有限核验使用 Python 3.10 及以上版本，仅需标准库。取得复验材料后，把 `verify_base.py`、`base_certificates.gz`、`check_double_ladder.py` 放在同一目录，再执行以下命令。

- `python3 verify_base.py`
- `python3 check_double_ladder.py`

原复验记录包含 8 种定向核、23,472 项要求、14,315 条完整路径、988,440 次严格换边，以及 899 个带标记的圆梯实例。一般归纳和两道接缝的讨论见证明第 7.6 节。

[Behrooznia 与 Mütze，STACS 2025](https://drops.dagstuhl.de/storage/00lipics/lipics-vol327-stacs2025/html/LIPIcs.STACS.2025.16/LIPIcs.STACS.2025.16.html) · [Bonamy 等，2026](https://arxiv.org/abs/2603.28614) · [王金超与谷风，2007，文献索引](https://cnki.istiz.org.cn/kcms/detail/detail.aspx?dbcode=CJFQ&dbname=cjfd2007&filename=LZTX200703041)


## 主证明资料

完整组合证明、证书与复现程序为 2026 年 12 月 12 日形成的研究材料。此目录现保留问题定义与构造概述；对应证明文件与复验包尚未加入仓库。
