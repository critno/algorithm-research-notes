# 无向生成树的严格共端点换边

每步删去一条树边，加入一条非树边，两条边在原图中须共享端点。计算机辅助证明稿主张，有限连通无向简单图只要含环，允许所有合法支点时，其生成树可组成 Hamilton 环。给每条无向边添上两个方向并固定根，可把有向版的 Hamilton 路投影为无向路，也可禁用选定的根作为支点。环需要额外证明。单环原图中，禁用一个支点会把状态环切成路。

有限核验使用 Python 3.10 及以上版本，仅需标准库。取得复验材料后，把 `verify_base.py`、`base_certificates.gz`、`check_double_ladder.py` 放在同一目录，再执行以下命令。

- `python3 verify_base.py`
- `python3 check_double_ladder.py`

原复验记录包含 8 种定向核、23,472 项要求、14,315 条完整路径、988,440 次严格换边，以及 899 个带标记的圆梯实例。一般归纳及两道接缝仍待独立审阅，重点见证明第 7.6 节。关于已有工作的范围，以引文和定义为准。

[Behrooznia 与 Mütze，STACS 2025](https://drops.dagstuhl.de/storage/00lipics/lipics-vol327-stacs2025/html/LIPIcs.STACS.2025.16/LIPIcs.STACS.2025.16.html) · [Bonamy 等，2026](https://arxiv.org/abs/2603.28614) · [王金超与谷风，2007，文献索引](https://cnki.istiz.org.cn/kcms/detail/detail.aspx?dbcode=CJFQ&dbname=cjfd2007&filename=LZTX200703041)
