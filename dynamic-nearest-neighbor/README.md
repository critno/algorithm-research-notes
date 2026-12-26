# 确定性最坏时间的动态二维最近邻与异色最近点对

## 定理
在给定点数上界 N 的实数比较/算术模型下，任意在线插入、删除二维点，可确定性维护：

- 精确最近邻与最远邻：每次更新 polylog(N) 最坏时间，任意查询 O(log² N)。
- 精确异色最近点对：每次更新 polylog(N) 最坏时间，O(1) 返回当前最优点对。
- 三维极值点查询：同样的多对数最坏更新、O(log² N) 查询。

预处理 O(N log² N)，空间 O(N)（使用逐层构造及按块隐式半空间报告；显式冲突表版本 O(N log² N) 峰值空间更直接）。保守的明确更新时间可写成 O(log^24 N)，重要的是最坏而不是摊还。模型没有有界坐标跨度或预知删除时刻假设。

## 为什么之前做不到最坏时间
Chan 在 SoCG 2019 将点对应成三维平面，构造一系列浅切割。删除某个旧平面可能使一整批平面需要突然迁入递归维护的小集合。原有结构把这批操作在阈值时一次做完，因此得到 O(log² n) 摊还插入、O(log⁴ n) 摊还删除。数值上它的摊还界仍然更低；本结果解决的是最坏更新时间这一维度。

第一处改动是提前搬运：在阈值约三分之一开始，每次相关删除只搬常数个平面，真正需要这些平面之前完成。每个静态目标对应的异色候选单独放堆，删除目标只需屏蔽堆顶而非逐条清除。

第二处，也是真正关键的改动，是分层后台重建。每个当前有效层可以启动一个新后缀建造任务。任务从上到下逐层构造，已完成的新层只执行局部更新，不再启动嵌套重建。第 j 层收到的加权操作数只比外部操作数多 O(j) 倍，因为搬运操作只产生插入，每次原删除在每层至多继续产生一次删除。由此能控制新链完成时每层年龄都低于自己的重建阈值，而不是假设它们不需要重建。旧链始终回答查询，新链完成时一次性替换。

## 与已有工作的关系
普通无色最近点对早在 Bespamyatnikh 1998 年已做到确定性 O(log n) 最坏更新时间、线性空间，这里不改进它。动态异色最近点对与精确最近邻旧界是多对数摊还，新的区别是最坏时间保证。2025 年 DCG 的 Fully Dynamic Maximum Independent Sets of Disks in Polylogarithmic Update Time 提及最坏多对数动态最近/最远邻开放问题；本证明覆盖二维欧氏点及平面提升模型，不等同于解决任意常数维或普通欧氏距离加权圆盘的全部问题。

完整证明见 [PROOF.md](PROOF.md)：§8–9 是分层重建调度，§6 与§12 是线性空间和可暂停报告，§3–5 是几何正确性及堆维护。

主要文献：
- Chan, Dynamic Geometric Data Structures via Shallow Cuttings, SoCG 2019, https://doi.org/10.4230/LIPIcs.SoCG.2019.24
- Chan & Tsakalidis, Optimal Deterministic Algorithms for 2-d and 3-d Shallow Cuttings, SoCG 2015 / DCG 2016, https://doi.org/10.4230/LIPIcs.SOCG.2015.719
- Afshani & Chan, Optimal Halfspace Range Reporting in Three Dimensions, SODA 2009, https://tmc.web.engr.illinois.edu/part_8_08.pdf
- Fully Dynamic Maximum Independent Sets of Disks in Polylogarithmic Update Time, DCG 2025, https://doi.org/10.1007/s00454-025-00793-8
