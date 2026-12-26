# 阅读入口 · 任意实费用精确二分匹配

**研究稿，2026 年 12 月 26 日。** 第一份应读 [MAIN_PROOF.md](MAIN_PROOF.md)。其中第二节是可执行参数表，第三、四节给出调用契约，第五节核算总费用。推导所得的统一界为
$$
 \boxed{(m+1)\,2^{O(x^{4/5}y^{1/5})}},\qquad
 x=\log_2(m+2),\quad y=\log_2(x+2).
$$
一个确定性程序同时输出最小费用完美匹配或不可行结论，以及不限基数的最大权匹配。输入实费用只用加法、减法、比较。显式顶点表另加扫描时间。证明计实数标量操作，保证有理输入算术记录位长为多项式。一次过滤版本需要允许线性位长的辅助费用坐标，不对费用读取数位。

**一般图 $m\operatorname{polylog}m$ 仍未解决。** 这是接口级数学算法稿，尚未经过独立审稿、可运行程序验证或 Lean 形式化。绝对常数和有限规模回退门槛极大，不作实用性能承诺。对原作者已有程序的形式化验证不能转用到这里的新步骤。请结合[单列的失败与障碍说明](OBSTACLES.md)审阅。

## 主证明的核验顺序

|顺序|建议核查|依据|
|---|---|---|
|1|已知结果的量词、原算术、固定深度的隐藏依赖|[文献核查](05_alternative/LITERATURE_AND_LIMITS.md)和[原式至新式的参数明细](01_local/PARAMETERS.md)|
|2|从一次成功的子博弈取分组，如何给缺失虚边补价，哪些费用乘入递归|[GAME_PRICE G2–G6](GAME_PRICE.md)|
|3|修复失败给出的轻侧、整数余量、普通缺口总势能、删除时历史行长|[REPAIR §2–5](01_local/REPAIR.md)|
|4|副本与原子改名各自付费，零副本边如何跨层存活，树延拓的精确权|[TREE §1–4](01_local/TREE.md)|
|5|从每层 $O(UN)$ 个单位记录到保护价，一组输出对任意未来至多 $\ell$ 个删除同时有效|[WEIGHTED_PRICE 命题 A、B](05_alternative/WEIGHTED_PRICE.md)，对照[原保护步骤](01_local/PROTECTED.md)|
|6|子图保留哪些边、保存割何时失效、为什么大宽度不随动态深度连乘|[DYNAMIC](DYNAMIC.md)，另有[预付式核算](02_epochs/EPOCHS.md)|
|7|同一森林的联合误差及方向和价格分支的实际进展|[JOINT_PROGRESS](04_isolation/JOINT_PROGRESS.md)和[ARITHMETIC](ARITHMETIC.md)|
|8|信号断接、局部份额、中央重置和真实报告|[报告证明](03_report/01_精确报告与分层计费.md)|
|9|不用实数乘除时的一次词典序调用、双镜像、匹配恢复|[ONE_FILTER](04_isolation/ONE_FILTER.md)，以及可选的[短费用隔离](04_isolation/SHORT_COSTS.md)|

文件内符号局部定义。主表的 $B=2^{64}(L+1)$ 是数值基数，$Bx$ 中 $B$ 是有向关联差算子。主文层号按剩余深度递减，报告附录按距根距离递增。局部字典时间 $\lambda$ 与主表 $\lceil\log_2(L+2)\rceil$ 分属不同证明。主证明采用 $14D$ 层加权静态版本，原始 $5D$、$N+N^2/\ell$ 以及旧版损失的数值只供对照。

## 额外可用的结果

- [小容量费用流和负权单源最短路](FLOW_AND_SSSP.md)保持同一指数。容量和平衡为固定多项式有界整数。首个单位容量环流用总流量打破主费用并列，正支撑的前向闭包给出全部负无穷点。
- [三端点压缩](04_isolation/THREE_TERMINALS.md)把调用规模缩至 $\min(16d,192s)$，其中 $d$ 是不同端点对数，$s\le5r$，$r$ 是化简图的环秩。以比较字典计，主界可改写成 $O((m+1)\log(m+2))+(r+1)2^{O((\log(r+2))^{4/5}(\log\log(r+4))^{1/5})}$。特别地，若 $r\le m\,2^{-x^{4/5}y^{2/5}}$，第二项为 $O(m+1)$，因 $y^{1/5}$ 最终超过任何固定常数。该子类有多对数额外开销。
- [CUBE_PRICE](CUBE_PRICE.md)给出独立的显式立方体定价引理。逆尾秩选锚点，一次近线性计算照顾所有截断阈值。加权部件只需线性个等重槽。第 7 节直接证短路由存在，求流费用照付。
- [平面图方案](05_alternative/PLANAR_AND_RATES.md)在给定嵌入并接受 Song–Yue 所列动态引理时有更好的条件界。[可相加的收缩](01_local/ADDITIVE.md)需要原图边界流和原点局部定价。两者均未用于一般图主证明。

## 归因与版本

[Matoya，2612.06996v1](https://hexagonmath.org/pdf/2612.06996v1) 的定理 6、引理 7 和第 8 节分别给出固定深度过滤器、阶段递推和开放问题。对照了[前驱证明图](https://github.com/tomabou/bi_matching_strong/blob/main/docs/proof-map.md)的五个技术文件 [oracle](https://github.com/tomabou/bi_matching_strong/blob/main/paper/oracle.tex)、[construction](https://github.com/tomabou/bi_matching_strong/blob/main/paper/construction.tex)、[graphs](https://github.com/tomabou/bi_matching_strong/blob/main/paper/graphs.tex)、[updates](https://github.com/tomabou/bi_matching_strong/blob/main/paper/updates.tex)、[time](https://github.com/tomabou/bi_matching_strong/blob/main/paper/time.tex)，及[新稿 Near 与 BinaryNear 证明图](https://github.com/tomabou/weighted_bipartite_matching_near_linear/blob/main/docs/proof-map.md)。

以二元费用逐轮减小最优支撑中的环秩，先例归于 [Zhao Song 与 Song Yue，Lemma 8.5](https://hexagonmath.org/pdf/2612.06531v1#page=57)。该文的 $O(\log^4 N)$ 次二元限制需另付支持集恢复工作。Matoya 对较弱的幸存图接口使用 $O(\log^9 M)$ 次二元调用。本文的有序对方案需要严格受限的实费用运算和较长辅助整数。三者的前提与调用费用不同。

固定初始普通残差分母、按比例量化、运输归一化、负权最短路的费用流规约、原始 $5D$ 障碍及分数路由建议，均有前期独立工作参与。各子证明注明了其余来源。没有据此作首创或发表优先权断言。

分路线继续阅读可从[局部构造](01_local/README.md)、[周期](02_epochs/EPOCHS.md)、[报告](03_report/README.md)、[隔离](04_isolation/README.md)、[其他算法](05_alternative/README.md)进入。
