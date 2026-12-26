# 用整数余量修复扩展证书

本节给出 Matoya 局部构造的一种修改。变化集中在维修证书的归一化和各层的摊还上。它只调用普通的确定性二分切割游戏，允许删除、加质量、增加点以及在分割后继承证书。本文是独立数学证明，未将修改录入 Lean。

## 1　接口与结论

在一个部件 $X$ 内维护无向单位多重图 $G$ 和正整数质量 $m_v$。令 $m(S)=\sum_{v\in S}m_v$，$s=m(X)$，$\partial S$ 只数部件内的切边，重边分计。假设

$$
\deg_G(v)\le m_v,\qquad 2s<2^b,\qquad b\ge2 .
$$

各部件只分不合。允许增加点或质量、增删边。先对一批原子操作更新存储并恢复度数上界，再调用维修。预先给定整数 $\rho\ge1$。维修成功时交付

$$
\min\{m(S),m(X\setminus S)\}\le Q|\partial S|\quad(S\subseteq X).
$$

若未成功，则交付一非空集合 $U$，满足 $2m(U)\le s$ 且 $\rho|\partial U|\le m(U)$。去除新边界后两边都可原地继续。

**对切割游戏的唯一要求。** 在任意偶数个、少于 $2^b$ 个点上，游戏每轮请求一个二等分，收到跨该二等分的任意完美匹配。共 $T$ 轮后，匹配多重并图 $H$ 满足

$$
\min(|Z|,|\overline Z|)\le k_0|\partial_H Z|.
$$

$k_0$ 取正整数。记 $C$ 为完整游戏每点工时，包含内部字典、请求和吸收应答，不含外部构造匹配的工时。可直接取 Matoya 的 $T=21b+1$ 和 $k_0=4\,\mathrm{jump}^{g+1}$，也可用增强游戏的 $k_0=q_g$。游戏深度与维修深度可以不同。所有参数见 [PARAMETERS.md](PARAMETERS.md)。

**定理 1。** 令

$$
\begin{aligned}
d&=b,& P&=(d+1)k_0,& \beta&=2TP+d,\\
R&=4\rho b,& Q&=4\rho TP+2\rho\beta d .
\end{aligned}
$$

可用 $d+1$ 层、相邻尺度至多相差两倍的证书实现上述接口。若一个持久化字典操作耗时 $O(\lambda)$，其中 $\lambda\ge b+1$ 并覆盖所需键长，可取

$$
\begin{aligned}
c_{\rm fix}&=O\!\left(C+\lambda\big(TP(2R+1)+(d+1)^2\big)\right),\\
c_{\rm unit}&=O\!\left(c_{\rm fix}(d+1)(Q+1)\right).
\end{aligned}
$$

对任意前缀，初始每单位质量、额外每单位质量、每次增删边和每次恢复请求，各摊 $O(c_{\rm unit})$。每个新切割另摊 $O(c_{\rm unit})m(U)$，涵盖失败尝试、切边拆除、划分记录和两次后续恢复。若边界端点需要加质量，则把所加质量另计。常数与 $d,g,b$ 无关。这里 $Q$ 对游戏损失 $k_0$ 只呈一次依赖，全部维修深度开销均是显式多项式。

## 2　单位路由器

输入 $q$ 个单元供应、若干单位接收槽，槽数至少为 $q$。各点供应数和槽数分别不超过 $A m_v$。边的两个方向共用有符号流 $-C_e\le f_e\le C_e$，这里 $C_e=2\rho A$。给定容许未匹配数 $z\ge0$。有两种调用。

* 全图调用允许扫描整个部件，$q\le s$，时间 $O(\lambda(2R+1)(s+1))$。
* 局部调用在 $v$ 处恰有 $m_v$ 个槽，$2q\le s$，时间 $O(\lambda(2R+1)(q+1))$。

成功返回除至多 $z$ 个遗漏外的供需配对及实际走法，每槽至多用一次。所有走法的总边数至多 $2Rq$，每边出现至多 $2\rho A$ 次。失败返回上述稀疏轻侧 $U$，并且 $z<A m(U)$。

**搜索。** 置 $H=2R$。起始流和各点整数标签 $h(v)$ 均为零，每一仍有剩余容量的弧 $v\to w$ 保持 $h(v)\le h(w)+1$，尚有空槽的点保持标签零。按固定顺序从各供应单元出发，若出发点标签已为 $H+1$ 则记遗漏。否则沿有余量且标签恰减一的弧作深度优先搜索。抵达空槽时沿栈增广一单位，槽永久用掉。无可用弧时将当前点标签加一并退栈，若已到源点则从该点继续尝试，直至成功或遗漏。一次增广中出现的新反向残量弧自动满足标签约束。无可用弧时，所有残量邻点标签至少等于当前标签，故加一保持约束。标签上界为 $H+1$。

每行设游标，同一标签下跳过的弧无需再看。若它当时有余量，邻点标签只能增大。若它当时饱和，则重开时必有反向增广，彼时邻点标签严格更大。一次失败退栈也使子点标签增大，可以推进父游标。成功路径上暂留的游标按总路径长度收费，该长度至多 $Hq$。每次扫描一行之前该点已无空槽。局部调用中所有曾扫描点的总质量至多 $q$，故总行长也至多 $q$。扩展新搜索时只对见到的点设置临时字段，允许重复记录升高的点，结束时去重。由此得到两种工时。槽用计数或预置链表表示，局部调用绝不清零整张图。

实际配对从末态整数净流提取。将净流正向展开，另加超级源到每个已用供应的边、每个已用槽到超级汇的边，以及汇回源的边使其平衡。按边出现次数线性地取欧拉回路并在回源边处切开，丢掉不带端点的环。实际配对可改变原来逐次到达的次序，游戏和维修均允许这种改变。总净流绝对值不超过所有增广长度之和，故走法数、总长与拥塞均满足所述界。可只记录曾增广的边，以免局部调用扫描全图。

**找切割。** 遗漏数为 $u>z$ 时考察

$$
F_j=\{v:h(v)\ge H+1-j\},\qquad B_j=\{v:h(v)\le j\},\quad 0\le j\le R .
$$

$F_0$ 含所有遗漏，$B_0$ 含至少 $u$ 个空槽，故两侧各层质量均至少 $u/A$。两末层不相交，取末层质量至多 $s/2$ 的方向。局部调用直接取 $F$，因 $F_R$ 上槽全满、质量至多 $q$。考虑正向的 $S=F_j$，逆向换成反流即可。若 $\rho|\partial S|\ge m(S)$，则从 $S$ 净流出至多 $A m(S)$，所以离开的总剩余容量至少

$$
C_e|\partial S|-A m(S)\ge C_e|\partial S|/2 .
$$

所有这些残量弧都进入下一层，每弧至多 $2C_e$，每点度数不超过自身质量。于是下一层至少增加 $m(S)/(4\rho)$。连续 $4\rho$ 次至少翻倍。若 $R$ 次都如此则末层至少有 $2^b$ 质量，矛盾。按层扫描即可找到所需切割，局部调用只扫描曾升高点及其邻接行。特别地失败时 $z<A m(U)$，与 $z$ 的舍入方式兼容。

## 3　整数证书及继承

标签 $j$ 从顶向下编号，$0\le j\le d$。记

$$
a_j=d+1-j,\quad b_j=2TP+j,\quad C_j=4\rho TP+2\rho\beta j .
$$

各层共同保留参考质量 $\gamma$，可只作分析之用。证书由走法多重集 $\mathcal W$ 与非负整数缺口 $r_v$ 组成。记 $w(S)$ 为走法的两个端点恰有一个在 $S$ 内的条数，$\deg_{\mathcal W}(v)$ 按端点次数计。要求

$$
\begin{aligned}
&\text{每边出现次数}\le C_j,\qquad
\deg_{\mathcal W}(v)+r_v\le b_jm_v,\\
&a_j m(S)\le w(S)+r(S)\quad
\text{当 }\gamma(S)\le\gamma(X\setminus S).
\end{aligned}\tag{1}
$$

缺口只在被考察一侧收费。底层无缺口时，任一切割取参考较轻一侧 $S$，用 $a_d=1$ 和 $w(S)\le C_d|\partial S|$ 即得定理中的扩展。任一有效证书均可沿用至所有更低层，因为 $a_j$ 递减，$b_j,C_j$ 递增。

**初始化与日常变动。** 空走法和 $r_v=(d+1)m_v$ 在每层有效。增质量 $\Delta$ 时每层补 $(d+1)\Delta$ 缺口，新点的 $\gamma$ 取零，已有点的 $\gamma$ 保持不变。对新点出现后的集合，旧不等式用其在旧点集上的交来检查。插边无需修改走法。删边时对每一受损走法只注销一次，并在其两端各补一缺口。原来跨越某切割的受损走法在被考察侧贡献一个缺口，故 (1) 保持。先注销所有新边界上的走法，再将记录限制到两个子部件。剩余走法整条留在其中一边。子部件中参考较轻的集合在分割前也参考较轻，故限制有效。切割后参考质量无须重新平衡。

**顶层重建。** 在每个 $v$ 造 $2m_v$ 份，游戏输入有 $2s$ 点。游戏的每轮二等分对应 $s$ 单位供应和 $s$ 个槽，取 $A=2$ 调用全图路由器，容许

$$
z=\left\lfloor\frac{s}{16TP(d+1)}\right\rfloor .
$$

失败返回 $s<32TP(d+1)m(U)$。成功时把遗漏的供应和空槽任意一一配对，补成游戏所需完美匹配。此类虚配对在原图不存走法，仅把两端各记一次缺口。记全部真实走法和缺口为 $\mathcal W^0,r^0$。对 $m$ 较轻侧 $S$，考虑其全部副本。游戏承诺和虚配对的逐端点记账给出

$$
2m(S)\le k_0\big(w^0(S)+r^0(S)\big).
$$

把所有真实走法和缺口各复制 $P$ 份，重置 $\gamma=m$。因 $P=(d+1)k_0$，这足够推出 (1) 的顶层式。每点的端点加缺口数等于 $2TPm_v$，总拥塞最多 $4\rho TP$，总缺口至多 $2PTz\le s/[8(d+1)]$。此时可把同一个证书根赋给整栈。复制只作用在游戏应答产生的走法和缺口，游戏本身只运行一遍。若游戏中途失败，任何合法前缀都能任意补全，故完整游戏的工时上界仍适用。

**从父层生成下一层。** 每单位父缺口只发一次，每点 $m_v$ 个接收槽，调用局部路由器，设置 $A=\beta$。局部调用的供应总数条件见下一节。令 $p$ 为遗漏，新走法的端点割计数为 $c(S)$。逐一检查从 $S$ 发出的单位，它要么遗漏，要么到达 $S$ 内的槽，要么穿越，故

$$
r(S)\le p(S)+m(S)+c(S).
$$

对父层 (1) 移项得

$$
(a_j-1)m(S)\le w(S)+c(S)+p(S).
$$

保留父走法，附加新走法，以 $p$ 代替原缺口。各点已发出的单位与遗漏的和恰等于原缺口，接收端最多再增 $m_v$，所以 $b_{j+1}=b_j+1$。新增拥塞至多 $2\rho\beta$。这一步解释了为何每层只减一个整数余量就足够。

## 4　二进制尺度与无指数信用

为方便选择更新位置，改从底向上用 $i=d-j$ 编号，令 $s_i=\min(s,2^i)$，$r_i$ 指该层总缺口。$s_d=s$。每次找最大的满足 $4r_i\ge s_i$ 的位置。若不存在，$s_0=1$ 强迫底层总缺口为零。若 $i=d$ 则做顶层重建。否则从紧邻父层生成新证书。父层未触发，故

$$
q=r_{i+1}<s_{i+1}/4\le\min(s/4,s_i/2).
$$

这同时验证局部路由器的规模和工时。令其容许遗漏 $z=\lfloor s_i/[8(d+1)]\rfloor$。失败时 $s_i<8(d+1)\beta m(U)$。两种成功修复都会生成总缺口 $r'\le s_i/[8(d+1)]$ 的证书，覆盖位置 $i$ 及其以下的所有层。

取普通整数势

$$
\Psi=\sum_{i=0}^d r_i .
$$

每次成功所删的旧贡献至少 $s_i/4$，新贡献最多 $(i+1)s_i/[8(d+1)]\le s_i/8$，故 $\Psi$ 至少下降 $s_i/8$，并且严格下降。失败不改原栈，所返回的轻侧新增一个部件。于是成功链有限，每批中的分割数也有限。

每次尝试工时至多 $c_{\rm fix}(s_i+1)$，包括选层、更新证书根、供应枚举、走法存储和必要的顶层复制。放置 $16c_{\rm fix}\Psi$ 信用可支付全部成功尝试。失败的尺度上界为

$$
s_i\le 32(d+1)(TP+\beta)m(U).
$$

因 $Q\ge TP+\beta$，失败工时可列入定理所述的轻侧费用。每个单位质量增加至多 $(d+1)^2$ 势，删边增加至多 $2(d+1)Q$ 势，分割继承时总势守恒。末次未触发的检查直接按恢复请求付费。由 $Q\ge d+1$ 得定理的 $c_{\rm unit}$。

## 5　路径记录为何可局部维护

对每个证书保存持久化字典的根。第一张表由边号索引走法出现记录，每条记录带走法编号和两端点。第二张表由走法编号记录是否已注销。另存可枚举所有非零缺口的字典和总缺口。写新版本只复制查找路径，继承或丢弃一版只需处理根指针。允许整个阶段使用顺序分配的存储，回收时按总写入次数付费。

必须约束包括已注销记录在内的历史行长。顶层从空表建立，历史行长最多 $4\rho TP$。生成子层时从父根派生，单次只新增至多 $2\rho\beta$ 次同边出现。此举不在待替换层原有的表上追加。故按层归纳，历史行长也满足 $C_j$。继承至更低位置只放宽该界。删边扫描历史行，逐个判断是否已注销，第一次见到当前存活的走法时立即注销并补两端的缺口。同一走法多次经过该边也只补一次。该操作不沿整条走法扫描。重新插入同号边时为它初始化空行。

分割时，先注销边界后两个部件都可共享旧的走法字典根。任一内部边的存活记录自动属于相应部件，旧表中其他部件的引用不会生效。路径编号仅要求同一证书分支内唯一。顶层最多写 $TP\,2^b$ 个编号，每次派生最多再写 $2^b$ 个，沿分支总数小于 $(TP+d+1)2^b$，分割不会增加此上界。可用

$$
\lambda=n_b+b+\lceil\log_2(TP+d+2)\rceil+O(1)
$$

作为字典键长，$n_b$ 为外部传来原有键长。也可把 $k_0$ 截断至 $2^b$，因为游戏图连通且任一非平凡割至少有一条边。此时原有 $n_b\ge128L$ 绰绰有余。缺口字典实现中，按较轻侧的点枚举并逐点拆分键，花费 $O(\lambda(d+1)m(U))$。局部路由只枚举父层非零缺口，键数不大于 $q$。

## 6　对应依据及改动范围

搜索所需标签、局部行长与失败保证可同原仓库 [Cut/Repair](https://github.com/tomabou/weighted_bipartite_matching_near_linear/blob/main/WeightedMatching/Cut/Repair.lean)、[Cut/Residual](https://github.com/tomabou/weighted_bipartite_matching_near_linear/blob/main/WeightedMatching/Cut/Residual.lean) 和 [Transfer/Theorem](https://github.com/tomabou/weighted_bipartite_matching_near_linear/blob/main/WeightedMatching/Transfer/Theorem.lean) 对照。共享索引与失效机制可同 [Journal/Index](https://github.com/tomabou/weighted_bipartite_matching_near_linear/blob/main/WeightedMatching/Journal/Index.lean)、[Journal/Erase](https://github.com/tomabou/weighted_bipartite_matching_near_linear/blob/main/WeightedMatching/Journal/Erase.lean)、[Journal/Share](https://github.com/tomabou/weighted_bipartite_matching_near_linear/blob/main/WeightedMatching/Journal/Share.lean) 对照。

修改替换了 [Repair/Level](https://github.com/tomabou/weighted_bipartite_matching_near_linear/blob/main/WeightedMatching/Repair/Level.lean) 的损失和度数递推、[Repair/Rebuild](https://github.com/tomabou/weighted_bipartite_matching_near_linear/blob/main/WeightedMatching/Repair/Rebuild.lean) 的下层供给倍数及 [Repair/Charge](https://github.com/tomabou/weighted_bipartite_matching_near_linear/blob/main/WeightedMatching/Repair/Charge.lean) 的层信用。原文给出的界与这里的修改分开列在参数表中。
