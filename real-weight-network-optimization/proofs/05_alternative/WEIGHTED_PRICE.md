# 加权同时截断与线性规模的受保护定价

本节给出对 Matoya 前驱中受保护定价构造的修改。调用的基本工具是原程序的一层静态分划及分块定价，其余步骤在此证明。以下工作量指逻辑运算量。将实数费用限制为加、减、比较时，文中已注明对控制数及比例的处理。

## 1. 结论与接口

设 $M=2^L$，$L\ge16$，整数 $2\le U\le M$，$U^D>M$。取 $1\le N\le M^2$，图的顶点和边记录共至多 $N$。允许重边和任意方向。实费用为 $d_e$，控制权重 $a_e\in[M^{-8},1]$，下文使用的控制权重均为短二进有理数。定义

$$
\rho_s(r)=\min(s,|r|),\qquad
E_s(x)=\sum_e a_e\rho_s(d_e-(Bx)_e),\qquad (Bx)_{uv}=x_u-x_v.
$$

**命题 A**　仅用 $14D$ 轮单层单位图定价，每轮至多 $4UN$ 条单位边、$5UN$ 个顶点，可确定性构造一个价格 $p$，对每个 $s\ge0$ 及每个 $x$ 同时满足
$$
 E_s(p)\le A_{14D} E_s(x),\qquad
 A_0=1,\qquad
 A_{j+1}=\max\{A_j,\,1+P+(P/U) A_j\}.
 \tag{1}
$$
$P$ 是下文单层分块价格损失。凡需纯整数上界时，可把 $P/U$ 换成 $\lceil P/U\rceil$，也可沿用原文较松的 $2+\lfloor P/U\rfloor$。任一选法均可由相同的输入规模和参数预先算出。更精确地，
$$
 A_j\le (1+j(1+P))\,\max(1,P/U)^j.
$$
若单位分划及价格对 $s'$ 条边的费用不超过 $C_{\rm unit}(1+s')$，固定 $L,U$ 时，命题 A 的费用为
$$
 O\!\left(DU N[C_{\rm unit}+\operatorname{poly}(L,D)]\right).
 \tag{2}
$$
用前驱的次数记法，$P\in\mathcal B_1$、$C_{\rm unit}\in\mathcal B_8$ 时，固定深度下 $A_{14D}\in\mathcal B_1$，式 (2) 中 $N$ 的系数属于 $\mathcal B_9$。该计数把 $U$ 个单位副本如实计入。

**命题 B**　对 $1\le k\le N$ 和 $M^{-5}\le w_e\le M^3$，可确定性产生一个价格 $p_0$ 及例外集合 $F_0$，对于任意 $|S|\le k$ 和任意 $x$ 有
$$
 |F_0|\le(2A+a_*)k,\quad
 R_0=\sum_{e\notin F_0}w_e|c_e-(Bp_0)_e|
 \le 2a_*\sum_{e\notin S}w_e|c_e-(Bx)_e|,
 \quad a_*=3(1+16L)A,
 \tag{3}
$$
其中 $A$ 为命题 A 的整数上界。费用在 (2) 的基础上只多乘 $\operatorname{poly}(L)$，**没有 $N/k$ 因子**。空图或只含孤立点时取全零价格及空集合即可。

## 2. 使用哪一条已知局部结论

设 $b_0=8L$，$R_{\rm cut}=16384(b_0+1)^3U$。在适用的确定性单位图例程中，一层调用输出分区 $r$ 及局部价 $p$。输入单位图为 $J$，边数为 $m'$，$J_\times$ 为跨分区边，$J_{\rm in}$ 为内部边。令 $\deg$ 对两端计数。该调用保证
$$
 R_{\rm cut}|J_\times|\le 8b_0m',
 \tag{4}
$$
并且对每个比较价 $y$ 和 $s\ge0$，存在各分区一个数 $z_X$ 使
$$
 \sum_v \big[\deg_J(v)+U\deg_{J_\times}(v)\big]\,
 \rho_s(p_v+z_{r(v)}-y_v)
 \le P\sum_{e\in J_{\rm in}}\rho_s(d_e-(By)_e).
 \tag{5}
$$

这两条可直接在前驱中定位。式 (4) 用的是 [Pricing/Proof.lean 的 Setup.decrease 证明中 Session.drop 的中间式](https://github.com/tomabou/bi_matching_strong/blob/main/WeightedMatching/Pricing/Proof.lean)，仅有输出边数 $\le m'/U$ 的简写会丢掉这里所需的常数余量。式 (5) 先按 [Pricing/Account.lean 的 Session.piece](https://github.com/tomabou/bi_matching_strong/blob/main/WeightedMatching/Pricing/Account.lean) 为每块选偏移，再用同文件的 Session.charge 求和。逐块右端是各块内部误差，故可保留 $J_{\rm in}$。若只采用全部 $J$ 的右端，把 (1) 放松为 $A_{j+1}=1+P+(1+P/U)A_j$ 即可，后续结论仍成立。单层费用的来源是 [Growth/Prices.lean](https://github.com/tomabou/bi_matching_strong/blob/main/WeightedMatching/Growth/Prices.lean) 及 [前驱构造](https://github.com/tomabou/bi_matching_strong/blob/main/paper/graphs.tex)。

本修改没有为分块游戏增加新的质量接口。每轮均传入普通的整数单位图，单位例程原有的偶数副本、平行边标签、空块与单顶点分支仍由它处理。若独立实现时需要给每个顶点分配偶数个质量副本，可以统一乘二，扩张不等式的逆因子及路由容量相应乘二，常数并入 $P,C_{\rm unit}$。所有新增的私人叶均与其宿主不同。

## 3. 加权例程

先剔除自环。它们对每个比较价贡献相同，最后加回即可。若没有其他边则直接结束。其余边乘公共控制比例 $\widetilde a_e=M^3a_e$，于是 $M^{-5}\le\widetilde a_e\le M^3$ 且总和不超过 $M^5$。这一步不改费用。把最初每个点 $u$ 的整数 $1+\deg_G(u)$ 记为其占用量。当前商图的点 $v$ 代表一组原始点，$P_v$ 为其占用量之和。始终有
$$
 \sum_v P_v\le 2N,\qquad
 \deg_{\rm live}(v)\le P_v.
 \tag{6}
$$
商图只保留仍跨块的真实边记录，多重边分别保留。费用随着收缩而更新，权重保持不变。

从 $i=0$ 开始。若仍有边，在本轮设
$$
 \tau_i=\frac{M^5}{NU^i},\qquad n_i(e)=\left\lfloor\frac{\widetilde a_e}{\tau_i}\right\rfloor.
$$
为每条当前边放 $n_i(e)$ 个单位副本，方向与当前费用不变。对每个当前顶点 $v$ 再接 $UP_v$ 个互不相同的私人叶，每条新边费用为零。此单位图为 $J_i$。

在 $J_i$ 调用 (4)–(5)，得到分块和局部价 $p^i$。抛弃私人叶，仅收缩每块中的真实顶点。所有成为内部边的真实记录从下一层移除，跨块真实边的新费用为原来当前费用减去 $(Bp^i)_e$。**零个副本的真实边也执行这一规则**。将每个合并点的占用量设为子点占用量之和。回代时把商点价格加给该块的所有真实子点。只含叶的块无须回代。

### 每轮规模与终止

记 $p_i=\sum_e n_i(e)$。首轮 $p_0\le N$。若 $p_i\le2UN$，则 $|J_i|\le4UN$，由 (4)
$$
 c_i=\sum_{e\text{ 跨块}}n_i(e)
 \le |(J_i)_\times|
 \le\frac{32b_0UN}{R_{\rm cut}}\le N.
$$
仍有至多 $N$ 条跨块真实边，且 $n_{i+1}(e)<U(n_i(e)+1)$，故 $p_{i+1}\le2UN$。该递推包含此前副本数为零的真实边。每轮顶点数至多 $N+2UN\le 3UN$，包括私人叶。若到 $14D$ 轮后还有跨块边，就有
$$
 n_{14D}(e)\ge
 \left\lfloor N U^{14D}M^{-10}\right\rfloor>2UN,
$$
与前述界矛盾。这里使用 $U^D>M$ 以及 $M^4>2U+1$。第一轮开始后若某层完全没有普通副本，私人叶仍然可以照常参与分划，终止论证不变。原始孤立点可以预先拿走，最后赋零。

所有单位图输入边数均 $\le4UN\le M^5$，原定价例程所需的输入规模限制保留。私人叶加边法也排除了把“单位分划对任意外给质量均可定价”另列为假设的需要。若仅使用较弱的 $|J_\times|\le m'/U$ 契约，可把分划宽度单独改为 $4U$，副本层的基数和私人叶数量仍用 $U$，同时按 $4U$ 重新核算局部例程参数。

### 实际权重的一步误差

令 $D(v)$、$D_\times(v)$ 为当层真实边的总加权度、跨块加权度，均用 $\widetilde a$ 计算。对每条边 $\widetilde a_e<\tau_i(n_i(e)+1)$。忽略私人叶对跨块度的贡献也有
$$
 \begin{split}
 D(v)&\le \tau_i \deg_{J_i}(v),\\
 U D_\times(v)&\le \tau_i\big[U\deg_{(J_i)_\times}(v)+UP_v\big]
 \le \tau_i\big[U\deg_{(J_i)_\times}(v)+\deg_{J_i}(v)\big].
 \end{split}
 \tag{7}
$$
第一式靠 $UP_v\ge P_v$，第二式靠 (6)。这两个不等式分别使用，不需要把两项合起来从同一份补偿中扣两次。

给定真实点比较价 $x$，赋每个私人叶与宿主相同的比较价。因此所有叶边的比较误差为零，包括跨块叶边。取 (5) 的偏移，记 $q_v=\rho_s(p^i_v+z_{r(v)}-x_v)$。将 (5) 乘以 $\tau_i$，再用 $\tau_i n_i(e)\le\widetilde a_e$，得到
$$
 \sum_v D(v)q_v\le P E_{\rm in},\qquad
 \sum_v D_\times(v)q_v\le(P/U) E_{\rm in}.
 \tag{8}
$$
$E_{\rm in}$ 和 $E_\times$ 分别为比较价在本层真实内部边与跨块边上的加权截断误差。内部边两端偏移相消，由 $\rho_s$ 的次可加性，回代后这组边实际误差至多 $(1+P)E_{\rm in}$。跨块边在下一层采用比较价 $z$，误差至多 $E_\times+(P/U)E_{\rm in}$。若余下 $j$ 轮的损失为 $A_j$，总误差因此至多
$$
 [1+P+(P/U)A_j]E_{\rm in}+A_j E_\times.
$$
对照总误差 $E_{\rm in}+E_\times$ 即得 (1)。所有 $z$ 只在证明中使用。返回价不依赖于 $s$。去掉公共比例 $M^3$ 后，任意自环的原有误差按因子一恢复，命题 A 得证。

### 工作量

每层用线性扫描或平衡字典初始化商图、建副本、回代。$n_i(e)$ 可用至多 $2UN$ 的整数范围和交叉乘法作二分。因 $D\le L$ 且 $U\le M$ 时 $U^{14D}$ 的位长为 $O(L^2)$，所有这里的额外控制工作均为多对数开销。若 $D>L$，取 $O(DL)$ 位即可。单位例程中的费用操作沿用路径加减、排序、取实际中位记录及整数容量的残量搜索，不需要在输入实数上乘除。命题 A 的总费用为 (2)。

## 4. 接入保护价格

先以 $a_e=1$ 调命题 A。把返回价记作 $\bar p$，去掉按绝对剩余费用排列最前 $A(k+1)$ 条边组成 $F_1$，不足则全取。令 $\Theta$ 是余下最大绝对剩余费用，空集取零。对于每个比较删除集 $S$ 和价格 $x$，记 $D_*=\sum_{e\notin S}w_e|c_e-(Bx)_e|$。当 $\Theta>0$ 时，有
$$
 (A(k+1)+1)\Theta
 \le E_\Theta(\bar p)\le A(k\Theta+M^5 D_*).
$$
因此 $\Theta\le M^5D_*$，当 $\Theta=0$ 也成立。基线候选 $(\bar p,F_1)$ 剩余费用至多 $M^5\Theta$。若 $\Theta=0$ 可立即返回。

在 $G\setminus F_1$ 上记 $d=c-B\bar p$。尝试 $T=2^i\Theta/M^7$，$0\le i\le12L$。若 $D_*\ge M^5\Theta$，基线已足够。否则由 $k\le M^2$ 及 $\Theta\le M^5D_*$，列表中有 $D_*\le kT\le 2D_*$。算法无须知道是哪一个试值。

对给定 $T$，记 $r_e(p)=d_e-(Bp)_e$。定义
$$
 \lambda_e=w_e/T,\quad \alpha_e(t)=\min(\lambda_e,1/t),\quad
 F(p)=\sum_e\min(1,\lambda_e|r_e(p)|),\quad
 F_t(p)=\sum_e\min(1,\alpha_e(t)|r_e(p)|),\quad
 U_t(p)=\sum_e\alpha_e(t)\rho_t(r_e(p)).
$$
从 $t=M^5T$ 开始逐次减半至 $t=T/M^3$。给命题 A 的权重取
$$
 a_e=t\alpha_e(t)=\min(1,w_e\,t/T)\in[M^{-8},1].
$$
$t/T$ 是已知二次幂。故每层直接得到一个 $f$ 满足
$$
 U_t(f)\le A U_t(y)\le A F(y)
 \quad\text{对每一个 }y.
 \tag{9}
$$
对比前驱 [construction.tex](https://github.com/tomabou/bi_matching_strong/blob/main/paper/construction.tex) 的单位复制做法，此处同时消去了 $N^2/k$ 的输入放大及 $Ak$ 的附加误差。

初始有 $F_t=U_t$，末尾有 $F_t=F$。第一层采用 $p=f$，以后各层将 $f$ 平移至最小坐标为零，并把连续排序后大于 $\Theta$ 的间隔缩至 $\Theta$。受影响的价格差保持符号且绝对值仍不小于 $\Theta$，因此对 $|d_e|\le\Theta$ 的费用不会增大误差。这一压缩也可在第一层做。随后按前驱的公共平移步骤，选择 $\xi\in[0,2t)$ 并设
$$
 p^+_v=f_v+2t\left\lfloor(p_v-f_v+\xi)/(2t)\right\rfloor.
$$
为完整起见，记某边前次与本次的残差为 $r=r_e(p)$、$z=r_e(f)$，令 $Y=(B(p^+-f))_e$。沿 $\xi$ 取均匀平均，$Y$ 是包围 $z-r$ 的相邻两个 $2t$ 倍数之一。因此 $\mathbb E|Y|=|z-r|$，$|Y-(z-r)|<2t$，且非零 $Y$ 的绝对值至少 $2t$。令 $a=\alpha_e(t)$、$b=\alpha_e(2t)$，则 $a=b$ 或 $2tb=1$。若 $b|r|\ge1$，旧项直接支配新项。否则当 $|z|<t$，有 $\min(1,a|z-Y|)\le a|z|+b|Y|$，其均值不超过 $b|r|+2a|z|$。当 $|z|\ge t$，若 $a=b$ 则用 $|z-Y|\le|r|+2t$，其余情形用 $1\le 2ta$。故存在共同的 $\xi$ 使
$$
 F_t(p^+)\le F_{2t}(p)+2U_t(f).
$$
每顶点只有一个跳变点，排序后扫过相同跳变点一组，每条边最多重算两次，所以该步确定性可实现。结合 (9) 得 $F(p)\le(1+16L)A F(y)$。

取 $y=x-\bar p$ 及上面括住 $D_*/k$ 的试值，$F(y)\le k+D_*/T\le2k$。故 $F(p)\le a_* k$，甚至其中的常数 $3$ 可改为 $2$。令新增例外边为所有 $w_e|r_e(p)|\ge T$ 的记录。它们至多 $a_*k$ 条，其余边的总实际误差至多 $a_*kT\le2a_*D_*$。最终在基线及所有满足例外数限制的候选中选实际剩余费用最小者。一个固定输出便覆盖所有 $S,x$，得证 (3)。若想保留原文所有后续常数，令 $a_*=3(1+16L)A$ 即可。

### 可选的更少试值

对于每个 $T$，将 $F(p)\le 2(1+16L)Ak$ 记为通过。凡 $D_*\le kT$ 必通过。若 $i=0$ 通过可返回该候选和基线中较优者。若 $i=12L$ 未通过则 $D_*>kM^5\Theta$，基线足够。其余情形二分保持左端未通过、右端通过，至两端相邻。左端失败意味着对所有比较解有 $D_*>kT_{\rm left}$，从而 $kT_{\rm right}<2D_*$。无需通过谓词本身单调。试值数降至 $O(\log(L+2))$，每个试值保留 $8L+1$ 个截断尺度。

### 实数加减比较

所有 $T$ 和 $t$ 都是 $\Theta$ 的已知二进倍数。计算 $F_t$ 时可统一比较 $tF_t=\sum_e\min(t,a_e|r_e|)$；对最终 $F$ 可比较 $TF=\sum_e\min(T,w_e|r_e|)$。若两个带实成本的量需比大小，先对齐符号记录的二进分母，再用整数倍反复加倍相加。不会读取输入费用的数位。跳点涉及的整数商范围是 $M^{O(1)}$，因为每个压缩价不超过 $N\Theta$，每次公共平移改变旧坐标不足 $2t$，所有试值和网格间距相差至多 $M^{O(1)}$。在有界整数范围对倍数作二分比较即可。控制权及其累积乘积的位长按调用处的二进网格计。

## 5. 对动态重建次数的影响

使用 Matoya [新稿 §4.2–4.3](https://hexagonmath.org/pdf/2612.06996v1#page=11) 的 $r+1$ 层例程，设 $\ell=U^{Jr}$，$N\in\mathcal B_{J(r+1)+1}$。原有保护价格启动项的次数为 $Jr+2J+10$，本节用于替换它的上界为 $Jr+J+10$。除以 $\ell$ 后，单次重建的相应次数由 $2J+10$ 降至 $J+10$。这个系数改善不自动给出多对数时间，子调用、精度和分区本身仍要另算。

沿新稿记号，若其它费用原样保留，表中两行可替为
$$
 S_r\in\mathcal B_{Jr+12+2r},\qquad
 E_{1,r}\in\mathcal B_{J+12+2r}.
 \tag{10}
$$
底层初始化和编辑分别为常数及一次，满足 (10)。在 $r+1$ 层，$G_*$ 次数至多 $r+1$，$E_*$ 次数至多 $J+12+2r$。初始例外支付 $(E_*+100)I$ 次数至多 $J(r+1)+13+2r$，树部分至多 $J(r+1)+5+r$，子启动和新保护价格也均落入 $J(r+1)+12+2(r+1)$。除以 $\ell$ 正好得到上一级编辑界。这里次数只比较固定参数下的 $U$ 次方。若让深度随规模变化，必须对 $P,C_{\rm unit}$ 和式 (1) 的常数重新统一计数。

这份证明复用了已公开局部契约。加私人叶后的算法及新次数没有在原 Lean 工程中重新形式化。
