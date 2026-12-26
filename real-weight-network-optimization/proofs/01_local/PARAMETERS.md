# 博弈、维修、收缩的显式参数表

本文把 [Matoya §4.2 及引理 7](https://hexagonmath.org/pdf/2612.06996v1#page=11) 中固定参数多项式拆开估计。**游戏控制的是顶层证书的质量，维修控制的是质量在删边后的保持，静态和动态收缩分别累计一次损失。** 这三种深度无需绑定。下文的工时大 $O$ 常数均为绝对常数，针对逻辑操作。原始实费用只需加、减、比较。乘除只涉及整数或预先界定的控制数，具体见 [受保护价格](PROTECTED.md)。

## 1　统一记号及替换顺序

$$
\begin{gathered}
M=2^L,\quad L\ge16,\quad 1\le 5D\le L,\quad b=8L,\quad B=2^{64}(L+1),\\
U=2^{5+\lfloor L/D\rfloor},\quad 32\le U\le W\le2^b,\quad
2^b\le W^{g+2},\quad 0\le g\le b,\quad a=g+1,\\
T=21b+1,\quad \rho=2^{14}(b+1)^3U,\quad n_b\ge128L,\quad v=n_b+1 .
\end{gathered}
$$

$W$ 为二的幂。$n_b$ 为本动态阶段的键长，不是顶点数。$\rho$ 是分割稀疏阈值的倒数。$U$ 控制外部度填充、静态和动态收缩；$W$ 控制游戏一次分组和原小商图的规模。本文给出两套选择。

|量|复用原始部件构造|整数余量维修与增强游戏|
|---|---|---|
|游戏深度|$g$|$g$|
|维修层数及相邻尺度比|$g+1,\ W$，此列另要求 $W^g\ge 2^b$|$b+1,\ 2$|
|部件逆扩张 $Q$|$U B^{19a^2}$|$U B^{12a+8}$|
|单层拟合损失 $P_{\rm part}$|$U B^{72a^2}$|$U B^{24a+10}$|
|静态 $5D$ 层后的 $A_*$|$U B^{5D(72a^2+2)}$|$U B^{5D(24a+12)}$|
|树 $14D$ 层后的 $\chi$|$U B^{14D(19a^2+2)}$|$U B^{14D(12a+10)}$|
|保护费系数 $f_0$，总费 $f_0N^2/\ell$|$O(v^2W^8 B^{128a^2})$|$O(v^2W^8 B^{115a^2})$|
|树部件和层内预付总费|$O(v^2W^4B^{128a^2}N)$|$O(v^2W^2 U^2 B^{64a^2}N)$|

表中损失均列上界，原式和估计见下。若 $W=U,\ g=8D$，第一列即原参数专门化。若 $D=H^2,\ W=2^{5+\lfloor L/H\rfloor},\ g=8H$，则两列都成立。第一列的损失随 $Dg^2$ 增长，第二列只随 $Dg$ 增长。这里的 $B$ 与 [动态周期分析](../02_epochs/EPOCHS.md) 第 2 节统摄多项参数的同名字母各自局部使用。

## 2　原始参数的逐项估计

以下推导使用 [Sizing/Parameters](https://github.com/tomabou/weighted_bipartite_matching_near_linear/blob/main/WeightedMatching/Sizing/Parameters.lean)、[Growth/Game](https://github.com/tomabou/weighted_bipartite_matching_near_linear/blob/main/WeightedMatching/Growth/Game.lean)、[Growth/Repair](https://github.com/tomabou/weighted_bipartite_matching_near_linear/blob/main/WeightedMatching/Growth/Repair.lean)、[Growth/Prices](https://github.com/tomabou/weighted_bipartite_matching_near_linear/blob/main/WeightedMatching/Growth/Prices.lean) 和 [Growth/Tower](https://github.com/tomabou/weighted_bipartite_matching_near_linear/blob/main/WeightedMatching/Growth/Tower.lean) 展开的正项算式。将原来都取同一值的参数拆分时，游戏需要 $2^b\le W^{g+2}$，维修底数 $W$ 需要 $2^b\le W^d$；外部端点增重 $\theta=U$ 独立满足 $\rho\ge256b(b+1)\theta$。参见 [Repair/Level 中 Rules](https://github.com/tomabou/weighted_bipartite_matching_near_linear/blob/main/WeightedMatching/Repair/Level.lean)、[Shard/Room 中 Rules](https://github.com/tomabou/weighted_bipartite_matching_near_linear/blob/main/WeightedMatching/Shard/Room.lean) 和 [Layer/Account 中 Budget](https://github.com/tomabou/weighted_bipartite_matching_near_linear/blob/main/WeightedMatching/Layer/Account.lean)。

### 2.1　质量上界

原游戏令
$$
r=3200Tb,\quad c=(3200r+1)b,\quad J_0=16Tc,\quad R=J_0^{g+1}.
$$

由 $r+1\le B^2,\ c+1\le B^3,\ J_0\le B^4$，得 $R\le B^{4a}$。原维修取 $d=g$，且
$$
\mu=16\cdot2^dR,\qquad u_0=2T,\quad u_{j+1}=\mu u_j+1,\qquad A_{\rm req}=\mu u_d+2.
$$

因 $\mu\le B^{5a}$，$u_d\le(2T+1)(\mu+1)^d$，所以

$$
A_{\rm req}\le B^{2+a(5a+1)},\qquad
Q_{\rm old}=4\cdot2^d R(T+d)\,(2\rho A_{\rm req})
\le U B^{8+6a+5a^2}\le U B^{19a^2}.
$$

原辅助游戏的递归拟合参数为

$$
s=4R+1,\quad h=32sTb,\quad F=(32s h+1)b,\qquad
L_0=32R,
$$

$$
Y_i=L_i T F,\qquad L_{i+1}=Y_i+32R(1+T Y_i).
$$

这里 $s\le B^{4a+1}$，$h\le B^{4a+3}$，$F\le B^{8a+6}$，从而 $L_{i+1}\le B^{12a+10}L_i$。经过 $g+2=a+1$ 次，得到

$$
L_{g+2}\le B^{12a^2+26a+11}\le B^{49a^2},\qquad
P_{\rm part}=4T(Q_{\rm old}+1)L_{g+2}\le U B^{72a^2}.
$$

若游戏与维修深度进一步分离，上一段仍仅有 $g+2$ 次；令 $e=d+1$，则原 $\mu\le B^{4a+e}$，$Q_{\rm old}\le U B^{8+4a+e+e(4a+e+1)}$。这展示将旧维修底数降至二同时让 $d=b$ 的代价。[整数余量维修](REPAIR.md) 避免了这一项。

### 2.2　工时上界

原游戏一次提问的每点费 $F_i$ 从 $F_{-1}=0$ 递推。取 $R_i=J_0^{i+1}$，令
$$
O_0=141000v(r+1)(T+1)(W^2+1)(c+1)\le v W^2 B^7.
$$

由原程序的提问代价式直接有

$$
\begin{aligned}
F_i&=(1000 R_i T+1)
     [100(T+1)(O_0+F_{i-1}+10000v)+100000v]\\
&\le B^{4(i+1)+4}(F_{i-1}+v W^2 B^8),\\
F_g&\le vW^2 B^{2a^2+6a+9}\le vW^2 B^{17a^2}.
\end{aligned}
$$

关键是 $W^2$ 只在加项内，不能与 $F_{i-1}$ 相乘。以下各行对原式做单调上界，短常数、$g+2$、$T$、$b$ 等直接以 $B$ 的幂控制。

|原模块中的量|使用的主乘积和加项|上界|
|---|---|---|
|Game 及 Pricing 的 event、play|$T[(v(h+1)(T+2)(W+1)(F+1))+(F_g+v)(W+2)]$ 再加线性项|$O(vW^3B^{40a^2})$|
|walk、join|$vTh$ 和 $v^2(W^2+1)^4$ 加低阶项|$O(v^2W^8B^{12a^2})$|
|low|上述项和上一次费用相加，共 $g+2$ 层|$O(v^2W^8B^{42a^2})$|
|Repair 的 topFee、rate|$T[v(8\rho b+1)+F_g+v]$ 和 $v(8\rho b+1)(W+1)$|$O(vW^2 B^{21a^2})$|
|bank、extra|费率再乘 $128\mu$，加 $O((d+1)^2)$，再乘 $2^{d+1}$|$O(vW^2 B^{30a^2})$|
|Panel 的 changeFee、price|前项乘 $1+(T+d)2\rho A_{\rm req}$，另加费率乘 $O(\mu(T+1)(A_{\rm req}+2))$ 和字典费用|$O(vW^3 B^{60a^2})$|
|Shard 的 factor、cost|前项与 $U$ 倍 extra 相加，再乘 $O(b+1)$|$O(vW^3 B^{64a^2})$|
|Ruler 的 unitCost|上两项加字典费用，再乘 $O((b+1)U)$|$O(vW^3 U B^{68a^2})$|

表中的 $F$ 为 2.1 节的拥塞参数，与提问费用 $F_g$ 有别。部件定价另有大图向有界度图的转移工作，其费由 $O(T[v(Q_{\rm old}+1)b+F_g+v])$ 控制。单层静态费取分割费与上述转移及 low 费之和，再乘 $O(5D)$，最后 [Sizing/Robust](https://github.com/tomabou/weighted_bipartite_matching_near_linear/blob/main/WeightedMatching/Sizing/Robust.lean) 的系数为
$$
1710000(L+1)^2(n_b+\mathrm{time}+1)+200000(D+1)^2+66L+100 .
$$

树单位费再乘 $14D$，加 $O((14D+1)(U+1)+n_b+D+L)$。这些给出第 1 节的工时表。合并或更换参数时可重算上界，无需执行原始封装对相同底数的特化。

## 3　改进例程的逐项估计

用 [增强切割游戏](../GAME_PRICE.md) 的 $k_0=q_g=B^{12a}$。即便同时对 $k_0$ 施加上节的 $2^b$ 截断，价格误差仍用原始 $q_g$。该游戏每点费用由建图和取价分成
$$
C_{\rm game}=O(W^2 B^{21a^2}),\qquad
C_{\rm price}=O(W^8 B^{100a^2}).
$$

前式来自该文 G6 的 $C_i\le B^{12i+20}(W^2+C_{i-1})$，累乘指数和 $6a^2+14a$，累加至多再付一个 $B$。取价在交付部件扩张证书时无需运行。若两种工时只能统一用后式，表中树的 $W^2$ 可以改为 $W^8$，对应的游戏有关工时指数一律加 $100a^2$，最终的渐近结论也成立。

按 [定理 1](REPAIR.md) 和 [树的重建](TREE.md) 计算。字典参数 $\lambda=O(v)$ 可用前述截断确保。

|量|公式|上界|
|---|---|---|
|冗余份数 $P$|$(d+1)k_0$，$d=b$|$B^{12a+1}$|
|度上界 $\beta$|$2TP+d$|$B^{12a+3}$|
|路由半径 $R_{\rm route}$|$4\rho b$|$U B^4$|
|逆扩张 $Q$|$4\rho TP+2\rho\beta d$|$U B^{12a+8}$|
|每尺度维修费 $c_{\rm fix}$|$O(C_{\rm game}+\lambda[TP(2R_{\rm route}+1)+(d+1)^2])$|$O(vW^2 B^{30a^2})$|
|单位编辑费 $c_{\rm unit}$|$O(c_{\rm fix}(d+1)(Q+1))$|$O(v W^2 U B^{55a^2})$|
|部件价格损失|$4q_gT(Q+1)$|$U B^{24a+10}$|
|一个周期的树部件费|$O(14D(b+1)^2 U N c_{\rm unit})$|$O(v^2 W^2 U^2 B^{64a^2} N)$|
|单位图单层分割与价格的每项费|式 (5) 中各项之和|$O(v^2W^8 B^{105a^2})$|

静态 $5D$ 次与保护的两重 $O(L)$ 扫描相乘，另有排序和整数倍比较，得第 1 节中 $f_0$ 的上界。若采用 [加权价格改进](../05_alternative/WEIGHTED_PRICE.md)，每次最多 $O(UN)$ 条单位记录、至多 $14D$ 层，因而替换后的保护费为 $O(v^2W^8U B^{115a^2}N)$。该版可免去 $N/\ell$ 副本系数。

## 4　收缩和全局门槛

若 $P_{\rm part}\le U B^p$，且 $Q\le U B^q$，使用下列整数递推即可

$$
A_0=1,\qquad A_{j+1}=1+P_{\rm part}+(2+\lfloor P_{\rm part}/U\rfloor)A_j,
$$

$$
\chi_0=0,\qquad \chi_{j+1}=Q+1+(2+\lfloor(Q+1)/U\rfloor)\chi_j .
$$

直接归纳有 $A_j\le U B^{j(p+2)}$ 和 $\chi_j\le U B^{j(q+2)}$。只须在比较的指数处使用 $1+P_{\rm part}\le2U B^p$，$2+\lfloor P_{\rm part}/U\rfloor\le3B^p$，树同理。此处 $\chi$ 取了比 [TREE.md](TREE.md) 多一的保守参数。改进例程含加权静态 $14D$ 层的所有版本中，统一可以用

$$
P_*=U B^{512Da}
$$

同时上界 $\chi$、保护价格损失 $6(1+16L)A_*$、例外数比值 $(2+3(1+16L))A_*$。原始例程采用静态 $5D$ 层时相应取 $P_*=U B^{402Da^2}$。

设动态层数 $H$，树高 $h=14D+1$，末个内部层的周期长为一。最底边数上界为 $(2h+1)(P_*+1)$。每上一层，原文通用损失递推将上一层的值 $z$ 换成至多

$$
4P_*+[1+2P_*(1+P_*)]z\le(1+10P_*^2)z,\quad z\ge1 .
$$

因此可用下式数值，或对实际递推的上界作向上二幂取整

$$
K=2^{\left\lceil\log_2\{(1+10P_*^2)^H(2h+1)(P_*+1)\}\right\rceil}.
$$

只用整数位长即可实现。原文 [Engine/Model 中 Ready](https://github.com/tomabou/weighted_bipartite_matching_near_linear/blob/main/WeightedMatching/Engine/Model.lean) 将 $K$ 视为独立的正整数上界，要求可用阶段共同损失不超过它。[Gate/Tests 中 verified](https://github.com/tomabou/weighted_bipartite_matching_near_linear/blob/main/WeightedMatching/Gate/Tests.lean) 校验层规模和容量，与 $K$ 的特定幂形式无关。外部另检 $1\le K\le M$、$L\ge16$、$5D\le L$、$5(4h+1)^H\le M$、各内部阶段 $N\le M^2$。改后的程序直接重算参数和这些不等式，不沿用旧程序固定 $K$ 的语法。

以改进版本取 $g=8H,\ D=H^2$，则
$$
\log_2 K=O(L/H+H^4\log(L+2)),\qquad
\log_2 C_{\rm price}=O(L/H+H^2\log(L+2)).
$$

这里 $\log_2 C_{\rm price}$ 指可以支付该费用的统一正数上界。取 $H$ 为满足 $H^5\lceil\log_2(L+2)\rceil\le L$ 的最大整数，两式均为 $O(L/H)$。原始例程改用六次方的条件即可。还需按 [动态层分析](../02_epochs/EPOCHS.md) 的方式核算编辑、初始例外和森林，不能把本地工时在动态层间逐项相乘。
