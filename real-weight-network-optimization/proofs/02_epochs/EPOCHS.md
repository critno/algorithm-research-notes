# 双宽度重建与统一时间界

本文独立核算 Matoya 动态层的时间及近似因子。第 4 节给出两套局部输入，第一套复用已有的路由、分割、修补和定价过程，第二套使用改进的修补与定价证明。两套共享相同的动态层调度。这里没有给出多对数时间算法，也没有对改动后的程序进行 Lean 验证。

## 1. 结论和量词

设 $M=2^L$，$L\ge16$。对需要调用过滤器的可行简单实例，取 $s+2q\le M\le 65536(s+2q+1)$，其中 $q$ 为每侧顶点数，$s$ 为边数。令 $a\in\{1,2\}$，定义

$$
\lambda=\lceil\log_2(L+2)\rceil,\qquad
H=\max\{z\in{\mathbb N}:z^{a+4}\lambda\le L\},\quad
D=H^2,
$$

$$
U=2^{5+\lfloor L/D\rfloor},\qquad
W=2^{5+\lfloor L/H\rfloor}.
$$

**重建定理。** 存在统一的确定性层调度和数值预检，使得充分大 $L$ 总能通过。设局部单位图上每个扩张部件的价格损失以及加权树每层的逆扩张都不超过 $U\,2^{O(H^a\lambda)}$，其余成本满足第 4 节的界。在通过预检的实例上，Matoya 的单次过滤器具有

$$
K=2^{O(L/H)},\qquad
T_{\rm filter}\le M\,2^{O(L/H)}
      =M\,2^{O(L^{(a+3)/(a+4)}\lambda^{1/(a+4)})}.
$$

这里 $K$ 是价格与方向查询的共同损失。所有 $O$ 常数为绝对常数。上一式按 Matoya 操作模型计时，若价格、报告和主迭代的每次原子操作改为 $\operatorname{poly}(L,H)$ 次加减比较和整数操作，且查询、报告、边修改次数各增加至多 $K^{O(1)}\operatorname{poly}(L,H)$ 倍，结论保持。第 7 节说明本调度在加减比较模型中的实现。数值预检失败时可采用确定性的基本增广路算法，因失败只涉及有界的 $L$，统一渐近界保持。

配合 [Matoya 定理 2、第 5 节](https://hexagonmath.org/pdf/2612.06996v1) 的二元隔离、可行性处理和两个匹配目标间的规约，额外调用次数为 $\operatorname{poly}(L)$。令 $x=\log_2(m+2), y=\log_2\log_2(m+4)$，则原始边表上的时间如下。

|采用的局部输入|$a$|统一总时间|
|---|---|---|
|原有例程，仅分离参数|2|$(m+1)\,2^{O(x^{5/6}y^{1/6})}$|
|使用第 4.2 节的改进修补与局部拟合|1|$(m+1)\,2^{O(x^{4/5}y^{1/5})}$|

两种推导都不依赖将原文固定 $\varepsilon$ 的常数当作输入无关常数。

## 2. 数值接口

下表以最外层 $L$ 设置。$i$ 表示剩余的动态层数，根为 $H$，底为 $0$。把同一程序中原来同取一个数的三个变量分别传参。

|对象|取值|用途|
|---|---|---|
|游戏深度 $g$ 与分组宽度|$8H,W$|覆盖 $2^{8L}$ 个单位|
|原修补深度 $d$ 及底数|$8H,W$|修补阈值|
|改进的修补深度 $d$ 及底数|$8L,2$|修补阈值|
|原有界度辅助图内的小组递归深度|$g+2$|每个小商图至多 $W^2$ 个合并后的弧|
|分割的外部度填充 $\theta$|$U$|静态收缩和递减树|
|稀疏割门槛 $R_{\rm cut}$|$16384(8L+1)^3 U$|只取决于填充与对数规模|
|单位图收缩次数 $j$|$5D$|覆盖 $M^5$ 条单位记录|
|加权收缩次数及树高 $h$|$14D,\ 14D+1$|最后一层无活跃边，再加公共根|
|周期长 $\ell_i$|$W^{i-1}$，$i\ge1$|仅消耗插入、删除，点增益不消耗|
|边限 $m_i$|$m_H=M$，$m_{i-1}=(2h+1)(I_i+\ell_i)$|初始例外和新增版本的路径|
|规模 $N_i$|$3m_i+\ell_i+1$|顶点、边、插入及预留|
|索引深度 $n_i$|$128L\,4^{H-i}$|复用原有键空间|
|报告连接长度及森林数|$w_b=4^{H+1}128L+3,\ F=(4h+1)^H$|原有显式森林实现|

大宽度 $W$ 的固定次幂可用于每层的本地构造，只要该项系数不继续乘下一层的边编辑费。每层都会乘到子问题上的因子需要限制为 $2^{O(L/H^2)}$。以下用

$$
P=2^{O(H+\lambda)},\qquad C_a=2^{O(H^a\lambda)},\qquad
B=2^{O(L/H^2)}
$$

表示三类上界。每个出现处允许改变绝对常数。第 5 节的递推使用同一个数值 $B\ge 2^{16}$，可取满足列明不等式的最小二次幂。注意 $H^{a+2}\lambda\le L/H^2$，$W^H\in(M,2^{5H}M]$，$U^D\in(M,2^{5D}M]$。

## 3. 独立宽度合法

[Sizing/Parameters.lean](https://github.com/tomabou/weighted_bipartite_matching_near_linear/blob/main/WeightedMatching/Sizing/Parameters.lean) 的具体实例让游戏宽度、修补尺度底数与分割填充相等。以下检查原有例程的调用前提。

1. 记 $b=8L,\ T=21b+1$，并用原始游戏参数
   $r=3200Tb,\ c=(3200r+1)b,\ J_0=16Tc,\ R=J_0^{g+1}$。
   游戏采用索引 $n_i$、对数上界 $b$、组位数 $\log_2 W$ 及费率 $R$。有 $32\le W\le 2^b$，$2^b<W^g\le W^{g+2}$，$(T+d)2^b\le2^{n_i}$。
2. [Repair/Level.lean 的 Rules](https://github.com/tomabou/weighted_bipartite_matching_near_linear/blob/main/WeightedMatching/Repair/Level.lean) 要求 $2^b\le\mathrm{base}^d$。取 $\mathrm{base}=W$。置

   $$
   \mu=16\cdot2^dR,\quad v_0=2T,\quad v_{j+1}=\mu v_j+1,\quad
   D_{\rm req}=\mu v_d+2,
   $$

   $$
   R_{\rm cut}=16384(b+1)^3 U,\quad
   {\rm radius}=4R_{\rm cut}\,b,\qquad
   {\rm cap}=2R_{\rm cut}D_{\rm req}.
   $$

   规则的乘数为 $\mu$。复制数、搜索深度、容量、正性及存储空间的要求均成立。此处没有 $R_{\rm cut}\ge W$ 的要求。
3. 分割例程以参数 $(p,g,d,\theta)$ 接收该规则，见 [Block/State.lean](https://github.com/tomabou/weighted_bipartite_matching_near_linear/blob/main/WeightedMatching/Block/State.lean)。填充 $\theta=U$，有 $4b\theta\le R_{\rm cut}$。静态价格配置改为 $(U,p,Q+1)$，其中 $Q=4\cdot2^dR(T+d){\rm cap}$。按 [Pricing/Proof.lean](https://github.com/tomabou/weighted_bipartite_matching_near_linear/blob/main/WeightedMatching/Pricing/Proof.lean) 的 Setup.decrease，取收缩速率 $U$ 满足 $8bU\le R_{\rm cut}$，并有 $U^{5D}>M^5$。辅助图游戏和小组递归继续使用 $W$。
4. 递减树按 [Ruler/Models.lean](https://github.com/tomabou/weighted_bipartite_matching_near_linear/blob/main/WeightedMatching/Ruler/Models.lean) 的公式定义 $\tau_j=M^5/(N_i U^j)$，仅将传入的分割配置换成上面的四元组。预算要求 $256b(b+1)\theta\le R_{\rm cut}$ 与 $2\cdot100(b+1)\theta N_i<2^b$。预检 $N_i\le M^2,\,5D\le L$ 即可满足。原始键位证明沿用 $U^D\le M^2$，给出 $N_i U^{14D}<2^{n_i/2}$。由于 $U^{14D}>M^{14}>(2U+1)M^{10}$，最后一层不可能保留容量至少 $M^{-5}$ 的活跃边。

基线的静态价格、递减树和保存切割的正确性由原有局部引理提供。改进例程需要保留第 3、4 项的分割接口。

## 4. 局部损失与成本

### 4.1 原有例程

核算来源为 [Growth/Game.lean](https://github.com/tomabou/weighted_bipartite_matching_near_linear/blob/main/WeightedMatching/Growth/Game.lean)、[Growth/Repair.lean](https://github.com/tomabou/weighted_bipartite_matching_near_linear/blob/main/WeightedMatching/Growth/Repair.lean)、[Growth/Prices.lean](https://github.com/tomabou/weighted_bipartite_matching_near_linear/blob/main/WeightedMatching/Growth/Prices.lean) 和 [Growth/Tower.lean](https://github.com/tomabou/weighted_bipartite_matching_near_linear/blob/main/WeightedMatching/Growth/Tower.lean) 中的原始算式。

|量|统一界|理由|
|---|---|---|
|$R,\mu$|$2^{O(H\lambda)}$|$J_0$ 为 $L$ 的固定次多项式|
|$v_d,D_{\rm req}$|$C_2$|迭代 $d=8H$ 次，$v_d\le(2T+1)(\mu+1)^d$|
|$\mathrm{cap},Q$|$UC_2$|代入第 3 节|
|游戏单位计算费|$W^2 C_2$|每次 findPrice 至多用 $2^{O(H\lambda)}$ 乘上子费与 $W^2$ 之和，迭代 $g+1$ 次|
|小组递归损失|$C_2$|初始 $32R$，每层乘以 $2^{O(H\lambda)}$ 并加同阶项，迭代 $g+2$ 次|
|小组递归单位费|$W^8 C_2$|子费系数为一，每层 play、walk、join 的费用分别至多 $W^3 C_2,C_2,W^8 C_2$|
|修补、分割单位费|$W^3 C_2$|topFee 和 rate 至多 $W^2 C_2$，bank、extra 仍为 $W^2 C_2$，changeFee 和 addCost 再乘至多 $WC_2$|
|扩张部件的价格损失 $P_0$|$UC_2$|小组损失乘 $4T(Q+1)$|

小组损失的递推可直接写成 $L_0=32R$，$Y_j=L_j T\,{\rm crowd}$，$L_{j+1}=Y_j+32R(1+T Y_j)$，其中 $\mathrm{crowd}=2^{O(H\lambda)}$。因为 $\log_2 n_i=O(H+\lambda)$，依赖 $L,n_i$ 的固定次多项式也满足相同上界。

### 4.2 改进例程的接口

把 $a$ 从 2 换为 1，需要两项独立的损失改进。动态及静态分割均需逆扩张 $Q\le UC_1$，并保留稀疏割阈值、信用和局部修改量的保证。扩张部件上的同步截断价格需 $P_0\le UC_1$，且其比较价格与阈值未知。仅改善其中一项仍要按另一项选参。局部单位工时在两项中都可为 $W^{O(1)}2^{O(H^2\lambda)}$。把大固定次幂记为 $W^c$，基线可用 $c=8$，如有必要可增大。

[博弈拟合](../GAME_PRICE.md)、[整数余量维修](../01_local/REPAIR.md) 及[递减分割](../01_local/TREE.md) 给出改进版的具体例程。令 $B_0=2^{64}(L+1)$，则[逐项参数表](../01_local/PARAMETERS.md) 给出 $Q\le UB_0^{12(g+1)+8}$，$P_0\le UB_0^{24(g+1)+10}$，均满足所需界。后一表的 $B$ 即这里的 $B_0$。若用[加权保护价](../05_alternative/WEIGHTED_PRICE.md)，将静态收缩层数从 $5D$ 换为 $14D$，保护费直接按 $O(N_i W^8U C_2)$ 支付，仍满足下面的保守估计。

### 4.3 收缩与开账

原静态收缩损失从 $A_0'=1$ 开始，树损失从 $\chi_0=0$ 开始，有

$$
A_{j+1}'=1+P_0+(2+\lfloor P_0/U\rfloor)A_j',\qquad
\chi_{j+1}=Q+1+(2+\lfloor(Q+1)/U\rfloor)\chi_j.
$$

故 $A_\ast=A_{5D}'$ 与 $\chi=\chi_{14D}$ 均为 $U2^{O(H^{a+2}\lambda)}$。重要的是 $U$ 只乘一次。保护损失 $A_i=6(1+16L)A_\ast$ 和初始例外数的比值 $I_i/\ell_i=(2+3(1+16L))A_\ast$ 因而至多 $B$。

静态保护费为 $f_iN_i^2/\ell_i$ 向下取整，$f_i\le W^c C_2$，计入所有 $O(L^2)$ 次试探、排序和复制。树每层有 $O((b+1)UN_i)$ 单位分割工作，加初始余额后整树开账及局部表费 $Y_i\le W^c C_2 N_i$。这里取 $c$ 足够大以计入 $U$，基线 $W^4$ 已足够。下面解释为什么 $W^c$ 没有乘到每次增益更新的递推中。

### 4.4 递减树信用

每层记累计输入副本数为 $p$、累计跨分割副本数为 $z$、编辑工作为 $w$。这些计数包括随后删除的版本，见 [Layer/Account.lean](https://github.com/tomabou/weighted_bipartite_matching_near_linear/blob/main/WeightedMatching/Layer/Account.lean)。有

$$
w\le(b+1)(24UN_i+12p+16Uz),\qquad
R_{\rm cut} z\le2b\,w .
$$

当 $p\le2UN_i$ 时，代入可得 $z\le N_i$，$w+2Uz\le100(b+1)UN_i$。证明从首层 $p\le N_i$ 启动。下一层每条边的副本数严格小于本层副本数加一后乘以 $U$，其累计输入至多 $U(z+N_i)\le2UN_i$。此处的 $N_i$ 支付所有真实边及零副本边。普通边只会被删除，商图名称的分离单调发生，因此同一真实边在同一层最多首次暴露一次。若低层某端点名称变动，它的重命名和字典编辑由 $w$ 支付。

预存这些单位的工作费后，[Tower/Run.lean](https://github.com/tomabou/weighted_bipartite_matching_near_linear/blob/main/WeightedMatching/Tower/Run.lean) 的 delete_spec 和 [Tower/Tree.lean](https://github.com/tomabou/weighted_bipartite_matching_near_linear/blob/main/WeightedMatching/Tower/Tree.lean) 的 charge 给出剩余摊还删除费

$$
(14D+1)(14U+250)+500(n_i+1).
$$

式中的 $U$ 来自 $\theta$。每次沿树层递归，原程序在本层开销外只调用一次下一层。昂贵的修补与分割已由 initialCost 购入。即使每次真实删除使许多副本消失，它们也只消耗这份信用。

按 [Canopy/Family.lean](https://github.com/tomabou/weighted_bipartite_matching_near_linear/blob/main/WeightedMatching/Canopy/Family.lean)，不涉及删边的点增益更新本身还可用 $h\cdot{\rm Track.rate}(n_i)+(50h+600)(h+1)$ 支付，它不改变子图边。为兼容原文统一的较松上界，以下仍用 $X_i\le UP$ 同时支付局部的点修改与删边。

## 5. 边通知与重建的显式递推

在一个周期内，一个新标记沿每个高度至多移动 $n_i$ 次，原因是每次移动进入较小分支。两次激活、换名或标记变化之间，保存的正容量每次刷新至少减半，故至多 $10L+2$ 次。采用原文的

$$
B_i^\#=h(2(10L+2)+1)(n_i+1)
$$

支付每个标记的子边通知。每条例外边有两个端点，更新至多含删除与插入，再加该例外边本身，子编辑费的系数为 $4B_i^\#+1$。启用前已有的例外边在开账时逐条支付。一个周期最多消耗 $\ell_i$ 次边编辑，点增益更新不触发周期结束。

以下直接使用 [Epoch/Plan.lean](https://github.com/tomabou/weighted_bipartite_matching_near_linear/blob/main/WeightedMatching/Epoch/Plan.lean) 的五项费用 $(S_i,Z_i,E_i,G_i,Q_i)$，分别为初始化、清空、边编辑、增益、查询。令 $\ell_0=1$，并取

$$
T_i=1+E_i+G_i+(S_i+Z_i)/\ell_i,\qquad
A=W^c B.
$$

固定 $B$ 足够大，使前面所有标成 $B,C_a,P$ 的小量及以下量均不超过 $B$。

* $(2h+1)(I_i/\ell_i+1), A_i,\chi,X_i+1,10^6(n_i+h+1)^2,4B_i^\#+1$；
* $4000(n_i+h+1), F,w_b$ 与原文报告器每条消息的操作费；
* $f_i/W^c,Y_i/(W^cN_i)$。

这些量的最大值向上取二次幂即可，仍有 $\log_2 B=O(L/H^2)$。边限满足 $m_i\le B W^i$，$N_i\le5BW^i$，$N_i/\ell_i\le5BW$。顶层 $m_H=M$ 也满足此界。底层按原文费用有 $T_0,G_0,Q_0\le B^6$。

记子费用为 $E',G',S',Z',Q'$。以下写出足够宽松的显式不等式，适用于所有 $B\ge2^{16}$。

1. 局部乘子 $C_i'=10^6(n_i+h+1)^2(G'+21)\le B^2(1+G')$。点增益费

   $$
   G_i\le B^4(1+G'),\qquad
   E_i^\ast\le 3G_i+(4B_i^\#+1)(E'+20)\le B^5T_{i-1}.
   $$

   $E_i^\ast$ 是不含重建的直接边费。
2. 设本周期的开账为 $S_i^\ast$。原文开账公式给出

   $$
   \frac{S_i^\ast}{\ell_i}\le
       A(5BW)^2
       +B^2(1+G')(A+14)\,5BW
       +\frac{S'}{\ell_i}+(E_i^\ast+100)B+500 .
   $$

   这里 $S'/\ell_i\le S'/\ell_{i-1}$。同理

   $$
   \frac{Z_i}{\ell_i}\le B(5BW+B+2)+\frac{Z'}{\ell_{i-1}} .
   $$

3. 每次编辑附加

   $$
   1+\left\lfloor(S_i^\ast+2Z_i+10000)/\ell_i\right\rfloor .
   $$

   完整周期结束时，这笔信用足够支付其后继。未用完的一级周期被上级清空时可丢弃余额，无需再向上计入一次重建。用 $S_i=S_i^\ast+1000$、$E_i\le E_i^\ast+1001+(S_i^\ast+2Z_i+10000)/\ell_i$，取和可得

   $$
   T_i\le B^8\big(T_{i-1}+A W^2+A W G_{i-1}\big),\qquad Q_i\le Q_{i-1}+B .
   $$

4. 先独立解 $G_i$，得 $G_i\le B^{6(i+1)}$。代回再归纳，

   $$
   T_i\le A W^2 B^{10(i+1)},\qquad Q_i\le B^6+iB.
   $$

   归纳中三个加项均不大于 $A W^2 B^{10i}$，$3B^8\le B^{10}$ 完成一步。若把 $G_{i-1}$ 直接换成 $T_{i-1}$ 再做单变量递推，就会凭空得到 $A^H$。保留有向依赖是得到统一时间界的关键。

根初始化费用 $S_H\le\ell_H T_H$，$\ell_H\le2^{5H}M$。根编辑费与增益费至多 $W^{c+2} B^{10(H+1)+1}=2^{O(L/H)}$。根查询的共同损失 $K_{\rm raw}$ 按 [Chain/Design.lean](https://github.com/tomabou/weighted_bipartite_matching_near_linear/blob/main/WeightedMatching/Chain/Design.lean) 的 combine 从 $m_0$ 出发，依次变为

$$
K_i=A_i+3\chi+K_{i-1}(1+2\chi(1+A_i))\le B^3(1+K_{i-1}).
$$

因此可取 $K=2^{\lceil\log_2\max(1,K_{\rm raw})\rceil}\le B^{4(H+1)}$。原文的数值预检改为直接检查 $5D\le L$、$5F\le M$、$K\le M$ 和所有 $N_i\le M^2$。上面各式表明这些不等式对充分大 $L$ 均成立。正容量沿每次保存切割均来自非空切割，故下限保持。总容量每层扩大至多 $4h+1$ 倍，最大不超过 $5FM\le M^2$。该预检只用整数，不需要运行图算法。

按 [Matoya 第 4.1、4.4 节](https://hexagonmath.org/pdf/2612.06996v1)，查询次数为 $O(K^4M(L+1))$，报告次数至多查询次数的 $F$ 倍。报告带来至多两次边编辑、四次增益更新。报告器每个连接、查询或重新定位操作都另乘至多 $B$，从而总计 $M2^{O(L/H)}$。若采用更小步长而将迭代数增加 $K^{O(1)}$，同一结论成立。

## 6. 可复用公式与当前估计的障碍

设 $\Lambda=L/H$，大宽度为 $2^{\Theta(\Lambda)}$，动态层数为 $H$，填充宽度为 $2^{\Theta(\Lambda/H)}$，收缩次数为 $O(H^2)$。若部件损失除去填充后为 $2^{O(H^a\lambda)}$，单层费用至多 $2^{O(\Lambda)}$，小额增益和子边通知的比例至多 $2^{O(\Lambda/H)}$，则相同证明要求

$$
H^{a+4}\lambda\le L .
$$

因此 $a=2$ 给出基线结论，$a=1$ 给出总开销指数 $O(L^{4/5}\lambda^{1/5})$，$a=0$ 给出 $O(L^{3/4}\lambda^{1/4})$。这里 $a=0$ 仅为满足条件时的推论。若仍用单一宽度 $U$ 且 $g=d=8D$，就会出现 $H^8\lambda\le L$。分离宽度避免了这项额外损失。

即便把部件例程改成常数倍 $U$ 的近似，采用现有数字预算也不能直接证明 $M\operatorname{poly}(L)$。预算内的静态收缩乘子至少为 2。设 $u=\log_2 U$，$j$ 次收缩需 $ju>5L$，且当前部件损失预算至少为 $U$。于是 $\log_2 A_\ast\ge\max(u,j-1)$，故单个保护价的预算对数已是 $\Omega(\sqrt L)$。若继续在 $H$ 个动态层相乘并按表中周期重建，预算还包含 $2^{\Omega(L/H)}$ 和 $2^{\Omega(H\sqrt L)}$，平衡后为 $2^{\Omega(L^{3/4})}$。这是对所用上界表达式的限制，不能推出某个实际匹配实例必须花费相应时间。仅把向下取整常数 2 改为 $1+\varepsilon$ 也不足以处理 $P_0/U$。

另见[常数局部损失下的指数放大实例](LIFT_OBSTRUCTION.md)和[仅用反收缩维护树为何不足](DECREMENTAL_TREE.md)。前一实例直接考察特定静态链的真实残差，后一证明只针对保留原端点二分的在线树。

## 7. 程序统一性和实数接口

* $H$ 可用整数循环求最大可行值。局部参数、树层、动态层和子时钟参数列表均以常数个嵌套循环生成。即使预检失败，显式递推所需整数的位数仍为 $\operatorname{poly}(L)$。若算到某一预检量已超出门槛，亦可提前走一般分支。
* 对原程序中以深度参数定义的递归族，执行时保留当前深度、阶段、子返回位置和本地记录的指针。比如 Tower.deleteAll 只把下一次高度减一，Chain.impl 下传一个子阶段描述符，Roll 处理期间调用子阶段。相同深度的处理例程共享代码。对状态的一次解包、换帧、指针访问可用 $O(\operatorname{poly}(H,D,L))$ 整数操作模拟。若使用 $n_i$ 位键，则把额外 $2^{O(H+\lambda)}$ 记入 $B$。按实际调用压栈和返回，无须预生成所有可能调用的展开树。信用证明仍按逻辑指令数计数，在总数外乘该模拟开销一次。
* 本调度只修改整数参数、复制计数、事件循环和信用。$M,U,W,\ell_i$ 均为二次幂。树副本由比较 $w_eN_i U^j$ 与整数倍的 $M^5$ 得到，乘整数可用二进制倍增。正容量为已有容量的加和，容量与增益的比值比较可交叉相乘整数分子，不需将给定实费用相乘或提取其数位。涉及原始实费用的静态保护定价、归一化与误差控制仍须各自的加减比较证明。

### 主要来源

原论文中参数化过滤器见 [Matoya，§4.2–4.4、Lemma 7](https://hexagonmath.org/pdf/2612.06996v1)。旧版给出了 [保护价](https://github.com/tomabou/bi_matching_strong/blob/main/paper/construction.tex)、[分割与树](https://github.com/tomabou/bi_matching_strong/blob/main/paper/graphs.tex)、[保存切割和提升](https://github.com/tomabou/bi_matching_strong/blob/main/paper/oracle.tex)、[更新](https://github.com/tomabou/bi_matching_strong/blob/main/paper/updates.tex) 和 [固定深度账本](https://github.com/tomabou/bi_matching_strong/blob/main/paper/time.tex)。[新稿证明索引](https://github.com/tomabou/weighted_bipartite_matching_near_linear/blob/main/docs/proof-map.md) 标明了上述结果在程序与形式化证明中的位置。
