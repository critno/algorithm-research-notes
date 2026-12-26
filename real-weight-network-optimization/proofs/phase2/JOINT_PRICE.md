# 任意实费用加一列整数的保护拟合

本节解决一个静态构造问题。公开 Matoya 过滤器只需要图关联差。前期费用流研究稿在《Real-cost flow via binary filter》最后一段指出，求最小平均圈另需同时优化一个全局系数，且不能在每次系数变化时重写所有费用。此处给出开期时的解法。随后的[子图提升](isolate/EXTRA_COLUMN.md)和[脉冲实现](report/EXTRA_WIRE.md)只访问本期固定数据。

## 1　目标

令 $M=2^L,\ L\ge16$，图点边总数至多 $N\le M^2$，允许自环、重边及孤点。记 $\partial x$ 为沿有向边取起点减终点。给 $w_e\in[M^{-5},M^3]$，分母为 $M^{30}$ 的因子，$c_e$ 为任意实数，$t_e$ 为带符号整数，$1\le k\le N$。允许 $t$ 全零。记
$$
 D(\lambda,x,S)=\sum_{e\notin S}w_e|c_e-\lambda t_e-(\partial x)_e|.
$$
全程只允许对输入实费用加、减和比较。符号分母及按已知整数倍比较可按[一期算术证明](../ARITHMETIC.md)实现。

调用[二列同时拟合](local/VECTOR.md)。对任意控制权 $a_e\in[M^{-8},1]$，它同时返回 $p_c,p_t$，使得对任意 $\lambda,x$ 及 $s>0$ 都有
$$
 \sum_e a_e \rho_s(c_e-\lambda t_e-\partial(p_c-\lambda p_t)_e)
 \le A \sum_e a_e \rho_s(c_e-\lambda t_e-(\partial x)_e),\qquad
 \rho_s(v)=\min(s,|v|). \tag{1}
$$
$A\ge1$ 是已知整数。$p_t$ 为整数，局部取价只对 $c$ 作加减，故这里只需逐次加减输入标量。设 $d$ 是 $t$ 的最大位长，初始调用所得 $t-\partial p_t$ 的位长上界为 $d'=d+O(L+\log_2 A)$。下文设 $A\le M$。不足条件时使用主程序的有限回退。

**定理 P。** 可输出一个实系数 $\lambda_0$、一组价格 $\pi_0$ 和例外集 $F_0$，令 $I_0=2^{12}(L+1)A$，使
$$
 |F_0|\le I_0 k,\qquad
 R_0=\sum_{e\notin F_0}w_e|c_e-\lambda_0t_e-(\partial\pi_0)_e|
 \le I_0 D(\lambda,x,S)
 \quad(\lambda,x\ \text{任意},\ |S|\le k).
 \tag{2}
$$
所需 (1) 调用次数 $O((L+d')(L+1))$，其余工作 $N\,\operatorname{poly}(L+d'+1)$。若 $c$ 输入可用同一符号整数分母表示，则 $\lambda_0,\pi_0$ 可用同一新分母，额外位长 $O(d'+L)$。下文给出的截断扫描对所有实数都是有限次确定性比较，并不枚举任意实数的指数范围。

## 2　先求可控费用尺度

用 $a_e=1$ 取一次 (1)，写 $\bar p(\lambda)=\bar p_c-\lambda\bar p_t$，$u_e=c_e-(\partial\bar p_c)_e,\ v_e=t_e-(\partial\bar p_t)_e$。设 $s_0$ 为边数，$h=A(k+1)$。若 $s_0\le h$ 可全部设为例外。否则定义
$$
 Q(\lambda)=\text{全体 }|u_e-\lambda v_e|\text{ 中第 }h+1\text{ 大的值}.
$$
给任意比较者及 $S$，用阈值 $Q(\lambda)$ 代入 (1)。若为正有
$$
 (h+1)Q(\lambda)\le A(kQ(\lambda)+M^5D(\lambda,x,S)),
 \qquad Q(\lambda)\le M^5 D(\lambda,x,S).
$$
为零时后式亦真。

取 $B_0$ 为覆盖全部 $|v_e|$ 及一的最小二幂。对 $v_e\ne0$ 把上式中的绝对残差换成 $|\lambda-u_e/v_e|$，其余保留常数 $|u_e|$。新分位函数 $\widetilde Q$ 满足 $\widetilde Q\le Q\le B_0\widetilde Q$，因为非零的 $v_e$ 为整数。取 $\lambda_b$ 最小化 $\widetilde Q$。做法是保留 $s_0-h$ 项，其中 $j$ 项为非常数，其他常数取最小若干项。非常数根排序后，取含 $j$ 个根的最短连续窗，其半宽为 $a_j$，在中点取到。$j=0$ 时半宽零，点取零。另记所需常数最大值为 $b_j$，空取零。允许的 $j$ 构成整数区间，$a_j$ 不减，$b_j$ 不增。在两者交叉的相邻位置及端点检查 $\max(a_j,b_j)$ 即可，二分共需 $O(\log(s_0+2))$ 次线性扫描。所有根及中点比较只交叉乘短整数。

令 $\Theta=Q(\lambda_b)$。删除该系数下残差绝对值最大的 $h$ 条，价取 $\bar p(\lambda_b)$，得到基线。对每个竞争者都有
$$
 \Theta\le B_0 M^5 D(\lambda,x,S),\qquad
 R_{\rm base}\le M^5\Theta . \tag{3}
$$
若 $\Theta=0$ 直接完成。若 $D_*=D(\lambda_*,x_*,S_*)$ 不小于 $M^5\Theta$，基线已够。其他情形枚举
$$
 T=2^i\Theta/(B_0M^7),\quad i=0,\ldots,12L+\log_2B_0 .
$$
由 $1\le k\le M^2$ 和 (3)，对每个需考虑的竞争者都有某个试值满足 $D_*\le kT\le2D_*$。算法不需要知道该竞争者或其费用。

## 3　用一维区间扫描代替全局参数的反复拟合

固定一个 $T$。本节**不预先删除基线的 $h$ 项**，因为 $\lambda_b$ 的大残差与真正竞争者的大残差可能完全不同。令
$$
 s_j=2^{-j}M^5T,\quad 0\le j\le8L,\qquad
 a_{ej}=\min(1,w_e s_j/T).
$$
$M^{-8}\le a_{ej}\le1$。每个 $j$ 调用一次 (1)，得一条仿射价格 $p_j(\lambda)$，其第 $e$ 项残差写成 $u_{ej}-\lambda v_{ej}$。定义
$$
 U_j(\lambda)=\sum_e a_{ej}
       \min(1,|u_{ej}-\lambda v_{ej}|/s_j).
$$
若 $D_*\le kT$，则
$$
 U_j(\lambda_*)\le A(k+D_*/T)\le 2Ak. \tag{4}
$$
一种可直接求和的替代评分如下。对任意 $z\ge0$，令
$$
 \psi(z)=\sum_{l=0}^{4L}2^{-l}\mathbf1\{z>2^{-l}\}.
$$
有 $\min(1,z)-M^{-4}\le\psi(z)\le2\min(1,z)$。取 $P=M^7T$，考虑
$$
 H(\lambda)=\#\{e:|u_e-\lambda v_e|>P\}
 +\sum_{j,e} a_{ej}\psi(|u_{ej}-\lambda v_{ej}|/s_j).
$$
若 $D_*\le kT$，则 $Q(\lambda_*)\le M^5 kT\le P$，从而
$$
 \min_\lambda H(\lambda)\le h+4(8L+1)Ak
 \le (32L+6)Ak=:C_* .
$$
所有计分事件为一条闭区间以外加一个非负固定权，或为常数。端点形如 $(u\pm s)/v$，$s$ 是 $\Theta$ 的已知二幂倍数，分母为非零短整数。排序时用交叉倍增比较。扫描同一点时先让所有新进入的闭区间生效，再测试这个点，再移去离开的区间。同点只计一次。若至少一个端点存在，全局最小值在某端点取到，因为区间内部向其任一有限端点移动不会新增罚项。无端点时取零。故可在 $O(N(L+1)^2)$ 个事件上求到最小者 $\lambda_0$。扫描只累计短控制数，未对输入实数相乘或相除。

若该最小值大于 $C_*$，放弃本次试值。否则删去首项计数的边，记为 $F_b$。从图上所有价格中减去 $\bar p(\lambda_0)$，剩余边费用
$$
 d_e=u_e-\lambda_0v_e,\qquad |d_e|\le P .
$$
对 $f_j=p_j(\lambda_0)-\bar p(\lambda_0)$，同样的残差不变。只在剩余边上取和，有
$$
 \sum_{j,e\notin F_b} a_{ej}
       \min(1,|d_e-(\partial f_j)_e|/s_j)
 \le C_*+(8L+1)N M^{-4}\le C_*+1 .\tag{5}
$$
这是接入共同平移所需的总误差。没有要求每个尺度选择同一个最优平移，也没有假设先在某个固定 $\lambda$ 最优的价格对其他 $\lambda$ 仍然可用。

## 4　只在选定的参数上作共同平移

引用[一期加权保护 §4 中逐边证明](../05_alternative/WEIGHTED_PRICE.md)，这里逐项写出代入。将每个 $f_j$ 的最小值移到零，连续排序间隙大于 $P$ 时压到 $P$，由于 $|d_e|\le P$ 不增加任何残差。取 $p=f_0$。对 $j=1,\ldots,8L$ 令 $s=s_j$，从 $\xi\in[0,2s)$ 中选择使下式的 $F_s$ 最小的共同平移
$$
 p^+_v=f_j(v)+2s\lfloor(p_v-f_j(v)+\xi)/(2s)\rfloor,\qquad
 F_s(p)=\sum_{e\notin F_b}\min(1,\min(w_e/T,1/s)|d_e-(\partial p)_e|).
$$
令 $U_j^{\rm rem}$ 为 (5) 左侧的第 $j$ 项。第一层 $F_{s_0}(p)\le U_0^{\rm rem}$，这里 $s_0$ 指最大阈值 $M^5T$。每次均匀平均 $\xi$，由前述逐边式得 $F_s(p^+)\le F_{2s}(p)+2U_j^{\rm rem}$ 的选择必存在。排序每点唯一跳变位置并更新边的实分子求最小值，所有商用有界倍数比较确定，因为初始各压缩价至多 $NP$，每次坐标移动小于 $2s$，最小网格为 $T/M^3$。因此最后
$$
 \sum_{e\notin F_b}\min(1,w_e|d_e-(\partial p)_e|/T)\le 2(C_*+1).
$$
把饱和项也改为例外，得到例外数至多 $3C_*+2$，输出价格为 $\bar p(\lambda_0)+p$，剩余总量至多 $2(C_*+1)T$。选取基线和全部通过候选中实际剩余总量最小的一个。在 (3) 不能直接覆盖的情形中代入 $kT\le2D_*$，得到 (2)。对每个竞争者都有一个满足要求的候选，故一次最小选择同时保证所有比较式。

## 5　分母和工作量

$\lambda_b$ 是至多两个根的平均值，故 $\Theta$ 只需输入公分母另乘两个整数与二。对一个试值的所有端点，比较时各自临时保留一个短整数分母，最后只固定一个获胜端点。$v_{ej}$ 的位长为 $d+O(L+\log A)$，由 (1) 的整数坐标保证或其在 $\lambda$ 趋向无穷、无截断下的极限得到 $\|t-\partial p_{t,j}\|_{a_j}\le A\|t\|_{a_j}$，配合各权的上下界即得。每个 $f_j$ 由选定端点的同一公分母获得。公共平移只增加二进尺度，分母指数按所有网格中最小的一个对齐，跳点 $\xi$ 只影响整数选择。候选间比较按交叉整数倍，不要求所有试值取一次公倍数。额外永久分母位长 $O(d+L+\log A)$。若 $c$ 有共同符号分母，则此处始终可以只对实数分子做加减和比较。复杂度为第 1 节所列。

**用途和限制。** 这个方法只利用额外列的整数坐标。两列都任意实时，端点比较会出现两个实输入的乘积，且第 2 节的非零整数下限随之消失。这里不据此主张获得任意实时长的受限算术算法。
