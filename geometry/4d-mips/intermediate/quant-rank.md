# 五维矩阵矛盾的有限误差版

本文给出 [四维最大内积证明稿](../4D-MIPS.md) 第三部分第 6 节的有限替代。它只对矩阵步骤作定量化。上游仍须用几何构造满足下列误差的平面或迹估计，才能据此给出整个算法的数值指数。下文的小数均表示精确有理数。

## 1. 输入接口和常数

在任意联合概率空间 \((s,t)\sim\omega\) 上，给定实对称五阶矩阵 \(D_s,E_t\)，均为半正定收缩且迹为二。取五个数
\[
            1\ge\lambda_1\ge\cdots\ge\lambda_5>0.
\]
用谱函数 \(F_\lambda(r)=\min(1,r/\lambda)\) 定义
\[
 X_i=F_{\lambda_i}(D_s),\qquad Y_i=F_{\lambda_i}(E_t).
\]
两列均按半正定序递增，仍为半正定收缩，迹至少为二。只对前四级作加权平均
\[
 w=(.12,.30,.35,.23),\qquad
 X=\sum_{i=1}^4 w_i X_i,\qquad Y=\sum_{i=1}^4 w_iY_i,\qquad
 A=\mathbb E X,\quad B=\mathbb E Y .
\]
矩阵内积和范数分别取 Frobenius 内积和范数。记 \(Z^\circ=Z-\operatorname{tr}(Z)I/5\) 为无迹部分。

**定理。** 以下三个条件不能同时成立。

1. **平衡。** \(\|(A-B)^\circ\|_F\le 1/5\)。特别地，允许均值相差任意标量阵。
2. **相关。** 令 \(V_X=\mathbb E\|X-A\|_F^2,\ V_Y=\mathbb E\|Y-B\|_F^2\)，要求
   \[
    \mathbb E\operatorname{tr}((X-A)(Y-B))
        \ge-\tfrac12\sqrt{V_X V_Y}-.005 .                     \tag{1}
   \]
   只需对 \(X,Y\) 的每一对对应标量条目有协方差下界“负二分之一乘标准差之积再减 \(1/5000\)”。逐项相加并作 Cauchy–Schwarz 即得 (1)。
3. **几何。** 写 \(x_i=\mathbb E\operatorname{tr}X_i,\ y_i=\mathbb E\operatorname{tr}Y_i\)。要求末级 \(x_5,y_5\le3+1/400\)，且对 \(1\le i\le4\)，
   \[
    \begin{split}
      \mathbb E\operatorname{tr}((I-X_i)Y_{i+1})&\ge 2-1/100,\\
      \mathbb E\operatorname{tr}((I-Y_i)X_{i+1})&\ge 2-1/100 .
    \end{split}                                                \tag{2}
   \]

证明只用 \(X_i,Y_i\) 的单调性、半正定收缩和这些数值条件，不需要精确判定某个小特征值是不是零，不要求矩阵的秩在极限中保持。

## 2. 从近似相交平面得到几何条件

对每一级 \(i\) 可各自给定一个联合随机的秩二正交投影 \(L_i\)，允许依赖 \((s,t)\) 和额外随机数。充分条件为
\[
 \mathbb E\operatorname{tr}(X_iL_i)\le1/400\quad (i\le5),\qquad
 \mathbb E\operatorname{tr}((I-Y_{i+1})L_i)\le1/400\quad (i\le4),  \tag{3}
\]
以及交换 \(X,Y\) 后对另一批投影成立。无需在各级使用同一投影。

事实上，对任意半正定收缩 \(U,V\) 和秩二正交投影 \(L\)，令 \(a=\operatorname{tr}(UL),\ b=\operatorname{tr}((I-V)L)\)。沿 \(\operatorname{im}L\oplus\ker L\) 作二块分解，有
\[
 \operatorname{tr}((I-U)V)\ge2-a-b-2\sqrt{ab}.                \tag{4}
\]
左上两块乘积的迹为 \(2-a-b+\operatorname{tr}(U_{11}(I-V)_{11})\ge2-a-b\)，右下两块乘积的迹非负。两个非对角项合计绝对值至多 \(2\sqrt{ab}\)，因为 \(\|U_{12}\|_F^2\le \operatorname{tr}((U^2)_{11})\le a\)，对 \(I-V\) 同理。将 (4) 取期望并用 Cauchy–Schwarz 可得 (2)。末级由 \(\operatorname{tr} X_5\le3+\operatorname{tr}(X_5L_5)\) 得到。

第一项的更直接充分条件为
\[
          \mathbb E\operatorname{tr}(D_s L_i)\le\lambda_i/400,
                                                                    \tag{5}
\]
因为 \(X_i\preceq D_s/\lambda_i\)。若能控制的只是高概率好事件，两种迹在坏事件上都至多为二，因此失败概率只按两倍计入 (3)。

### 同格条件抽样的第二项

固定 \(t\)，令 \(\xi_t\) 是 \(s\mid t\) 的分布。设 \(E_t\) 来自两次独立抽取 \(s_1,s_2\sim\xi_t\) 的秩二投影 \(L(s_1,s_2)\)，按权重 \(a(s_1,s_2)\in[0,2]\) 加权再除以正的权重期望。允许投影及权重使用额外随机数。给定至多 \(B_i\) 格的分划，先抽 \(s\mid t\)，再在同格内按 \(\xi_t\) 重抽 \(s'\)，令 \(L_i=L(s,s')\)。假定同格内的权重至少为 \(a_0>0\)。对极限方向权重 \(1+u\cdot v\)，将球面切为直径不超过 \(\sqrt2\) 的小片并放入分划，即可取 \(a_0=1\)。

对 \(Z=I-F_{\lambda}(E_t)\) 记 \(b_C\) 为两次独立抽样都限制在格 \(C\) 内时 \(\operatorname{tr}(ZL)\) 的条件期望，\(p_C=\xi_t(C)\)。忽略空格。由权重下界和分母至多二，
\[
 \frac{a_0}{2}\sum_Cp_C^2 b_C
       \le\operatorname{tr}(ZE_t)\le 3\lambda/4
                   \quad(0<\lambda\le1/4).
\]
最后一步因为迹二的五阶半正定收缩最多有三个特征值严格小于 \(1/4\)，而 \(r(1-r/\lambda)_+\le\lambda/4\)。由 \(0\le b_C\le2\) 得
\[
 \mathbb E[\operatorname{tr}(ZL_i)\mid t]
    =\sum_C p_C b_C\le\sqrt{3B_i\lambda/a_0}.                  \tag{6}
\]
因此在精确抽样模型，取
\[
        \lambda_{i+1}\le\min(\lambda_i,1/4,a_0/(480000 B_i))
\]
就足够。双向情形取较大的格数和较小的权重下界。若同格权重下界只在好事件上成立，可将 \(b_C\) 改成迹乘好事件指标的条件期望，(6) 右端另加同格重抽坏事件概率的两倍。若同格抽样用到的投影或核与 \(E_t\) 的定义不一致，仍须为差异预留误差，不能直接套用 (6)。

## 3. 上界中保留相邻级的差

以下证明定理。记
\[
 m_i=(x_i+y_i)/2,\quad m=\sum_{i=1}^4w_i m_i,\quad
 \Delta_i=m_{i+1}-m_i\ge0,\quad
 W_i=\sum_{j\le i} w_j,\quad H_i=W_i(1-W_i).
\]
由假设 \(\sum_{i=1}^4\Delta_i\le1.0025\)。令
\[
 c_i=\mathbb E\operatorname{tr}(X_iY_i),\qquad
 k_i=\mathbb E\operatorname{tr}((X_{i+1}-X_i)(Y_{i+1}-Y_i))\ge0,\qquad
 R=\mathbb E\operatorname{tr}(XY).
\]
矩阵不必交换。任意两个半正定矩阵乘积的迹都非负，因此
\[
\begin{aligned}
 \sum_iw_i c_i-R
 &=\sum_{1\le i<j\le4}w_iw_j\,
     \mathbb E\operatorname{tr}((X_j-X_i)(Y_j-Y_i))\\
 &\ge\sum_{i=1}^4 H_i k_i .                                   \tag{7}
\end{aligned}
\]
最后一行把差逐项展开，只留下同级增量的乘积；跨越第 \(i\) 条间隙的权重和为 \(H_i\)，其中 \(H_4=0\)。

记
\[
 t_0=0,\qquad (t_1,t_2,t_3,t_4)=(.105,.19,.16,0),\qquad
 q_i=w_i+t_i-t_{i-1}.
\]
得 \(q=(.225,.385,.32,.07)\)，满足 \(\sum q_i=1,\ 0\le t_i\le H_i,\ 2t_i\le q_i\)。由 (2) 和单调性，若 \(u_i=m_{i+1}-2+.01\)，则
\[
 c_i\le u_i,\qquad
 c_{i+1}+c_i-k_i
   =\mathbb E\operatorname{tr}(X_iY_{i+1}+X_{i+1}Y_i)\le 2u_i.
\]
所以
\[
 q_i c_i+t_i(c_{i+1}-c_i)-t_i k_i
  =(q_i-2t_i)c_i+t_i(c_{i+1}+c_i-k_i)\le q_i u_i .
\]
左端求和时 \(c_i\) 的系数为 \(w_i\)。结合 (7)，
\[
 R\le\sum_{i=1}^4 q_i u_i
   =m-2+.01+\sum_{i=1}^4(w_i-t_{i-1})\Delta_i.                \tag{8}
\]
这里保留 \(k_i\) 的好处是把原本系数 \(w_i\) 降到 \(w_i-t_{i-1}\)，减少了所需的阈值数量。

## 4. 下界中的二阶矩

对 \(i<j\)，有 \(\operatorname{tr}(X_iX_j)\le\operatorname{tr}X_i\)，对角项亦然。因此
\[
 \mathbb E\operatorname{tr}X^2\le
 \sum_{i,j}w_iw_j x_{\min\{i,j\}}
 =\operatorname{tr}A-\sum_{i=1}^4 H_i(x_{i+1}-x_i).
\]
最后一步可按两个独立下标是否在间隙两侧展开。对 \(Y\) 同理，故 (1) 给出
\[
\begin{aligned}
 R&\ge\operatorname{tr}(AB)-\tfrac14(V_X+V_Y)-.005\\
  &\ge \tfrac32\operatorname{tr}\left(\left(\tfrac{A+B}{2}\right)^2\right)
      -\tfrac18\|A-B\|_F^2-\tfrac12 m
      +\tfrac12\sum_i H_i\Delta_i-.005 .
\end{aligned}
\]
用五维迹平方下界和
\[
     \|A-B\|_F^2
       =\|(A-B)^\circ\|_F^2+\frac{(\operatorname{tr}A-\operatorname{tr}B)^2}{5}
       \le .04+\frac{1.0025^2}{5}
\]
后，和 (8) 合并得到
\[
 \frac18+.3(m-2.5)^2
 \le .01+.005+.005+\frac{1.0025^2}{40}
       +\sum_i (w_i-t_{i-1}-H_i/2)\Delta_i .                  \tag{9}
\]
常数表如下。

| \(i\) | \(W_i\) | \(H_i\) | \(w_i-t_{i-1}-H_i/2\) |
|---|---:|---:|---:|
| 1 | .12 | .1056 | .0672 |
| 2 | .42 | .2436 | .0732 |
| 3 | .77 | .1771 | .07145 |
| 4 | 1 | 0 | .0700 |

右端至多 \(.020+1.0025^2/40+.0732\cdot1.0025<.119<1/8\)，与左端矛盾。定理得证。

## 5. 有限核上的无迹平衡

这里说明第 1 节的平衡与主稿第三部分第 3 节兼容。给定两列有限的五维向量，各自任意至多五个标号线性无关。给定 \(s\) 后按某个标号分布独立抽取两个测试，给定 \(t\) 后按另一个标号分布独立抽取两个点。这些标号核在选矩阵前固定，且每次抽取时每个标号的概率都至多为
\[
                             \eta\le\lambda_4/1000 .          \tag{10}
\]
考虑无迹对称矩阵 \(H\)，测试列乘 \(e^H\)，点列乘 \(e^{-H}\)。\(D_s(H),E_t(H)\) 为变换后抽得的两列所张平面的正交投影的加权平均，权重 \(1+\bar v\cdot\bar w\)，其中横线表示单位化，除以权重的期望。重复标号时用固定秩二投影代替。每个分母至少为一。以第 1 节的前四级权重和阈值定义 \(A(H),B(H)\)。

**平衡引理。** 存在有限 \(H\) 使 \((A(H)-B(H))^\circ=0\)。

**证明。** 记 \(G(H)=(A(H)-B(H))^\circ\)。它在无迹对称矩阵空间连续。谱函数的连续性也可由 \([0,1]\) 上的一致多项式逼近看到。若不存在充分大半径使球面上的 \(\operatorname{tr}(HG(H))\) 处处为正，则有一列范数趋于无穷的反例。抽子列使有序正交特征基和 \(H/\|H\|_F\) 均收敛。对归一化极限的任一严格特征隙，记前 \(r\) 维极限特征空间为 \(U\)，投影为 \(\Pi\)。

先看测试。若 \(r\ge2\) 且原两列投到 \(U\) 线性无关，则其变换后平面趋近包含在 \(U\) 内。确实，原两列矩阵在移动的前 \(r\) 维投影上的最小奇异值有正下界，变换后后部与前部的相对界包含趋零因子 \(\exp(\lambda_{r+1}(H)-\lambda_r(H))\)，此处 \(\lambda_j(H)\) 仅指矩阵的第 \(j\) 大特征值。若 \(r=1\)，只要第一列在 \(U\) 的投影非零且两标号不同，平面就趋近包含 \(U\)。

坏标号对概率至多 \(9\eta\)。第一列落入 \(U^\perp\) 的概率至多 \(4\eta\)。否则当 \(r\ge2\)，第二列投影相关需要它属于第一列与 \(U^\perp\) 所张的真子空间，概率至多 \(4\eta\)。另留 \(\eta\) 给重复标号。加权后坏比例至多 \(18\eta\)，故令 \(\zeta=36\eta\)，当 \(r\ge2\) 时有
\[
 \limsup\operatorname{tr}((I-\Pi)D_s(H))\le\zeta,\qquad
 \liminf\operatorname{tr}(\Pi D_s(H))\ge 2-\zeta .
\]
当 \(r=1\) 时第二个下界换成 \(1-\zeta\)。这些估计对所有条件核一致，因为在固定有限输入上只涉及有限个好标号对。

由 \(D_s\preceq X_i\preceq D_s/\lambda_4\) 对前四级成立，当 \(r\ge2\) 时
\[
 \liminf\operatorname{tr}(\Pi A^\circ)
       \ge(1-r/5)(2-\zeta)-(r/5)\zeta/\lambda_4>.35 .
\]
当 \(r=1\) 时用 \(\operatorname{tr}A\le5\) 得到下界 \(-\zeta\)。对点侧的 \(B\) 用 \(U^\perp\) 和维数 \(5-r\) 得同样结论。因
\[
 \operatorname{tr}(\Pi G)=
       \operatorname{tr}(\Pi A^\circ)+\operatorname{tr}((I-\Pi)B^\circ),
\]
且两边至少一个维数不小于二，故每个严格隙都有正下界。将归一化极限写成标量阵加所有严格隙的正系数投影之和，即与反例符号矛盾。最后在半径充分大的闭球上使用 Brouwer 不动点定理，若 \(G\) 无零点，则 \(H\mapsto-RG(H)/\|G(H)\|_F\) 的不动点违反球面的严格正号。证毕。

取 \(\lambda_1=1\) 即可开始第 2 节的阈值选择。平衡引理要求在选 \(H\) 之前固定前四个阈值和抽样核，因此用于确定阈值的几何误差和分划格数上界须对所有待选变换统一，不能根据最后得到的 \(H\) 回头更改平衡的定义。
