# 一般实数最小费用流：突破平方界

给定有向图，边的上下界、单位费用以及各点的供需都可以是任意实数。目标是在满足流量平衡的前提下，精确最小化总费用。

本研究稿给出确定性强多项式算法，令 \(N=n+m\)，对任意预先固定的 \(\varepsilon>0\)，

\[
O_\varepsilon(N^{9/5+\varepsilon})
\]

次算术运算与比较即可求出原始、对偶最优解，或判定不可行。较简洁的初版为 \(O_\varepsilon(N^{13/7+\varepsilon})\)。相较于经典 Orlin 算法在稀疏图上的平方级复杂度，这是固定幂的改进。

算法依赖两类混合模型的近线性子程序：实数容量与整数费用，以及整数容量与实数费用。它们的推广证明分别见 [I](outputs/review/01-SY-I.md) 和 [R](outputs/review/05-Matoya-R.md)，依赖 Song–Yue 和 Matoya 的预印本。全实数结论是基于这些推广的研究稿，不是原预印本直接给出的定理。

## 核心方法

把容量与费用分别转换成可观察的流量和松弛证书，在二维网格上同时推进两侧的排名。局部大格用终端压缩和排名求解，小格通过前次预测修复；统一摊还分析对实际失败计费。进一步压缩费用拟合的异常集后，总成本为 \( (N^2/K+NK^4)N^{\varepsilon}\)（略去多对数因子），取 \(K=N^{1/5}\)。

- [完整主证明](outputs/MAIN.md)：§1–8 给出 \(13/7\)，§9 与 §11 分别给出两种 \(9/5\) 推导。
- [模型与恢复](outputs/F/00-model.md)、[双侧误差回收](outputs/ROOT-GRID.md)、[网格构造](outputs/B/05-front.md)。
- [大格排名](outputs/E/09-final-heavy.md)、[终端压缩](outputs/D/07-terminal-fit.md)、[费用拟合](outputs/F/06-response.md)、[隐藏排名的摊还](outputs/H/06-online-sign.md)。
- [主证明审阅](outputs/review/07-audit-grid.md)、[实数容量与整数费用的推广](outputs/C/10-I-audit.md)、[整数容量与实数费用的推广](outputs/A/06-R独立审读.md)。

## 复验

在本目录运行 `python -B outputs/check_main.py`。端到端的 98 个有理数算例使用精确但较慢的子程序，核对最优值和原始对偶证书；不用于推断快速算法的实测复杂度。其他局部复验见 [证明索引](outputs/INDEX.md)。

[返回费用流专题](../README.md)
