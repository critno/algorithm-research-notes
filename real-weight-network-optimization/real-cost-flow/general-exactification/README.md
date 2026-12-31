# 一般实数费用流：精确化与动态接口

**更新：** 一般图上次二次的确定性强多项式研究稿 \(O_\varepsilon(N^{34/19+\varepsilon})\) 见 [新主证明](../subquadratic-all-real/README.md)。整体近线性的目标仍未实现。

## 本目录内容

这里的问题是一般实数费用流：费用、容量、供需都是任意实数，要求精确的最小费用流。

“精确化”大致指这样的思路：先求出近似的流和价格，再借助证书永久固定一部分边的状态（例如收缩、缩小容量），逐步把问题化为能精确求解的形式。

本子目录记录这条较早精确化路线的阶段性结果，并把它们与尚未解决的总计费问题分开。

## 已证明的具体构造

### 中心可行流与中心可行价格

[中心可行流](36-SCALE-FREE-CENTRAL-FEASIBLE-FLOW.md) 与 [中心可行价格](37-SCALE-FREE-CENTRAL-FEASIBLE-PRICE.md)：

- 用加权 SCC 阈值树，估计所有边的可行最大余量与对偶 slack；
- 找到同时满足多项式因子中心性的见证；
- 价格中心限定在指定的有界 gauge 盒内。

这并不直接给出最优面。

### 联合费用/流量固定证书

[联合费用/流量固定证书](34-JOINT-COST-FLOW-ALL-SCALE-BRIDGE.md)：给出所有尺度的 SCC 与最小生成森林桥证书，可用于每个原最优解的安全正流收缩。

### SCC 守卫增益

[SCC 守卫增益](11-SCC-GUARDED-APPROXIMATION.md)：

- 按容量拆分，并枚举 guard shift；
- 把原实容量的近似增益规约为多项式整数容量实例，总记录数为线性；
- 任意实比率环见 [割与比率环目录](../../cuts-and-ratio/)（比率环证明单列）；
- 配合移价 \(D/u_a\) 得到 \(H\le mD\)，从而取得多项式宽度的相对增益 bracket。

### 固定价格的精确缩容

[固定价格的精确缩容](44-FIXED-PRICE-WEIGHTED-SPLIT.md)：求出近似的 primal/dual 后，由 \(U_e|r_e|>\Lambda G\) 得到保真的缩容，以及真正的 mate 正流。当前的近似 primal 也满足新的容量帽，不需要再次路由。

### 任意权重路由

- [任意权重 expander 线性路由](40-ARBITRARY-WEIGHT-EXPANDER-LINEAR-ROUTER.md)：处理任意权重跨度，给出显式线性映射及其转置。
- [一般图局部确定性 cut-or-router](46-ARBITRARY-WEIGHT-DETERMINISTIC-HEAVY-SLOT-CUT-ROUTER.md)：使用实数匹配流、O(N) 个重槽、向下网格匹配、补虚边，以及已有的确定性无权 cut player/expander pruning。

后者不是动态层级路由。

### 一般图静态加权 affine 拟合

[一般图静态加权 affine 拟合](41-ARBITRARY-WEIGHT-STATIC-AFFINE-RATIO-GAIN.md)：利用 signed-box 环流对偶、相对增益与比率环，得到真正的近似顶点价。

## 混合递归与动态计费

- 第 35 篇的 ghost 势能及第 42 篇的逐容量归一化，使原容量对每次首次出现 ghost 时，都有可计数的真实 mate 正流。
- 第 38 篇的稳定 gauge 与第 39 篇的持久基线商图，使得不必每次重新构造全部中心路径。
- 第 43 篇对任意基准权重窗口，给出单 gain CUT 的部分方向。

## 尚未解决的问题

仍然缺少以下之一：

- 在终端数很大时，精确优化不断变化的商图；
- 或者证明总扫描体积是次二次的。

任意跨度的**动态 protected affine** 与报告机制也尚未完成。这里不把静态 cut-or-router 或一次近似增益当作这种动态结构。

以上是较早的精确化路线；最新的全局次二次界见 [新主证明](../subquadratic-all-real/README.md)。

## 其他相关文件

- [直接构造对称中心](08-直接构造对称中心.md)：避免第二次可行性流。
- [一次对偶支撑与路线](32-SONG-YUE-DUAL-SUPPORT-CONGESTION.md)
- [跨尺度合批归约](01-batched-real-mcf.md)
- [全局计费](02-global-ledger.md)

合批归约把任意多个余额尺度合并处理，并按收缩秩付费。但稀疏实数 RHS 的精确优化仍是尚未解决的环节。

## 有限异质盒的新精确化

[完整证明与检查](heterogeneous-box/README.md)（共六篇）：

- 一次合格的停点，就能直接永久固定真实的物理上下界；旧 ghost 上的大松弛也能参与定边。不需要知道 OPT 或最小非零间隔。
- 对 k 个点、m 条平行边记录，有独立的精确算法，用时 \(\widetilde O(m+k^4)\)。
- 固定森林版本的全程界为 \(N^{1+o(1)}+O(F(N))+\widetilde O(\sum_s k_s^3)\)。一般情形下 \(\sum_s k_s^3\) 如何控制仍未解决；另外给出了一个反复缩帽的明确退化族。
