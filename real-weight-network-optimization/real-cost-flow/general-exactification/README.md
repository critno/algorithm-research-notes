# 一般实数费用流：精确化与动态接口

**更新：** 一般图次二次确定性强多项式的研究稿 \(O_\varepsilon(N^{9/5+\varepsilon})\) 见 [新主证明](../subquadratic-all-real/README.md)。整体近线性目标仍然未闭合。本子目录把阶段性结果与未解决的总计费问题分开。

### 已闭合的具体构造

- [中心可行流](36-SCALE-FREE-CENTRAL-FEASIBLE-FLOW.md) 与 [中心可行价格](37-SCALE-FREE-CENTRAL-FEASIBLE-PRICE.md)：用加权 SCC 阈值树估计所有边的可行最大余量与对偶 slack，找同时满足多项式因子中心性的见证。价格中心限定在指定的有界 gauge 盒。不是直接得到最优面。
- [联合费用/流量固定证书](34-JOINT-COST-FLOW-ALL-SCALE-BRIDGE.md)：所有尺度的 SCC 与最小生成森林桥证书；适用每个原最优解的安全正流收缩。
- [SCC 守卫增益](11-SCC-GUARDED-APPROXIMATION.md)：按容量拆分、枚举 guard shift，把原实容量近似增益规约为总记录数线性的多项式整数容量实例。任意实比率环 [见同目录上级](../../cuts-and-ratio/)（比率环证明单列）；配合移价 \(D/u_a\) 得到 \(H\le mD\)，从而取得多项式宽度的相对增益 bracket。
- [固定价格的精确缩容](44-FIXED-PRICE-WEIGHTED-SPLIT.md)：求近似 primal/dual 后由 \(U_e|r_e|>\Lambda G\) 得到保真缩容和真正的 mate 正流。当前近似 primal 也满足新帽，不需要再次路由。
- [任意权重 expander 线性路由](40-ARBITRARY-WEIGHT-EXPANDER-LINEAR-ROUTER.md) 与 [一般图局部确定性 cut-or-router](46-ARBITRARY-WEIGHT-DETERMINISTIC-HEAVY-SLOT-CUT-ROUTER.md)：任意权重跨度、显式线性映射及转置。后者用实数匹配流、O(N) 重槽、向下网格匹配、补虚边与已有确定性无权 cut player/expander pruning。不是动态层级路由。
- [一般图静态加权 affine 拟合](41-ARBITRARY-WEIGHT-STATIC-AFFINE-RATIO-GAIN.md)：signed-box 环流对偶，利用相对增益与比率环，得到真正的近似顶点价。

### 混合递归与动态计费

35 的 ghost 势能及 42 的逐容量归一化使原容量对的每次首次 ghost 都有可计数的真实 mate 正流；38 的稳定 gauge 以及 39 的持久基线商图不需要每次重新构造全部中心路径。43 给出任意基准权重窗口的单 gain CUT 部分方向。

仍缺的是在大终端数下精确优化不断变化的商图，或者证明总扫描体积次二次；任意跨度的**动态 protected affine** 与报告机制也尚未闭合。此处不将静态 cut-or-router 或一次近似增益冒作该动态结构。上述是较早的精确化路线；最新全局次二次界见 [新主证明](../subquadratic-all-real/README.md)。

另见 [直接构造对称中心](08-直接构造对称中心.md)（避免第二次可行性流）、[一次对偶支撑与路线](32-SONG-YUE-DUAL-SUPPORT-CONGESTION.md)、[跨尺度合批归约](01-batched-real-mcf.md) 和 [全局计费](02-global-ledger.md)。合批归约把任意多个余额尺度合并并按收缩秩付费，但稀疏实数 RHS 精确优化仍是未闭合接口。

### 有限异质盒的新精确化

[完整证明与复验](heterogeneous-box/README.md)（六篇）：一次合格的停点可直接永久固定真实物理上下界，旧 ghost 上的大松弛也能参与定边；不需知道 OPT 或最小非零间隔。对 k 点 m 条平行边记录，独立精确算法为 \(\widetilde O(m+k^4)\)。固定森林版本的全程界为 \(N^{1+o(1)}+O(F(N))+\widetilde O(\sum_s k_s^3)\)，一般 \(\sum_s k_s^3\) 仍未闭合，另有反复缩帽的明确退化族。
