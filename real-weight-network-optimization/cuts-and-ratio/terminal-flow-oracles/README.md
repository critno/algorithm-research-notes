# 小端口与有界树宽的实容量动态最大流

- [固定端口及附加图的精确流见证](17-TERMINAL-MAXFLOW-WITNESS-ORACLE.md)：固定 \(h\) 端口，预处理 \(O(h2^h T(N))\)、空间 \(O(h2^hN)\)，小端口新增弧/附加图的割、值与压缩原流见证。\(T\) 是所用实容量最大流代价。
- [给定有界树宽的动态最大流](17A-DYNAMIC-REAL-MAXFLOW-TREEWIDTH.md)：预处理/空间 \(2^{O(t)}N\)，在线容量修改、任意点对精确流值、割点侧与单弧流见证查询 \(2^{O(t)}\log N\)。

均允许任意有限非负实容量；不宣称一般主图动态精确最大流的多对数界。动态小端口最小费用流见相邻的[实费用流专题的固定端口最小费用流](../../real-cost-flow/special-models/17G-DYNAMIC-REAL-MINCOST-TERMINALS.md)。
