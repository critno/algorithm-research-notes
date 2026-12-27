# Bijective BWT：最优旋转与轨道可达性

## 1. 所有旋转的 run 数

设字符串长度 \(n\)，本原根长度 \(d\)。确定性算法以 \(\widetilde O(n+d^{4/3})\) 时间、\(\widetilde O(n)\) 字空间得到所有循环旋转的 BBWT run 数及所有最优切口。在一般串上为软 \(n^{4/3}\)，重复幂串可按 \(d\) 加速。不需要动态 BWT run-count 黑盒。

[最强完整证明](BBWT-FOUR-THIRDS.md)；[周期与分段复验](verify_periodic.py)、[分段复验](verify_segments.py)。早期熵与局部因子界见 [技术支持](proof-support/BBWT-OPTIMAL-ROTATION-ENTROPY.md)。

## 2. BBWT 与循环旋转可达性

Badkobeh、Bannai、I、Köppl 的猜想要求相同 Parikh 向量的所有字符串由 BBWT 和旋转相互连通。已证二元字母表及排列来自原论文。这里的新结论是：

- 三元字母表中最小字符只出现一次、中间字符至多出现两次或最大字符只出现一次时，整个 Parikh 类可达。极值字符频数的同余提升产生更多可达类；唯一最小字符还给出任意字母表的 orbit-minimum 前缀结构。
- 对任意三元频数，每个轨道含一个中间字符集中于单个循环连续段的代表；建立 marker 精确转换与切口图结构。

[特殊情形完整证明](BBWT-REACHABILITY-UNIQUE-MINIMUM.md)；[三元聚集与切口结构](BBWT-TERNARY-GATHERING-AND-CUTS.md)。**一般三元可达性仍未解决**：切口图连通性的抽象结构不足以跨不同二元尾方向建立轨道等价。

两项研究均有完整相应结论的证明；不把一般猜想的尚未闭合部分当定理。
