# 其他几何结构与模型限制

本页收录几项范围较窄的几何结果。每一项都注明了它依赖的模型和限制。

## 算法结果

- [固定全集故障敏感 EMST/BCP](FAULT-SENSITIVE-EMST-BCP.md)
  - 点集全集固定，至多 \(k\) 个点处于 inactive 状态时，精确维护异色最近点对。
  - 动态改色或切换活跃状态需 \(O_d((k+1)\log N)\)，查询 \(O(1)\)。
  - 静态预处理依赖 EMST（欧氏最小生成树）的计算。
- [固定凸面上的动态最远邻](DYNAMIC-FARTHEST-FIXED-CONVEX-SURFACE.md)
  - 凸体固定，查询点位于指定的表面上。
  - 精确结果；更新为随机期望 polylog，查询为确定性 polylog。
  - 其中固定椭球的部分是已知工具的直接推论。
- [限制角棱柱的动态连续体积](DYNAMIC-ONE-AXIS-CORNER-PRISM-VOLUME.md)
  - 外盒固定，并有特殊的前缀/后缀限制。
  - 确定性 \(O_d(\log^2 n)\) 摊还更新，常数时间查询。
  - 这不是一般立方体并的结果。
- [可比尺寸平面矩形的连续面积归属](CONTINUOUS-COMPARABLE-BOX-KLEE-CN.md)
  - 这是已知动态面积技术的自然推论。
  - 新的离散动态红点版本见 [Skyline 与覆盖](../../skyline-and-coverage/README.md)。

## 条件下界与模型障碍

- [相同尺寸立方体最大深度下界](DYNAMIC-CONGRUENT-CUBE-MAXDEPTH-LOWER.md) 与 [随机盒存在的期望并量下界](DYNAMIC-EXPECTED-CONGRUENT-CUBES-LOWER.md)
  - 两者都是依赖 OuMv 的条件归约，不是并体积的上界。
- [抽象近点对报告 oracle 障碍](NEAR-PAIR-REPORTING-BLACKBOX.md)
  - 只是在存在性/witness oracle 模型中的条件限制，不是欧氏三维的一般计算下界。
