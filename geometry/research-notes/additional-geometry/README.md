# 其他几何结构与模型限制

- [固定全集故障敏感 EMST/BCP](FAULT-SENSITIVE-EMST-BCP.md)：至多 \(k\) 个 inactive 点的精确异色最近点对，动态改色/活跃状态 \(O_d((k+1)\log N)\)，\(O(1)\) 查询；静态预处理依赖 EMST 后端。
- [固定凸面上的动态最远邻](DYNAMIC-FARTHEST-FIXED-CONVEX-SURFACE.md)：固定凸体与指定查询表面，精确随机期望 polylog 更新、确定性 polylog 查询；固定椭球部分为已知工具直接推论。
- [相同尺寸立方体最大深度下界](DYNAMIC-CONGRUENT-CUBE-MAXDEPTH-LOWER.md) 与 [随机盒存在的期望并量下界](DYNAMIC-EXPECTED-CONGRUENT-CUBES-LOWER.md)：依赖 OuMv 的条件归约，不是并体积上界。
- [限制角棱柱的动态连续体积](DYNAMIC-ONE-AXIS-CORNER-PRISM-VOLUME.md)：固定外盒及特殊前缀/后缀限制，确定性 \(O_d(\log^2 n)\) 摊还更新、常数查询，非一般立方体并。
- [可比尺寸平面矩形的连续面积归属](CONTINUOUS-COMPARABLE-BOX-KLEE-CN.md)：已知动态面积技术的自然推论；新的离散动态红点版本在 [Skyline 与覆盖](../../skyline-and-coverage/README.md)。
- [抽象近点对报告 oracle 障碍](NEAR-PAIR-REPORTING-BLACKBOX.md)：仅存在/witness oracle 模型的条件限制，不是欧氏三维一般计算下界。
