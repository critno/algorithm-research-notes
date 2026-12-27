# 统一动态字符串的双侧上下文统计与隐式自动机

## 摘要

以同一子串的左右扩展次数和颜色集合为基础，维护不同子串、SAM 状态、CDAWG 边数、缺失词、边界及固定频率阈值等统计，并支持按模式进行隐式导航。设文本长度上界 \(N\)，整数多项式字母表。单字符更新确定性摊还 \(O(\log^5 N\,\mathrm{polyloglog}\,N)\)，块复制、切删插及区间赋值确定性摊还 \(O(\log^6 N\,\mathrm{polyloglog}\,N)\)，全局标量统计 \(O(1)\)。给定内部模式，出现和证人查询 \(O(\log^2 N\,\mathrm{polyloglog}\,N)\)，隐式 SAM 投影、转移及 CDAWG 压缩弧 \(O(\log^3 N\,\mathrm{polyloglog}\,N)\)，出边可输出敏感枚举。预处理与空间 \(O(N\,\mathrm{polylog}\,N)\)。

## 重要性

传统字符串算法经常分别维护多个互不相干的结构。本证明将扩展统计、顺序位置、颜色证书和精确动态 PILLAR 结合；重点是共享底层结构与按需导航，不声称动态维护显式 SAM/CDAWG 的全部弧。

## 完整证明

- [双侧扩展统计](01-context-products.md)
- [全动态归约](02-fully-dynamic.md)
- [隐式导航](03-navigation.md)
- [直接推论](04-consequences.md)
- [共享 rope 与运行接口](05-shared-rope.md)
- [失败反例和模型边界](06-counterexamples.md)
- 底层支持证明：[上下文顺序](proof-support/unified-context-order-ac-sam-lyndon.md)、[动态 trie/PILLAR](proof-support/unified-dynamic-trie-pillar-runs.md)、[Lyndon 二进制链](proof-support/lyndon-dyadic-chain-dynamic-trie-runs.md)。

上述是完整研究证明及底层依赖；未主张任意区间翻转、显式自动机结构或无条件超线性空间下界。
