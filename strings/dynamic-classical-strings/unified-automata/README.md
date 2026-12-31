# 统一动态字符串的双侧上下文统计与隐式自动机

[详细中文导读：例子、关键想法与复杂度](GUIDE-cn.md)

## 问题

维护一个可以编辑的字符串，长度上界为 \(N\)，字母表为整数多项式字母表。在编辑的同时，回答一大类子串统计和导航问题：

- **全局统计：** 不同子串数、SAM 状态数、CDAWG 边数、缺失词、边界，以及固定频率阈值下的统计等。
- **按模式导航：** 给定一个内部模式，查询它的出现和证人，并在后缀自动机（SAM）和 CDAWG 上隐式地移动。

## 关键想法

所有这些统计都以同一份信息为基础：对每个子串，记录它向左、向右各能扩展出多少种不同的字符（左右扩展次数），以及相应的颜色集合。

例如在 abcabd 中，子串 ab 出现两次，右边分别接 c 和 d，所以它有两种右扩展。

传统的字符串算法常常为每种统计分别维护一个互不相干的结构。本稿把扩展统计、顺序位置、颜色证书和精确动态 PILLAR 结合起来，让各种统计共享同一套底层结构，并在需要时按模式导航。

## 结果

- **单字符更新：** 确定性摊还 \(O(\log^5 N\,\mathrm{polyloglog}\,N)\)。
- **块复制、切删插及区间赋值：** 确定性摊还 \(O(\log^6 N\,\mathrm{polyloglog}\,N)\)。
- **全局标量统计查询：** \(O(1)\)。
- **给定内部模式时的出现与证人查询：** \(O(\log^2 N\,\mathrm{polyloglog}\,N)\)。
- **隐式 SAM 投影、转移及 CDAWG 压缩弧：** \(O(\log^3 N\,\mathrm{polyloglog}\,N)\)。出边可以按输出规模敏感地枚举。
- **预处理与空间：** \(O(N\,\mathrm{polylog}\,N)\)。

## 适用范围

本稿的重点是共享底层结构和按需导航。它不声称动态维护显式 SAM/CDAWG 的全部弧。

此外，本稿不主张以下三点：

- 支持任意区间翻转；
- 维护显式的自动机结构；
- 无条件的超线性空间下界。

## 完整证明

- [双侧扩展统计](01-context-products.md)
- [全动态归约](02-fully-dynamic.md)
- [隐式导航](03-navigation.md)
- [直接推论](04-consequences.md)
- [共享 rope 与运行接口](05-shared-rope.md)
- [失败反例和模型边界](06-counterexamples.md)
- 底层支持证明：[上下文顺序](proof-support/unified-context-order-ac-sam-lyndon.md)、[动态 trie/PILLAR](proof-support/unified-dynamic-trie-pillar-runs.md)、[Lyndon 二进制链](proof-support/lyndon-dyadic-chain-dynamic-trie-runs.md)。

以上是完整的研究证明及其底层依赖。
