# 字符串算法与压缩

## 核心研究

| 主题 | 最新主要结果与证明 |
| --- | --- |
| [动态经典字符串统一结构](dynamic-classical-strings/README.md) | AC、SAM、CDAWG、Lyndon、不同子串与重复串按共同的上下文、顺序及周期引擎整理；隐式自动机统计单字符确定性摊还 \(O(\log^5N\,\mathrm{polyloglog}\,N)\)，块操作多一重对数。各结构的精确适用范围见专题。 |
| [最小文法（SGP）](smallest-grammar-approximation/README.md) | 确定性线性时间 \(O(R/\log(2+R))\) 近似（\(R=1+\lceil\log_2(n/g)\rceil\)）；任意字母表精确 \(O^*(1.5975^n)\) 时间、线性字空间。 |
| [动态 LZ77](dynamic-lz77/README.md) | 确定性最坏 \(\widetilde O(n^{2/3})\) 单字符更新、多对数查询、\(\widetilde O(z+1)\) 字空间。 |
| [Suffixient set](suffixient-sets/README.md) | 编辑、旋转和块移动的紧平方根加性敏感性；确定性最坏软平方根动态更新。 |
| [BBWT](bbwt/README.md) | 所有旋转的 run 数确定性 \(\widetilde O(n+d^{4/3})\)，另有三元可达性新特例。 |
| [动态子串长度及频率谱](dynamic-substring-profiles/README.md) | 确定性软平方根级更新；精确长度/频率统计和归一化指标。 |
| [虚拟片段与幂片段索引](virtual-fragment-index/README.md) | 不展开虚拟串即可查询后缀次序及输出敏感的 RLE-BWT、suffixient、LZ77。 |

完整理论稿及早期版本均按相关问题合并；不同模型的界不直接混用。近似算法的理论保证与已有工程实现分别列出。

[返回首页](../README.md)