# 字符串算法与压缩

## 核心研究

| 主题 | 最新主要结果与证明 |
| --- | --- |
| [动态经典字符串统一结构](dynamic-classical-strings/README.md) | AC、SAM、CDAWG、Lyndon、不同子串与重复串按共同的上下文、顺序及周期引擎整理；隐式自动机统计单字符确定性摊还 \(O(\log^5N\,\mathrm{polyloglog}\,N)\)，块操作多一重对数。各结构的精确适用范围见专题。 |
| [最小文法（SGP）](smallest-grammar-approximation/README.md) | 确定性线性时间 \(O(R/\log R)\) 近似（\(R=1+\lceil\log_2(n/g)\rceil\)）。 |
| [动态 LZ77](dynamic-lz77/README.md) | 确定性最坏 \(\widetilde O(n^{2/3})\) 单字符更新、多对数查询、\(\widetilde O(z+1)\) 字空间。 |
| [BBWT](bbwt/README.md) | 所有旋转的 run 数确定性 \(\widetilde O(n+d^{4/3})\)，另有三元可达性新特例。 |
| [动态子串长度及频率谱](dynamic-substring-profiles/README.md) | 确定性软平方根级更新；精确长度/频率统计和归一化指标。 |
| [虚拟片段与幂片段索引](virtual-fragment-index/README.md) | 不展开虚拟串即可查询后缀次序及输出敏感的 RLE-BWT、suffixient、LZ77。 |
| [动态不同回文串与频率统计](dynamic-palindromes/README.md) | 点编辑最坏 \(\log^{2+o(1)} n\)，全串数量常数查询；另有块编辑摊还 \(\log^{3+o(1)} n\) 版本。 |
| [完全动态最短覆盖串](dynamic-shortest-cover/README.md) | 单字符插删改，确定性最坏 \(\widetilde O(K)\) 更新，任意长 \(m\) 的当前子串查询 \(\widetilde O(1+m/K)\)，近线性空间；全部长度可用对数个等差数列表示。 |
| [动态最短低频子串](dynamic-rare-substrings/README.md) | 给定区间与任意 \(k\)，求最短覆盖该区间且全局出现次数至多 \(k\) 的子串，点编辑多对数、确定性最坏 \(\widetilde O(\sqrt n)\) 查询。 |
| [动态 BWT run 数](dynamic-bwt-runs/README.md) | 单字符及剪切粘贴，确定性最坏 \(\widetilde O(K+n/K)\)，常数 run 数查询、对数访问，近线性空间（不是压缩到 run 数空间）。 |
| [二进制字符串编辑距离询问恢复](edit-distance-oracle/README.md) | 长度上界 \(n\)，用 \(2n\) 次编辑距离询问恢复隐藏二进制串，询问串长度至多 \(\lfloor3n/2\rfloor\)。 |

各专题中有详细证明；SGP 和 LZ77 也附有实现或实验资料。

[返回首页](../README.md)
