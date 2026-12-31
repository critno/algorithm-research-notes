# 字符串算法与压缩

这里的问题大多围绕两件事。一是字符串可以被编辑，要在每次编辑后快速维护压缩表示或统计量，而不是整串重算。二是为字符串找到尽量小的压缩表示，或者在压缩形式上直接回答查询。

## 核心研究

- **[动态经典字符串统一结构](dynamic-classical-strings/README.md)**：AC 自动机、SAM、CDAWG、Lyndon 分解、不同子串与重复串，都用同一套上下文、字符串顺序和周期结构来处理。隐式自动机的统计在单字符修改下为确定性摊还 \(O(\log^5N\,\mathrm{polyloglog}\,N)\)，块操作多一重对数。各结构的精确适用范围见专题。
- **[最小文法（SGP）](smallest-grammar-approximation/README.md)**：寻找能生成给定字符串的最小文法，这是一种压缩方式。本结果是确定性线性时间的 \(O(R/\log R)\) 近似，其中 \(R=1+\lceil\log_2(n/g)\rceil\)，\(g\) 为最优文法大小。
- **[动态 LZ77](dynamic-lz77/README.md)**：字符串支持单字符编辑，维护它的 LZ77 分解。单字符更新为确定性最坏 \(\widetilde O(n^{2/3})\)，查询为多对数时间，空间为 \(\widetilde O(z+1)\) 字。
- **[BBWT](bbwt/README.md)**：对所有旋转计算 run 数，时间为确定性 \(\widetilde O(n+d^{4/3})\)；另有三元可达性的新特例。
- **[动态子串长度及频率谱](dynamic-substring-profiles/README.md)**：字符串可编辑，维护子串按长度和按出现频率的统计。更新为确定性软平方根级时间，支持精确的长度、频率统计和归一化指标。
- **[虚拟片段与幂片段索引](virtual-fragment-index/README.md)**：不必展开虚拟串，就能查询后缀次序，并以输出敏感的方式得到 RLE-BWT、suffixient 与 LZ77。
- **[动态不同回文串与频率统计](dynamic-palindromes/README.md)**：字符串可编辑，统计本质不同的回文子串及其频率。点编辑为最坏 \(\log^{2+o(1)} n\)，全串回文数量为常数时间查询；另有块编辑摊还 \(\log^{3+o(1)} n\) 的版本。
- **[完全动态最短覆盖串](dynamic-shortest-cover/README.md)**：如果字符串的每个位置都落在子串 \(C\) 的某次出现之内，就说 \(C\) 覆盖了它，例如 `aba` 覆盖 `abaaba`。本结果支持单字符插入、删除和修改，更新为确定性最坏 \(\widetilde O(K)\)；对当前串中任意长为 \(m\) 的子串，查询为 \(\widetilde O(1+m/K)\)，空间近线性。全部覆盖长度可以用对数个等差数列表示。
- **[动态任意模式编辑距离出现计数](dynamic-edit-occurrences/README.md)**：固定编辑距离阈值 \(k\)，任选模式与起点区间，精确统计不同匹配起点；确定性根号级最坏更新和查询，短模式可多对数查询。
- **[动态任意模式 Hamming 出现计数](dynamic-hamming-occurrences/README.md)**：固定失配数 \(k\)，任意单字符编辑与任意起点区间查询，确定性最坏 \(\widetilde O_k(K)\) 更新、短模式多对数查询，长模式按起点区间长度与模式长度的比例计费。
- **[动态最短低频子串](dynamic-rare-substrings/README.md)**：给定一个区间和任意 \(k\)，求覆盖该区间、且在全串中出现次数至多 \(k\) 的最短子串。点编辑为多对数时间，查询为确定性最坏 \(\widetilde O(\sqrt n)\)。
- **[动态 BWT run 数](dynamic-bwt-runs/README.md)**：支持单字符编辑及剪切粘贴，时间为确定性最坏 \(\widetilde O(K+n/K)\)。run 数查询为常数时间，访问为对数时间，空间近线性（不是压缩到 run 数级别的空间）。
- **[二进制字符串编辑距离询问恢复](edit-distance-oracle/README.md)**：藏起一个长度至多 \(n\) 的二进制串，每次可以询问它与某个串的编辑距离。用 \(2n\) 次询问就能恢复这个串，询问串的长度至多 \(\lfloor3n/2\rfloor\)。

各专题中有详细证明；SGP 和 LZ77 还附有实现或实验资料。

[返回首页](../README.md)
