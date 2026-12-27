# 动态不同子串长度谱与出现次数谱

令 \(d_{k,\ge q}(T)\) 为当前文本中出现至少 \(q\) 次的不同长度 \(k\) 子串个数（允许重叠），\(d_k=d_{k,\ge1}\)，\(\delta=\max_k d_k/k\)。

- **完整长度谱**：确定性最坏 \(\widetilde O(\sqrt{n+1})\) 单字符插删替、循环移位及任意长剪切插入更新；\(\widetilde O(n)\) 预处理/空间，polylog 单个 \(d_k\) 与精确 \(\delta\) 查询。固定母串的一次长复制查询有同样软平方根界；不声称任意重复动态复制。
- **频率约束谱**：对固定 \(q\)，确定性最坏 \(\widetilde O(q\sqrt{n+1})\) 更新，polylog \(d_{k,\ge q}\) 查询，\(\widetilde O(n+1)\) 空间；可维护精确 \(\max_k d_{k,\ge q}/k\) 及至少出现 \(q\) 次的不同子串总数。通过阈值 \(q+1\) 得恰好 \(q\) 次的计数。同时维护 \(q\le Q\) 时，更新 \(\widetilde O(Q^2\sqrt n)\)、空间 \(\widetilde O(Qn)\)。这一结论不覆盖长复制操作。
- 对虚拟片段/幂片段串，长度谱可以由其 BWT run 参数隐式表示，软 \(O(s(r+1))\) 时间，见 [虚拟片段索引](../virtual-fragment-index/README.md)。

[长度谱完整证明](DYNAMIC-SUBSTRING-LENGTH-PROFILE.md)；[出现次数阈值完整证明](DYNAMIC-FREQUENCY-CONSTRAINED-LENGTH-PROFILE.md)。底层端点覆盖及动态接口参见 [Suffixient 研究](../../others/suffixient-sets/README.md)。

这里新增的是精确的任意长度谱及频率谱，不是更快的不同子串总数：后者已有 [polylog 更新](../dynamic-classical-strings/dynamic-distinct-substrings/README.md)。静态 irreducible-PLCP 压缩长度谱的先前结果也在主证明中归功。
