# 全动态任意模式的编辑距离出现计数

[详细中文导读：例子、关键想法与复杂度](GUIDE-cn.md)

在长度不超过 \(N\) 的字符串中任意单字符插删改。查询给出非空模式 \(P\) 的内部或不可变字符串句柄、起点集合区间 \(I\)，统计有多少不同的 \(i\in I\) 存在某个终点 \(j\)，使 \(\operatorname{ed}(P,T[i:j])\le k\)。同一起点有多个匹配终点或编辑方案也只计一次；重叠起点分别计数。

固定 \(k\)，设模式长 \(m\)，可选参数 \(K\)：

- 确定性最坏 \(\widetilde O_k(K+1)\) 单字符更新；
- \(m\le K\) 时多对数查询，与匹配数及终点数无关；
- \(m>K\) 时最坏 \(\widetilde O_k(1+|I_{\mathrm{feasible}}|/m)\) 查询；
- 近线性初始化和空间 \(\widetilde O_k(N+1)\)。

取 \(K\approx\sqrt N\) 得到平衡的根号级最坏界。隐藏的对数指数可达 \(O(4^k)\)，不主张对增长的 \(k\) 同样高效。显式模式的读取和句柄构造另计。依赖精确动态字符串的确定性最坏多对数句柄、LCE、IPM 和稳定顺序接口。

相对 [Hamming 版本](../dynamic-hamming-occurrences/README.md)，最关键的难点是第一次编辑可以是替换、插入或删除，这三种方案并不互斥，直接把计数相加会出现重复。证明用带权多约束前缀计数和容斥处理重复，随后复用 Hamming 版本的动态维护；长模式采用 [CKW PILLAR 匹配算法](https://arxiv.org/abs/2004.08350) Main Theorem 9 的紧凑表示。

- [完整证明](PROOF.md)
- [静态计数复验](dynamic-edit-count-test.py)、[动态复验](dynamic-edit-epoch-test.py)
- [静态测试结果](dynamic-edit-count-test.log)、[动态测试结果](dynamic-edit-epoch-test.log)、[移至仓库目录后的复验](RELOCATED.log)

参考程序验证编辑距离前缀恒等式、容斥和不同起点计数，不是完整的快速动态字符串接口实现。
