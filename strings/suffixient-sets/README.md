# 最小 suffixient set：紧的编辑敏感性与动态维护

## 摘要与主定理

\(\chi(T)\) 表示加唯一终止符的字符串的最小 suffixient set 大小；SRE 为后缀极大的右极大子串扩展字符串集合，而非特定位置选取。

- 对任意单字符插入、删除、替换或循环移位，\(\lvert\chi(T')-\chi(T)\rvert=O(\sqrt{n+1})\)，SRE 字符串集合的对称差同样为 \(O(\sqrt{n+1})\)，其中 \(n=\max(|T|,|T'|)\)。结合已有二元串下界达到 \(\Theta(\sqrt n)\)，解决原论文的加性敏感性猜想，不声称解决乘性猜想。
- 任意长度剪切再插入、一次复制再插入及其逆操作具有同样的紧加性敏感性。任意块替换 \(UXV\to UYV\) 则为 \(O(\sqrt n+|X|+|Y|)\)。
- 整数多项式字母表下，确定性数据结构的单字符及循环移位最坏更新为 \(\widetilde O(1+\min\{\sqrt{n+1},\chi_{\rm old}+\chi_{\rm new}\})\)，线性对数因子空间，大小 \(O(1)\) 查询，实际新增/消失 SRE 以原/新文本区间报告。基础最坏更新明确为 \(O(\sqrt{n+1}\log^6(n+2))\)。任意长剪切插入有软平方根动态版本；长复制的结果是固定母串独立查询，非反复动态复制索引。
- 小 \(\chi\) 的压缩空间版本继承随机压缩索引：期望 \(\widetilde O(\chi+1)\) 空间，单字符期望 \(\widetilde O(\chi_{\rm new}+1)\) 更新，不主张确定性或循环移位。

## 意义与证明

最小 suffixient set 是刻画文本压缩和子串扩展覆盖的度量。原猜想和已知下界来自 Fujimaru 等（arXiv:2506.05638v7）；我们将周期端点覆盖迁移为所有异色上下文 LCP 的不变性，从而不仅控制数值，还能维护实际集合。

- [紧加性敏感性主证明](SUFFIXIENT-TIGHT-ADDITIVE-EDIT-SENSITIVITY.md)；[块替换和下界补充](BLOCK-EDIT-AND-LOWER-PADDING.md)
- [任意长块移动和复制](SUFFIXIENT-BLOCK-MOVEMENT-DUPLICATION.md)
- [动态算法](SUFFIXIENT-FULLY-DYNAMIC-SQUARE-ROOT.md)、[最坏界加强](DYNAMIC-WORST-CASE-UPGRADE.md)、[自适应及压缩空间](DYNAMIC-ADAPTIVE-AND-COMPRESSED.md)
- [小规模复验](CHECK.js)、[动态复验](DYNAMIC-CHECK.js)

完整数学研究稿。域与前提、已知归功及尚未解决的乘性敏感性见证明。
