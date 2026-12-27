# 虚拟片段与重复幂字符串的压缩索引查询

## 摘要

预处理固定母串 \(T\)，查询给定 \(s\) 个任意重叠、重复、重排的母串片段 \(U_i\)，甚至二进制指数表示的幂
\[
X=U_1^{e_1}U_2^{e_2}\cdots U_s^{e_s}.
\]
不展开整个 \(X\) 即可进行以下精确查询：

| 查询 | 确定性时间（软 \(O\)） |
|---|---:|
| 后缀 rank / select | \(\widetilde O(s)\) |
| RLE-BWT | \(\widetilde O(s(r(X\$)+1))\) |
| 最小 suffixient set 与 SRE 区间 | \(\widetilde O(s(\chi(X)+1))\) |
| 自重叠贪心 LZ77 分解 | \(\widetilde O(s(z(X)+1))\) |

母串近线性预处理和空间；工作空间按查询时间计。指数和位置须能用相应 word 表示，对数因子含虚拟串长度 \(|X|\)，不能把它省略为仅 \(\log |T|\)。纯静态 LCE 的简化版本以 \(s^2\) 替代 \(s\)。

OMv 条件下，若近线性预处理后同时有每次 \(s\) 片段描述准备软 \(O(s^{2-\varepsilon})\) 与后缀 rank/select 软 \(O(s^{1-\varepsilon})\)，将反驳 OMv；不是无条件下界，也不是 BWT 输出时间乘积下界。

## 证明与重要性

[任意片段主证明](VIRTUAL-FRAGMENT-SUFFIX-QUERIES.md)；[二进制幂、LZ77 与 OMv 补充](POWER-FRAGMENTS-LZ-OMV.md)。单片段 BWT 索引已有 SODA 2015 等先前结果，我们新增的是任意片段拼接、重复幂及其输出敏感接口，特别适用于压缩文本与虚拟复制查询。
