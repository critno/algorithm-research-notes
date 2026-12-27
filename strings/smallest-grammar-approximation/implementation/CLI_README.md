# 可直接使用的普通 SLP 压缩原型（最终版）

推荐：sgp_fastpath_certified.cpp（GCC/Clang C++17，编译后在 Windows 可直接运行）。
Windows MinGW 编译：

    g++ -std=c++17 -O2 sgp_fastpath_certified.cpp -o sgp_fastpath_certified.exe -lpsapi

Linux GCC/Clang 去掉 -lpsapi 即可（源码使用 GCC/Clang 的 __int128 和 bits/stdc++.h）。
用法：

    sgp_fastpath_certified.exe --compress-fast input.txt output.slp
    sgp_fastpath_certified.exe --compress input.txt output.slp
    sgp_fastpath_certified.exe --decompress output.slp restored.txt
    sgp_fastpath_certified.exe --certificate-bench 100000

--compress-fast 先构造经过精确调优的 intrusive RePair + RHS postprocess，测实际普通 RHS 数。使用确定性的 k-gram lower-bound certificate（k=1,2,4,...,64，逐步停止）；若过阈值，不需要计算 LZ77。若不过则计算精确 LZ77 z，重新检查并尝试多个宏/parirun 候选。--compress 会比较完整小组合，取实际 RHS 最小者。它们不是完整理论 ensemble 的实现；certificate_kind=uncertified 时明确只返回启发式结果。程序原型限单文件 100,000,000 bytes（内存和 32-bit 索引限制）；支持任意 bytes，包括空文件和单字节。

输出为普通 SLP：SGP1 魔数，ULEB128 的原始长度、终结符表大小、非终结符数和根，其余为拓扑顺序 RHS 长度/符号 ID；没有幂 primitive。所有构造候选在输出前精确展开比对原输入。--decompress 检验引用拓扑约束及长度，不需要原文本。

## 为什么 measured certificate 有数学意义？

设 d_k 是不同长度 k 子串数。沿最优 SLP 推导树下降到某个首次被子串跨越的 RHS 边界；每个固定规则内的相邻边界至多 k 个相对起点，因此 d_k≤kg（k=1 时不同终结符数也≤g）。任选有限 k 的 x=max d_k/k≤g；overlapping LZ77 计数 z 同样≤g。

程序完全整数地取 r_x=1+ceil(log₂(n/x)), h_x=ceil(log₂(2+r_x))，阈值 floor(8 x r_x /h_x)。若实际 ordinary RHS 小于等于阈值，则立即有目标 O(gR/log(2+R)) 大小保证。证明：记 R=1+log₂(n/g), t=log₂(g/x)≥0，则 r_x≤R+t+1，h_x≥log₂(2+R)，因而与 gR/log₂(2+R) 的比值至多 2^(−t)(2+t)≤2。常数 8 是实用 certificate 阈值，不是完整理论算法的巨大保守常数。若证书失败，完整理论仍有 ensemble fallback，但该 fallback 未实现于此原型。

## 最后测试

100k synthetic 七类：不计算 LZ 的 distinct_substrings certificate 通过 5/7（period127、Fibonacci、mutated copy、nested copy、random DNA）；runs 和 Thue–Morse 退回 LZ。数据见 DELTA-CERTIFICATE-100K.csv。

真实生成文档：
- 110,902-byte proof corpus：最终 tuned RePair 27,282 RHS，55,895 encoded bytes。只用 k=4 的 d_k/k=19016/4 通过证书，无 LZ77，64.4ms end-to-end（读取、构造、验证、序列化）。SHA256 恰好等于原文。
- 264,812-byte combined proof corpus：51,987 RHS，107,362 encoded bytes，k=4 lower bound 29337/4 通过，无 LZ77，180.9ms，SHA256 恰好等于原文。
- Empty canonical binary 8 bytes；single byte 0xFF binary 10 bytes、ordinary RHS certificate=1，均精确 roundtrip。

单次本机实测，非理论运行时间证明。独立 tuned RePair 参考在 1M synthetic 上对原 lazy pair-reference 整个语法序列完全相同且 Median3 构造约 82–245ms vs 1.54–2.45s（独立参考基准），单独进程 peak working set 57.1MiB vs 101.1MiB。不得把宏原型声称为更快或质量更好于这个调优 RePair：在已有七类合成数据 RePair-post 的 grammar RHS 普遍更小。理论新意是 SGP 的确定性最坏大小近似比，不是替换所有工业级 RePair。

本目录提供源码与合成数据表。完整数学证明见上一级 latest-approximation；本 CLI 不声称实现完整 ensemble。所有测试使用自己生成的公开风格证明/合成内容，未访问用户私密文本。

