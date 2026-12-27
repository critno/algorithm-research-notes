# 动态经典字符串结构：AC、SAM、CDAWG、Lyndon 与重复统计

本目录围绕统一的子串上下文、顺序和压缩表示组织结果。此前分别维护的 Lyndon 分解、CDAWG 编辑敏感性、不同子串和重复查询均保留原证明、版本及实验；统一接口在此另设一份完整证明，不再把同一底层技术拆成多个顶层项目。

## 最新主要结果

令 \(N\) 为已知文本长度上界，字母表为 \(N\) 的多项式规模整数宇宙。

- **统一双侧上下文统计与隐式自动机导航**：[证明入口](unified-automata/README.md)。任意单字符插入、删除、替换以确定性摊还 \(O(\log^5 N\,\mathrm{polyloglog}\,N)\) 维护双侧扩展统计及 CDAWG 弧数；块复制、剪切、删除、插入和区间赋值为 \(O(\log^6 N\,\mathrm{polyloglog}\,N)\)。全局统计查询 \(O(1)\)；对给定显式内部模式，出现与证人查询 \(O(\log^2 N\,\mathrm{polyloglog}\,N)\)，SAM 投影、转移和 CDAWG 压缩弧导航 \(O(\log^3 N\,\mathrm{polyloglog}\,N)\)。这是**隐式**导航和统计，不维持全体显式自动机弧或任意 colex 顺序。完整研究证明依赖同目录底层引理；非独立第三方审查结论。
- **动态 Lyndon 分解**：[专题](dynamic-lyndon-factorization/README.md)。固定容量模型下，确定性最坏 \(\log^{2+o(1)} N\) 更新及相应内部查询；精确计数、最长因子等不同接口的约束见原稿。
- **动态不同子串总数**：[专题](dynamic-distinct-substrings/README.md)。单字符确定性摊还 \(O(\log^5 N\,\mathrm{polyloglog}\,N)\)，块操作 \(O(\log^6 N\,\mathrm{polyloglog}\,N)\)，总数 \(O(1)\)；另有文法/LZ 压缩空间版本。完整长度谱和频率谱另见 [动态字符串谱](../dynamic-substring-profiles/README.md)。
- **动态重复串**：[专题](dynamic-internal-repetition/README.md)。内部不同平方串及各种相关重复查询有确定性软 \(O(N^{1/3})\) 更新/查询和相应条件下界；全局重复统计的 polylog 更新模型不同，不混淆。各查询条件、见证及 prior 见原稿。
- **CDAWG 编辑敏感性**：[专题](cdawg-edit-sensitivity/README.md)。任意 \(k\) 次编辑的边数 \(O(k^2 e(T))\) 上界及二元构造的近二次下界；区别于上述动态导航。

- **前缀链、Border 与动态字典匹配**：[专题](internal-prefix-dictionary-queries/README.md)。将 KMP 前缀匹配、AC 输出与后缀树上下文结合；静态内部 Hook / 前缀分解最坏 \(O(\log^2 n)\) 查询，前缀链布尔计数及一般动态字典的更强限制分别说明。

原各成果按主题保留，不以同一算法的变体或中间引理重复计为新主定理。
