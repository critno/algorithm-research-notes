# 一般实权完美匹配：批量发现 laminar 支撑

[完整主证明](EXPOSURE-CREDITS-BATCHED-LAMINAR-DISCOVERY.md) · [独立小图检查](check_batched_discovery.py)

任意实费用，不预给奇集或最优支撑。参数 K 控制 O(1+n/K) 轮线性规模的整数容量实费用流和无权一般匹配调用，以及 O(1+K) 次传统带权 blossom 搜索。如果两项调用均采用确定性几乎线性实现，得 N^(3/2+o(1))；只把无权匹配换成经典确定性算法，得 N^(7/4+o(1))。数学证明稿分别给出外层计费和准确的调用条件。尚非一般图近线性算法。