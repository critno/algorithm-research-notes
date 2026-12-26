# 有限证书与复现实验

对应 [完整证明](../PROOF.md) 的有限基例与两道接缝验证。原始核验代码和证书保持逐字节一致。

Python 3.10+，仅使用标准库：

~~~sh
python3 verify_base.py
python3 check_double_ladder.py
~~~

第一项验证 8 种定向核、23,472 项要求、14,315 条完整路径和 988,440 次严格换边。第二项验证 899 个带标记圆梯实例。具体输出见 [verification.txt](verification.txt)。

可选重建证书（C++17）：

~~~sh
g++ -std=c++17 -O3 -Wall -Wextra make_base.cpp -o make_base
./make_base > rebuilt.txt 2> rebuilt.log
gzip -cd base_certificates.gz | cmp - rebuilt.txt
~~~

[SHA256SUMS](../SHA256SUMS) 记录本次纳入仓库的原始文件摘要，可在上级目录运行 sha256sum -c SHA256SUMS。
