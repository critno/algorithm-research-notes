# 有限证书与复现实验

本目录检查[完整证明](../PROOF.md)中的有限基例和两道接缝。原始核验代码和证书都保持逐字节一致。

## 运行检查

需要 Python 3.10+，只使用标准库：

~~~sh
python3 verify_base.py
python3 check_double_ladder.py
~~~

- 第一项检查 8 种定向核、23,472 项要求、14,315 条完整路径和 988,440 次严格换边。
- 第二项检查 899 个带标记的圆梯实例。

具体输出见 [verification.txt](verification.txt)。

## 重建证书（可选）

需要 C++17：

~~~sh
g++ -std=c++17 -O3 -Wall -Wextra make_base.cpp -o make_base
./make_base > rebuilt.txt 2> rebuilt.log
gzip -cd base_certificates.gz | cmp - rebuilt.txt
~~~

最后一行把重新生成的证书与仓库中的压缩证书逐字节比较。

## 文件校验

[SHA256SUMS](../SHA256SUMS) 记录了本次纳入仓库的原始文件摘要。在上级目录运行 sha256sum -c SHA256SUMS 即可校验。
