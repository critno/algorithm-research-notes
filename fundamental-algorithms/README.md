# 基础算法、数论与代数

| 课题 | 主要成果 |
| --- | --- |
| [固定正特征的形式幂级数复合](power-series-composition/README.md) | 任意固定正特征的交换环上，确定性 \(O_{c,\varepsilon}(n\log^{7/6+\varepsilon}n)\) 时间、线性空间。（研究稿） |
| [积性函数的精确求和](multiplicative-function-summation/README.md) | 输入多项式指定素数幂，确定性 \(n^{o(1)}\) 精确求和；布尔电路规则与一般 \(\#\mathrm{CircuitSAT}\) 亚指数精确计数等价。 |
| [确定性素数枚举](prime-enumeration/README.md) | Word RAM 上前 \(k\) 个素数的 \(O(k)\) 时间算法，[预印本](https://arxiv.org/abs/2612.05929)。 |
| [确定性矩阵乘法检验](matrix-product-verification/README.md) | 实矩阵乘积验证的确定性算法，[预印本](https://arxiv.org/abs/2611.34814)。 |
| [数字自动机与布尔电路限制的素数计数](prime-digit-counting/README.md) | \(b=\log N\)，显式 DFA 有 \(S\) 个状态，\(\log S=o(b)\) 时扣除读取描述的成本可在 \(N^{o(1)}\) 确定性精确统计接受的素数。 |
| [大光滑模数下的素数乘积与最小公倍数](prime-products/README.md) | 模数 \(M\) 的位长 \(O(\log N)\)、最大素因子 \(N^{o(1)}\) 时，确定性 \(N^{o(1)}\) 计算素数乘积、LCM 及单位部分的模值，无需提供分解。 |
| [光滑数的精确计数](smooth-counting/README.md) | 任意 \(y\)，确定性 \(N^{1/2+o(1)}\) 精确计数 \(\Psi(N,y)\)，小 \(y\) 与大 \(y\) 有更强参数界。 |
| [乘法表的不同数值计数](multiplication-table-counting/README.md) | \(M(n)=|\{ij:1\le i,j\le n\}|\)，计算全部 \(M(1),\ldots,M(n)\)，确定性 \(O(n^2\exp(-\sqrt{\ln n}\ln\ln n/100))\)，\(n^{1+o(1)}\) 字空间。 |
| [多重狄利克雷卷积的亚多项式求和](dirichlet-powers/README.md) | 固定模数下 \(k\) 重狄利克雷卷积（含广义约数函数）求和时间 \(2^{O(\log N/\sqrt{\log\log N})}+\operatorname{poly}(\log k,\log N)\)，另有统一增长参数界。 |
| [快速多项式和集合幂级数运算](fast-polynomial-and-set-series/README.md) | 确定性统一实际算法 \(O(n\log^{1/2+\varepsilon}n)\)，线性空间；区分已知电路界与程序构造。 |
| [真正实时的在线卷积](realtime-online-convolution/README.md) | 小素域 \(p\le\operatorname{poly}(\log n)\) word-RAM，每次输入后立即输出，确定性最坏 \(O((1+\log p)\exp(O(\sqrt{\log\log n})))\)，线性空间。 |

[返回首页](../README.md)