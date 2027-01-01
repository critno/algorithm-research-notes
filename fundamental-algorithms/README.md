# 基础算法、数论与代数

- **[多项式乘法的严格半对数界](fast-polynomial-and-set-series/strict-half-log/README.md)**：特征零或 \(p>(1+\log n)^C\) 时，统一确定性 \(O(n\sqrt{\log n})\) 域运算及地址操作；显式字大小模数由 CRT 获得同样 word-RAM 时间，保守空间 \(O(n\sqrt{\log n})\)。

这里收集数论计数、多项式与幂级数运算、卷积等基本问题上的结果。很多问题看似简单，比如数一数某类素数有多少个，但要做到精确且远快于逐个枚举，并不容易。

- **[固定正特征的形式幂级数复合](power-series-composition/README.md)**：给定两个形式幂级数，求复合结果的前 \(n\) 项。在任意固定正特征的交换环上，算法为确定性 \(O_{c,\varepsilon}(n\log^{7/6+\varepsilon}n)\) 时间、线性空间。（研究稿）
- **[积性函数的精确与近似求和](multiplicative-function-summation/README.md)**：素数幂值由输入整系数多项式给出，且描述长度、次数与系数位长均为 \(\operatorname{poly}(\log n)\) 时，确定性精确求和为 \(n^{o(1)}\)；非负函数还有无条件 FPRAS（关于 \(\log n\) 的多项式时间），带符号函数则保证按绝对质量归一的加性误差。一般布尔电路的精确求和仍与 \(\#\mathrm{CircuitSAT}\) 的亚指数计数等价。
- **[区间限制下矩阵秩与行列式精确计数](matrix-rank-determinant-counting/README.md)**：每个矩阵元素可独立取整数区间，模素数秩分布与模素数幂行列式余数区间计数为 \(2^{O(k^2b/\sqrt{\log b})}\) 位时间（省略多项式因子，维数 \(k\le b^{O(1)}\)，\(b\) 是模数位长）。依赖 Ni 计数网络。
- **[确定性素数枚举](prime-enumeration/README.md)**：在 Word RAM 上输出前 \(k\) 个素数，时间为 \(O(k)\)。[预印本](https://arxiv.org/abs/2612.05929)
- **[确定性矩阵乘法检验](matrix-product-verification/README.md)**：给定实矩阵，检验其乘积是否正确，给出确定性算法。[预印本](https://arxiv.org/abs/2611.34814)
- **[数字自动机与布尔电路限制的素数计数](prime-digit-counting/README.md)**：统计数位满足某种约束的素数个数，例如十进制写法中不含数字 7 的素数。设 \(b=\log N\)，约束由有 \(S\) 个状态的显式 DFA 给出。当 \(\log S=o(b)\) 时，扣除读取描述的成本，可以在 \(N^{o(1)}\) 时间内确定性地精确统计被接受的素数。
- **[大光滑模数下的素数乘积与最小公倍数](prime-products/README.md)**：当模数 \(M\) 的位长为 \(O(\log N)\)、最大素因子为 \(N^{o(1)}\) 时，可以确定性地在 \(N^{o(1)}\) 时间内算出素数乘积、LCM 及单位部分对 \(M\) 的模值，不需要提供模数的分解。
- **[光滑数的精确计数](smooth-counting/README.md)**：\(\Psi(N,y)\) 表示不超过 \(N\)、且所有素因子都不超过 \(y\) 的正整数个数。对任意 \(y\)，可以确定性地在 \(N^{1/2+o(1)}\) 时间内精确计算 \(\Psi(N,y)\)；\(y\) 较小或较大时有更强的参数界。
- **[乘法表的不同数值计数](multiplication-table-counting/README.md)**：\(n\times n\) 乘法表中不同的数值个数记为 \(M(n)=|\{ij:1\le i,j\le n\}|\)。计算全部 \(M(1),\ldots,M(n)\) 的时间为确定性 \(O(n^2\exp(-\sqrt{\ln n}\ln\ln n/100))\)，空间为 \(n^{1+o(1)}\) 字。
- **[多重狄利克雷卷积的亚多项式求和](dirichlet-powers/README.md)**：在固定模数下，对 \(k\) 重狄利克雷卷积（包括广义约数函数）求和，时间为 \(2^{O(\log N/\sqrt{\log\log N})}+\operatorname{poly}(\log k,\log N)\)；另有统一的增长参数界。
- **[带符号稀疏多项式的精确乘除](sparse-polynomial-arithmetic/README.md)**：显式有理系数、精确有序域算术模型下，按实际输出稀疏度确定性计费，允许抵消。
- **[变量次数多项式的精确 floor sum](polynomial-floor-sum/README.md)**：设数值范围位长为 \(b\)、多项式次数为 \(d\)，精确 Turing 时间 \(2^{O(b\sqrt{d+1}/\sqrt{\log b})}\operatorname{poly}(A+b)\)，其中 \(A\) 为系数输入长度；依赖 Ni 计数引擎。
- **[Euler 变换与积性函数求和](multiplicative-function-summation/euler-transform/README.md)**：最终非负 Euler 指数子类，时间 \(2^{O(b/(\log b)^{1/(2s)})}\operatorname{poly}(b)\)，不取代原更广模型。
- **[快速多项式和集合幂级数运算](fast-polynomial-and-set-series/README.md)**：确定性统一实际算法，时间为 \(O(n\log^{1/2+\varepsilon}n)\)，空间为线性。专题中区分了已知的电路界与程序构造。
- **[正特征环上的多项式乘法与 Taylor 平移](positive-characteristic-ring-arithmetic/README.md)**：系数环可以含零因子、幂零元，甚至不交换。对固定正特征 \(c\)，乘法与中心平移均为确定性 \(O_{c,\varepsilon}(n\log^{1/2+\varepsilon}n)\) 环运算、线性空间，不要求输入系数可逆。
- **[有限域上的多项式根积与插值](dense-finite-field-polynomial-arithmetic/README.md)**：任意有限域，域大小 \(q=\Theta(n)\) 时，从 \(n\) 个根（允许重复）恢复系数与任意互异点插值均达到确定性 \(O_\varepsilon(n\log^{1/2+\varepsilon}n)\) word-RAM 时间。利用加法群卷积计算乘法群的指数和，省掉乘积树的额外一层对数。
- **[真正实时的在线卷积](realtime-online-convolution/README.md)**：每读入一个输入，就要立即输出下一个卷积系数。在小素域 \(p\le\operatorname{poly}(\log n)\) 的 word-RAM 上，每步时间为确定性最坏 \(O((1+\log p)\exp(O(\sqrt{\log\log n})))\)，空间为线性。

[返回首页](../README.md)
