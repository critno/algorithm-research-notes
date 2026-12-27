# Algebraic Hopcroft on an implicit curve, found from moments

## 中文摘要

平面 Hopcroft 问题：给定 n 个实坐标点与 m 条实系数直线，判断是否存在点在线上。若所有点位于低次代数曲线 F=0 上，不需要参数化：把全部直线方程之积在 F 模下计算，保持每个中间多项式的 y 次数很低，再批量求值得到答案。若曲线没给出，则利用实数平方和的 Hankel 矩阵核及快速多项式矩阵逼近基找曲线，而不枚举所有点对。若 n=m、最低可检测次数 d=O(n^{1/3-δ})，确定性实数域运算复杂度为 Õ(nd)，严格优于 n^{4/3}。一般位置的点集通常只能找到 Θ(√n) 次曲线，所以这不是一般 Hopcroft 的指数突破。

## 1. Exact model and statements

All arithmetic and comparisons are exact, in the uniform real field RAM. Input lines have nonzero affine-linear equations. We use standard quasi-linear univariate polynomial arithmetic over an arbitrary field (e.g. Cantor–Kaltofen), and standard product-tree multipoint evaluation, allowing repeated abscissae. The notation Õ suppresses logarithms. The empty incidence problem can be answered immediately; below n,m,d≥1.

**Theorem 1.** If a nonzero supplied real polynomial F, of total degree d, vanishes at all n input points, incidence with m input lines is decidable deterministically in Õ((n+m)d+d²) field operations. The answer can include one witness incidence at an additional O(m) cost. No rational parametrization, smoothness, irreducibility, generic-position assumption, or polynomial root extraction is required.

**Theorem 2.** Given n points and d≥1, in Õ(nd+d^{ω+1}) field operations one can either find a nonzero polynomial of individual x and y degrees at most d that vanishes at all points, or certify there is none. Here ω is any admissible matrix multiplication exponent; classical ω=3 suffices. Consequently, if there exists a vanishing polynomial of total degree ≤d, Theorem 1 applies to the returned polynomial (degree ≤2d) with total cost Õ((n+m)d+d^{ω+1}). Even if total degree ≤d does not exist, a polynomial of bidegree (d,d) may be returned and is equally valid for the algorithm.

Both theorems hold under the dual condition on the line parameter points. For nonvertical lines y=a x+b, map to dual points (a,b), and map an original point (x,y) to the dual line b=y−x a. Vertical original lines can be tested separately by sorting point x-coordinates. This chart is enough for the stated dual result.

For balanced n=m=N, classical ω=3 and d=O(N^{1/3−δ}) give Õ(N^{4/3−δ}) time. If d is not known, repeatedly double from 1, stopping at a predetermined threshold and using the unrestricted O(N^{4/3}) algorithm of Chan–Zheng if no curve is found. The total successful-case cost is within logarithms of that of the first successful d.

## 2. Normal form and modular product

Write F_d for the nonzero highest homogeneous part. At least one of the d+1 integers t=0,...,d satisfies F_d(t,1)≠0, since F_d(t,1) is a nonzero univariate polynomial of degree ≤d. Find one by multipoint evaluation. Make the coordinate change x=x'+t y', y=y'. Its invertibility preserves incidence. The coefficient of y'^d becomes the nonzero constant F_d(t,1). Divide by this constant. The shear costs Õ(d²), not cubic time: separately write each homogeneous slice as y^j f_j(x/y), and compute the univariate Taylor shift f_j(X+t) by fast polynomial arithmetic. All input points and lines are transformed in O(n+m). Omit primes below.

Now F=y^d+∑_{j<d}f_j(x)y^j, deg f_j≤d−j. Because F is monic in y, division in R[x][y] has a unique remainder of y-degree <d.

For each affine line L_i, compute the product of all L_i modulo F, using a balanced binary subproduct tree. At a node with g≥1 factors, the remainder has y-degree <d and total degree≤g: replacing y^d by −∑f_j y^j never increases total degree. Thus dense storage needs O(min(g²,dg)) entries (with the usual harmless +1 in degree dimensions). A product of two children can be computed in Õ(min(g²,dg)) by Kronecker substitution (choose x-coordinate stride larger than the maximum x-degree of the product to prevent coefficient overlap).

For g<d, reduction does nothing. For g≥d, let H be the raw product, D=deg_y H≤min(2d−2,g). If D<d, again no reduction. Otherwise define
  A(x,z)=z^dF(x,1/z)=1+∑_{h=1}^d f_{d-h}(x)z^h.
Compute its inverse modulo z^d once by Newton iteration. Each coefficient of z^h has x-degree at most h by the triangular inverse recurrence. Hence this inverse costs Õ(d²). Let Hhat=z^D H(x,1/z). The reversed quotient of H divided by F is
  Qhat = Hhat A^{-1} mod z^{D-d+1}.
Indeed reversing the identity H=QF+R makes its remainder term divisible by z^{D-d+1}. The coefficient of z^k in Hhat has x-degree≤g−D+k; multiplying by inverse coefficients preserves the same bound. Reverse back to obtain Q, then form H−QF. All polynomial arrays in the operation have y dimension O(d), x dimension O(g+d)=O(g), and fast convolutions therefore cost Õ(dg). This argument also covers F or H with missing coefficient terms. A zero product can immediately remain zero (and proves incidence if n>0).

Each subproduct level has ∑g≤m. Hence total time for this computation is Õ(md+d²); the logarithm of m is absorbed. If m<d the product itself has O(m²) coefficients and no reduction is required. Degree bounds include d=1, in which case y-remainders have degree zero and lines are reduced initially by substitution in O(1) time per line. For all d≥1, a leaf can similarly reduce if necessary.

The final remainder is R(x,y)=∑_{j=0}^{d−1}r_j(x)y^j, with total degree≤m. Use univariate multipoint evaluation of each r_j at all n x-coordinates, and Horner evaluation at each y-coordinate. The cost is Õ(d(n+m)). At every input point p we have F(p)=0 and thus R(p)=∏L_i(p). Since a field has no zero divisors, R(p)=0 exactly when some original line passes through p. Testing all evaluations decides the incidence problem, with an optional scan of all lines to recover one witness. This proves Theorem 1.

## 3. Discovering a vanishing curve deterministically

The challenge is to avoid forming the full n × (d+1)² Vandermonde evaluation matrix V. Its columns are the rectangular monomials x^a y^b, 0≤a,b≤d. Let
  M_{u,v}=∑_{i=1}^n x_i^u y_i^v, 0≤u,v≤2d.
For a coefficient vector c indexed by monomials, its Gram matrix has entries
  G_{(a,b),(c,e)}=M_{a+c,b+e}.
In the real field G=V^T V gives ker(G)=ker(V): if G c=0 then 0=c^T G c=∑F_c(p_i)^2, so each evaluation vanishes. Thus no random projection or genericity assumptions are needed for this step.

### 3.1 Moment computation

For each v=0,...,2d compute
  S_v(z)=∑_i y_i^v/(1−x_i z) mod z^{2d+1}.
Its coefficient of z^u is exactly M_{u,v}. The values y_i^v are updated successively in O(n) per v. A binary rational-function sum tree computes the numerator N_v and denominator P with total degree ≤n, using quasi-linear polynomial arithmetic at each level; the denominators are shared across v and may be precomputed. The constant coefficient of P is 1, so invert P modulo z^{2d+1} and multiply by N_v. Cost Õ(n+d) per v, and Õ(nd+d²) total. Repeated x-coordinates or zero x-values pose no issue.

### 3.2 Structured Hankel kernel via an approximant basis

Define H_s(z)=∑_{j=0}^{2d}M_{s,j}z^j and the (d+1) × (d+1) polynomial matrix A by A_{u,a}=H_{u+a}(z), for u,a=0,...,d.

For an unknown vector c_{a,b}, define f_a(z)=∑_{b=0}^d c_{a,b} z^{d-b}. The coefficient of z^{d+v} in (Af)_u is ∑_{a,b}M_{u+a,v+b}c_{a,b}; this is precisely the Gram equation indexed (u,v). Therefore Gc=0 iff the coefficient interval d,...,2d of Af vanishes in every position. Equivalently, there is a polynomial vector q of individual degree <d for which
  Af−q ≡ 0 mod z^{2d+1}.

Compute a shifted minimal approximant basis of the row relation module for the 2(d+1) × (d+1) matrix [A | −I]^T (the transpose includes A^T, which also equals A), of uniform order 2d+1. Use shift vector zero on the first d+1 coordinates (f), one on the last d+1 coordinates (q). A relation row then has shifted degree≤d exactly if it satisfies the required bounds on f and q.

A shifted-row-reduced basis has the predictable-degree property: the smallest shifted degree of any nonzero polynomial combination is at least the minimum shifted degree among basis rows. Consequently, a qualifying vector exists iff at least one basis row has shifted degree≤d. A nonzero qualifying vector cannot have f=0, since q would be divisible by z^{2d+1} with degree<d. Recover the nonzero c by reversing each f_a.

For the deterministic shifted interpolation-basis algorithm of Jeannerod–Neiger–Schost–Villard [2], order sum σ=(d+1)(2d+1)=Θ(d²), number of input relation components r=2(d+1)=Θ(d), shift minimum 0 and shift sum d+1. The complexity bound Õ(r^{ω−1}(σ+sum shift)) is Õ(d^{ω+1}) field operations. To interpret the approximation problem as the general interpolation module, the order constraints are multiplication on a direct sum of truncated polynomial algebras R[z]/(z^{2d+1}); each is a Jordan shift. Filling the repeated polynomial matrix A explicitly takes O(d³), within this bound. The method works over any field, but the preceding Gram-nullspace argument specifically uses a formally real field (such as R). This proves Theorem 2.

## 4. Generic-input limitations

These are algorithmic bottlenecks, not Hopcroft lower bounds.

* Generic point sets impose independent constraints on monomials until dimension reaches n. A rectangular degree-d polynomial then requires about d≥√n, and a total-degree polynomial also requires degree Θ(√n). Thus the curve theorem cannot handle general inputs in sub-n^{4/3} time by direct generic interpolation.
* Expanding g line factors gives O(g²) coefficients. Even a hypothetical ideal arbitrary-real bivariate multipoint evaluator taking Õ(g²+n) per block gives a block-product strategy costing Õ(mg+mn/g), minimized near g=√n for m=n, i.e. Õ(n^{3/2}). Taking a generic univariate interpolant of the point coordinates and multiplying all the line residuals in the quotient by ∏(x−x_i) has the same explicit intermediate array crossover. A better generic algorithm must exploit the compressed product representation without materializing all these coefficients or all n evaluations per block.
* Finite-field point-line incidences can exploit Fermat powers and finite-grid transforms, but there is no field homomorphism from opaque arbitrary real inputs to finite characteristic. Modular tests for integer input are a different model and need a proof of exact witness preservation and false-positive removal.

## References

[1] T. M. Chan and D. Zheng, *Hopcroft's Problem, Log-Star Shaving, 2D Fractional Cascading, and Decision Trees*, https://arxiv.org/abs/2111.03744 . The O(n^{4/3}) geometric baseline is general; our theorem is a restricted algebraic alternative.

[2] C.-P. Jeannerod, V. Neiger, É. Schost, G. Villard, *Computing minimal interpolation bases*, https://arxiv.org/abs/1512.03503 . The small nonnegative shift variant directly gives the stated deterministic polynomial-matrix complexity.
See also the same authors, *Fast Computation of Minimal Interpolation Bases in Popov Form for Arbitrary Shifts*, https://arxiv.org/abs/1602.00651 .

[3] J. Erickson, *New lower bounds for Hopcroft's problem*, https://jeffe.cs.illinois.edu/pubs/pdf/hopcroft.pdf . Its geometric partitioning model is not a lower bound for general field RAM algorithms.
