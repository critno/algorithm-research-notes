# Variable Dirichlet-convolution powers modulo a fixed integer

Private mathematical research note, 2026-12-31. Proof relies on the arithmetic-network counting engine reported in Tulsyan's and Ni's preprints; it does not claim any new proof of that engine, and it is not a Lean formalization. No claim of priority before a fuller literature check.

## Theorem

Fix an integer modulus M >= 2. Let d_k(n) = (1 * ... * 1)(n), with k copies of the constant-one arithmetic function, where * denotes Dirichlet convolution. The empty convolution is the identity supported at 1. For a binary input N >= 1 and an arbitrary binary input k >= 0, the residue

  D_k(N) = sum_{1 <= n <= N} d_k(n) mod M

has a deterministic algorithm with running time

  2^{O_M(b/sqrt(log(b+2)))} + poly_M(b, bitlength(k)), where b = bitlength(N).

In fact the exponent-reading work can be done in O_M(bitlength(k) polylog(b+2)) bit operations, since once N is known we keep only a residue of k of O_M(log(b+2)) bits. The counting query's input length is O_M(b), **not** b + bitlength(k). Prefix subtraction gives the same bound on arbitrary intervals [A,N]. Negative k also works if interpreted as the Dirichlet inverse's convolution power (the inverse of the constant-one function is the Möbius function).

More generally take any fixed finite family f_i of nonnegative integer-valued arithmetic functions satisfying f_i(1)=1 and each given by a fixed-size arithmetic description counting auxiliary witness tuples. Require for each argument n>=1 that all witnesses and necessary intermediate variables are bounded by (n+1)^C for a fixed C, and that each n has exactly f_i(n) witnesses. Allowed constraints are the fixed algebraic product, linear-chain, and comparison constraints in the arithmetic compiler below. Then the same bound (constant depending on M and the family, and a polynomial in the sum of the input exponent lengths) computes

  sum_{n<=N} (f_1^{*k_1} * ... * f_r^{*k_r})(n) mod M,

including independently signed integer k_i. No multiplicativity of the f_i is needed.

Examples include f=1, n^s for fixed nonnegative integer s, tau(n), sigma_s(n), and phi(n). This is a modular theorem for a **fixed** M, not an exact integer-valued theorem, nor a uniform growing-modulus bound.

## 1. Finite truncated Dirichlet ring

Use A_N with Z-basis e_1,...,e_N and multiplication

  e_i e_j = e_{ij} if ij<=N, and 0 otherwise.

It is a commutative unital ring; multiplication is truncated Dirichlet convolution, since discarded large products can never contribute to a smaller index. We may equivalently work over Z/MZ. For t a positive integer define the ring endomorphism F_t by e_n -> e_{n^t}, with 0 when n^t>N, and act identically on integer coefficients. Write f also for the corresponding ring element.

For prime p, coefficient-wise Frobenius modulo p gives

  A^p = F_p(A) mod p

for every A in A_N. Indeed the ring is commutative, cross terms vanish modulo p, and integer coefficients satisfy a^p=a mod p.

If U=V mod p^s with s>=1 in a commutative Z-ring, then U^p=V^p mod p^{s+1}. Expand (V+p^s W)^p. For intermediate binomial indices j=1,...,p-1 the coefficient is divisible by p; the last term is divisible by p^{sp}, at least p^{s+1}, including p=2,s=1. Repeated lifting therefore gives

  A^{p^j} = F_p(A)^{p^{j-1}} mod p^j (j>=1).

Fix p^a, a>=1. Apply this congruence successively to F_p(A), F_{p^2}(A), and so on, stopping while the modulus p^a is still available. Since F_s F_t=F_{st}, we obtain, for every j>=a-1,

  A^{p^j} = F_{p^{j-a+1}}(A)^{p^{a-1}} mod p^a.   (1)

For j=a-1 the statement is the identity, including a=1,j=0. For j=a the first step already has the needed modulus. For j>a there are j-a+1 steps, whose respective powers of p are j,j-1,...,a. There is no hidden dependence of the reduction on an assumption that j is fixed.

## 2. Exponent truncation and digit compression

Let J>=0 satisfy p^J<=b<p^{J+1}; if b=1, J=0. Put L=J+1 and T=p^{J+a}. Then (1) gives

  A^T = F_{p^L}(A)^{p^{a-1}} mod p^a.

Every n>=2 has n^{p^L}>=2^{p^L}>2^b>N, so if A_1=1 the RHS is e_1. Thus any such A has A^T=e_1 in the truncated ring modulo p^a; in particular A is a unit there. For signed or unsigned k it suffices to compute r=k mod T with 0<=r<T. T has O_{p,a}(log(b+2)) bits; compute r by scanning the binary input k with modular doubling and addition, and apply the sign if necessary. For the original integer ring A_1=1 also implies an inverse by the triangular coefficient recursion (or nilpotence of the ideal supported at n>=2); the reduction preserves inverse identities.

Write the base-p expansion r=sum_j d_j p^j (0<=d_j<p). Let

  c_0 = r mod p^a,
  c_l = p^{a-1} d_{l+a-1},   1<=l<=J.

Missing high digits are zero. All c_l are bounded by p^a-1, a fixed constant, and sum_l c_l p^l=r. Group the digits j=0,...,a-1 into c_0, then use (1) for j=l+a-1. We obtain the coefficientwise modular identity

  A^k = product_{l=0}^J F_{p^l}(A)^{c_l} mod p^a.    (2)

This is *not* a product of k unrelated full-width factors. At exponent level l, there are only c_l=O_{p,a}(1) factors, each appearing as a p^l-th power of a positive integer index. If k=0 all c_l are zero and the product is e_1. The cases N=0,1 can be returned directly.

## 3. Arithmetic count implementing exactly (2)

Let A be the constant-one function first. The coefficient-sum of the RHS of (2) over indices n<=N is exactly the number of tuples of positive integers a_{l,t}, 0<=l<=J, 1<=t<=c_l, satisfying

  product_{l,t} a_{l,t}^{p^l} <= N.

Count this by introducing x_{J+1}=1 (a constant, not a variable) and the chain

  x_l = (product_{t=1}^{c_l} a_{l,t}) (x_{l+1})^p,  l=J,J-1,...,0,
  1<=x_0<=N, all a_{l,t}>=1.

All partial products are uniquely determined, and can be checked by ordinary binary product chains. Use p-1 multiplications for the p-th power and at most c_l multiplications to combine factors with it, with all intermediates positive. A c_l=0 or x_{l+1}=1 chain is allowed; a trivial identity can be encoded with a product by constant 1. Each choice of the a's satisfying the product bound has exactly one tuple of these new variables.

By positivity each x_l and each factor a_{l,t} is <= N^{1/p^l}; each actual intermediate product in level l is <= x_l. Precisely, x_l^{p^l}<=x_0<=N. This proves the needed box bounds in **both directions**: the compiler may give larger boxes, but a positive assignment satisfying the chain and root bound automatically tightens them; all intended tuples fit in the boxes.

## 4. Mapping to the cited engine, including spread and operand levels

Reference: Vaibhav Tulsyan, *The parity of the prime-counting function in time x^{o(1)}, assuming the new #SAT algorithms*, [Hexagon 2611.00116v1](https://hexagonmath.org/2611.00116v1), §4.3 Proposition 4.1 (arithNet_value / arithSys_U_le / arithSys_is) and §4.4. The independently restated machine interface appears in Jiayan Ni, *Exact prime counting and deterministic prime finding in time N^{o(1)}*, [Hexagon 2612.00123v1](https://hexagonmath.org/2612.00123v1), §2.3 Theorem 2.6 and Proposition 2.5, and §2.4 for polynomial preprocessing/batching. We invoke their stated arithmetic-description compiler and counting-machine bound.

For clarity the cited leveled-description conditions used are:
- A level j variable box contains every y with y^{2^j}<2^n, where n is the top size parameter.
- At a chain of level j, operands may have levels >=j (geometrically narrower). Comparisons of variables are within one level or against constants. Plain variables in equations are represented as a product with constant 1. Each product belongs to one chain. Coefficient sums per chain are bounded by 32.
- For each object kind, i-th object ordered by level must have level >= floor(i/c) for some fixed spread constant c. There are at most floor(log_2(n+2))+O(1) levels (Ni's theorem uses nu(n)+3).
- The input must admit a polynomial-time description generator; the top size n must be <= the padded input length. The compiler produces a counting package with total shared width O_c(n), and per-node load O_c(n/g + n^{3/4}). Applying Proposition 2.5 yields 2^{O_c(n/sqrt(log(n+2)))} time, including machine compilation.

Assign the dyadic level

  h_l = floor(log_2(p^l))

to x_l, a_{l,t}, and intermediates of the l-th product chain. These are strictly increasing as l grows. Since 2^{h_l}<=p^l and x_l^{p^l}<=N<2^b, every positive variable we've introduced fits the level-h_l box at size n>=b. The low-level chain uses x_{l+1} (if not a constant) at level h_{l+1}>=h_l, exactly the compiler's allowed operand direction. Intermediate products are all put at h_l. Comparisons positivity and x_0<=N are against constants; no mismatched-level comparison is needed. Every equation can be written as one product equals another product (one side may be y*1) and has coefficient sums <=1. Constant x_{J+1}=1 is not stored as a variable of higher level. The maximum real level h_J<=floor(log_2 b), within the required number of levels.

For fixed p,a, there are O_{p,a}(1) variables, products, chains and comparisons at each occupied level, independently of N and k. Empty levels do no harm. Sort objects of each kind by nondecreasing level (renumber references accordingly). If at most c objects occur at each level then the largest index at level j is <c(j+1), hence floor(i/c)<=j, proving the actual spread condition. This is stronger than merely saying the aggregate width is linear; it is the exact compiler condition from the sources. The description is generated by polynomial-time digit and integer-length computation from N and r, and uses only O(log(b+2)) levels. Use a padded input word of length C*b+O(log(b+2)) with constant C>=1. The top size n can be b or another fixed multiple, not the original long exponent's bitlength. Invalid encoded input can be assigned the trivial all-one description for uniformity.

Consequently the integer count of tuples in Section 3 is deterministically computed in 2^{O_{p,a}(b/sqrt(log(b+2)))} time. Reduce the count modulo p^a. For fixed composite M, use its fixed prime-power factorization, apply this procedure for each factor, and ordinary CRT. This establishes the claimed theorem and the stated reading-time separation. Factorization of the **fixed** M is only part of choosing the machine. For M growing, c_l and the spread constants also grow, so the stated complexity does not follow.

## 5. Arithmetic-count weighted bases and useful corollaries

For f_i with f_i(1)=1 and the witness condition in the theorem, apply (2) to each f_i. At each level l introduce c_{i,l} factors of type i. The product constraint is as above, now over all i,t at level l. For each such factor a, insert a separate witness tuple with f_i(a) choices. The total count is exactly the coefficient-sum of the product of compressed ring elements: the witnesses implement the coefficients. All intermediate variables/witnesses of fixed descriptions are put at h_l. The bound (a+1)^C, including the constant-factor slack, fits by multiplying the padded top size by a fixed constant; indeed a<=N^{1/p^l}, and (a+1)^C <= 2^C N^{C/p^l}, hence y^{2^{h_l}} <= 2^{C*2^{h_l}} N^C <= 2^{O_C(b)}. The fixed number of factors per level and fixed description sizes preserve spread, and same-level comparisons and products are permitted. Thus this counting construction has exactly the same asymptotic exponent.

Concrete witnesses, all constant-size:
- f=1: one empty witness.
- f(n)=n^s, s fixed: choose s independent integers from [0,n).
- tau(n): choose positive d,e with de=n.
- sigma_s(n): choose positive d,e with de=n and s integers in [0,d).
- phi(n): choose 1<=u,v<=n and nonnegative q with uv=nq+1. For each 1<=u<=n with gcd(u,n)=1 there is exactly one such v, hence q is unique. For n=1 the solution is u=v=1,q=0. The auxiliary q<=n; no nonunique Bezout witnesses.

The same proof supports independent variable convolution exponents for several bases, because the family size is fixed. It further supports fixed-order powers or shifted correlations by using several independent compressed chains and root-level constraints. E.g. given h>=0 and two binary exponents k_1,k_2, the exact residue

  sum_{1<=n<=N} d_{k_1}(n) d_{k_2}(n+h) mod M

uses two roots x_0=n and x'_0=n+h, followed by the two compressed chains, with outer bounds 1<=n<=N. Use b=bitlength(N+h) (or max(1, ...)) for both. Any fixed number of factors at fixed/variable shifts is supported similarly. For nonnegative exponents the counting identity applies literally. For negative exponents the residues agree by Section 2. A fixed polynomial weight can be implemented as a fixed combination of monomial-weight counts (for x_0^s add s variables < x_0). Congruence restrictions x_0 = q z + a with fixed canonical a and q supplied in O(b) bits are another simple root-level chain. This extends the natural applications without relying on an unproved product-tree verifier or new arithmetic model.

## 6. What is genuinely different from the old barrier

Tulsyan 2611.00116v1 §6.2 explicitly identifies the variable k-fold divisor sum for k≈b/log b as an obstacle: directly checking k independent full-product factors has total width at least the entropy of their product tree, which for similar-size factors is Θ(b log k). It is not valid to declare this solved for integer values by the present modular theorem. Instead, (2) exploits congruences for each *fixed output modulus*, replacing large k with bounded multiplicities on geometrically sized levels. The cited compiler's linear-spread bound is respected by the **actual** described constraints. For any fixed k, the ordinary constant-size count was already an immediate corollary of earlier arithmetic-network tools. Fixed arbitrary output modulus with **binary variable k** is the new target here; the Frobenius and p-adic congruences themselves are classical, and no priority claim is made for these identities.

A targeted literature search found the source's old variable-k product-tree bottleneck and standard Dirichlet convolution formula, but no directly advertised matching variable-k modular-time algorithm. This is not a comprehensive novelty audit. We have not obtained an integer-valued answer by CRT: to recover an arbitrary O(b)-bit output would need growing moduli, and the constant c_l bound then depends on them. Nor do we claim a uniform bound for moduli p^a where p or a grows. Product-tree limitations on the integer problem and this modular solution are compatible.

The numerical test in the companion Python file executes ordinary modular Dirichlet convolution powers/inverses independently of the compressed chain, plus generalized binomial prime-power values of d_k, and compares every coefficient and sample interval. It checks algebraic identities only, not the published counting engine or asymptotic running time itself.
