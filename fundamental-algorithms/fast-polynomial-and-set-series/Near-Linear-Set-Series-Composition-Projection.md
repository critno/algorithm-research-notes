# Near-linear polynomial composition and power projection for set power series

Private research note, 31 December 2026. This is an application of the previously established near-linear word-RAM subset-convolution theorem, not a new claim for the old derivative recurrence. It gives two natural OI primitives (Library Checker [Polynomial Composite Set Power Series and Power Projection of Set Power Series](https://judge.yosupo.jp/)) at the same asymptotic time scale as our subset convolution. The exact recurrence goes back at least to Elegia's 2021 China Team Selection report, explained in [Optimal Algorithm on Polynomial Composite Set Power Series](https://codeforces.me/blog/entry/92183), which gives Θ(k² 2^k) field operations with the then-standard subset convolution. Current [maspypy implementation](https://maspypy.github.io/library/setfunc/sps_composition.hpp) uses related derivative/EGF recurrences. For ordinary one-variable formal power series, [Kinoshita–Li, arXiv:2404.05177v2](https://arxiv.org/abs/2404.05177), achieves near-linear composition/power projection by bivariate Graeffe; this *set*-series result does not require their algorithm or discover a faster ordinary composition. One could use ranked zeta + batched pointwise K-L instead, but the elementary dual-number recurrence below is simpler and avoids nonlinear lane-transpose overhead.

## 1. Statements

Work in A=K[x_1,...,x_k]/(x_1²,...,x_k²), N=2^k. A set series G has coefficients g(S) on the squarefree monomial x^S. Let m≥0 and f(t) an ordinary polynomial of degree <m; another input may be a linear form w:A→K given by its N coordinate weights w(S). Consider:

* Set-series composition: compute all N coefficients of f(G), for arbitrary G including nonzero constant.
* Set-series power projection: given G,w, compute u_j=w(G^j) for j=0,...,m−1.

**Word-RAM result.** For K=F_p with given prime p≤(k+2)^C, C fixed, and integer words of Θ(k+log(m+2)) bits (or Θ(k) when m is at most polynomial in N), each problem has a deterministic uniform algorithm with O_{ε,C}(m+N(1+k)^ε) word operations for every fixed ε>0. Field residues are ordinary word integers. Working memory O_{ε,C}(N(1+log p)) words beyond the read-only input/output arrays, or O_{ε,C}(m+N(1+log p)) words including them. Ordinary word operations/bit operations/multiplication/lookup required as in the packed subset-convolution proof. In particular for a fixed characteristic the working memory is linear in N, and the time includes reading the outer polynomial or producing all m projected values. For p=2 these particular composition/projection tasks are even elementary linear time (the positive-degree part squares to zero); the nontrivial improvement here is uniform for p polynomial in k, including p≥k, not a purported breakthrough for the trivial characteristic-two composition itself. The underlying subset-convolution breakthrough does improve the characteristic-two word-RAM model.

**Scalar-field consequence.** In the abstract exact field + word arithmetic model, for any field K both tasks cost O_ε(N(1+k)^{1+ε}+m(1+log(m+2))^{1/2+ε}), using the uniform scalar subset-convolution theorem and Taylor-shift theorem established earlier (Zhao's scalar circuit exponent O(N k^{1+ε}) already known). This is a direct consequence, not a new field-circuit exponent for subset convolution. For the scalar m-term contribution to power projection, transposing a generated Taylor-shift program may need its linear trace storage; no linear-space claim in that general model.

Both statements use **ordinary powers** and ordinary polynomial coefficients, not coefficients divided by factorial. All proofs below work without requiring k! invertible. This matters when p≤k. For fixed large p practical instances may have p≫k; the running-time statement is asymptotic and uniform over polynomially growing p.

## 2. Exact dual-number recurrence for ordinary polynomial composition

Let c=g(∅), H=G−c, so H(∅)=0. Let H_ℓ denote H restricted to the first ℓ axes (set all others to zero), and decompose
\[
H_\ell=H_{\ell-1}+x_\ell B_\ell,\qquad B_\ell(A)=h(A\cup\{\ell\})\quad(A\subseteq[\ell-1]).
\]
For any ordinary polynomial F, in this commutative ring with x_ℓ²=0 one has
\[
 F(H_\ell)=F(H_{\ell-1})+x_\ell B_\ell F'(H_{\ell-1}).
\]
This follows by expanding each monomial via the binomial theorem, with all quadratic/higher powers of x_ℓ B_ℓ zero. Thus no formal differentiation operator on the quotient ring is needed (such an operator need not be well-defined in general characteristic). The derivative here is the ordinary polynomial derivative F'(t). The identity is valid even if the characteristic divides exponents, with those derivatives correctly zero. Because H has no constant coefficient, H^{k+1}=0 (a product of k+1 nonempty squarefree monomials cannot be supported on pairwise disjoint subsets of k axes). Let F(t)=f(c+t) mod t^{k+1}, so f(G)=F(H).

For 0≤ℓ≤k and 0≤i≤k−ℓ define C_{ℓ,i}=F^{(i)}(H_ℓ) as a set series on the first ℓ axes. At ℓ=0 it is the constant i! F_i, with factorial calculated in the field. For ℓ>0, its low/high halves are
\[
 C_{\ell,i}^{\rm low}=C_{\ell-1,i},\qquad
 C_{\ell,i}^{\rm high}=B_\ell*C_{\ell-1,i+1}.
\]
Here * is ordinary subset convolution on ℓ−1 axes. Compute these arrays from ℓ=0 upward, ending C_{k,0}. Precisely k−ℓ+1 subset convolutions of length 2^{ℓ−1} occur at level ℓ; copy/assemble and extract B_ℓ in linear array time. The number of coefficients in a complete layer is (k−ℓ+1)2^ℓ≤2^k, because (j+1)≤2^j for integer j=k−ℓ≥0. Only two adjacent layers are needed and the new high halves run one convolution at a time. This is the known Elegia recurrence, applied to our stronger actual subset-convolution bound. No hidden evaluations of all k derivatives on the *full* N-dimensional cube.

## 3. True algorithmic transpose: no trace explosion

For each fixed B on a d-bit cube, let M_B be linear convolution by B (in either order since K is commutative). For the ordinary coordinate dot pairing, its transpose has an equally simple subset convolution implementation. If y(S)=(B*a)(S), then
\[
 \langle z,y\rangle=\sum_A a(A)\sum_{V\subseteq[d]\setminus A} B(V)z(A\cup V).
\]
Let J denote the complement permutation, (Jz)(S)=z([d]\setminus S). The inner sum equals (B*(Jz))([d]\setminus A). Thus
\[
 M_B^{\mathsf T}=J M_B J.
\]
This is another actual subset convolution plus two O(2^d) permutations; it does not require transposing a huge execution graph or assuming a word-RAM instruction has a derivative. The identity works over field characteristics including two, and for arbitrary B.

Start with adjoint W_{k,0}=w. In decreasing ℓ, initialize W_{ℓ−1,i}=0 for 0≤i≤k−ℓ+1. For each i≤k−ℓ, split W_{ℓ,i} into its low and high half, add the low half to W_{ℓ−1,i}, and add J(B_ℓ*J(W_{ℓ,i}^{high})) to W_{ℓ−1,i+1}. This is literally the transpose of the preceding linear array recurrence with H held fixed. At the bottom obtain scalars s_i=W_{0,i}(∅). For every outer polynomial F of degree≤k,
\[
 w(F(H))=\sum_i s_i (i! F_i).
\]
By choosing one coefficient at a time this yields b_i=i! s_i=w(H^i) for i=0,...,k. In particular i!≡0 in small characteristic causes no difficulty; no inverse factorial is used. The number and sizes of actual convolutions are identical to the forward recursion (one per output high half), and holding adjacent adjoint layers gives identical space. This is the power-projection algorithm; returning a matrix vector is not a substitute for computing the requested m numbers.

## 4. Remove any dependence on large m in the word-RAM case

For K=F_p the squarefree nilpotent algebra gives a stronger identity. Frobenius is a homomorphism of this commutative ring. Every nonempty monomial has pth power zero, because p≥2 and some variable occurs at least squared. Therefore H^p=0 and
\[
 G^p=(c+H)^p=c^p=c \quad\text{in } A.
\]
The last equality uses the prime field, not an arbitrary field of characteristic p. This gives the exact reduction for arbitrary input polynomial f:
\[
 f(G)=(f\bmod(t^p-c))(G).
\]
For every r<p, the remainder's rth coefficient is the sum of f_{r+jp} c^j. Process blocks of p coefficients from highest to lowest with Horner (update every residue r by c times previous value plus next coefficient). Over F_p with p≤poly(k), scalar arithmetic on single residues can be implemented by a precomputed p² table in poly(k) setup and O(1) word operations per operation. Remainder generation then costs O(m+p) word operations and p slots (if m<p, simply pad zeros, or keep only the actual degrees). Translate this degree-<p remainder by c and truncate to k+1, e.g. direct Horner on the truncated series, O(pk) scalar operations and O(k+p) slots; polynomial in k regardless of m. This is negligible compared with 2^k for all sufficiently large k, with constants dependent only on the fixed exponent C. If c=0, of course truncating f initially suffices. Feeding the resulting F to Section2 returns the requested f(G) exactly. Importantly no m×k shift cost is hidden when m is huge.

For power projection, after Section3 we know b_i=w(H^i) for i≤k. For r=0,...,p−1 (or only min(p,m) if m<p), compute
\[
 u_r=w(G^r)=\sum_{i=0}^{\min(r,k)}\binom{r}{i}c^{r-i}b_i.
\]
Use Pascal recurrence and c-power vector, no factorial divisions, O(pk) field steps (with 0⁰=1). Then for j≥p use u_j=c u_{j-p}; this follows exactly from G^p=c. Produce m residues in O(m) time, retaining at most the last p or the first p with a block scalar. If m=0 output empty. A polynomial input of length zero returns zero series. At k=0 use direct Horner and powers. All p-dependent setup and residue storage are polynomial in k and therefore absorbed into N beyond a fixed threshold. The returned output itself has N or m ordinary residues; no compressed-output loophole. For p=2, G^2=c makes both tasks trivial O(m+N), and we do not pretend that case alone is difficult; the uniform result for p growing with k is the relevant extension.

## 5. Complete summation of work and storage

Apply the proved near-linear word-RAM subset-convolution algorithm to the actual high halves of length 2^{ℓ−1}. For ℓ≥k/2, p≤(k+2)^C≤(ℓ+2)^{C'} for an absolute C' depending only on C, so its stated small-prime bound applies uniformly. Machine word length Θ(k+log(m+2)) is at least that required for the subproblem (operations can just use the low Θ(k) bits; all local integer sizes and addresses fit). For ℓ<k/2, use the classical O(ℓ² 2^ℓ) ranked subset-convolution algorithm, even naive O(3^ℓ) works, implemented with actual single-residue tables/word arithmetic; p remains polynomial in k but need not be polynomial in the much smaller ℓ. These low-level costs, summed with their k−ℓ+1 multiplicity, are at most O(k³ 2^{k/2})=o(N), so no invalid small-dimensional call is hidden. If the subset-convolution proof itself uses a fixed direct fallback threshold, that is already included in its uniform constant.

For high levels the total is
\[
 \sum_{\ell=1}^k (k-\ell+1) O_{\varepsilon,C}(2^{\ell-1}(\ell+1)^\varepsilon)
 \le O_{\varepsilon,C}(2^k(1+k)^\varepsilon)\sum_{j\ge0}(j+1)2^{-j}
 =O_{\varepsilon,C}(N(1+k)^\varepsilon).
\]
Linear copies, complements, fragment assembly, extraction of B_ℓ and all output additions have the same or smaller sum. The bound holds for forward and actual reverse recurrence. Running independent convolutions sequentially permits one subset-convolution work region at a time, O(2^ℓ(1+log p)) words, plus adjacent recurrence levels O(N) coefficient slots. Table/preprocessing from each invocation is in that invocation's explicit time/space bound; even if regenerated every time, the above sum applies. There is no need to retain one table per level, no uncharged p-free tables, and no storing all recursion levels simultaneously. Total working memory O(N(1+log p)) words. Factorials, p-dependent setup, input scan and output all counted in the claimed O(m+N(1+k)^ε). This is a direct concrete transfer of our packed word-RAM subset exponent to these two fundamental problems, irrespective of whether a per-S Kinoshita–Li composition would be more complicated to vectorize.

## 6. Scalar-field variant and comparison

For arbitrary exact K, use the same ring-correct recurrence with the uniform scalar subset convolution O_ε(2^ℓ(1+ℓ)^{1+ε}) field+word operations. The geometric sum leaves O_ε(N(1+k)^{1+ε}). For forward arbitrary f at constant c, use the uniform ordinary Taylor-shift theorem at full length m, then retain first k+1 coefficients. This costs O_ε(m(1+log(m+2))^{1/2+ε}); the zero-c constant case can discard unneeded terms directly. For projection to G (not H), pad/truncate b_i to length m. If S_c is the ordinary Taylor-shift matrix f(t)↦f(t+c), then desired vector is S_c^T b by the same bilinear identity. Use the actual uniformly generated linear Taylor-shift program transposed, with its fixed dimension/characteristic/c-dependent constants generated and actual linear gates reversed. The uniform algorithm has no variable-data tests when c fixed (zero c test and all extension/constant constructions depend on known c and dimensions). The transpose time is the same bound. This gives the stated scalar consequence.

The original Elegia 2021 result is Θ(k² N) scalar operations from the classical subset convolution, and explains why general composition can express subset convolution by polarization where 2 is invertible. Our ordinary-derivative formulas explicitly avoid inverse 2 or any factorial; we make no equivalence claim based on that polarization in characteristic two. Zhao's newer scalar rank-transform bound already implies the improved scalar set-series complexity through the same recurrence, even without our uniform proof if one only counts circuits. The new word-RAM bound follows from our newly improved subset convolution model, so it is a strong algorithmic application rather than a separate discovery of the recurrence. This is why the main statement explicitly names both model and small-prime range and does not claim arbitrary outer-ring scalar improvement beyond the earlier results. A local exact Python test exercises forward/reverse recurrence and g^p=c reduction across prime fields (including p≤k and m≫k); it does not implement the asymptotically fastest packed subset convolution all over again.

## 7. Optional fixed-arity extension: multivariate outer polynomial and moment box

For every fixed r≥1 the same argument evaluates any supplied dense r-variate polynomial f(t_1,...,t_r) on r set series G_1,...,G_r in the same asymptotic word time O_{r,ε,C}(M+N(1+k)^ε), and computes all moments w(∏_j G_j^{a_j}) in a supplied rectangular multi-index box of cardinality M, with working memory O_{r,ε,C}(N(1+log p)). M denotes exactly the number of dense outer entries / requested moment entries. We assume each box side is positive, or the empty-output case is immediate, and addressing words again fit m=box volume. This does not claim a bound uniform in arbitrarily many set-series inputs: the factor depends exponentially on fixed r.

Write c_j=G_j(∅), H_j=G_j−c_j. At each prefix ℓ, store F^{(α)}(H_{1,ℓ},...,H_{r,ℓ}) for all nonnegative mixed derivative indices α with |α|≤k−ℓ. In a square-zero variable x_ℓ, the exact polynomial expansion gives high half = Σ_{j=1}^r B_{j,ℓ}* C_{ℓ−1,α+e_j}, low half = C_{ℓ−1,α}; cross terms of degree ≥2 in x_ℓ vanish. At level zero, mixed derivative value is (∏_j α_j!)F_α. This extends §§2–3 directly, using actual coordinate transposes and summing adjoints for every j. The number of stored arrays at codimension d=k−ℓ is binom(d+r,r); since Σ_{d≥0} binom(d+r,r)2^{−d}=2^{r+1}, both the time summed over layers and worst live array space have only O(r2^r) extra factor for fixed r. The low-ℓ direct fallback remains exponentially negligible even with d^{O(r)} multiplicity.

Preparation of the dense outer polynomial of box volume M: each G_j^p=c_j, so reduce modulo all t_j^p−c_j. One may apply the one-variable residue-block Horner separately along every axis, reducing the dimensions to min(p,m_j), where m_j are original side lengths, and never enlarging an array beyond its original box. At each pass work is O(M) (if m_j≤p, simply keep), with total O(rM) time; this is a sequential read/write transformation of input/output-size work arrays. To ensure the stated working-memory bound independent of huge M, alternatively scan the original outer entries once: represent a_j=p q_j+b_j and add coefficient times ∏_j c_j^{q_j} into location b⃗ of the p^r residue box. Maintain c_j^{q_j} as each mixed-radix original box axis advances, using ordinary counters and multiplying by c_j only when the exponent quotient increments; when the digit resets, reset quotient/power to 0/1. No repeated per-entry exponentiation, cost O(rM) word instructions. The residue and translation tables are polynomial(k) for fixed r,p≤poly(k). Truncate translated F to |α|≤k, since a product of k+1 positive-degree monomials vanishes. For projection, base adjoints multiplied by ∏α_j! give all H_j mixed moments of total exponent≤k; transform by the multivariate binomial identity on the p^r box in poly(k) time, then each requested moment in the original output box is c_1^{q_1}···c_r^{q_r} times its reduced-index moment, with same streaming update. This is rank-free ordinary polynomial algebra, not a set-exponential formula requiring factorial inverses. For large m_j the counters and addresses fit the prescribed word width, and p^r≤poly(k) is absorbed by N. This fixed-arity extension is also an exact mathematical consequence of the derivative recurrence and improved subset convolution, not a new claim about that recurrence's historical origin.
