# Exact output-sensitive dynamic fixed-cardinality product-weight sampling

## Statement and scope

There are \(n\le N\) items with nonnegative integer weights on a word RAM with \(w=\Theta(\log N)\), each weight fitting a constant number of words. Updates insert/delete an item or change its weight, with stable handles. A query gives \(k\), and should sample a **set of exactly \(k\) distinct items** with probability
\[
P(S)=\frac{\prod_{i\in S}w_i}{\sum_{|A|=k}\prod_{i\in A}w_i}.
\]
This is conditional Poisson/rejective sampling (not successive sampling, not PPS with specified marginals). We assume the number \(n_+\) of positive weights is at least \(k\). The cases \(k=0,n_+\) are deterministic.

**Theorem.** There is a deterministic \(O(N\operatorname{polylog}N)\) preprocessing, \(O(N)\)-word persistent data structure, deterministic \(O(\log N)\)-time update, and an exact Las Vegas query algorithm using expected \(\widetilde O(k+1)\) word operations, with worst-case \(O(N\operatorname{polylog}N)\) total working space. More precisely the number of nonempty groups is \(O(\min(N,k\log N))\), and the approximate coefficient product tree stores at most \(O(\min(N,k\log^2N)\log N)\) coefficient records (excluding small polylog factors in integer convolution workspace). The query supports \(k\) changing arbitrarily. No approximation to the output distribution is allowed; all numerical uncertainty is resolved by exact rational residual sampling. The space can be reduced further by recomputing product subtrees during recursive quota sampling at a polylogarithmic time cost; we state the conservative bound.

Prior: Hájek's conditional Poisson/rejective sampling and the independent-draw collision rejection representation are classical. Chen–Dempster–Liu (1994), Weighted finite population sampling to maximize entropy, Biometrika, gives sequential algorithms. The exact conditioning via elementary symmetric polynomials and polynomial product tree is standard; see recent technical demonstration by Tim Vieira, https://timvieira.github.io/conditional-poisson-sampling/conditional-poisson-sampling/ (static arithmetic operation complexity). A direct tilted Bernoulli rejection has the usual \(\Theta(\sqrt{k})\) expected attempts near diffuse instances. The added property of the present theorem is dynamic **output-sensitive \(\widetilde O(k)\)** exact sampling, not the conditional Poisson distribution or the product tree itself. No priority claim beyond checked references.

## 1. Data structure and fine rounding

Maintain positive weights in a comparison-based balanced order-statistic tree (keys weight + unique item ID), augmented with subtree sizes. Stable handles permit deletion/change in \(O(\log N)\); insertion costs the same. A weight interval can be counted and its first rank determined using two rank searches. A random rank within such an interval can be returned by one order-statistic select in \(O(\log N)\). Zero-weight records can be kept separately. Initial sorting or standard insertion is \(O(N\log N)\); space \(O(N)\) words.

On query, take a power of two \(L\ge 4k\) with \(L<8k\). For an integer positive weight \(x\), exponent \(e=\lfloor\log_2 x\rfloor\) and mantissa bin \(j=\lfloor Lx/2^e\rfloor-L\), define rounded **scaled** integer weight
\[
U(x)=(L+j+1)2^e,\qquad Lx\le U(x)\le (1+1/L)Lx.
\]
There are \(O(L\log N)=O(k\log N)\) possible bins since raw weights occupy \(O(\log N)\) exponents. Read each bin's actual count \(c_g\) and rank interval by order-statistic searches; empty bins ignored. This costs \(O(k\log^2N)\) and needs no maintained fine-grained structure or dependence of update time on \(k\). Each of the \(M\le\min(n_+,O(k\log N))\) nonempty groups has one common rounded weight \(U_g\).

Let \(P_U\) be target fixed-size law with weights \(U(x)\). Once we have an exact sampler for \(P_U\), accept a proposed subset \(S\) independently with probability
\[
a(S)=\prod_{x\in S}Lx/U(x).
\]
Generate the individual rational Bernoulli decisions in \(O(k)\) expected word operations by fair-bit comparison or exact uniform integers; all ratios fit a constant number of words. The weight of accepted \(S\) is proportional to \(\prod_{x\in S}x\). Moreover \(a(S)\ge (1+1/L)^{-k}\ge e^{-1/4}\) for every proposal; so expected trials are constant. Thus it suffices to sample exactly from \(P_U\).

## 2. Choose a rational tilt

For any \(Z>0\), let \(p_g=U_g/(Z+U_g)\). In group \(g\), let \(K_g\sim\mathrm{Bin}(c_g,p_g)\), independently. Conditioning the underlying Bernoulli subset on \(\sum_g K_g=k\) gives the desired \(P_U\): every success contributes odds \(U_g/Z\), and the common factor \(Z^{-k}\) cancels.

Choose \(Z\) such that \(|\sum_g c_gp_g-k|\le1/4\). This is possible with \(Z\) fitting \(O(1)\) words and found in \(\widetilde O(M)\) operations:
- The mean is continuous decreasing in \(Z\), above \(k\) at \(Z_\ell=U_{\min}/(4N)\) and below \(k\) at \(Z_h=4NU_{\max}\) (when \(0<k<n_+\)).
- Both endpoints are polynomial in \(N\), and everywhere inside the bracket the magnitude of derivative is at most \(N/Z_\ell\le4N^2\).
- Bisection on a sufficiently fine dyadic grid to width \(1/(100N^2)\), evaluating each mean in an outward fixed-point interval of radius at most \(1/100\), finds a valid tilt in \(O(\log N)\) iterations. If an interval contains \(k\), stop; if not, select the proper half. Rounding the final midpoint to grid precision \(N^{-C}\) does not interfere. Multiplication/division of a constant number of words suffices. Both \(p_g\) and \(1-p_g\) are at least \(N^{-O(1)}\) because all weights and \(Z\) have polynomial magnitudes.

We only require a polynomial lower bound on the probability of the conditioning event; no local limit theorem is needed. Let \(X=\sum K_g\) and \(\mu=\mathbb EX\), \(|\mu-k|\le1/4\). Since \(X\in[0,n_+]\),
\[
\mathbb P(X\ge k)\ge \frac{\mu-(k-1)}{n_+-k+1}\ge \frac{3}{4N},\qquad
\mathbb P(X\le k)\ge \frac{k+1-\mu}{k+1}\ge\frac{3}{4(N+1)}.
\]
Thus there exist support values \(a\le k\le b\) with both masses at least \(\Omega(N^{-2})\). The Poisson-binomial mass function is log-concave and has no internal zero: a single Bernoulli is; convolution with \((\alpha,\beta)\) preserves this by
\[
q_t^2-q_{t-1}q_{t+1}=
\alpha^2(p_t^2-p_{t-1}p_{t+1})+\beta^2(p_{t-1}^2-p_{t-2}p_t)+
\alpha\beta(p_tp_{t-1}-p_{t-2}p_{t+1})\ge0.
\]
For the mixed term use decreasing successive positive ratios, with zeros checked by contiguous support. Therefore
\(\pi:=\mathbb P(X=k)\ge\min(\mathbb P(X=a),\mathbb P(X=b))=\Omega(N^{-2})\).
This rough bound already makes rare residual work negligible.

## 3. Truncated approximate polynomial tree, with rigorously directed error

For a node \(v\) of a binary tree over groups, let \(P_v(t)=\Pr(K_v=t)\), where \(K_v\) sums the counts in that subtree. At leaves these are binomial probabilities. At internal nodes their polynomials convolve.

Choose an arbitrarily large fixed precision exponent \(A\) later. Set a grid denominator \(B=2^{b}\) with \(b=\Theta(A\log N)\) sufficiently large for all the following error bounds. For each group \(g\), truncate its degree at
\[
D_g=\min\{c_g,\lceil 10 c_gp_g+C\log(N+2)\rceil\},
\]
where \(C\) is a large fixed constant depending on \(A\). By \(\Pr(K_g\ge r)\le(e c_gp_g/r)^r\), each nonempty omitted tail has total mass \(N^{-A-O(1)}\). The sum of truncated degrees is
\[
D=\sum_g D_g=O(k+M\log N),\qquad D\le n_+.
\]
For each \(0\le j\le D_g\), compute a rational lower endpoint for \(\Pr(K_g=j)\) with absolute error \(O(1/B)\), round downward to a nonnegative multiple of \(1/B\), and set omitted coefficients to zero. This is possible in constant operations per coefficient after deterministic \(O(N)\) universal numeric-table preprocessing:
1. Certified log and exp on polynomial-size inputs use a mantissa lookup of \(N^\eta\) entries (\(0<\eta<1\) fixed) plus fixed-degree Taylor for residual \(O(N^{-\eta})\), with a fixed constant precision multiplier. Use MSB scaling for log, and clip exp for arguments below \(-C'\log N\). Each table entry is obtained by rational Taylor interval arithmetic in polylog time. Log of a rational is obtained by subtraction of log numerator and denominator. Log/exp are not RAM instructions.
2. Precompute certified intervals for all \(\log(j!)\), \(j\le N\), by cumulative sum of certified log values. Use enough extra precision to absorb \(O(N)\) additions.
3. Evaluate \(\log(c_g!)-\log(j!)-\log((c_g-j)!)+j\log p_g+(c_g-j)\log(1-p_g)\). It is nonpositive; any cancellation is bounded by the sum of absolute interval errors, which have polynomially small size. Exponentiate with outward error \(O(1/B)\), taking zero lower bound if clipped. This avoids starting a probability recurrence from an underflowed \(\Pr(K_g=0)\).

At an internal node, convolve the children's stored dyadic lower arrays exactly, then round each coefficient downward onto the \(1/B\) grid. Store the resulting \(Q_v(t)\). For every node and count,
\[
0\le Q_v(t)\le P_v(t),\qquad \sum_t(P_v(t)-Q_v(t))\le\delta:=N^{-A}
\]
if \(C,b\) chosen large enough. Indeed omitted mass and coefficient rounding errors at each leaf sum to its local loss. Convolution of subprobability distributions can increase missing total mass by no more than the sum of both children's missing masses; rounding adds at most (degree+1)/B per internal node. Total coefficients over all levels at most \(O((N+M)\log(M+1))\), so \(B\) polynomially large in \(N\) makes total defect below \(\delta\). The stored arrays may be shorter than actual support, with absent values interpreted zero.

Exact convolutions do not require an ill-conditioned real FFT. Encode each child's numerator coefficients (integers in \([0,B]\)) in base \(2^{2b+\lceil\log_2(N+1)\rceil+1}\), multiply exactly by standard quasi-linear integer multiplication, then decode and round by division by \(B\). There is no cross-digit carry. A length-\(\ell\) convolution costs \(\widetilde O(\ell)\) word operations (even the bit-complexity quasi-linear bound suffices, since each block has \(O(\log N)\) bits). Allocate a balanced binary tree on the \(M\) groups. At each level sum of degrees at most \(D\), with \(O(M)\) coefficients for constants. Hence whole tree costs \(\widetilde O(D+M)=\widetilde O(k+1)\), including leaf evaluation, and \(O((D+M)\log(M+1))\) coefficient words plus standard polynomial-multiplication workspace. This is \(O(N\operatorname{polylog} N)\) worst-case and output-sensitive for moderate \(k\).

## 4. Exact recursive conditional sampling by certified lower masses

Start with quota \(K_{\mathrm{root}}=k\). At a node \(v\) with quota \(t\), its two children \(A,B'\) have conditional distribution
\[
p_j=P_A(j)P_{B'}(t-j)/P_v(t)\quad (0\le j\le t).
\]
Impossible support values have zero mass. If quota zero, skip whole subtree. Leaf quota determines number for that group. Otherwise sample \(j\) exactly as follows. Use \(B\) again for dyadic grid. For each \(j\), compute
\[
m_j=\left\lfloor B\,\frac{Q_A(j)\,Q_{B'}(t-j)}{Q_v(t)+\delta}\right\rfloor,\qquad 0\le m_j/B\le p_j.
\]
All arithmetic is fixed-word (take \(\delta\) dyadic and at least certified defect; replacing \(N^{-A}\) by the next larger dyadic changes constants). Cumulative sums of \(m_j\) plus dummy mass \(R=B-\sum_jm_j\) fit a constant number of words. Uniformly sample an integer in \([0,B)\) using fair bits. Within a listed interval return its \(j\). For dummy, sample from the exact residual mass proportional to \(p_j-m_j/B\). This recovers exactly \(p_j\), independent of floating-point approximations. Recurse on children with quotas \(j,t-j\).

The dummy fallback is extremely rare over the whole query, even if many potential conditional probabilities have a tiny denominator. Sum of unrounded numerator defects in a convolution is at most \(2\delta\); the artificial upper denominator exceeds \(P_v(t)\) by at most \(\delta\). Thus the dummy probability at a visited quota \(t\) is bounded by
\[
\min\{1,\ 3\delta/P_v(t)+(t+1)/B\}.
\]
Conditioned on total \(k\), \(\Pr(K_v=t\mid X=k)\le P_v(t)/\pi\). Therefore the unconditional probability for any fixed node to enter its dummy branch is at most
\[
\sum_{t=0}^{n_+}\frac{3\delta}{\pi}+\frac{N+1}{B}=O(N^3\delta+N/B).
\]
This argument requires no lower bound on the individual subtree coefficient. The bound applies whether or not the sampler terminates recursion early in deterministic quota cases. There are \(O(M)\le O(N)\) nodes, and every exact residual subroutine costs a fixed polynomial in \(N\) (see below), including the one possible extreme probability path. Choose \(A\) once sufficiently large so their total expected work is \(O(N^{-2})\). The output quotas remain exactly distributed, so the conditioning bound is valid without any circular approximation argument.

Ordinary node cost \(O(t+1)\) to compute all relevant masses and sample, using linear scan or binary search. At a fixed tree depth, total of positive quotas is \(k\), so at most \(k\) nodes with positive quota are visited and their scan costs \(O(k)\). Tree depth \(O(\log(M+1))\), so all usual recursive sampling costs \(O(k\log(M+1)+1)\). One may store only current positive-quota node arrays on recursion stack if desired; this is smaller than the main product tree.

### Exact residual without superlinear extra space

For node \(v\), compute elementary symmetric integers \(E_v(t)\) of its rounded weights (including multiplicities); the common conditional probability numerator is \(E_A(j)E_{B'}(t-j)\), denominator \(E_v(t)>0\). The factor \(Z^{-t}\) cancels. The residual integer masses are
\[
W_j=B E_A(j)E_{B'}(t-j)-m_j E_v(t)\ge0,\quad \sum_j W_j=R E_v(t).
\]
Generate a uniform integer in \([0,R E_v(t))\) by rejection from binary strings of its bit length, then sequentially locate cumulative residual weight. This uses \(O(N)\) word buffers: each \(E\) has at most \(O(N\log N)\) bits from \(E_v(t)\le 2^{n_+}U_{\max}^{n_+}\). For each needed coefficient one may compute it separately modulo sufficiently many distinct word-sized primes and reconstruct by incremental CRT:
- For a prime modulus, compute \(E_v(t)\bmod p\) by descending-index DP on a degree-\(t\) vector of word integers, multiplying each factor \(1+U_g x\) (repeat \(c_g\) times). Cost \(O(Nt)\) word operations and \(O(t+1)\) words.
- Use distinct primes of size at most \(N^2\), generated by trial division if necessary. For large \(N\) there are more than enough to make their product exceed \(2^{C_0 N\log N}\), by the standard prime-count estimate. Small \(N\) handled directly. No prime table or extra fast number-theoretic black box is needed.
- Reconstruct a single coefficient with incremental CRT, using \(O(N)\) words, modular inverses and ordinary multiword arithmetic in polynomial time.
- Recompute coefficients as needed in the residual scan rather than storing all exact coefficients. This is intentionally a slow polynomial-time primitive with linear extra workspace, only invoked in a negligible probability branch. The rounded arrays remain unchanged. If \(R=0\) the branch is impossible.

Therefore exactness is mathematical, not a numerical stability assumption or an approximate sampler relabeled exact.

## 5. Uniform within groups, rejection correction, and complexity

Given \(r_g=K_g\), the rounded conditional subset law chooses a uniform \(r_g\)-subset of the \(c_g\) members independently across groups. Use ordinary Floyd's algorithm for distinct uniform local ranks and a temporary dictionary (balanced tree costs \(O(r_g\log(r_g+1))\)), then select each corresponding item by global rank in the maintained tree. This costs \(\widetilde O(r_g+1)\) only for groups with positive quota; sum quotas \(k\), so \(\widetilde O(k+1)\). Apply Section 1's per-item exact thinning correction, discard the whole rounded sample only when its product correction fails, and repeat from the same precomputed product tree. Each trial has acceptance probability at least \(e^{-1/4}\); trials' expected costs are uniformly bounded, irrespective of success. Expected total time is therefore constant times the trial expectation plus setup time. Stable tree records are never changed during sampling. Updates remain worst-case \(O(\log N)\).

The persistent storage is one order-statistic tree plus universal log/exp/log-factorial tables of \(O(N)\) words. Query workspace stores a balanced probability product tree of \(O(N\log N)\) coefficients and standard quasi-linear multivariate/big-integer multiplication buffers, conservatively \(O(N\operatorname{polylog}N)\), exact residual buffers \(O(N)\), and output at most \(N\). Thus the advertised dynamic theoretical complexity holds for arbitrary positive polynomial-sized word weights and varying \(k\).

## 6. Optional entropy refinement (not needed for headline)

If desired, choose the fine mantissa width \(L=\Theta(k\log^C N)\) rather than \(\Theta(k)\), with fixed \(C>1\). This increases only polylog factors, and the correction fails with probability \(O(\log^{-C}N)\). To obtain the sharp entropy budget analogous to dynamic DPSS, sample each dyadic conditional mass vector through the shared rational recycler rather than wasting the uniform grid position. Scan already needed \(O(t+1)\) candidate intervals, and on main branch recycle the uniform rank inside selected interval; dummy loss and exact residual entropy negligible. Quota entropy sums exactly by chain rule. For the uniform within-group stage, recursively split the \(c_g\) ranks into halves, sample the hypergeometric number of \(r_g\) chosen ranks in the first half, and recurse on positive counts only. Compute candidate hypergeometric probabilities with certified log-factorials and dyadic lower masses; denominator here is an integer binomial coefficient, and direct exact residual computation uses factorial products with \(O(N)\) words. At each depth sum positive quotas \(\le k\); scanning at most quota+1 per node costs \(\widetilde O(k)\), and the recursive uniform sample contributes exactly its entropy plus negligible grid/recycler loss. All exact residuals can be conditioned on already sampled quotas. This avoids the random permutation/order entropy from Floyd's draws.

Let \(\rho=1-\mathbb E_{S\sim P_U}a(S)\le k/L=O(\log^{-C}N)\). For a full proposal attempt with acceptance flag, mixture identity \(P_U=(1-\rho)P+\rho R\) implies \(H(P_U)\le(1-\rho)H(P)+\rho H(R)+h_2(\rho)\), and \(H(R)\le\log\binom Nk\le k\log(eN/k)\). The extra entropy of per-item adjustment bits is at most \(k\,h_2(1/L)\). Repeated attempts by renewal thus add only \(O(\rho\,k\log N + h_2(\rho)+k h_2(1/L)+N^{-A})=o(k+1)\) per query. Shared recycler state contributes one-time \(O(\log N)\) bits. This entropy refinement also remains \(\widetilde O(k)\) and exact. It requires the same small-denominator online recycler as the accompanying DPSS result. Logical random bits are charged, with whole-word buffering as previously.
