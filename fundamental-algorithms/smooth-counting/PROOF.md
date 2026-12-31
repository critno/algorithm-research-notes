# Exact smooth-number counting: adaptive prime split, rounded-log repair, and a growing-order inclusion-exclusion

Private research note, 2026-12-31. Complete mathematical algorithms in the models specified below; no Lean claim and no public priority claim. Let N be a positive binary integer, y an integer smoothness cutoff, and

    Psi(N,y) = #{1 <= a <= N : every prime factor of a is <= y}.

The empty product 1 is smooth for every y. The interesting case is 2 <= y <= N; otherwise return 1 for y<2, or N for y>=N (including N=1). Put b=bitlength(N). The three bounds below may be combined by running the algorithms in parallel, e.g. round-robin simulation, stopping upon the first exact answer. All are deterministic. The first does not rely on the new counting algorithms.

* Algorithm A (word RAM): O(Psi(ceil(sqrt(N y)),y) log N) time, O(Psi(ceil(sqrt(N y)),y)) words, using the usual O(log N)-bit word arithmetic, sorting and Fenwick trees.
* Algorithm B (word RAM with Ni's unconditional-in-his-development prime-counting algorithm as a subroutine): N^(1/2+o(1)) operations uniformly for all y. More explicitly, O(sqrt(N)*polylog(N) * 2^{O(b/sqrt(log(b+2)))}) time. The subpolynomial factor relies on the validity of the cited recent counting engine and Ni's theorem; this is not an independent proof of those external results.
* Algorithm C (deterministic Turing-machine bound from Ni's analytic gadgets and the raw weighted arithmetic-network compiler): Let r be the largest nonnegative integer with (y+1)^r <= N. Uniformly for r <= b^(1/100), time 2^{O((r+1)b/sqrt(log(b+2)))}. In particular, if r=o(sqrt(log b)), the cost is N^o(1), with no constant depending on r substituted into a fixed-r theorem. This quantitative dependence is useful only for sufficiently large y. It is not a general N^o(1) solution for all intermediate smoothness.

## A. Adaptive canonical prefix split

Set S=ceil(sqrt(N*y)). Then y <= S <= N. Enumerate every y-smooth integer in [1,S], making a list A. For each a>1 store lpf(a) (largest prime factor), spf(a) (smallest prime factor); put lpf(1)=1. The smallest factor of 1 is never used.

If n in (S,N] is y-smooth, write its prime factors with multiplicity as

    p_1 <= p_2 <= ... <= p_t.

Let a be the longest prefix product not exceeding S; if empty it is 1. Set b'=n/a, and p=spf(b'). Because n>S, there is a next factor p, so

    a <= S,  a*p > S,  lpf(a) <= p,  a*b' <= N,  b'>=2.

Moreover a > S/p >= S/y, hence

    b' <= N/a < N*y/S <= S.

Therefore a and b' both lie in A and b'>=2. Conversely, fix b' in A with b'>=2 and p=spf(b'). Any a in A satisfying

    lpf(a) <= p,
    floor(S/p)+1 <= a <= min(S, floor(N/b'))

gives the sorted factorization of n=a*b' by concatenating the sorted factor lists of a and b'. All factors of a are no larger than those of b'. The first b'-factor makes the prefix exceed S. Thus a is *precisely* the maximal prefix in that sorted factorization, and n>S. Since sorted factor values with multiplicity are unique by unique factorization, there is only one such a and b' for each n, even if p occurs on both sides of the cut: the number of copies before the cut is forced by the strict threshold. In particular no counting factor for distinguishable occurrences of equal prime values is needed.

The exact answer is consequently

    |A| + sum_{b' in A,b'>=2}
          #{a in A : lpf(a)<=spf(b'), floor(S/spf(b'))< a <=floor(N/b')}.

This is a set of offline 2D dominance/range-counting queries. Sort the records a by lpf(a), sort query records b' by spf(b'), and make a coordinate array of distinct a values in increasing numerical order. Sweep query spf upward; before a query at p, insert into a Fenwick tree every not-yet-inserted a with lpf(a)<=p. Each insertion adds 1 at the numerical coordinate of a. Two binary searches and two Fenwick prefix sums give the desired range count, or zero for inverted bounds. Each list record causes at most one insertion and one query. Setup sorting and all queries take O(|A| log(|A|+1)) word operations.

Enumeration is also genuinely output-sensitive. Sieve all primes <=y in O(y log log(y+2)) word operations; the list includes each integer from 1 through y because each of their prime factors is <=y, so |A|>=y. Recursively extend the sorted prime-factor sequence beginning with 1, each time trying primes indexed at least as large as the previous index, in increasing order; stop that loop at the first candidate exceeding S/current. Every successful extension is a distinct integer <=S, because its sorted prime factor sequence is unique. Every nonunit smooth integer <=S appears, because every earlier prefix is no larger than its product. There are |A|-1 successful edges, and at most one failed upper-bound check per recursion node (plus loop-end checks). The first chosen factor remains the spf; the last is the lpf. Recording these requires O(1) per extension. Stack depth at most log_2 S. Thus enumeration after sieving is O(|A|), and the full claimed bound follows. Word sizes are O(log N); Ny and temporary products have at most 2b bits and fit a fixed number of words. The arithmetic count can equally be stated with polylogarithmic overhead if word division is not unit cost.

### A.1 Parameterized consequences

For fixed C>1 and y=floor((ln N)^C), S=N^(1/2+o(1)). Choose sigma=1-1/C+1/sqrt(ln ln N) for sufficiently large N that sigma is in (0,1). Rankin's elementary inequality gives

    Psi(S,y) <= S^sigma * product_{p<=y}(1-p^{-sigma})^{-1}.

Because sigma is bounded away from zero by a C-dependent positive constant, -ln(1-p^{-sigma}) <= C' p^{-sigma}. Also for sigma bounded away from 1 (as it is for this fixed C eventually),

    sum_{p<=y} p^{-sigma} <= sum_{2<=j<=y} j^{-sigma}
                          <= 1 + y^{1-sigma}/(1-sigma)
                          = o(ln N).

The last equality follows from y^{1-sigma} <= ln N * exp(-C sqrt(ln ln N)). Thus Algorithm A runs in

    N^{(1-1/C)/2+o(1)}.

For y<=(ln N)^{1+o(1)}, the same type of choice with sigma=o(1) can be made; alternatively use the elementary usual smooth-count estimate. Explicitly, if ln y <= (1+eta_N) ln ln N, eta_N->0 and y->infty, choose sigma = max(2|eta_N|, 1/sqrt(ln ln N)) plus 1/sqrt(ln ln N). Then sigma=o(1), sigma ln 2>0, the bound -ln(1-p^{-sigma}) <= O(1/sigma) p^{-sigma}, and y^{1-sigma} <= ln N * exp(-Omega(sqrt(ln ln N))); the O(1/sigma) factor is harmless. Bounded y is even easier by enumerating exponent choices. So in this small-cutoff regime A is N^o(1).

The same canonical split works for any prescribed set of allowed prime factors, as long as that set can be enumerated at the cost claimed and all primes used are <=y. If squarefree products are wanted, require the strict lpf(a)<spf(b') and enumerate only squarefree smooth records (use strictly increasing prime indices). For intervals, count by the difference of two prefix answers. We do not claim any short-interval listing bound from this count.

### A.2 Comparison with prior exact algorithms

Daniel J. Bernstein, 1995, [Enumerating and counting smooth integers](https://cr.yp.to/papers/epsi.pdf), Section 3 Algorithm 3 splits the fixed generator set G={p^{2^k}: p<=y, k>=0} into two disjoint predetermined subsets. It enumerates each subset-product list up to N, then sweeps sorted products. Algorithm A instead chooses a canonical sorted-prime cut depending on each full product. Its two lists have the same allowed primes (strict ordering of values and the maximal-prefix condition remove multiplicities), and both have the smaller cap S. This is a distinct algorithm.

The difference in parameterized bounds is demonstrable for this exact fixed-generator-partition algorithm. For y=(ln N)^C, C>1, one part of every two-piece partition contains at least pi(y)/2 of the generators p themselves. By the prime number theorem, the number u of those primes has ln u = C ln ln N-O(ln ln ln N). Let t=floor(ln N/ln y). Every t-element subset of those generators gives a distinct product <= y^t <=N. Since u/t -> infinity, the list that this part of Algorithm 3 explicitly enumerates has length >= binom(u,t) >= (u/t)^t = N^{1-1/C+o(1)}. This proves no general lower bound for smooth counting, not even for all meet-in-the-middle approaches; it just explains why the older particular fixed-generator split does not yield our exponent in this regime.

Bach and Sorenson, [Algorithms to generate random factored smooth integers](https://link.springer.com/article/10.1007/s40993-026-00799-y), 2026, Lemma 2.1, give the exact full enumeration bound and discuss approximate counting and ranking/sampling. Parsell and Sorenson, 2006, also survey exact enumeration and earlier algorithms (see B below). I did not find the adaptive canonical split in these primary sources. A broader literature search is required before any publication or claim that this is the first such exact bound.

## B. Exact integer logarithmic buckets and narrow repair

Bernstein's [Arbitrarily tight bounds on the distribution of smooth integers](https://cr.yp.to/papers/psi.pdf), 2002, already uses rounded-logarithm Euler products and fast power series exponentiation. Parsell and Sorenson's [Fast Bounds on the Distribution of Smooth Numbers](https://butler.elsevierpure.com/ws/portalfiles/portal/40119402/Fast%20Bounds%20on%20the%20Distribution%20of%20Smooth%20Numbers.pdf), ANTS 2006, Algorithm 3.1, groups approximate prime weights by taking differences of pi at logarithmic bucket endpoints. These parts are not new. The combination below uses modest precision, exact integer threshold construction, Ni's improved exact prime counts, and exact correction of all overcounted integers. Bernstein's 2002 Section 4 exact-case method instead increases accuracy until there is no possible integer boundary error, then uses sparse enumeration or fixed partition rather than this repair; Parsell--Sorenson state rigorous upper/lower bounds, not this corrected all-y exact cost.

### B.1 Weights without floating-point issues

For sufficiently large N, choose K=ceil(sqrt N), Q=K^2, and define the rational beta=(K+1)/K only for analysis. Compute successive integers

    T_0=Q,
    T_{j+1}=ceil((K+1)*T_j/K).

Writing A_j=T_j/Q gives beta*A_j <= A_{j+1} < beta*A_j+1/Q. Summing the geometric recurrence or inducting yields

    beta^j <= A_j <= beta^j + (K/Q)(beta^j-1) < beta^{j+1},

because K/Q=1/K and beta=1+1/K. The last strict inequality holds also at j=0. The sequence is strictly increasing. Stop at the first index J with T_J>Q*N. Hence

    J-1 <= log_beta N < J+1,
    J <= log_beta N+1 = O(K b).

For every integer p in [2,N], let w(p) be the largest j with T_j<=Q*p (so j<J). Then beta^w <= A_w <= p < A_{w+1} < beta^{w+2}, or

    w(p) <= log_beta p < w(p)+2.                         (B1)

All weights are positive when K>=2. For K>=5 they are at least K ln(2)-2 >= K/4, since ln beta <=1/K. No decisions about logarithms or exponentially close real values have to be made: the table and classification are exact integer arithmetic. All T_j through the stopping index are O(Q*N), with O(b) bits; the constant number of larger arithmetic intermediate words has O(b) bits. Compute the integer boundaries C_j=ceil(T_j/Q). Weights j correspond precisely to the intervals [C_j,C_{j+1}-1]. Coincident integer boundaries give empty intervals; nothing goes wrong. By restricting each interval to [2,y], define c_j as its prime count, zero when empty. For a nonempty restricted interval [a,d], c_j=pi(d)-pi(a-1), no list of its individual primes needed.

There are J=O(K b) consecutive buckets. Ni's [Exact prime counting and deterministic prime finding in time N^{o(1)}](https://hexagonmath.org/2612.00123v1), Theorem B, gives a single deterministic algorithm for pi(t) in 2^{O(bitlength(t)/sqrt(log(bitlength(t)+2)))} steps. All our t are at most N, and its bound is at most 2^{O(b/sqrt(log(b+2)))} uniformly, including small t by a constant adjustment. Thus computing every c_j costs O(K b * 2^{O(b/sqrt(log(b+2)))}). One may run that Turing-machine subroutine on the word RAM, with each addressed tape-cell access an ordinary O(log N)-bit memory operation. There is no adaptive undecidability or primality approximation.

### B.2 Exactly what the truncated Euler product counts

Define for any y-smooth positive integer n

    W(n)=sum_{p<=y} v_p(n) w(p).

From unique factorization,

    [z^d] F(z) = #{y-smooth n : W(n)=d},
    F(z) = product_{1<=j<J}(1-z^j)^{-c_j}.

Let A=sum_{d=0}^J [z^d]F. If n<=N and smooth, W(n)<=log_beta n<=log_beta N<J+1, and W(n) is an integer, so W(n)<=J. Thus A >= Psi(N,y).

Conversely, W(n)<=J and all weights are at least K/4, giving Omega(n) <=4J/K. The bound ln(1+1/K)>=1/(K+1) follows by integrating 1/(1+t). Hence J <= (K+1) ln N+1 <=2Kb for large enough N, so Omega(n)<=8b. Summing (B1) with multiplicity and using J ln beta <= ln N+ln beta gives

    ln n < (W(n)+2 Omega(n))*ln beta
          <= ln N+(1+16b)/K
          <= ln N+17b/K.

For K>=34b, 17b/K<=1/2 and exp(t)<=1+2t on [0,1/2] by the series or convexity bound. Every counted n is consequently bounded by the explicit integer

    U=N+ceil(40*N*b/K).

In particular U<=2N for sufficiently large N (e.g. require K>=80b). All exceptions to any of these fixed numerical thresholds lie in a finite initial range, where an ordinary exact sieve can be used; this does not affect the asymptotic statement. The important fact is U-N=O(sqrt N*b), proved without assuming anything about the short-interval distribution of smooth numbers.

### B.3 Computing A using fast formal power series over a finite field

Choose two distinct primes q1 in (J+1,2(J+1)) and q2 in (2(J+1),4(J+1)), using Bertrand's postulate (J+1>1) and an ordinary sieve up to 4(J+1). This costs O(J log log(J+2)) arithmetic; the primes have O(b) bits. Both are >J. Since J+1>log_beta N>=K ln N, q1*q2>2N>=U for sufficiently large N. Thus the integer A, which is at most U, is uniquely reconstructed by CRT from its two residues. (A single larger Ni-found prime would work as well; we do not need it.)

Over either field, all denominators 1 through J are invertible. The formal logarithm is

    log F(z) = sum_{1<=j<J} c_j * sum_{k>=1} z^{jk}/k.

Truncate after degree J, evaluate each coefficient by the harmonic loop over multiples jk<=J, and use the inverses 1 through J computed with O(J polylog(N)) bit arithmetic or the usual recurrence. There are O(J log(J+1)) additions/field multiplications. The truncated exp of this zero-constant series gives the actual F coefficients modulo q. Standard fast Newton doubling in a field of characteristic >J, using logarithm via derivative, inverse, integration, computes exp in O(M(J) log J) field-arithmetic time, where M(J) is the polynomial multiplication time. For clarity its step is F_new=F_old*(1+G-log F_old) modulo z^{2l}, assuming F_old=exp(G) modulo z^l. The discrepancy starts in degree l, so terms of its exp of order >=2l vanish; this proves doubling. Series inversion is the usual Newton step. Fast polynomial multiplication over O(b)-bit prime fields is available by reduction to integer multiplication (Kronecker packing coefficients with O(b+log J) bits so intermediate convolutions do not carry, then reducing mod q). With fast exact integer multiplication this costs J*b^{O(1)} bit work per fixed number of such operations; factor log J is likewise polylogarithmic. Thus evaluating both truncated Euler products and summing their coefficients takes O(J polylog N) work on the word RAM with no transcendental computation. The finite-field result equals the reductions of the integer coefficients: all displayed logarithm/exp identities hold in each truncated ring because degrees are <=J<q. Recover A unambiguously from the two residues.

### B.4 Correct every excess locally

Factor every integer in the interval (N,U] by segmented sieving. Sieve p<=floor(sqrt U). Maintain the residual value for every n in the interval; for each such prime traverse its multiples in the interval, removing all factors p and recording the exponent. After processing all those primes, any residual greater than 1 is prime: otherwise its least prime factor is <=sqrt(residual)<=sqrt U and would already have been removed. The actual number of attempted multiple visits is at most

    sum_{p<=sqrt U} (H/p+1) = O(H log(U+1)+sqrt U),
    H=U-N.

The weaker harmonic bound suffices. Successful divisions total at most H*log_2 U, as each removes at least one factor 2 in magnitude. Initialization, prime sieve, and all factor loops take O((H+sqrt U) polylog N) work and storage bounded by O(H polylog N+sqrt U). For each n factorized, if any prime factor exceeds y, it was never counted; otherwise compute W(n) exactly from the stored threshold table via binary searches for its prime factors. If W(n)<=J, decrement A by one. Each factorization contains O(log U) factors with multiplicity. By B.2 every and only overcounted integer is corrected once. Return the resulting integer.

The sum of the exact bucket, series, and correction costs is

    O(K b * 2^{O(b/sqrt(log(b+2)))} + (K b+N b/K+sqrt N) polylog N)
    = N^{1/2+o(1)}

for K=ceil sqrt N. This does not claim sqrt-bound novelty without full independent literature review; it proves the exact cost under the cited Ni theorem. It works uniformly for every cutoff y. Replacing Ni by the classical N^{1/2+o(1)} exact pi routine would not prove the same arbitrary-y sqrt bound, which is why the new count subroutine matters.

## C. Uniform large cutoff and a growing number of prime witnesses

Define C_0=N, and for j>=1 set

    C_j = #{(m,p_1,...,p_j): m>=1, y<p_1<...<p_j primes,
                              m*product_i p_i<=N}.

Inclusion-exclusion over prime divisors larger than y proves

    Psi(N,y)=sum_{j=0}^r (-1)^j C_j,

because for each n<=N having d distinct prime factors >y the contribution is (1-1)^d. The number d<=r by the product bound, and every m appears exactly once as the cofactor of the chosen set. Compute r by integer multiplication until exceeding N; never use rounded logarithms.

The old fixed-number admissible-sums theorem (Ni Theorem 10.4) cannot be invoked uniformly with j growing. We instead describe directly its pointwise analytic expression, exact integer rounding and raw network size.

### C.1 Analytic formula and precision that is only O(b), not O(j b)

For each candidate integer n_i>=2 use Ni Lemmas 3.1--3.2:

    1_prime(n_i) =
       - sum_{d_i | n_i, x_i in U(n_i), z_i in U(d_i)}
          log(n_i/d_i)/log n_i * e(x_i/n_i) * e(z_i/d_i),

with e(t)=exp(2*pi*i*t), U(d) the reduced residue classes 0<=x<d (including 0 when d=1). Terms with d_i=n_i have log 1=0 and may be omitted. Replace p_i in C_j by candidate integers y<n_1<...<n_j and expand the product of these j pointwise indicators. The true C_j is an integer. The domain includes m>=1 and m*product n_i<=N.

For each n_i, choosing d_i,x_i,z_i yields at most n_i^3 raw tuples (at most n_i choices each, no need the sharper divisor bound). Across all slots this is <=(product n_i)^3<=N^3. The number of (m,n_1,...,n_j) in the domain, even without ordering and lower cut, is at most

    sum_{1<=n_i<=N} N/product_i n_i
    = N * H_N^j <= N*(1+ln N)^j.

Thus the TOTAL number of analytic terms is at most N^4(1+ln N)^j, not N^{O(j)}. This sharper global domain bound is why uniform precision beta=2b suffices even when j grows.

Use Ni Theorem 5.3 and Sections 5--6 at precision beta=2b. Its certified table generator runs in polynomial time in beta. The four evaluations per slot represent log m_i, 1/log n_i, e(x_i/n_i), e(z_i/d_i), using m_i=n_i/d_i and the binary-length bins from Ni (with m_i>=2 after zero-term omission). Every exact factor's magnitude on this real domain is <=beta+1 (the log <=ln N, reciprocal <=1/ln2, phases unit), and every approximation is within delta_beta=2^{-6beta-6} and has magnitude <=beta+2. The product of 4j factors changes by at most 4j*(beta+2)^{4j-1}*delta_beta by telescoping one factor at a time. Total error for the approximate C_j is at most

    N^4(1+ln N)^j * 4j*(beta+2)^{4j-1}*2^{-6beta-6}.

For 1<=j<=b^{1/100}, the base-two logarithm of this bound is <=4b+O(j log(b+2))-12b-6 < -1 for sufficiently large b, uniformly in j. Therefore rounding the real part of the computed approximation gives C_j exactly. No factorized accuracy is assumed at a changing precision per slot. Handle the finitely many smaller b by brute force.

### C.2 Actual integer query expansion

Use Ni Lemma 5.7, Section 7.1, and Lemmas 7.1--7.2. Each evaluator at a rational point a/q belongs to s^{-1} Z[i], with the common denominator s=s_beta=M_beta*2^{p_beta+t_beta}, log s=O(beta). The integer numerator is a sum over M_beta=O(beta) pole choices, two component choices and an appropriate sign. Partition by the binary-length bins of n_i and m_i and the d_i=1 branch, and by the component sign bits exactly as in Ni Section 7.1. For j slots this yields

    at most (O(b^2)*2*(O(b))^4*16)^j = b^{O(j)}

queries, each an integer coefficient times an integer count, with coefficients computed by products of the chosen table residues and fixed signs (including (-1)^j). All these coefficients have O(j b) bits. The signed sum divided by s^{4j} is the approximation from C.1. Sum one query at a time; the signs may cause cancellation, but all arithmetic is exact over Gaussian integers. The numerator/denominator have polynomial bitlength: even the count over all O(j) O(b)-bit variables is <=2^{O(jb)}, and multiplying the number of queries adds O(j log b) bits.

One query consists of j copies of the actual head and four kernel blocks in Ni Section 7.2/Table 1, with free weight-n coordinate omitted (the desired prime indicator has weight 1 as in Section 8.2). Each head encodes n_i=d_i*m_i, the reduced-residue conditions, and the unique canonical nonnegative Bezout pair in the specified branch, along with exact bin and sign conditions. Each kernel block computes the quadrant/sign and the component quotient using constant-degree integer arithmetic and the unique Euclidean quotient/remainder, all inputs pinned to the table constants or head coordinates. A free integer < the kernel quotient gives exactly its intended multiplicity. In particular all copied auxiliary variables are uniquely determined except the free multiplicity variables, as in Ni Proposition 7.4. These are constant-size arithmetic descriptions per head/slot, not an oracle prime test or an unknown polynomial-size circuit.

Add the exact constraints y<n_1<...<n_j<=N, 1<=m<=N, and m*product_i n_i<=N. Compute the product through a chain (or balanced tree) of positive integer products with intermediate values required <=N. This does not exclude any feasible tuple because all factors are >=1. A product u*v=w can be represented in the arithmetic library by u*v=w*1, with two product records in one carry chain, so every intermediate is uniquely determined. Adjacent comparisons have coefficient mass 1. Therefore one query has T=O(j+1) variables/products/chains/comparisons, all fitting O(b) bits at level 0 of a top parameter B0=C*b for some fixed sufficiently large constant C independent of j (Ni Section 7.3 bounds every head/kernel value at precision 2b, and the additional positive products are <=N). The total requested bit width is S=O((j+1)b). All object lists, constants, branches, and context generation have bit complexity polynomial in b for j<=b^(1/100); enumerate the b^{O(j)} indices with a mixed-radix counter, not assuming a polynomial number of indices in the growing-j model.

### C.3 Uniform raw grouping, with no fixed-spread claim

For the full detailed actual raw family wire/degree and reader estimates, see the companion note [dirichlet-power-uniform-weighted-proof.md](dirichlet-power-uniform-weighted-proof.md), Sections 2--3. In brief, from the generic (pre-spread) arithmetic-network estimates in Tulsyan's pinned library (ArithLNetCount: numAW_eq, aBSum_le'; ArithLNetDeg: g_mul_card_inc_le'; ArithLNetParsimony: arithNet_value), the actual number U of incident bits, and the maximum bits P per node in the g-node label system, satisfy

    U=O(S+T sqrt b),
    P=O((S+T sqrt b)/g + T b^{3/4}+1).

These estimates require well-formedness, not a bound with a constant spread parameter. The uniform polynomial-time readers are the generic context maker and local checks there, and the label weights are 0/1.

Apply Ni's Theorem 2.3 grouping sequence, selecting its largest K<=b^{1/40}, hence log K=Theta(log b), and set g=3K^8. Let s0=j+1, so S=O(b s0), T=O(s0)<=O(b^(1/100)). Then U=O(bs0), and

    gP/K=O(bs0/K + K^7*T*b^{3/4}+K^7)
         =o(bs0/sqrt(log b)).

Indeed the second term is O(s0*b^{37/40}), a fixed-power saving relative to b*s0. The remaining grouping terms K^2 log(poly(b)) and log(K^g) are O(b^{1/20} log b) and O(b^{9/40} log b), each o(b/sqrt(log b)). The grouped clique exponent is O((U+gP/K+K^2)/sqrt(log b)), giving one count in

    2^{O((j+1)b/sqrt(log(b+2)))}.

This substitutes the actual growing-j budgets, not Theorem 2.6 or Theorem 10.4 with an unverified uniform constant. Specifically s0 can exceed log b up to b^.01 here: the previous weighted companion proof's restriction to O(log b) was only the range of its application, not necessary for these displayed estimates; all overhead parameters are still polynomial in b, and the main exponent and subordinate terms above explicitly show this. The generic arithmetic-network compiler and counting algorithm are uniform in the actual descriptor and unary parameters. As in the companion note/Ni machine simulation, fixed-polynomial overhead in stepped-machine running time and size preserves this exponential rate. No claim is made for r>b^.01, even though some of the bounds might admit a further extension.

The number of indices b^{O(j)} contributes exponent O(j log b), negligible compared with (j+1)b/sqrt(log b). Summing across j<=r, computing beta tables once, and rounding C_j separately, yields the claimed uniform deterministic time

    2^{O((r+1)b/sqrt(log(b+2)))}.

For each epsilon>0 the estimate implies existence of fixed constants c_epsilon>0 and b_epsilon such that for b>=b_epsilon and r<=c_epsilon sqrt(log(b+2)), the time is <=N^epsilon (adjust constants for b/log N). A single algorithm thus has N^o(1) time on every regime with r=o(sqrt(log b)). This includes cutoffs y>=N^{1/f(b)} for f(b)=o(sqrt(log b)); it neither treats y=exp(sqrt b) as small-r nor treats every y=N^{o(1)} as covered. The ordinary elementary complement formula for y>=sqrt N is the r<=1 special case; the point here is actual uniform growing r.

## Remaining problem

These three algorithms cover all cutoffs with a uniform sqrt upper bound and improve both ends parametrically. They do not establish an N^o(1) algorithm for all intermediate cutoffs. For example y=exp(sqrt(log N)) has r approximately sqrt(log N) and a smooth count of N^{1-o(1)}; neither the canonical split nor the current analytic growing-r proof yields subpolynomial time there. A genuinely new way to combine many prime factors without paying a number of full-precision prime-indicator copies proportional to r would be needed. The arbitrary exact multiplication-table distinct-product count remains unclosed: counting (a,b) pairs is insufficient because one product can have many admissible factorizations, and sorted-prime maximal prefixes need not give an admissible pair even when some other factorization does.

All new results above are paper proofs, conditional only on the cited external new counting algorithm where explicitly stated. Tests in the companion Python script check combinatorial identities, exact threshold classification, the finite-field coefficient recurrence/CRT and excess correction, not the external analytic/kernel implementation or the asymptotic performance of the fast FPS algorithm.
