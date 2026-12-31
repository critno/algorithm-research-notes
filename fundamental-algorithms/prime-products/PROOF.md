# Exact primorial and least common multiple modulo high prime powers

Private mathematical research, 2026-12-31. This uses the established deterministic counting engine and Ni's prime indicator, not a new primality test. New ingredient: multiplicative aggregation by p-adic bins and precision-aware Newton identities, with only a logarithmic number of full-width modular multiplication gadgets in each weighted prime query. No prime list is required by the asymptotic algorithm.

## 1. Theorem

For binary N>=2 and a prime-power modulus p^a (p prime, a>=1), put
b=bitlength(N), A=bitlength(p^a), L=b+A+8. Define

    P(N) = product_{q<=N, q prime} q,
    C(N) = lcm(1,2,...,N).

There is a single deterministic Turing-machine algorithm computing P(N) mod p^a and C(N) mod p^a in

    2^{ O( L log_2 log_2 L / sqrt(log_2 L) + log_2 p ) } * poly(L).     (1)

The same bound holds for the p-adic unit parts, namely P(N)/p^[p<=N] and C(N)/p^v where v=max{j:p^j<=N}, reduced modulo p^a. The O(.) constant and polynomial are independent of N,p,a. We assume p is given prime (this promise can also be checked in polynomial bit time by AKS). The input can explicitly supply p,a, and construct p^a in poly(A+log a+log p) bit time, which accounts for output precision. A is the bit length of the numerical modulus; we do not claim running time sublinear in that output precision when a is itself succinctly represented.

For a binary general modulus M>=2, let A=bitlength(M) and Pmax=max{p : p prime, p divides M}. The full two functions modulo M can be computed in

    2^{ O( (b+A+8) log_2 log_2(b+A+8) / sqrt(log_2(b+A+8))
           + log_2 Pmax ) } * poly(b+A).                              (2)

This holds given the prime-power factorization of M, and also without it: deterministic trial division through its largest prime factor takes at most Pmax*poly(A) time. CRT is explicit. There is no promise of fast factorization of arbitrary large primes beyond this charged term.

In particular, if A=O(b) and log Pmax=o(b), the algorithm is N^{o(1)}, even when a prime-power component has exponentially many residues in b. For fixed p, A=O(b), the sharper rate is 2^{O(b log log b/sqrt(log b))}. Uniform epsilon interpretation: for each fixed C>0 and epsilon>0, choose a sufficiently small c>0 (depending on C,epsilon and the absolute engine constant) and sufficiently large b0. For A<=Cb, b>=b0, log Pmax<=cb, and sufficiently large b to absorb the polynomial factor, the time is <=N^epsilon (increase constants to cover bounded inputs). For the fixed-p bound, c is unnecessary. The general formulation (2) retains actual output length A instead of pretending every M is at most N^{O(1)}.

Examples: find the bottom b bits of the primorial, or the p-adic unit part of C(N), for N with b binary digits and p=2, in deterministic N^{o(1)} time. C(N) mod 2^b itself would be uninteresting: v_2(C(N))=b-1, so it equals 2^{b-1}; the nontrivial full-LCM example is C(N) mod 2^{2b}. This does not compute all bits of P(N)/C(N) in sublinear output time, nor solve arbitrary large prime moduli, nor improve the separate factorial N! mod a large prime problem.

## 2. Why multiplying primes is harder than adding; the exact bin identity

Ni's exact prime count, and its fixed progression extension, allow one to multiply residue r a known number of times modulo a small fixed modulus. That alone costs a query for every residue if the modulus grows. For p^a there can be exponentially many residues in b, even if the prime p is 2. We instead need only few leading p-adic digits of a residue representative; the remaining part is small in the p-adic sense.

Choose

    D = ceil(sqrt(log_2 L)),  k = max(1,ceil(a/(D+1))),
    B = p^k,  d = floor((a-1)/k).

Then d<=D since k(D+1)>=a. For each 1<=r<B with p not dividing r, consider the finite list I_r of all primes q<=N with q=r+B*t_q, t_q>=0. The condition gives a UNIQUE t_q for each such prime. All primes except p itself belong to exactly one bin (if p>N, none are excluded). Empty bins are permitted; residues r>N may be skipped, but this is not needed for the bound.

Let C_r=|I_r| and e_j be the j-th elementary symmetric polynomial of its t_q values (e_0=1 and e_j=0 for j>C_r). In Z/p^a Z, r has an inverse. Expanding the product,

    product_{q in I_r} q
     = r^{C_r} product_{q in I_r} (1 + B*r^{-1}*t_q)
     = r^{C_r} sum_{j=0}^d (B*r^{-1})^j e_j   mod p^a.               (3)

Every term beyond d has factor B^{d+1}=0 modulo p^a; no analytic approximation occurs. For example if a=2k exactly, only e_0 and e_1 are needed. This identity remains correct when t_q=0 or C_r=0; the empty product is 1.

It now suffices to compute C_r exactly, and the power sums

    S_j = sum_{q in I_r} t_q^j     (1<=j<=d)

at a modest p-adic precision. Although S_j as an exact integer may have j*b bits, we avoid constructing all of those bits in a prime-count query. Instead we ask for their residues in the larger modulus

    Q = p^{a+v_p(d!)}.

Its bit length is A+O(d+1), because v_p(d!)<=d/(p-1) and log_2(p)/(p-1)<=1 for primes p>=2. In particular, log Q=O(L) since d<=D. The factorial valuation is computed by repeated exact divisions in polynomial L time; d=0 means Q=p^a and no S_j query.

## 3. Newton's identities without invalid division modulo a prime power

Over the integers, the formal derivative of E(X)=product_{q in I_r}(1+t_q X) gives

    E'(X) = E(X) sum_q t_q/(1+t_q X),

so comparison of coefficient X^{j-1} yields the exact recurrence

    j e_j = sum_{i=1}^j (-1)^{i-1} e_{j-i} S_i.                      (4)

Naively dividing by j in Z/p^a Z is not legitimate when p divides j. Here is a direct algorithm that accounts for lost precision and only uses the residues S_i mod Q.

Define Q_j=p^{a+v_p(d!)-v_p(j!)} for 0<=j<=d. Thus Q_0=Q and Q_d=p^a. Store e_0=1 and after step j store an integer representative of e_j modulo Q_j. At step j, every previously stored e_{j-i} has precision at least Q_{j-1}. Compute the nonnegative residue R_j of the right side of (4) modulo Q_{j-1}, using the S_i mod Q. Write j=p^h u, h=v_p(j), gcd(u,p)=1. We have Q_{j-1}=p^h Q_j. The true right side is j e_j, so R_j is divisible by p^h AS AN INTEGER (because the true value and its modulus are divisible by p^h). Divide exactly and obtain

    e_j mod Q_j = (R_j / p^h) * inverse(u mod Q_j) mod Q_j.           (5)

The above induction proves this yields the exact residue at each step, even for p=2 and j highly divisible by p. All Q_j are known positive powers, and only units are inverted. After d steps every e_j is known modulo at least p^a, sufficient for (3). Computing (4)--(5) uses O(d^2) modular additions/multiplications and d inversions on O(L)-bit numbers. We can use ordinary polynomial-time big-integer arithmetic and Euclid; no fast arithmetic claim is needed.

Exponentiate r^{C_r} by binary exponentiation (C_r<=N has b bits). Then evaluate (3), combine bins modulo p^a, giving the unit part of P(N). Multiply by p if p<=N to obtain P(N) itself (or return zero when a=1 and p<=N). All per-bin work outside prime queries is polynomial in L.

## 4. Exact weighted prime-count queries

We use Ni, [Exact prime counting and deterministic prime finding in time N^{o(1)}](https://hexagonmath.org/2612.00123v1), his Theorem 2.3 generic network grouping (from the imported counting engine), Sections 3,5--7 analytic indicator and arithmetic expansion. We reuse the original pinned Tulsyan arithmetic-gadget construction, [commit 4193596](https://github.com/xennygrimmato/eth-hamiltonicity/tree/4193596/lean-bridge-anthropic/bridge/EthFollowup/Primes). Its fixed-spread specialization alone would not justify a number of arithmetic objects growing with D. The actual uniform bill is proved in Section 5 below.

For one (r,j), choose arithmetic candidate n satisfying 2<=n<=N, n=r+B*t with t>=0. r and B are pinned input constants. All t and the linear equation are unique for n. For C_r use weight 1. For j>=1 compute the integer z=t^j mod Q, 0<=z<Q, by binary modular exponentiation inside an arithmetic-description count:
- First t=Q*h_0+t_0 with 0<=t_0<Q and h_0>=0.
- Start at 1 and for each binary exponent bit perform a square and if necessary multiply by t_0. Each modular multiplication u,v -> z' is represented by

       u*v = Q*h + z',  0<=z'<Q, 0<=h<Q.

  All u,v are known to lie in [0,Q); the relation has exactly one solution h,z' by Euclidean division; h<Q follows from u*v<Q^2. The initial quotient h_0<=N and the remainder are also unique. This includes t=0 and j>=1.
- A new free integer w with 0<=w<z provides exactly z choices. For z=0 it provides no choices. Thus the exact sum of these choices over prime n is sum_{q in I_r} (t_q^j mod Q), whose residue modulo Q is S_j mod Q.

No discrete logarithm or modular exponent with guessed very large exponent is hidden in this construction; j is known, j<=d<=D, and we use O(1+log_2(j+1)) constrained multiplication/quotient/variable objects. All input/intermediate numbers are bounded by an absolute constant power of NQ B+2, hence O(L) bits. Products can be encoded as separate binary product records followed by addition/equality/carry chains with constant coefficient mass. For example equation u*v=Q*h+z' uses two multiplication records plus a linear term in the same chain; alternatively form each separately and a linear equality. Constraints impose the actual numeric bound, not just padded bit widths.

We justify using weight and extra arithmetic objects with Ni's prime indicator, rather than plugging variable j into a theorem stated for fixed finite systems. At n>=2, his exact identity (Section 3) is

    1_prime(n) = - sum_{m|n, x in U(n), y in U(m)}
       log(n/m)*(1/log n)*e(x/n)*e(y/m),

where U(s) denotes reduced residues (U(1)={0}), e(v)=exp(2*pi*i*v). Terms n/m=1 give zero and may be omitted. Choose common certified precision beta=8(L+1); there are at most N^4 Q base terms including the extra free w<Q. In count-query case weight 1 no extra w is needed. Each of the four true analytic factors is bounded in magnitude by beta+1. Ni Theorems 5.3,5.5 and 6.1 construct approximants with error <=2^{-6beta-6} on the normalized rational arguments and all certified pole/residue tables in polynomial beta time. Telescoping four factors gives total error at most

    N^4 Q * 4(beta+2)^3 * 2^{-6beta-6} < 1/2

for our precision choice (finitely small cases can also be checked directly). Restricting to unique arithmetic constraints and w choices does not add multiplicity beyond Q. Taking the real part and rounding the exact rational approximation therefore recovers the wanted nonnegative integer sum, not only its residue.

More explicitly, the kernel expansion of Ni Sections 7.1--7.2 partitions by normalized binary-length bins, reduced-residue m=1 case, chosen pole/component and sign branches (a fixed polynomial in beta many combinations). Each reciprocal Cauchy kernel component is a signed integer coefficient times a nonnegative integer quotient with common denominator of O(beta) bits. Each quotient can be counted by one witness range 0<=v<kappa, kappa=floor(numerator/denominator), with unique quotient and remainder. The gcd test uses the unique inverse u in [1,n-1] in x*u=1+n*c with 0<=c<x, and the analogous m inverse (the m=1,y=0 branch is explicitly pinned). The normalized rational operands and their constant-size polynomial expressions are O(beta)-bit quantities; hence per kernel/head there are O(1) well-formed arithmetic objects with constant-size product/addition/comparison constraints, and all auxiliary variables except explicit multiplicities are uniquely forced. This is the same real/nonnegative integer expansion used in Ni's proof (coefficients may be Gaussian integers; we sum them exactly). Our input-dependent arithmetic circuit only restricts and weights n; its modular quotient witnesses are unique. No new analytic estimate for prime powers or growing-degree polynomials is used.

Thus each of polynomially many expanded integer queries is a well-formed arithmetic description of T=O(1+log(D+1)) objects (including fixed prime head and kernel objects), all with common bit budget W=O(L), and all constants explicitly constructible in poly(L) time. Each integer count has O(T L) bits by the finite box count; exact recombination and rounding of the signed sum use polynomial L bit arithmetic. We finally reduce modulo Q. The same machinery with no powering or extra w gives exact C_r (not C_r modulo Q), needed for exponent r^{C_r}.

## 5. Uniform network bound with actual object count

For completeness we prove the needed uniform, rather than fixed-T, rate of the arithmetic count. It suffices to use a common top bit budget W=Theta(L) for all T objects (no multiscale savings needed). Use the actual two-dimensional transform and carry gadgets from Tulsyan's pinned library (cited above), e.g. ArithLShape/ArithLNetCount/ArithLParams/ArithLNetParsimony/ArithLNetDeg/ArithLPackage. We give a direct local graph construction and count its bits; it is the same Fermat-ring multiplication layout.

Represent each bounded natural input by ell=s^2=Theta(sqrt L) limbs in radix R=2^h, h=Theta(sqrt L), s a power of 2 of order L^{1/4}; choose constants and round up ell,h so ell*h>=W. Represent a multiplication by ordinary two-dimensional convolution of the limb arrays indexed i+s*j with 0<=i,j<s, padded to side 2s. Use modulus 2^J+1 where J is a positive multiple of s, 2^J>ell(R-1)^2 and J=O(sqrt L), and the root omega=2^{J/s}. It satisfies omega^s=-1; since s is a power of 2, every nontrivial geometric sum of omega powers of length 2s cancels in pairs separated by half its order. Also 2s is invertible in the odd modulus. Hence the usual row/column DFT, pointwise product, and inverse column/row recover exact integer convolution coefficients (<2^J+1). Flattening exponents i+s*j sums at most two coefficient positions at the same exponent, and exact signed carry u_i+D_i=R*u_{i+1} with initial/final carries zero enforces arithmetic equality. The carry is uniquely forced by the coefficients and has O(sqrt L) bits by the geometric recurrence bound. Bounded signed sums of constant many products use the same chain with zero padding; integer comparisons have a uniquely forced three-state high-to-low scan. Other arithmetic components are copies or range pins, so every desired arithmetic assignment has exactly one extension to its circuit wires. Details of exactly these convolution/carry checks also appear in our independent prime-digit-circuit note.

Each object introduces O(ell)=O(sqrt L) wires carrying O(sqrt L)-bit labels, and a constant number of stage families: either O(ell) bounded-degree cells or O(s) row/column vertices of degree O(s). Thus per object total shared-bit incidence O(L). Arithmetic variables reused by multiple objects need at most O(T) copies of each limb, charged to the using objects; balance sources within each variable's contiguous limb stage. If one variable has O(T) consumers, its source degree is O(T) and its worst per-node load is bounded by the sum of O(T) copies' loads, which fits the estimate below; total uses across all variables are O(T) because every constraint has constant arity. For each stage distribute consecutive vertices as evenly as possible across g nodes. Set each node's local weight to 1 exactly when its local arithmetic checks pass. For every cross-node wire take both copies and enforce their equality via the single concatenated equality relation for that node pair. Internal wire labels are stored once within the node. This is precisely a valid binary shared-label interaction of Ni Definition 2.2, with all numeric weights bounded by 1, and unique deterministic auxiliaries; it requires no explicit 2^P-size table construction. Local readers can verify DFT rows, carries, comparisons and pin/check predicates by polynomial-time ordinary big-integer arithmetic.

Consequently the actual raw network has total shared bits and maximum node bit burden bounded by

    U=O(T L),
    P=O(T*(L/g+L^{3/4}+1)).                                          (6)

The additive L^{3/4} comes from at most one extra row/column vertex per family per node, times O(s) labels of O(sqrt L) bits; source copy imbalance is <=O(T sqrt L). Local stored labels and shared incident bits both fit P. The explicit finite graph layouts, bit widths, constants, and local readers are uniform polynomial L time, since T=O(log(D+1))=O(log log L), g below is polynomial and all primitive gadgets have polynomial size. In particular no constant in (6) depends on the variable number T of arithmetic objects. This construction is also obtained by adding the per-object raw terms in ArithLNetCount/ArithLNetDeg before using any fixed-spread bound.

Apply Ni Theorem 2.3 uniform grouping with largest allowed clique level K<=L^{1/40} and g=3K^8 (bounded small cases use brute force). The theorem's level sequence grows at most by a fixed power, hence log K=Theta(log L); the levels and contexts are constructible in poly L time. Write lambda=ceil((U+gP/K)/K^2), B'=ceil(2gP/K)+g^2. Its main clique exponent is e_l K^2 lambda+2gP/K with e_l=O(1/sqrt(log K)). From (6),

    gP/K=O(T L/K + T K^7 L^{3/4} + T K^7)
         =O(T L/K + T L^{37/40}).

Both terms are o(T L/sqrt(log L)). The log of its K^g overhead is O(L^{9/40}log L), and that of extra clique overhead K^{O(K^2)}*(lambda+B')^{O(K^2)} is O(L^{1/20} log L), both lower-order. Thus the deterministic Turing time, with the fixed polynomial reader/recombination overhead, is

    2^{O(T L/sqrt(log L))}*poly(L)
     <=2^{O(L log log L/sqrt(log L))}*poly(L).                         (7)

The exponent is bounded independently of p,a,j. This accounting is necessary: putting each of d separate powers into one unweighted fixed-spread expression, using entire S_j exact powers, or treating a variable exponent-bit length as constant would not prove (7).

## 6. Total running time and LCM / CRT

There are at most B=p^k bins and d+1<=D+1 queries per bin. The choice of k satisfies k<=a/(D+1)+1, and therefore

    log_2 B <= (A/(D+1))+log_2 p = O(L/sqrt(log L)+log p).

Multiplying this enumeration by (7), and polynomial-time postprocessing (Sections 2--3), gives (1). The algorithm stores and processes one bin at a time, multiplying its result into a running residue; we assert no refined memory bound beyond the time/engine guarantee. It does not secretly generate the list I_r: equations and counts define its moments, and all bin iteration is charged above. The proof of formula (3) uses the conceptual list only.

For C(N), for each 1<=h<=floor(log_2 N), compute N_h=floor(N^{1/h}) by exact integer binary search; comparing m^h to N uses repeated squaring with overflow cutoff N+1, and h<b. Then

    C(N) = product_{h=1}^{floor(log_2 N)} P(N_h).

Indeed the exponent of an individual prime q equals the number of positive h with q^h<=N, exactly its largest exponent in 1..N. For its p-unit part replace each P(N_h) by its p-unit part; for the full C(N) multiply by p^v, where v is computed by repeated multiplication of p up to N. In particular return 0 if v>=a. There are O(b) calls, each with no larger numeric or precision bound, so (1) still holds, including actual integer root extraction time poly(b). To compute P(N) or C(N) modulo M, for every prime-power component perform the stated algorithm and combine by integer CRT, using extended Euclid for pairwise coprime component moduli. Read and check input factor-list powers/product if given. Otherwise trial-divide M by d=2,3,... while d^2<=remaining, removing each divisor completely; those encountered with positive exponent are prime as all smaller factors have been exhausted, and a final remainder >1 is prime. At most O(Pmax) divisors are tested, each poly(A) bit cost, hence the factorization and CRT satisfy (2). The number of components is <=A, their precision <=A, and polynomial multiplicative factors are included. No assumption that M is fixed, or that its prime powers are small, is made.

## 7. Literature and limitations

Ni's Corollary 10.5 gives exact prime counts/sums in arithmetic progressions, and Theorem 10.4 handles fixed-size admissible arithmetic sums. Applying those individually for every residue class already handles fixed M, but yields roughly M counting queries when the modulus is large. Newton identities and binomial truncation over a prime power are classical; the research contribution here is their combination with growing, modular-power weighted prime counts and the precision/parameter balance above. The generic counting engine is external and the argument depends on its established theorem as used by Ni. The actual queries are linear-bill arithmetic networks with O(log D) objects, not a fresh proof of the engine.

Prior direct primary source on exact residue-class prime counting: Lagarias--Odlyzko, *Computing pi(x): An analytic method*, Journal of Algorithms 8 (1987), pp. 355--372, [doi:10.1016/0196-6774(87)90037-X](https://doi.org/10.1016/0196-6774(87)90037-X). That method generalizes to progression counts; it is not this compressed multiplicative residue algorithm. Targeted searches for primorial modular multiplication produced mainly ordinary sieve/product implementations, exact prime counts, and unrelated primorial-factor methods; no inspected primary paper gave this high-prime-power result. We do not claim absolute priority or best prior bound without deeper bibliography work. In particular fast modular factorial algorithms (Pollard--Strassen, Bostan--Gaudry--Schost) are not directly applicable to the prime-only selection. No claim is made for arbitrary modulus with a large prime factor or for a primorial modulo a comparably large prime.

The companion test independently checks the finite bin expansion, power-sum residues, every descending Newton precision, prime exclusion, LCM integer-root identity and CRT against direct sieve/products. Its prime-count test oracle enumerates small primes deliberately; it does not test or reimplement Ni's analytic or clique machinery.
