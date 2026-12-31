# Counting distinct multiplication-table products: delete a growing block of largest primes

Private continuation, 2026-12-31. This is a paper proof of an exact deterministic word-RAM algorithm, **not** a formalization or a practical fast implementation. It builds on the independently proved and tested single-largest-prime algorithm in multiplication-table-dyadic-proof.md, which also contains the verified literature comparison.

For n>=1, let M(n)=|{ab:1<=a,b<=n}|. Put B=ln n, t=ln B, H=sqrt(B*t), L=exp(H), for sufficiently large n. We prove two stronger statements.

**Theorem A (fixed block size).** For every fixed integer k>=1 there is a deterministic exact single-evaluation algorithm for M(n) in O_k(n^2/L^{2sqrt(k)-o(1)}) time. The algorithm below, with k supplied, is uniform; this fixed-k bound is one way to exhibit the parameter gain.

**Theorem B (growing block size).** A single deterministic algorithm evaluates M(n) exactly in

    O(n^2 * exp(-c * sqrt(ln n) * ln ln n))

time for an absolute c>0 (for example c=1/100 is valid for sufficiently large n in the specified construction). The space is O(n) words of O(log n) bits. This is an exponent-savings improvement over the bound exp(-(1/sqrt(2)+o(1))sqrt(ln n lnln n)) in Theorem 3 of Brent--Pomerance--Purdum--Webster, INTEGERS 21 (2021), for the *single-value* problem. The cited older algorithm additionally tabulates every M(j) for j<=n and quotes O(n) bits; we do not claim faster whole tabulation, that bit-space bound, a polynomial exponent drop, or priority over all uninspected later research.

The crucial ingredient is a deterministic count of a union of divisor-feasibility cases by recursively partitioning the coordinates of precomputed prime tuples. Although there are 2^k subset-product coordinates, the number of nonempty cells for each cofactor is controlled by an arrangement of hyperplanes in only k dimensions. This keeps the moment of tau(m) down to k+1, rather than a constant raised to 2^k.

## 1. Integer setup and canonical disjoint decomposition

Sieve primes <=n and store their prefix counts pi(0),...,pi(n), O(n polylog n) time and O(n) words. For a fixed desired k, or for the growing choice below, write b=bitlength(n), ell=bitlength(b). Set

    J = ceil(sqrt(16*k*b*ell)),
    Y = 2^J.

All quantities are computed from integers, using integer square root with an upward rounding. If n<2, return 1. If k*J>b/4 (equivalently 4*k*J>b), or Y>n, use the proved single-largest-prime dyadic algorithm instead. In both asymptotic regimes of interest this fallback is only for a finite initial range because k=O(t), J=O(sqrt(k)H)=o(B/k), and b=Theta(B). The fallback also ensures words can hold all subset products <=Y^k, while n^2 uses a fixed number of words. The exact numerical threshold can be constructed as a binary power by shifting, or compared via its bitlength before constructing it. For sufficiently large n we have

    ln Y=(4+o(1))*sqrt(k)*H,
    k ln Y=O(k^{3/2}H)=o(B).

Partition actual products into three disjoint classes.

1. Integers x>1 with largest prime P^+(x)>Y. Use the single-largest-prime algorithm from the companion note, clipping the first applicable dyadic bucket to [Y+1,n]. Specifically for dyadic P with y_P=min(n,2P-1), a=max(P,Y+1), skip a>y_P; enumerate y_P-smooth m<=floor(n^2/a), and add the exact prime interval [max(a,P^+(m)), min(y_P, floor(n/(m/D_n(m))))], with D_n(m) the largest divisor <=n. The proof there shows each x is counted once, including repeated largest primes. Its time is O(polylog n * sum n^2/a)=O(n^2/Y*polylog n) by the unrestricted divisor sum bound (even an extra O(log n) factor from summing all dyadic buckets is harmless). It streams with O(n) words. This class will not occur in the other two branches.

2. Integers x with all prime factors <=Y and fewer than k factors counting multiplicities. Enumerate all sorted prime-factor sequences of lengths 0,...,k-1 from primes <=Y, allowing repetitions. For each, evaluate its product and test all subsets of its positions for a factorization into two integers <=n; add exactly one if any such subset works. Each sequence determines a unique integer, including the empty sequence x=1. Any factorization corresponds to some partition of occurrences, so this is exact even with repeated factors. (Under the integer fallback threshold, the product of a sequence of length <k is already <=Y^k<=n, but the stated test also works without that convenience.) There are at most (k+1)Y^k sequences and testing consumes at most 2^k poly(k,log n) per sequence, hence exp(o(B)) time.

3. Integers x with all prime factors <=Y and at least k of them with multiplicity. Remove the k largest prime-factor occurrences. Write these as an ordered value sequence p=(p_1,...,p_k) with p_1<=...<=p_k<=Y and let m=x/(product p_i). Put P^+(1)=1. Then P^+(m)<=p_1. The sorted list (with multiplicities) of prime values of x is unique; the k final values are unique as a list even when the value p_1 occurs both in m and in the removed sequence. Thus (m,p) is unique, with no choice of labels attached to equal prime values. Conversely, for every positive m and nondecreasing p satisfying P^+(m)<=p_1, the removed sequence is precisely the final k values of the sorted factorization of x=m*product p_i. Therefore distinct such pairs produce distinct integers. This remains true when repeated primes occur in any of the factors.

For the third branch place the smallest removed prime p_1 in a dyadic bucket

    P <= p_1 <= y_P=min(Y,2P-1),    P=2^j, j>=1, P<=Y.

For an actual table entry x<=n^2, every p_i>=P, so m<=floor(n^2/P^k). All prime factors of m are <=p_1<=y_P. Enumerate the y_P-smooth integers

    1<=m<=X_P=floor(n^2/P^k)

by the exact sorted-prime DFS proved in the companion note. Compute each m's full divisor list d_1=1<...<d_tau=m (tau=tau(m)), sorting its exponent-enumerated divisors if needed, in O(tau(m) polylog n) work. We have m<=n^2, and m=1 is perfectly valid with tau=1, d_1=1. For each such record the remaining work is to count, NOT list, all removed prime tuples p having p_1 in

    [max(P,P^+(m)), y_P]

and for which x=m*product p_i has a factorization into two integers <=n. The next three sections give this exact counting subroutine. If the interval for p_1 is inverted, return zero for the record.

The same m may be enumerated in different buckets; those tuples have different p_1 buckets and so cannot represent the same x. Similarly no record in the third branch overlaps the first or second branch. We do not impose an additional upper bound on x in the tuple subroutine because an accepted factorization into two <=n already forces x<=n^2.

## 2. Precomputed orthogonal counts with an explicit dimension-dependent bill

Precompute all nondecreasing k-tuples of prime values <=Y (repetitions allowed). There are Q<=Y^k of them, and they can be enumerated by nested nondecreasing prime-index loops in exp(o(B)) time. All tuples are genuine prime tuples, from the elementary sieve, rather than guessed tests. For each tuple form a point with one integer coordinate for every subset A of {1,...,k}:

    z_A = product_{i in A} p_i.

Include the empty coordinate z_empty=1 and the full coordinate. The number of coordinates is D=2^k. The coordinate of singleton {1} is p_1, so no extra coordinate is needed. The point construction requires at most D multiplications via the lowest-set-bit recurrence, and each coordinate is <=Y^k. The full list of singleton coordinates determines the ordered tuple, so two distinct tuples cannot accidentally be the same full point (the method would also support multiplicity). This dataset depends only on n,k,Y, not on m.

We need deterministic box counts with constants explicit even when D grows. Here is one basic construction, which avoids any unquantified fixed-dimension data-structure theorem. For each dimension separately, sort and deduplicate its Q coordinate values, using increasing integer ranks 0,...,q_A-1 with q_A<=Q. Pad every rank line to a power-of-two length R>=Q with R<2(Q+1); call h=ceil(log_2 R). Build the conceptual binary interval hierarchy on each rank line. Each actual rank belongs to exactly one dyadic interval per level, h+1 in total. For each point, enumerate all (h+1)^D Cartesian products of its ancestor intervals, create a key consisting of the D dyadic node identifiers, and contribute 1 to that key. Sort all keys lexicographically and aggregate equal keys by summing their counts. Use the resulting sorted key-value array as a deterministic static searchable dictionary (a missing key means count 0). Keys contain D indices of O(log(Q+1)) bits; key comparison takes O(D) word comparisons. A point contributes once to each ancestor combination. Thus the recorded count of any key is exactly the number of points in that box.

For an ordinary box query (closed integer bounds per coordinate), binary search the sorted coordinate values of each dimension to get the corresponding interval of ranks. An inverted rank interval gives zero. Decompose each rank interval into at most 2(h+1) disjoint dyadic intervals by the ordinary segment-tree decomposition. Their Cartesian products are disjoint dyadic boxes covering exactly the query, so sum their counts by binary searches in the dictionary. This has deterministic time

    R_query = O(D*log(Q+1)
              + (2h+2)^D * D * (1+log(Q+1)+D*log(h+2))).

Preprocessing time is at most

    O(Q D log(Q+1)
       + Q(h+1)^D * D * (1+log(Q+1)+D*log(h+2))),

and space is O(Q D (h+1)^D) words, with standard comparison sorting. Temporary and stored counts each fit O(log(Q+1)) bits (a box counts at most Q points, and its disjoint sub-box counts add to at most Q). All membership/rank computations are exact integer operations.

For fixed k these estimates have exp(O(log log n)) factors on top of the Q-sized preprocessing, and polynomially small query costs. For the growing k specified in Section 6, log Q=O(k^{3/2}H)=o(B), h=O(B), and D<=B^{1/100} for sufficiently large n. Thus log R_query=O(D*t+log D+log B)=o(H). The preprocessing and space have logs at most log Q + O(D*t+log B)=o(B). All indexing into these arrays fits O(log n) bits. In particular *both* the dimension cost and the preprocessing are paid, not assumed to remain constant.

## 3. Deciding a factorization via all largest permissible divisors

For a positive integer s and cofactor m, define D_m(s)=max{d|m, 1<=d<=s}, or the sentinel 0 if no such divisor exists. The index s can be zero. For each subset A write

    d_A = D_m(floor(n/z_A)).

A tuple p (with the current m) gives a factorization into two positive integers <=n exactly when some subset A satisfies

    d_A>0, d_Ac>0, d_Ac >= m/d_A,                  (1)

where Ac is the complement of A. Every d_A>0 is an actual divisor of m, so the division m/d_A is exact and only performed in that case.

Proof: any factorization of x=m*product p_i assigns occurrences from the removed tuple to its two factors, and all remaining occurrences from m to the factors. Unique prime factorization ensures there is some such A even when equal primes can be assigned in several ways. If the first factor is z_A*d and the second z_Ac*(m/d), then d|m, d<=floor(n/z_A), so d_A>=d>0. The complement m/d_A is also a divisor of m, and m/d_A<=m/d<=floor(n/z_Ac); hence d_Ac>=m/d_A and (1). Conversely (1) means z_A*d_A<=n and z_Ac*(m/d_A)<=n, giving positive product x. Existence, not the number of assignments, is what is counted.

For divisor list 1=d_1<...<d_tau=m, the exact positive-integer coordinate intervals where d_A=d_j are

    floor(n/d_{j+1}) < z_A <= floor(n/d_j),    j<tau,
    0 < z_A <= floor(n/d_tau),               j=tau.

The sentinel d_A=0 corresponds to z_A>n, since 1 is smallest divisor. These intervals are disjoint and cover all positive z_A, after discarding empty intervals caused by equal adjacent rounded endpoints (or zero upper endpoint). The endpoints are integers. They follow directly from d_j*z_A<=n<d_{j+1}*z_A. Thus each coordinate interval gives one unique largest allowed divisor, including equality, and any coordinate product belongs in exactly one interval. No decision about real logarithms enters the algorithm.

## 4. Partition into nonempty boxes, only k-dimensional sign patterns

For a particular m and bucket, start with the full box on the precomputed tuple points, except for the restriction on singleton coordinate {1} to [max(P,P^+(m)),y_P]. Process the D subset coordinates one at a time, in any fixed order. At a current nonempty box, split the next coordinate according to the tau+1 disjoint intervals from Section 3 (intersect each interval with the box's current bound). For each integer intersection not inverted, issue the box-count query of Section 2. Recurse only on children whose count is positive. Record the divisor label for that coordinate. Initially count the root and skip it if empty. Siblings are disjoint on that coordinate; hence all retained boxes at any one level are pairwise disjoint subsets of the precomputed points.

At depth D every subset coordinate has a known label d_A on the entire retained box. Test (1) using the recorded labels. If true add the box's point count, otherwise add zero. Distinct leaves are disjoint, and every point in the initial box follows exactly one child at each level and reaches one leaf. Therefore every acceptable prime tuple is counted exactly once regardless of how many assignments A work. No inclusion-exclusion over 2^k or over the divisor list is needed. Also no scan of the point list occurs for a record: all positivity/count checks use the prebuilt box index.

Naively the number of boxes could look like (tau+1)^D. The following **sign-pattern lemma** is the critical improvement.

Consider the finite set of precomputed tuples as points in R^k with real coordinates u_i=ln p_i. Each determination d_A only depends on the binary answers to the tau inequalities

    z_A*d <= n    (d divides m),
    equivalently sum_{i in A} u_i <= ln(n/d).

For any depth, two distinct retained boxes have distinct d_A labels for at least one processed A, hence different values of at least one of these inequality truth bits. This is true even if some floor endpoints coincide, because empty intervals are removed and all labels for actual coordinate values are unique. The fixed initial p_1 restriction is the same for every box. There are at most D*tau inequalities in total, whose defining hyperplanes live in R^k, NOT R^D. The A=empty conditions are constant and can be ignored.

We must account for equalities exactly. For each proper hyperplane, over the finite point set, if some points are strictly above its threshold, choose a positive displacement smaller than the smallest positive gap to that threshold; if none, choose any sufficiently small positive displacement. Such a displacement makes points originally exactly on the threshold fall strictly below it, without changing any of the original <= versus > truth bits. If there are points exactly below or above, the same argument holds; constant inequalities need no displacement. Thus all original binary patterns on these finite points are strict side patterns for a perturbed arrangement of at most h_m=D*tau hyperplanes in R^k. The displacement is used only to prove a bound; we never need to compute it, compare logarithms, or evaluate floating-point signs. Boundary equality in the actual algorithm is handled by the exact floors in Section 3.

The number of regions of h_m proper affine hyperplanes in R^k is at most sum_{i=0}^k binom(h_m,i)<=(h_m+1)^k. For completeness, adding one hyperplane splits at most as many old convex open regions as the number of regions in its induced (k-1)-dimensional arrangement of the previous hyperplanes. The usual recurrence R(h,k)<=R(h-1,k)+R(h-1,k-1), with R(h,0)=R(0,k)=1, proves the binomial sum by induction; coincident and degenerate hyperplanes only reduce the number of possible splits. A strict sign pattern determines an intersection of open halfspaces, which is convex and hence contained in a single region when nonempty. Therefore the number of distinct actual patterns, and thus of retained boxes at any particular recursion level, is at most (h_m+1)^k. It is not claimed that all those real-space patterns are realized; this is an upper bound on only the nonempty boxes visited by the algorithm.

Multiply by D+1 levels. Every retained parent tries at most tau+1 interval children, including rejected/zero children. Hence the exact number of attempted box counts per m is at most

    1 + D*(tau+1)*(D*tau+1)^k <= 2^{O(k^2)} * tau(m)^{k+1}.

For the last inequality use tau>=1 and D=2^k, so D*tau+1<=2D*tau, tau+1<=2tau. The bound includes the processing of rejected branches; it is not an output-size estimate alone. Copying box bounds or maintaining/restoring them uses O(D) work per query, already smaller than the explicit query bound. A leaf's test of (1) needs O(D) operations. DFS of the partition tree uses a stack of depth D and O(D^2) words even if boxes are copied.

Combining the cofactor enumeration, its sorted divisor list, the actual range queries, and the partition traversal, the cost per m is at most

    2^{O(k^2)} * R_query * poly(log n,k) * tau(m)^{r},
    r=k+1.

The extra polylogarithmic factor is enough for divisor enumeration and sorting. The bound is uniform in k because the explicit D-factor and all sorting costs are accounted for. This is the essential replacement of tau(m)^{2^k} (or worse) by tau(m)^{k+1}.

## 5. Uniform high divisor moments on smooth numbers

For X>=1 and y>=2 put

    W_r(X,y)=sum_{m<=X, P^+(m)<=y} tau(m)^r.

Rankin's trick and unique factorization give, for 1/2<=sigma<=1,

    W_r(X,y)<=X^sigma * product_{p<=y} F_p(sigma),
    F_p(sigma)=sum_{e>=0}(e+1)^r p^{-sigma e}.

Everything is nonnegative. We need an explicit uniform bound on the Euler term with r growing, rather than using an estimate stated only for fixed r.

For small primes p<2^{4r+4}, use p^{-sigma}<=2^{-1/2}=exp(-a0) with a0=(ln2)/2. For e>=0, the maximum over real v>=0 of (v+1)^r exp(-a0*v/2) is at most exp(O(r ln(r+2))): the derivative of its log is r/(v+1)-a0/2, so either the maximum is at v=0 or v+1=2r/a0. Summing the remaining geometric factor exp(-a0*e/2) shows log F_p(sigma)<=O(r ln(r+2)), with an absolute constant. Thus all such primes contribute at most

    O(2^{4r+4} r ln(r+2))

to the logarithm of the Euler product. This crude count of small primes by all integers suffices.

For p>=2^{4r+4}, since e+1<=2^e for every integer e>=1, the series is bounded by 1/(1-2^r p^{-sigma}). As sigma>=1/2, 2^r p^{-sigma}<=2^{-r-2}<=1/2. Hence log F_p(sigma)<=2^{r+1}p^{-sigma}. By the same unconditional Chebyshev partial-summation estimate as in the companion note, sum_{p<=y}1/p=O(1+ln ln(y+2)). Writing delta=1-sigma>=0 yields the **uniform raw bound**

    log product_{p<=y} F_p(sigma)
        <= O(2^{4r+4} r ln(r+2)
              + 2^r * y^delta * (1+ln ln(y+2))).           (2)

The implicit constants are absolute for r>=1, 1/2<=sigma<=1, and every y>=2. In particular (2) does not smuggle an exp(r log r) multiplicative constant into the large-prime sum. The earlier small-prime bound is used only on the explicitly limited set p<2^{4r+4}.

## 6. Uniform growing k and total time

Set, using the integer quantities b and ell of Section 1,

    k = max(1, floor(ell/1024)).

Thus k -> infinity and k=Theta(t) with t=ln ln n in the real analysis. The algorithm uses exact integers only; its proof parameters below need not be computed. For sufficiently large n, r=k+1<=t/100, D=2^k<=B^{1/100}, and k>=t/2048. These inequalities follow from ell=(t/ln2)+O(1), since b=(B/ln2)+O(1). As noted before, the small-n fallback eventually ceases.

For each prime bucket P put gamma=ln P/H so gamma>0. Recall X=floor(n^2/P^k) and y=min(Y,2P-1). We show uniformly

    W_r(X,y) <= exp(2B - sqrt(2k)*H + o(H)).                 (3)

In (2), the small-prime contribution is O(2^{4r+4} r ln(r+2))=O(B^{0.03+o(1)})=o(H), since r<=t/100 and ln2<0.7. For the large-prime contribution, it will suffice in the first two cases below to show delta ln y<=t/4+o(1). Then 2^r<=B^{0.007} (r<=t/100), y^delta<=B^{1/4+o(1)}, and (1+ln ln(y+2))=O(t+1) since y<=n. The resulting bound O(B^{0.26+o(1)}(t+1)) is o(H) uniformly. For sigma=1 in the third case it is even smaller. All implicit constants above are absolute.

* Small gamma<=1/(4sqrt(k)). Choose delta=sqrt(k*t/B). For sufficiently large n, delta<=1/2 and delta ln y<=delta*(ln P+ln 2)<=t/4+o(1). With sigma=1-delta and ln X<=2B,

      ln X^sigma <= 2B - 2sqrt(k)*H.

  This is at least the claimed savings in (3).

* Middle 1/(4sqrt(k))<=gamma<=2/sqrt(k). Choose delta=(1/(4gamma))*sqrt(t/B). Again delta<=sqrt(k*t/B)=o(1), and delta ln y<=t/4+o(1) uniformly. Since ln X<=2B-k gamma H,

      ln X^sigma <= 2B - (k gamma + 1/(2gamma))*H + k*t/4
                  <= 2B - sqrt(2k)*H + O(k*t).

  We used the arithmetic-geometric mean inequality. The O(k*t)=O(t^2)=o(H) term and the Euler log o(H) prove (3).

* Large gamma>=2/sqrt(k). Choose sigma=1, so delta=0. Now ln X<=2B-k gamma H<=2B-2sqrt(k)*H and the same uniform Euler bound is o(H). This proves (3) in all cases, including endpoints and truncated last buckets.

By Section 4 and the explicit range count Section 2, multiplying (3) by 2^{O(k^2)}, R_query, and a fixed polylogarithmic factor changes the logarithm by at most O(k^2)+O(D*t+log B)=o(H). Summing across O(log n) buckets adds O(t)=o(H). Thus the full third branch is bounded by

    exp(2B - sqrt(2k)*H + o(H)).

The precomputation and small-factor branches cost exp(o(B)), asymptotically negligible. The large-largest-prime branch costs O(n^2/Y polylog n)=exp(2B-(4+o(1))*sqrt(k)*H+O(t)), also negligible at that bound. The global sum remains exp(2B-sqrt(2k)*H+o(H)). Since k>=t/2048 eventually, sqrt(2k)*H >= sqrt(B)*t/32. Absorb the o(H) term and a fixed summation constant; for example the time is O(n^2 exp(-sqrt(B)*t/100)) for sufficiently large n. The finite initial fallback does not affect this absolute asymptotic constant. This is Theorem B.

Space: the elementary sieve and pi array use O(n) words. The tuple index and construction of Section 2 take exp(o(B)) words, thus o(n) asymptotically. Streaming generation of the m uses O(log n) stack. Its divisor list is at most tau(m)=m^{o(1)}=n^{o(1)} words for m<=n^2, uniformly in m; an elementary proof of the usual divisor upper bound is that for each epsilon>0, for all sufficiently large primes p, (e+1)<=2^e<=p^{epsilon e}, and the finitely many small primes have a fixed bound on (e+1)/p^{epsilon e}; multiply these finite constants and obtain tau(m)<=C_epsilon*m^epsilon. The classification stack needs O(D^2) words and range queries are likewise streamed. Large-prime tail and short-sequence branches are streamed. Each count is at most the number of precomputed tuples or n^2; accepted leaves are disjoint, so per-record sums count at most Q and global sums at most n^2. Index addresses and key components fit O(log n) bits; keys themselves have D components and are charged by the explicit construction. No hidden real-RAM operations or exponentially precise log values are used. Thus O(n) words suffice.

## 7. Recovering the sharper constant for fixed k

The same exact algorithm with k fixed gives Theorem A by a sharper choice of Rankin's proof parameter. Here r=k+1 is fixed, so (2)'s prime factors have only fixed constants. Choose eta=t^{-1/4} and use delta=(1-eta)/(2 gamma)*sqrt(t/B) for gamma in [1/(2sqrt(k)),2/sqrt(k)]. Uniformly delta ln y<=(1-eta)t/2+o(1), so log Euler is O_k(t sqrt(B) exp(-t^{3/4}/2+o(1)))=o(H). The exponent for X^sigma becomes

    2B - (k gamma+(1-eta)/gamma) H + O_k(t)
    <=2B - 2sqrt(k(1-eta))*H + o(H).

For gamma<=1/(2sqrt(k)), use delta=(1-eta)*sqrt(k*t/B), with the same Euler bound and savings 2(1-eta)sqrt(k)*H. For gamma>=2/sqrt(k), use sigma=1 and the simple Euler estimate O_k(t)=o(H), saving at least 2sqrt(k)*H. Thus the cofactor moment is at most exp(2B-(2sqrt(k)-o(1))H), uniformly. Fixed-dimension range-query costs, all node factors, and summation across buckets multiply by exp(o(H)). The initialization Y^k=n^{o(1)} and tail with ln Y~4sqrt(k)H are negligible. This proves Theorem A.

Fixed k=1 is compatible with the simpler algorithm in the companion note; the latter is preferable because no tuple table or geometry is needed. The growing-k theorem does not merely take an unspecified fixed-k result and replace k by a function of n: Sections 2,4,5,6 explicitly bound the growing dimension, divisor moments, arrangement nodes, word sizes, and all initialization/query costs.

## 8. Test scope and unresolved comparison

The companion regression program checks the exact canonical decomposition, full counted product sets (not merely scalar M(n)), d_A partition labels and acceptance, and the deterministic dyadic index on finite instances. It tests configurable small k and Y, because the theoretical growth schedule only reaches k>1 at enormous n. The asymptotic growing k guarantee is the mathematical proof, not an experiment at its infeasible scale. No new Lean or paid proof verification was used.

As in the companion note, the published 2021 theorem is verified primary-source comparison; Blom's 2024 university abstract (but not its inaccessible PDF) and subsequent searches were checked. It would be inappropriate to claim a comprehensive first or final best-known theorem without reviewing that other work. A polynomial-exponent improvement n^{2-epsilon} and faster exact whole tabulation remain unresolved here.
