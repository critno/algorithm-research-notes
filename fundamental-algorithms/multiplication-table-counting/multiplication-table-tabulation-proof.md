# Exact whole multiplication-table tabulation by delayed histogram updates

Private follow-up, 2026-12-31. This extends, rather than changes, the individually completed single-evaluation results in multiplication-table-dyadic-proof.md and multiplication-table-arrangement-proof.md. In the same deterministic O(log n)-bit word-RAM model, we now compute the full sequence

    M(1), M(2), ..., M(n),   M(u)=|{ab:1<=a,b<=u}|.

**Theorem.** With the uniform growing k schedule of the arrangement note, the full tabulation is possible in

    O(n^2 * exp(-c sqrt(ln n) * ln ln n))

time for an absolute constant c>0 (c=1/100 works eventually), and n^{1+o(1)} words of space. For every fixed k>=1 there is also a bound O_k(n^2/L^{2sqrt(k)-o(1)}), where L=exp(sqrt(ln n lnln n)). This time bound now improves the verified 2021 published full-tabulation coefficient 1/sqrt(2) for the SAME OUTPUT task, but uses more space than their O(n) bits. The single-value theorem remains O(n) words; do not transfer that tighter space bound to whole tabulation. No polynomial exponent decrease or exact practical performance is claimed. This is a paper proof, relying on elementary prime estimates and deterministic data structures, not Ni's counting engine; the finite tests are described in the companion program.

The basic idea is to compute a histogram of the smallest size table containing each possible distinct product. Let

    w(x) = min_{d|x} max(d,x/d),  x>=1.

Then x occurs in the u by u table exactly when w(x)<=u, and

    hist[v] = #{x>=1: w(x)=v},   M(u)=sum_{v<=u} hist[v].

All and only relevant x have w(x)<=n; hence x<=n^2. We must count those x once without constructing their entire set. We describe the explicit histogram execution.

## 1. Canonical classes

Use exactly the integer setup of the arrangement note: b=bitlength(n), ell=bitlength(b), k=max(1,floor(ell/1024)) for the growing case (or a fixed k), J=ceil sqrt(16 k b ell), Y=2^J, with the same finite-input fallback if 4kJ>b or Y>n. Sieve primes <=n and build pi prefix counts and their sorted list. Define B=ln n, t=ln B, H=sqrt(B*t), all analysis only.

The three disjoint classes are:

* x>1 with largest prime p>Y.
* x with all prime factors <=Y and fewer than k factors with multiplicity (includes x=1).
* x with all prime factors <=Y and at least k factors with multiplicity.

For the third class, remove the k largest prime-factor occurrences as a sorted tuple p_1<=...<=p_k, and denote the remaining cofactor by m, with P^+(m)<=p_1, P^+(1)=1. The pair (m,tuple) is unique even when repeated factors occur within the tuple and across its boundary, as proved in the arrangement note. Each tuple's p_1 belongs to exactly one dyadic bucket [P,y], y=min(Y,2P-1). Since x<=n^2 necessarily, the cofactor satisfies m<=floor(n^2/P^k) and is y-smooth. Use exactly that streaming sorted-prime DFS enumeration. Repeated m across different buckets gives different p_1 ranges, so no duplicate x. Every accepted tuple/record will still be checked for w(x)<=n.

For the second class, enumerate all nondecreasing prime sequences of lengths 0,...,k-1 from primes <=Y. For each sequence the minimum of the largest factors over all subsets of occurrences is exactly w(x); compute it by at most 2^k subset products and add once to hist[w(x)] if w(x)<=n. This costs exp(o(B)) as before. Including the empty sequence adds hist[1]=1.

The next sections give an efficient histogram for the first and third classes. For n=1 simply output M(1)=1. In the finite-input fallback initialize hist[1]=1 for x=1 and use the first-class procedure for every prime (replace cutoff by 1), which is also a full-tabulation version of the single-largest-prime algorithm.

## 2. Large largest prime: exact adjacent-divisor intervals and prime-rank differences

Take the dyadic buckets of the one-largest-prime algorithm, clipped to p>Y. For a bucket with P=2^j, y=min(n,2P-1), a=max(P,Y+1), skip a>y. Enumerate y-smooth m<=floor(n^2/a), and let a'=max(a,P^+(m)). We only permit primes p in [a',y]. Each x=p*m counted this way has that exact largest prime and cofactor, even if p reappears in m. Sort the enumerated divisors of m as d_1=1<...<d_tau=m. The list includes d_1=d_tau=1 when m=1.

Because p is prime, any factorization of p*m has at least one side divisible by p, so the other side is a divisor d of m. Conversely every d|m yields a factorization d*(p*m/d). Thus

    w(p*m)=min_{d|m} max(d, p*m/d).

For each adjacent pair d_i,d_{i+1}, consider the integer prime range where

    d_i^2 <= p*m < d_{i+1}^2.

Its exact endpoints, clipped to [a',y], are

    lo_i=max(a', ceil(d_i^2/m)),
    hi_i=min(y, ceil(d_{i+1}^2/m)-1).

The inclusive lower and strict upper inequalities are important when p*m is a square. All ranges with i<tau are disjoint. Their final counterpart i=tau is [max(a',m),y] (p*m>=m^2). If lo>hi skip that interval.

For i<tau with p in the indicated range, d_i is the largest divisor <=sqrt(p*m) and d_{i+1} the smallest divisor greater than sqrt(p*m). Among divisors on the lower side, max(d,p*m/d)=p*m/d is nonincreasing in d; among divisors on the upper side, it equals d and increases. Therefore exactly

    w(p*m)=min(s_i*p, d_{i+1}),    s_i=m/d_i.

For i=tau, all divisors are on the lower side and the minimum is p, i.e. slope s_tau=1. No actual square root is computed. Positive integer d_i^2 has O(log n) bits (at most 4 log_2 n) because m<=n^2; use exact ceiling division and a fixed number of RAM words.

Split each adjacent range into the following intervals:

* Linear part: [lo_i, min(hi_i, floor(d_{i+1}/s_i), floor(n/s_i))]. For primes here w=s_i*p<=n. We assign equality of the linear and constant maximum to the linear part.
* Constant part: [max(lo_i,floor(d_{i+1}/s_i)+1), hi_i]. If d_{i+1}<=n, add pi(upper)-pi(lower-1) to hist[d_{i+1}], otherwise discard it. All primes here have w=d_{i+1}.
* Last range i=tau contributes the linear part [max(a',m), y], slope 1, since y<=n.

Discard inverted intervals (before accessing prefix sums). This handles m=1 (only last case), repeated largest primes, prime bucket boundaries, w exactly n, and perfect-square products. All p in any bucket with w<=n contribute exactly once, because the adjacent threshold ranges partition the interval and the constant/linear tie convention is disjoint.

The linear parts must not be expanded over their primes per cofactor. Allocate one integer range-difference row for each slope s=1,...,n, indexed by the ranks 1,...,q_s of primes <=floor(n/s), where

    q_s=pi(floor(n/s)).

Provide two sentinel locations per row and use a contiguous array with offsets. A linear update for prime interval [lo,hi] clipped to s*p<=n has rank range [ell0,r0]=[pi(lo-1)+1,pi(hi)]; if nonempty, add 1 at diff[s,ell0], subtract 1 at diff[s,r0+1]. This takes O(1) word work. A slope s>n has no valid prime and can be discarded, or equivalently the clipped range is empty. At the end, scan each row, maintain its running sum c, and for the j-th prime p_j<=floor(n/s) add c to hist[s*p_j]. This sums *all* linear interval contributions with that slope and never loops over the primes separately for each cofactor.

The total size and final scanning cost of all rows (including empty ones) is

    O(n+sum_{s<=n} pi(floor(n/s)))
      = O(n+sum_{p<=n} floor(n/p))
      = O(n*(1+ln ln(n+2))),

using the unconditional Chebyshev reciprocal-prime bound. Computing row offsets costs O(n) prefix-array accesses. There are O(tau(m)) adjacent breakpoint and interval operations per enumerated m; divisor enumeration and sorting add only polylogarithmic overhead. The total tail time is O(n^2/Y*polylog n) using the unrestricted sum of tau up to n^2/a, as in the arrangement note, plus the row initialization/scanning cost. For the fallback using all primes, replace that unrestricted estimate by the dyadic smooth-cofactor Rankin proof of the companion note to get O(n^2/L^{2-o(1)}) time and O(n lnln n) words. Each nonempty actual interval update represents at least one accepted distinct x and each such x appears once; row counts and hist sums are O(n^2) in magnitude, so signed difference entries have O(log n) bits.

## 3. Small largest prime, k-removed branch: comparisons on ratios

Precompute the same set of nondecreasing genuine prime k-tuples <=Y as before, Q<=Y^k=exp(o(B)). For a tuple define z_A=product_{i in A}p_i for every subset A. Rather than index only the 2^k subset-product coordinates, use the following rational coordinates with one per signed pattern:

    z_epsilon = product_{epsilon_i=+1} p_i / product_{epsilon_i=-1} p_i,
    epsilon in {-1,0,+1}^k.

There are D'=3^k coordinates. The ratio z_A/z_C is precisely the coordinate with signed vector 1_A-1_C (shared occurrences cancel), and z_A/1 is also present. Each ratio has a representation by two positive integers <=Y^k, which fit O(log n) bits under the fallback condition. We retain numerator and denominator without reduction: compare fractions a/b,c/d by the exact comparison a*d vs c*b; equality is also exact this way. Cross products of ratio numerator/denominator and the divisor thresholds below are O(log n)-bit numbers (m<=n^2), and a fixed number of words is sufficient. There is no need to compute logarithms, rational roots or high-precision real signs.

Build the same deterministic observed-key dyadic box index as Section 2 of the arrangement note, now on the D' coordinates, using exact rational comparison to sort/deduplicate coordinate values and binary-search query bounds. Keep also the list of its Q points (with tuple values and z_A products) and for each point the sorted-key indices of every Cartesian product of its one-dimensional ancestor dyadic intervals. These ancestor lists are constructed explicitly from the same preprocessing by enumerating the (h+1)^{D'} key combinations and finding their dictionary indices, all of which exist as observed keys. This adds at most another copy of the preprocessing upper bound.

The actual construction time/space and query bound are the same displayed formulas with D' replacing D. For the growing schedule k=floor(ell/1024), D'<=B^{1/100} for sufficiently large n because ln(3)/(1024 ln(2))<1/100. Thus log R_query=o(H), log preprocessing size=o(B), exactly as before. All key coordinates and indexing costs are paid explicitly. For a box, its canonical disjoint dyadic product decomposition can be returned as the list of positive observed-key indices (skip absent/zero keys) with the same asymptotic work as counting it. This list is used for histogram updates; there is never a list of individual points returned for a large query.

### 3.1 A constant symbolic winner within each comparison cell

For the current m in the p_1 bucket [P,y], let d run through its divisors (tau=number of them). The finite candidate factor values for a tuple are

    q_{A,d} = d*z_A,
    A subset {1,...,k}, d|m.

For any factorization of x=m*product p_i, choose which occurrences of the k removed primes go into its first factor; let that subset be A and let d be the product of its remaining occurrences from m. This gives the factor pair (q_{A,d}, q_{Ac,m/d}). Conversely any such pair is a valid factorization. Equal prime occurrences can be allocated in more than one way, but the minimum over the resulting possibilities is exactly

    w(x)=min_{A,d} max(q_{A,d},q_{Ac,m/d}).

We do not count these assignments, only choose a deterministic symbolic winner.

Build the sorted list of distinct positive rational thresholds

    T_m = {e/d: d,e divide m} union {n/d : d divide m},

of length q_m<=tau^2+tau. Deduplicate by exact fraction comparison. Any comparison q_{A,d}<=q_{C,e} is equivalent to z_{1_A-1_C}<=e/d, which is one of these threshold comparisons; q_{A,d}<=n is similarly z_{1_A}<=n/d. Even if a candidate factor value exceeds n, no overflow or approximate comparison is needed.

For each coordinate epsilon, partition its rank line into the disjoint regions corresponding to

    z_epsilon <= T_1,
    T_{j-1} < z_epsilon <= T_j,
    z_epsilon > T_{q_m},

discarding empty rank intervals. Each cut rank is exactly the number of sorted coordinate values <= its rational threshold, found by binary search using cross multiplication. Equivalently the child label is the index of the first threshold >= the point coordinate, or q_m+1 if none. All binary comparison truths with that coordinate are recovered by comparing the label to a threshold's index. We need not store expanded truth tables. The rank partition handles a ratio exactly equal to a threshold by the inclusive upper endpoint.

Start from the root box restricted on the signed singleton coordinate for p_1 to max(P,P^+(m))<=p_1<=y. Perform the same coordinate-by-coordinate partition recursion as the arrangement algorithm. Try each rank interval of the next coordinate intersected with the current box; issue a range count for nonempty interval and recurse only if positive. Children are disjoint. Record the interval label at each chosen coordinate. At a leaf, every comparison of two candidate factor values, and every comparison of a candidate with n, has a constant truth value throughout the leaf.

Scan all possible (A,d). For each pair choose the symbolic identity of the larger of its two factors by the available comparison tests, with a fixed tie convention (e.g. in equality choose the first side). Then find the smallest of the chosen maxima. Use fixed order of pairs (mask order then ascending d) and replace a current best only for a strict numerical improvement; both directions of <= can be queried, so equality is correctly recognized. This makes the symbolic winning pair (A*,d*) unique by deterministic tie-breaking, even when several different pairs have identical maxima. The resulting numeric size across the leaf is w(x)=q_{A*,d*}=d* z_{A*}, and the truth of w(x)<=n is constant there. No assumption that w itself is constant on a leaf is made.

Each such accepted leaf is a disjoint subset of the actual precomputed tuples for that m. Every tuple in the initial box reaches exactly one leaf. If w>n skip the leaf. Otherwise d* is a positive integer divisor of m with d*<=w<=n; the subset mask A* is the symbolic winner. The next section gives a way of adding their exact histogram contributions without expanding those tuples.

### 3.2 Uniform partition complexity

A threshold comparison z_epsilon<=T corresponds in log coordinates u_i=ln p_i to

    sum_i epsilon_i u_i <= ln T.

These are affine hyperplanes in R^k, not R^{D'}. Constant signed coordinate epsilon=0 is harmless. Every distinct retained box at a given depth has different actual threshold truth bits for some processed coordinate (distinct interval labels), and contains at least one precomputed tuple. The finite-set upward-displacement argument of Section 4 of the arrangement note preserves all <= versus > truths, including equality, and therefore the number of nonempty retained boxes per depth is bounded by the region count of at most h_m=D' q_m proper hyperplanes in R^k:

    #(boxes) <= (h_m+1)^k.

The algorithm uses only exact rational and rank operations; the logarithms and the perturbation exist only in this counting proof.

There are D'+1 depths, at most q_m+1<=tau^2+tau+1 attempted interval children per parent, and each attempted range query costs the explicit R_query. Thus the complete split checking (including rejected/empty child attempts) costs at most 2^{O(k^2)} tau^{2k+2} * R_query. At each retained leaf choosing the winner takes O(2^k*tau*poly(k,log n)) word operations: scan pairs and use the threshold label plus binary search for e/d or n/d, construct the signed coordinate index in O(k) if necessary. The number of leaves bound (h_m+1)^k makes this cost at most 2^{O(k^2)} tau^{2k+1} poly(log n,k), dominated by a slightly looser bound with exponent r=2k+3. Threshold construction/sorting takes O((tau^2+tau) polylog n) and rank partition setup O(D' (tau^2+tau) log(Q+1)); likewise negligible in that per-m bound. Updating an accepted leaf by its disjoint dyadic keys below costs at most another query per leaf (plus an O(1) counter update per actual key).

The total third-class per-cofactor time is consequently bounded by

    2^{O(k^2)} R_query poly(log n,k) tau(m)^{2k+3}.

In the prescribed growing schedule r=2k+3<=t/100 eventually, and D'<=B^{1/100}. These are exactly the uniform conditions used in the high-moment Rankin estimate (2) of the arrangement note. Apply it with this new r. The small-prime contribution O(2^{4r+4} r ln(r+2)) and large-prime contribution O(2^r y^delta (1+ln ln(y+2))) satisfy the same uniform bounds; no constant is increased beyond that already allowed range. The exact same three gamma cases, delta choices and middle bound k gamma+1/(2 gamma)>=sqrt(2k) show

    sum_{m<=X_P, P^+(m)<=y} tau(m)^{2k+3}
          <= exp(2B - sqrt(2k) H + o(H))

uniformly for all buckets. Summing the actual query, sorting, rejected child, and leaf-win costs with log overhead o(H) preserves this total. For fixed k the sharper eta choice in Section 7 of the arrangement note equally applies to this fixed r, yielding the 2sqrt(k)-o(1) coefficient. The only additional work not yet paid by this term is the deferred histogram processing, next.

## 4. Delayed histogram updates by (winning divisor, subset, observed key)

Let Kobs be the number of positive observed dyadic keys in the tuple index, at most Q*(h+1)^{D'}. Allocate an array of counters

    C[d,A,key],   1<=d<=n, A a subset of {1,...,k}, 0<=key<Kobs,

initialized to zero. The index uses the contiguous deterministic rank of every observed dyadic key. This is a deliberate dense allocation of at most n*2^k*Kobs integer counters: it gives an explicit space/time bound and avoids pretending all updates fit O(n) words. Since 2^k,Kobs=exp(o(B)), its size and initialization time are n^{1+o(1)} words/operations, negligible compared to the near-quadratic time bound (but larger than the single-value solver's space).

For each accepted leaf in Section 3, take its symbolic winning (A*,d*) and the disjoint dyadic decomposition of the leaf's rank box. For every *positive observed key* in this decomposition, increment C[d*,A*,key] by **one**, not by the number of points in that key. (Empty/nonobserved keys are omitted.) This updates all tuples in the query lazily. A point of the leaf belongs to exactly one of these boxes. Dyadic decompositions are disjoint products of disjoint one-dimensional interval decompositions. Thus across all accepted leaves for a fixed m, each allowed tuple receives exactly one lazy update corresponding to the winning symbolic factor for that tuple. For different m, the resulting x is canonically different. Even a tuple receiving updates from many distinct cofactors or different masks causes no double count of a particular product. A winner d*<=n has already been verified in the leaf.

After ALL third-class cofactor records have been processed, run the following explicit sweep (the ancestor-key-index lists were precomputed in Section 3):

    for d = 1,...,n:
      for every subset A:
        for every precomputed tuple p:
          v = d * z_A(p)
          if v <= n:
            weight = sum_{key in ancestor_keys(p)} C[d,A,key]
            hist[v] += weight

All arithmetic is exact positive integer arithmetic. If any nonzero counter contributes to a point, there was an accepted leaf with that point and winner (d,A), so its v<=n; the guard is harmless. Critically, when the sweep considers one tuple and one earlier accepted leaf, that tuple belongs to an updated key's box if and only if that key is one of its ancestor combinations; if it is in the leaf, it belongs to exactly ONE of the leaf's disjoint component boxes. So the sweep reads that update exactly once, and at exactly the minimal table-size index d*z_A. It reads zero from all boxes of that leaf if the tuple is not in the leaf. Summing over all updates, the weight is precisely the number of canonical cofactor/tuple records with that winner and tuple, and every one contributes one x to the correct histogram entry. This is a direct combinatorial proof of the lazy transpose; no sparse decoder, sampling, or post hoc duplicate removal is assumed.

This final sweep takes O(n*2^k*Q*(h+1)^{D'}*poly(log n,k))=n^{1+o(1)} operations, since there are exactly (h+1)^{D'} ancestor combinations per point (some repeated values between points are allowed but not repeated within a point). No enumeration of all accepted cofactor/tuple pairs occurs; only the n*2^k*Q row/point sweep. Hist updates and counter addresses fit O(log n) bits because the dense array size is exp(B+o(B)), and counts fit at most n^2. In detail, any positive-key update corresponds to at least one actual accepted tuple, and the updated boxes within an accepted leaf are disjoint, so the total number of positive-key increments is no greater than the number of accepted canonical records, itself <=n^2; any counter or accumulated histogram sum therefore fits O(log n) bits. Key storage and ancestor lists for all Q tuples were n^{o(1)} words. The row loop computes v in O(1) fixed words or with an absorbed polylog surcharge; since d<=n and z_A<=Y^k<=n, v<=n^2. No log coordinate arithmetic is performed.

## 5. Combining costs and outputs

Initialize hist[1..n] to zero. The second-class explicit enumeration, the first-class constant and slope histogram logic, and the third-class delayed sweep produce disjoint, collectively complete contributions to this histogram. Correctness of the three branch decomposition, exact minimum search and disjoint boxes prove

    hist[v]=#{x with w(x)=v}

for every v<=n. Prefix-sum once in O(n) time to return all M(1),...,M(n).

For growing k, the third-class main time is exp(2B-sqrt(2k)H+o(H)), tail time is O(n^2/Y polylog n), and initial sieve, precompute, short-sequence, allocation, row processing and delayed sweep cost at most n^{1+o(1)}. Since sqrt(k)H=o(B), n^{1+o(1)} is asymptotically negligible. As k>=t/2048 eventually, the main theorem's previous conversion gives O(n^2 exp(-sqrt(ln n)*lnln n/100)) for sufficiently large n. For fixed k the 2sqrt(k)-o(1) H saving holds by the explicitly proved Rankin variant.

Space is n^{1+o(1)} words, dominated by C[d,A,key]; tail slope rows use O(n lnln n) words, sieve/hist/output O(n), and streaming enumeration stacks and stored divisors use n^{o(1)}. Threshold construction for one m uses O(tau(m)^2*D')=n^{o(1)} words by the usual divisor bound proved in the arrangement note; partition DFS retains only O(D'^2) box-bound words plus those lists. Index construction and ancestor lists use n^{o(1)} words. This proves the stated space upper bound, but not O(n) words or O(n) bits.

The full-output comparison to Brent et al. 2021 INTEGERS 21 #A92 Theorem 3 now matches their output task. It is still a time--space tradeoff (their space O(n) bits), and the full PDF of the later Blom thesis remains uninspected, as explicitly documented in the dyadic note; further literature verification is required for a priority claim. The exact finite tests check actual slope breakpoints and diff rows, comparisons and winner in every accept leaf, delayed key transpose, and final whole histograms against an independent brute-force incremental multiplication table on finite n. As in the previous notes, the astronomical asymptotic k/Y regime is established by the above proof, not by practical runtime benchmarks.
