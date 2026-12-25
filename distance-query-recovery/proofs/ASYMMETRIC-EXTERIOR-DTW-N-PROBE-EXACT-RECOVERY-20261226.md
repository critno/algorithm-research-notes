# Exact bounded-real DTW recovery with n probes and TWO asymmetric exterior query symbols
2026-12-26 Beijing. Final main breakthrough. Supersedes all earlier finite-alphabet upper bounds for query count and auxiliary count except binary one-aux midpoint prior. Ordinary DTW and every fixed finite p>=1; arbitrary bounded real inputs, not just finite scalar alphabet. Exact oracle.

## Theorem
Let R>=0 be a public bound, unknown nonempty real word s=(s_1,...,s_m), 1<=m<=n, each s_i in [-R,R]. Fix finite p>=1 known. There exist two real constants H>R and L=-M<-R, depending only R,p (NOT n, actual input, alphabet separation), such that exactly n deterministic nonadaptive p-DTW queries
    Q_t = H^t L,  t=0,...,n-1
of lengths t+1<=n determine m and every s_i. Decoder uses O(n) arithmetic operations plus at most n evaluations/inversions of a known strictly monotone scalar function (for p=1 affine inverse; finite known alphabet can precompute and look up; arbitrary real p exact inversion specified mathematically). For ordinary p=1 decoder exact O(n) simple arithmetic. Both auxiliary values fixed, unequal magnitudes. If R=0 input is all zeros, length from one singleton; still two exterior values and n-probe theorem fine.

This gives sigma>=3 finite scalar alphabet MINIMAL auxiliary count two, even allowing unlimited queries, via independent length-six outside-one-side impossibility theorem. Binary one-midpoint sufficient by Hu et al. 2026; our 2-aux theorem improves query count there but not auxiliary count. For continuous bounded real input, n probes also optimal in NUMBER of deterministic nonadaptive queries by topological dimension (see §6). For finite alphabet do not claim query-count lower n (counting lower n/log n remains).

## 1. Choice of outside symbols
Use powered oracle values throughout:
    Z_t = d_{p-DTW}(Q_t,s)^p.
For ordinary DTW p=1 no power transformation needed. Let
    c_H(x) = (H-x)^p,
    c_L(x) = (M+x)^p,
    d(x)=c_H(x)-c_L(x),
    h_min=min_{[-R,R]} c_H = (H-R)^p,
    d_max=max_{[-R,R]} d = d(-R).
Require:
 (i) c_H,c_L>0 on interval.
 (ii) d(x)>0 for all x.
 (iii) h_min>d_max.
Then d strictly decreasing (c_H strictly decreases and c_L strictly increases), c_L strictly increasing. Existence easy. For p=1 choose M>3R, H>M+2R (e.g. R0=max(R,1), M=4R0,H=8R0): d(x)=H−M−2x, min positive, h_min=H−R>H−M+2R=d_max. Both outside alphabet.
For general finite p>=1, set R0=max(R,1), M=10(p+1)6^p R0, H=2M. Then H−R>M+R so d_min>0. High range
    max c_H−min c_H = (2M+R)^p−(2M−R)^p <= 2Rp(3M)^{p-1}
by mean value theorem. Low min (M−R)^p >= (M/2)^p >2Rp(3M)^{p-1}, since choice M>2^{p+1}p 3^{p-1}R. Hence
    d_max <= max c_H − min c_L < min c_H=h_min.
No gap/separation condition among input values; uniform R suffices. For rational R and integer p, H,M can be fixed integers of O(1) bits depending R,p.

## 2. Exact canonical alignment for t<m
Case t=0: query singleton L, unique one-row warping path visits all m input positions exactly once. Thus
    Z_0=sum_{i=1}^m c_L(s_i).
For integer t with 1<=t<m, consider canonical path: high rows 1..t match first t input columns exactly one each, diagonally; low last row t+1 enters column t+1 diagonally and traverses remaining suffix horizontally. Cost
    Z_t^* = sum_{i=1}^t c_H(s_i) + sum_{i=t+1}^m c_L(s_i)
          = Z_0 + sum_{i=1}^t d(s_i).

Claim canonical cost exact, all optima canonical in this regime.

Take arbitrary monotone warping path through (t+1) by m grid. Its first t high rows visit precisely input cols 1..r for some r in [1,m]. Let total visited cells in these high rows equal t+h, h>=0 (number of horizontal cell additions inside high part beyond one per row). Since each of r input positions visited at least once, number of extra repeated input-column visits there is
    v = t+h-r >=0
(the count of vertical steps inside high part). Record multiset of the v extra visits E, each a symbol from s; not necessarily distinct. The low final row starts either col r+1 (diagonal entry) or col r (vertical entry). Define o=0 in former case, o=1 latter. It visits every remaining input col once, including s_r if overlap. If r=m, o must1. Original path cost:
    sum_{i<=r} c_H(s_i) + sum_{x in E} c_H(x)
       + sum_{i>r} c_L(s_i) + o c_L(s_r).
Here E is a multiset, and high part contains all r distinct positions exactly once plus those extra visits.

Subtract canonical:
    cost - Z_t^* =
      [sum_{i<=r} d(s_i) - sum_{i<=t} d(s_i)]
        + sum_{x in E} c_H(x) + o c_L(s_r).

If r>=t, first bracket nonnegative, strictly positive if r>t by d_min>0. Other terms nonnegative, strictly positive if v>0 or o=1. Thus equality only when r=t,v=o=0; then h=0 too. If r<t, first bracket >= -(t-r)d_max, and sum extra costs >= v*h_min=(t-r+h)*h_min, so diff >=(t-r)(h_min-d_max)+h*h_min>0. Thus canonical unique cell pattern of zero extra high visits and no overlap, exact claimed formula.

In ordinary p=1, same calculation yields explicit
    Z_t = Mm + sum_i s_i + (H−M)t − 2 sum_{i<=t} s_i
for 0<=t<m. (Not valid t>=m.) An alternative direct difference bound uses (H−M−2R)h+(M−3R)v+(M−R)o>0.

## 3. Detect unknown m from first large increment
For fixed t>=1 any path splits into high constant-run part against prefix r>=1 and low singleton suffix starting r+1 or r (overlap). Minimum over these cuts is exact by concatenating optimal constant/low subpaths. For fixed r, high-run optimal cost with t high rows equals
    A_r+(t-r)_+ h_r,
where A_r=sum_{i<=r} c_H(s_i) and h_r=min_{i<=r} c_H(s_i)>=h_min. Proof: each input col of prefix visited at least once and each query row at least once, giving >=max(t,r) cells; base A_r plus at least (t-r)_+ h_r. Achieve if t<=r by partitioning r input cols into t nonempty consecutive groups (one per row, horizontal within groups and diagonal between); if t>=r expand prefix to t cells repeating cheapest input column, one cell per query row. Costs nonnegative; no worse extra cells. Low singleton suffix exact sum over suffix. Split allowed diagonal if r<m, and vertical overlap for any r>=1. Thus for t>=1:
    Z_t = min_{r,o:1<=r<=m, o=0 only if r<m, o∈{0,1}}
            [ A_r + (t-r)_+ h_r + sum_{i>r} c_L(s_i) + o c_L(s_r) ].
The split formula valid even if actual path at high end crosses multiple suffix positions; r records actual terminal high col.

For integer t>=m+1, both (t-r)_+ and (t−1-r)_+ differ by1 for every r<=m. Every fixed candidate cost increases by h_r>=h_min from t−1 to t, so their minimum increases by >=h_min.

At transition t=m:
- If m>=2, candidate r<=m−1 increases by h_r>=h_min from t=m−1 to m, since high rows >=r before transition. Hence its new cost >=Z_{m−1}+h_min.
- Candidate r=m necessarily overlaps o=1. At t=m its cost A_m+c_L(s_m). Canonical formula at t=m−1 gives Z_{m−1}=A_{m−1}+c_L(s_m), difference exactly c_H(s_m)>=h_min. (No need to assert this candidate optimal.)
Therefore Z_m−Z_{m−1}>=h_min.
- If m=1,t=m=1: Q0=L, Q1=HL, unique one-col input path; increment c_H(s1)>=h_min. If n=1 transition not sampled, infer m=1.

Combining §2 and §3: for t=1,...,n−1,
    Z_t−Z_{t−1} = d(s_t) <= d_max < h_min   if t<m,
    Z_t−Z_{t−1} >= h_min                   if t>=m.
So the FIRST sampled increment >=h_min is exactly t=m. If no such increment, m=n. This works even if high part optimum for t>=m varies with t, because every candidate grows fast enough; no erroneous claim all input necessarily assigned to high part for t>=m.

## 4. Decode with no extra singleton query
After length detection, for i=1,...,m−1,
    s_i=d^{-1}(Z_i−Z_{i−1}),
unique since d strictly decreasing on known interval [-R,R].
Finally
    c_L(s_m) = Z_0 - sum_{i=1}^{m−1} c_L(s_i),
so s_m=c_L^{-1}(that) = (that)^(1/p)-M, unique since c_L strictly increasing. This also handles m=1 directly. When m=n, all n−1 increments are of d type, then same last-symbol computation, no unavailable Q_n needed.
No extra singleton H needed (earlier version n+1 probes simply used it to get last; this version recovers last using Q0 already). Exactly n queries.
For p=1 explicit:
    s_i=(H−M−(Z_i−Z_{i−1}))/2, i<m;
    s_m= Z_0−Mm−sum_{i<m}s_i.
All O(n) arithmetic. For fixed finite alphabet, precompute map d(x), c_L(x) to symbols; exact sorted lookup O(log sigma) per symbol, O(n log sigma) comparisons (or O(n) fixed sigma). For arbitrary reals p fixed, monotone d inversion is well-defined; do not assert finite algebraic closed form for arbitrary real p. For exact real oracle paper convention, decoder obtains unique real via this inverse. Numerical stable since derivative nonzero and transition gap h_min-d_max>0.

## 5. Relation to prior and optimal auxiliary palette
Primary motivating source Hu et al. arXiv:2612.19393v1, Appendix G ternary extension, real exact DTW Definitions2.1,2.5–2.6; main binary construction uses one midpoint (3n probes). Prior Hu et al., ITCS2023 arXiv:2209.05676 Thm6.14 uses two nearby interior step-probe symbols n+2 queries for BINARY unknown word, and Appendix D high-precision encoding with many symbols. Our highly ASYMMETRIC exterior prefix plus a SINGLE cheap final guard uses horizontal advances at the guard, rather than enforcing uniform one-cell-per-row expansion for long probes. This is different and much simpler; works arbitrary bounded real sequence with n short probes, independent of finite alphabet size or separation.
Separate lower TERNARY-DTW-ONE-AUXILIARY-IMPOSSIBILITY-20261226.md proves ordinary p=1 one auxiliary cannot identify any finite scalar alphabet size>=3 (n>=6) even arbitrary query lengths/adaptivity. Thus two auxiliary count exactly optimal in that model, with linear probes achieved here. For p>1 do not claim same one-aux impossibility; all-high exterior equivalence proof relies linear cost. For scalar real continuum input palette notion different (all bounded interval included), no auxiliary lower claimed. For binary p=1 one midpoint known necessary/sufficient; 2 exterior method improves count but not minimal palette.

## 6. Continuous input query count exactly n optimal
For fixed n and R>0, consider unknown real vector s in open box (-R,R)^n, already known length n. For each fixed query q, exact DTW distance or powered distance is continuous in input s: min over finitely many monotone path costs, each continuous; taking p-root also continuous. A deterministic nonadaptive family of Q queries recovering ALL such s gives continuous injective map from open subset of R^n to R^Q. If Q<n, composing with zero-padding linear inclusion into R^n gives continuous injective map into proper coordinate subspace, contradicting Brouwer invariance of domain (image of open subset under continuous injective map in same dimension must open). Hence Q>=n. Our n probes are exactly optimal for continuous signals, even unknown length, among deterministic nonadaptive families. Does not claim finite alphabet query count n minimal, nor adaptive topological lower where query selection may discontinuously depend on answers.

## 7. Regression
Exact integer powered DTW DP exhaustive checks for alphabets {-4,0,5} all lengths<=7, {0,2,3,7} all lengths<=6, p=1,2,3,4. Chosen H=2M, large M respectively [100,200,300,1000] and [100,300,500,1500], conditions h_min>d_max verified. Total 34,956 word/p cases, 222,852 Q_t computations. All actual powered costs equal canonical formula for t<m; all increments t>=m cross h_min threshold, all recovered words correct. Last symbol test initially used extra singleton H subtract known prefix c_H values; final n-probe proof uses Q0 and c_L inverse instead, immediately given verified exact Q0 formula. No numeric approximation (integer powered costs within exact integer range). Proof mathematical independent of regression.

