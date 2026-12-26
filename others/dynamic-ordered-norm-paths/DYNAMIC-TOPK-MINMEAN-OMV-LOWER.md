# OMv-conditional exact dynamic Top-k and minimum mean lower bounds on directed series-parallel graphs

## Main results
Two independent elementary reductions, both on FIXED topology with only online changes to nonnegative integer arc weights (polynomially bounded, O(log N)-bit numbers), graph edge/vertex count N. They establish conditional barriers beyond the explicit hinge-profile-size obstacle; neither is an unconditional scalar-query lower bound.

1. Exact dynamic s-t Top_k path objective (sum of largest k arc weights, zeros padded), on directed two-terminal series-parallel DAGs, with k chosen once at preprocessing and k=Theta(sqrt N). Assuming OMv, no polynomial-preprocessing data structure has simultaneously amortized update O(N^{1/2-epsilon}) and exact value query O(N^{1-epsilon}) for any fixed epsilon>0. In particular a polylog exact dynamic update/query oracle for arbitrary k is unlikely under OMv. This does NOT cover a fixed constant k such as2. A second reduction yields symmetric sqrt barrier when both update/query small.

2. Exact dynamic minimum s-t mean path on directed TTSP DAGs (all transit times UNIT, optimize sum of arc weights divided by number of traversed arcs), and exact dynamic minimum mean directed cycle on fixed underlying treewidth-2 graphs (only one cycle-return arc breaks DAG structure). Assuming OMv, no polynomial-preprocessing data structure has both amortized edge-weight update and exact value query O(N^{1/2-epsilon}). This matches the sqrt-N exponents of our dynamic exact ratio tradeoffs (DYNAMIC-EXACT-RATIO-MACRO-PROFILES.md) for TTSP ratio path and fixed-width unit-transit minimum mean cycle. The edge costs in lower bound are nonnegative integers. Ratio path with positive real transit includes this unit case.

Source hypothesis: Henzinger, Krinninger, Nanongkai and Saranurak, STOC 2015, *Unifying and Strengthening Hardness for Dynamic Problems via the Online Matrix-Vector Multiplication Conjecture*, https://arxiv.org/abs/1511.06773, Theorem 2.2 (OMv with polynomial preprocessing) and Theorem 2.7 (OuMv), text https://people.csail.mit.edu/virgi/6.s078/papers/omv.pdf. Given an n×n Boolean matrix preprocessed polynomially, OMv receives n Boolean vectors, must produce each Boolean matrix-vector product before next. OuMv receives n pairs (u,v), must output Boolean u^T M v online. The conjecture rules out truly subcubic total online computation under these theorem formulations. Bounds here are in the usual word-RAM O(log N)-bit arithmetic setting (or any model for which that OMv hypothesis is invoked); a stronger real-RAM operation that cannot be simulated in that model is not automatically excluded. Randomized bounded-error dynamic algorithms require standard online correctness; logarithmic independent amplification per query preserves polynomial exponents if necessary. State any assumptions as conditional. No known resolution of OMv is assumed; focused recent search did not identify a truly subcubic disproof. Initial searches for dynamic largest-k / minmean on TTSP did not identify these reductions; further novelty screening before priority claims.

## 1. Exact dynamic Top-k: encode row discounts by hinge valleys

Given Boolean matrix M of size n×n. Set row parameters tau_i=3i (1<=i<=n), R=3n. Define constants C=8R+8 (even), L=n+2, C_r=(L+3)R+3, base=n*C+C_r, G=10(base+R+1), and integer k=2n+L+1=3n+3. All weights below are nonnegative integers of polynomial magnitude. Graph size Theta(n^2).

Recall standard hinge identity: for any path P,
  Top_k(P)=min_{tau>=0} [k*tau + sum_{e in P}(w_e-tau)_+].
Min over P also commutes with min over tau, per K-sum shortest path literature and previous notes. We use this exact identity, not an approximation.

### 1.1 Column j module and activation
The active branch of column j consists of a gate edge in series with n parallel three-edge paths, one per row i, of weights
  [ C - tau_i - M_ij, tau_i, tau_i ].
The inactive baseline branch consists of a separate gate followed by two serial edges of weights C/2,C/2. These two branches are parallel between module's terminals. Enabled gate weight0, disabled gate weight G; selecting vector bit v_j=1 enables active branch and disables baseline, v_j=0 vice versa (two edge updates). Internal large weights >R.

For any tau in [0,R], ignoring gate, active row-i path transformed cost is
  (C-tau_i-M_ij-tau) + 2(tau_i-tau)_+
    = C - 2tau + |tau-tau_i| - M_ij.
Parallel min gives active function C-2tau + d_j(tau) where
  d_j(tau)=min_i (|tau-tau_i|-M_ij).
Each d_j is 1-Lipschitz (min of finitely many 1-Lipschitz functions). At tau=tau_i row spacing>=3 ensures d_j(tau_i)=-M_ij: own term 0 or -1, others >=2. Inactive baseline transformed price is C-2tau over this interval. Enabled gate contributes0.

### 1.2 Row selector module
Parallel over rows i, branch i has one edge of weight C_r-L*tau_i, then 2L serial edges of weight tau_i, and a gate edge. Gate weight0 iff u_i=1, else G. For enabled row branch, transformed cost over [0,R] is
  C_r-L*tau_i-tau + 2L(tau_i-tau)_+
    = C_r-(L+1)tau + L|tau-tau_i|.
Thus enabled row-selector function is C_r-(L+1)tau + L min_{i:u_i=1}|tau-tau_i|. All large row weights >R. Empty u handled directly as OuMv answer0 without querying (or leave selector states arbitrary for that skipped pair). Number row-selector edges n(2L+2)=Theta(n^2).

Overall graph is series concatenation of this selector and every column module. It is TTSP, DAG, fixed topology. Distinct internal path vertices may be used to avoid unintended transitions. Branch gate positions can be before or after own branch so long as no cross use.

### 1.3 Correct minimum, including outside threshold interval
For any tau in [0,R], any root path using a disabled gate has transformed cost plus k*tau >= G-R>base, since every other term nonnegative. For an active row i, the enabled complete path choosing active row and corresponding active-column minimizing branches has objective <=base at tau_i. Hence a winning threshold/path in [0,R] never needs a disabled gate.

For enabled paths, cancel affine slopes via k=2n+L+1. Objective at tau in [0,R] is exactly
  base + L min_{i:u_i=1}|tau-tau_i| + sum_{j:v_j=1} d_j(tau).
Choose nearest enabled row i to tau. Since each d_j is 1-Lipschitz, sum is n-Lipschitz or less. Therefore objective(tau) - objective(tau_i) >= (L-n)|tau-tau_i| >=0, so minimum attained at an enabled row parameter. At tau_i it is
  base - sum_{j:v_j=1} M_ij.
Thus min over [0,R] is base - max_{i:u_i=1} sum_j M_ij v_j.

For tau>=R, on EVERY complete path (enabled or disabled), all tau_i-weight arcs have zero hinge contribution. Row path has at most two remaining potentially positive hinge arcs (one large weight and gate). Each column inactive branch has at most three (two large and gate), active at most two (one large and gate). Hence total heavy edges <=3n+2 < k. On this entire tail every individual k*tau+hinge(P,tau) is nondecreasing: slope where differentiable is k-#edges(weight>tau)>=0. Min over paths nondecreasing, so no threshold beyond R gives a value smaller than at R. Negative tau not needed by standard identity. Therefore exact global
  OPT_k = base - max_{i:u_i=1} sum_j M_ij v_j.
In particular OPT_k<base iff OuMv Boolean product u^T M v=1. Empty u direct return0. This proves the gadget without assuming optimum threshold among row parameters independently of other τ.

### 1.4 Complexity and consequences
One incoming online vector pair requires <=n row gate changes plus <=2n column gate changes, then one exact Top_k scalar query. Initial graph construction polynomial O(n^2), and polynomial data structure preprocessing allowed by HKNS OuMv theorem. For n online pairs, O(n^2) weight updates and O(n) queries, total online O(n^2 U(N)+n Q(N)+n^2) for graph size N=Theta(n^2). Simultaneous truly sub-sqrt updates and truly sublinear queries with fixed polynomial exponent savings contradict OMv. For symmetric sqrt lower via OMv directly, after enabling column vector v, enable precisely row i one at a time (two gate flips between consecutive rows) and query, yielding full Mv with O(n) updates and n queries per incoming v, thus total O(n^2(U+Q+1)). This proves cannot have both U,Q truly sub-sqrt, though OuMv formulation stronger query limit with same update scale.

k fixed by topology but grows Theta(n), not a constant-2/3 lower. Number of distinct possible weights in construction O(n) (row large weights vary over n, column large weights at n positions with +/-1, tau_i, common constants/gates). Thus the simple exact dynamic algorithm that keeps one ordinary threshold DP per possible edge weight has Otilde(n)=Otilde(sqrt N) update for this alphabet and fast query, matching update scale on constructed instances. Our approximate fully dynamic Top-k scheme of DYNAMIC-TOPK-APPROXIMATE-HINGE-PROFILE.md does not contradict lower: base=Theta(n^2), signal for a yes-product may only 1, relative gap Theta(1/n^2); arbitrary constant epsilon cannot detect it.

Rectangular extension: n1 rows, n2 columns, row parameters 3i up to R=3n1, L=n2+2, same constants using n2 in place of n for number of column modules and k=3n2+3. Size N=Theta(n1*n2) (row selector n1*O(n2), column paths n2*n1). O(n1+n2) updates and one query per pair. For fixed exponent ratio n1=n2^gamma and HKNS gamma-OuMv, forbids simultaneously updates O(min(n1,n2)^{1-eps}) and query O((n1*n2)^{1-eps}) for fixed eps>0 (true polynomial improvement with respect to source dimensions). k=Theta(n2), so for k<=sqrtN in this regime exact update barrier tied to k if query strongly sublinear in N. No conclusion when k genuinely constant or polylog from this parametrization.

## 2. Exact dynamic minimum mean path/cycle: concave profiles from affine line gadgets

Now every original arc has UNIT transit, nonnegative integer cost, and minimum mean of a path/cycle is ratio sum cost/number edges. Use parameter r and transformed cost sum(c_e-r). For any nonempty feasible path/cycle, denominator positive. Minimum transformed cost g(r)<0 iff true minimum ratio<r; g(r)=0 iff equal; sign decision suffices to decode matrix product.

### 2.1 Represent arbitrary concave discrete column values with positive-transit affine lines
For n>=2 and bit vector b=(b_1,...,b_n), define values at r_i=i:
  F_b(i) = -2i^2 - b_i.
Baseline b all-zero F_0(i)=-2i^2. Adjacent slope
  d_i = F_b(i+1)-F_b(i) = -(4i+2) -(b_{i+1}-b_i).
Every slope strictly negative, and d_{i+1}-d_i=-4 -(b_{i+2}-2 b_{i+1}+b_i)<=-2, so slopes strictly decreasing. The piecewise-affine interpolation extended by first/last segment is concave; it equals minimum of all adjacent segment lines extended to the real line (standard supporting-line property). Line for i=1,...,n-1 is
  c_i - t_i*r,
  t_i=4i+2+(b_{i+1}-b_i)>0 integer,
  c_i=F_b(i)+i*t_i=2i^2+2i+i(b_{i+1}-b_i)-b_i >=2i^2+i-1>0.
Thus t_i=O(n), c_i=O(n^2), all integer. The parallel set of positive-transit lines realizes exact desired F_b(i) at grid i. Handle n=1 trivially (asymptotic reduction can use n>=2).

CRUCIAL unit-transit compression: do NOT make separate path of length t_i for each line (would cost n^2 per column). Let T=max_i t_i. Build one zero-cost directed chain v_0->...->v_{T-1}, all unit length, sink v_{T-1}; add new source a. For every line i, add entry arc a->v_{T-t_i} of cost c_i and unit length. Any path chooses one entry and then follows unique chain suffix, total number edges exactly t_i and cost c_i. No other paths. So min transformed cost equals min_i(c_i-r t_i)=F_b(r) with graph of only O(n) vertices/edges. This fan-chain graph is TTSP: process chain positions in order, path network from a to v_i consists of previous network in series with zero arc plus any direct entry arcs in parallel; earliest entry at v_0 exists (max t_i). Every vertex after reachable; parallel edges allowed. This is a convenient affine-line encoding without blowing up transit length.

### 2.2 Controlled column modules
For each matrix column j create two disjoint fan-chain branches in parallel, one for active column bits b_i=M_ij, one for baseline zeros. Each branch has an additional gate edge of unit transit in series before the fan-chain. Enabled gate cost0, disabled gate cost2. Set according to v_j: active branch enabled iff v_j=1, inactive baseline otherwise. At r=i gate contributes -i (or 2-i). Since F_active(i) differs from baseline by 0 or -1, disabled branch cannot win at grid i; even when active branch disabled it costs at least baseline+1. Thus column j transformed min at grid i is
  -2i^2 - M_ij v_j - i.
No requirement that disabled branch forever loses outside grid; ratio sign will only query grid values and exact minimum sign equivalence holds on all parameters.

Concatenate n column modules in series. Graph size O(n^2), all edges unit transit/nonnegative integer cost. Add one calibration edge also in series, unit transit, adjustable cost C_i. This edge is the only row selector and is changed for each row query. For path ratio set
  C_i=(n+1)i+2n i^2.
Then at parameter r=i global min transformed s-t path cost is
  sum_j(-2i^2 - M_ij v_j - i) + C_i - i
    = - sum_j M_ij v_j.
Consequently exact minimum mean path < i iff (Mv)_i Boolean equals1; equality iff zero. Costs including calibration O(n^3), fit O(log N) bits. Strict positive lengths; signed transformed costs no issue DAG. Works for arbitrary online v, all row queries via one cost modification each. Graph TTSP.

### 2.3 Directed minimum mean cycle with treewidth 2
Add one return arc t->s, cost0, unit transit. Original graph DAG, so every simple directed cycle must use return arc exactly once and otherwise be one s->t path. Conversely each path followed by return is a simple directed cycle (TTSP path in DAG simple). Minimum mean of any closed directed walk agrees with minimum simple cycle mean by decomposing closed walks into cycles with positive lengths, ratio weighted average. Add extra -i transformed return cost to preceding formula, and instead set
  C_i=(n+2)i+2n i^2.
Then min transformed simple cycle cost at i again exactly -sum_j M_ij v_j. Hence exact minimum mean cycle <i iff required row bit1, equality iff zero. All arc costs nonnegative, including return. Fixed topology except original edge COST modifications, no transit changes.

Underlying undirected treewidth <=2: standard TTSP decomposition can be made with bag containing both terminal vertices at top (single edge bag; series connect child terminal bags via bag {source,shared,sink}, parallel attach both via pair terminal bag). Add return edge endpoints already in such bag, width unchanged. Thus reduction applies even when supplying width-2 decomposition. No use of a large excluded minor. Can build this decomposition alongside graph construction in O(n^2).

### 2.4 OMv lower bound and matching scope
For one incoming Boolean vector v, make <=2n gate cost changes, then for each row i modify the same calibration edge once and query exact mean value, compare to i. Read whole Boolean product before next v. For n vectors, total O(n^2) updates and O(n^2) exact queries; graph size N=Theta(n^2), polynomial preprocessing permitted by HKNS Theorem2.2. Simultaneously U,Q=O(N^{1/2-eps}) gives O(n^{3-2eps}) total online, contradiction under OMv. This is conditional even for fixed supplied topology treewidth2, nonnegative poly integer costs and positive unit times. General exact dynamic minratio includes this as special case. It matches our upper-bound sqrt-N update/query exponents on arbitrary-real TTSP ratios and fixed-width unit-transit mean cycle, up to polylogs/state factors. It is not a lower bound for static minmean cycle algorithms, and not a claim fixing one s,t with changing topological edges. Approximate mean can evade by 1/N-size gaps.

### 2.5 Parameterized exact upper compatibility
The gadget's modules are serial fan-chain graphs of O(n)=O(sqrt N) size, precisely the serial small-module case of DYNAMIC-EXACT-RATIO-MACRO-PROFILES.md §6 with Otilde(sqrt N) update and O(log N) query. Thus lower rules out genuinely beating sqrt updates with sub-sqrt query in this regime; it does not forbid even faster query when update pays sqrt. It also concretely explains why a general dynamic polylog exact ratio algorithm on width2 would contradict OMv, despite static ratio optimization being nearlinear.

## 3. Small computational checks
Verified the Top-k construction numerically on 840 random cases n=1..7, forcing nonempty u as needed, by explicit enumeration of all original edge-weight thresholds and each local module's path transformed minima, comparing to exact base-max active row sum. All passed. Verified affine-line ratio construction on 7,700 row checks for n=2..12, random M,v, including gate costs and calibration+return edge, with integer arithmetic: every transformed min exactly negative Boolean-row count. Shared-chain encoding follows exact edge-count identity; tests evaluated equivalent affine lines. These are sanity checks for formulas, not independent proof of OMv assumption or dynamic benchmarking.

## 4. Honest limitations
The Top-k lower applies to exact queries and k growing as sqrt graph size in square instances; no constant-k hardness proved here. Both reductions use small integer costs, so are not artifacts of arbitrary real arithmetic or implicit gigabit weights. Strict query comparisons exact. Conditional statements use standard OMv hypothesis and theorem reductions, not APSP/SETH; no assumption about validity of unrelated fine-grained conjectures. Explicit linear changes of hinge breakpoints are a separate structural obstruction, now complemented by a scalar-query conditional barrier. Dynamic approximation and exact special-parameter algorithms remain compatible.

