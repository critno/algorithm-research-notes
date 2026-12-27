# Random slope-rank localization: a 3/2 minimum-mean-cycle refinement

Private research addendum, independent final FVS algorithm. Combine
with WEAK-ED-HYBRID-SCC-7-4.md §2–5 and
MULTIPLICATIVE-PROGRESS-5-3.md (geometric active-edge progress).
No use of the hybrid SCC tester in the improved mean exponent.
The 5/3 bounded-arbitrary-real-transit extension remains separate.

## 1. New conditional theorem

For arbitrary real arc costs, transit in {0,1} with no zero-time
directed cycle (in particular ordinary unit-time MMC), given a
directed graph of N=O(n+m) size, for every fixed eta>0 there is an
exact Las Vegas strongly polynomial O_eta(N^(3/2+eta)) algorithm,
conditional on the same Matoya fixed-epsilon real weighted matching
and HLLZ nearlinear real negative-SSSP black boxes as the previous
proofs. Also works for nonnegative integer transit times bounded
by N^C, no zero-time cycle, since slope range becomes N^(C+1)
and gap tests remain logarithmic. No unrestricted real transit
claim at this exponent.

Core new lemma: on an arbitrary-real-cost directed sparse graph
with unit or 0/1 times and a SUPPLIED feedback vertex set F of k
vertices, exact min ratio can be found in expected
    O~(N^(3/2) + kN + k^3)
plus subpower factors for numeric HLLZ tests.
This improves the earlier N^(3/2) sqrt(k)+k^3 FVS tester in the
integer-time setting.

## 2. Macro graph and integer slopes

Remove all outgoing arcs of F, obtaining DAG G0. For every p in F,
add a separate virtual source s_p to G0 for the p-th distance
computation; its outgoing arcs are copies of the removed arcs
e=(p,v), with their original costs and times. It has no incoming
arcs. For each v, define
    d_pv(lambda) = min over s_p-to-v paths P
                        [ c(P) - lambda t(P) ].
An unreachable value is +infinity for ALL lambda and can be omitted
in every slope calculation.

All reachable distances are concave piecewise-linear functions of
lambda: a minimum of finitely many affine path costs. On a fixed
DAG a path uses at most O(N) arcs including its initial removed
arc. For 0/1 times its total time is an integer in [0,O(N)].
For bounded integer times, use bound O(N*t_max). Consequently each
d_pv has nonincreasing derivative, with integer negative slope
(the change to larger time as lambda increases). Define

    a_pv(lambda) = MINIMUM time among shortest paths at lambda,
    b_pv(lambda) = MAXIMUM time among shortest paths at lambda.

Then left derivative of d_pv is -a_pv and right derivative is
-b_pv. Both are obtained by exact tie-broken DAG DP: store the
minimum shifted cost, minimum original transit among minimizers,
and maximum original transit among minimizers. At an edge
relaxation add its transit to both endpoints' extrema; on an
equal-cost relaxation take min of the minima and max of maxima.
This is O(N) per source p even with negative shifted weights.
At points away from breakpoints a=b; both can only increase as
lambda increases. A strict slope jump from time i to j>i accounts
for j-i integer threshold copies. This multiplicity lets us
count all breakpoints without explicitly constructing the lower
envelopes.

The macro graph on F has affine/piecewise-affine arc p->q of
weight d_pq(lambda). Any negative original cycle splits at
removed arcs into a negative macro closed walk (each segment
may be replaced by a cheaper DAG path); any negative macro
cycle expands to an original closed walk of negative cost.
Every original cycle uses F, so equivalence holds for every
lambda. At OPT, macro cycle of value 0 exists: split an actual
optimum cycle, macro sum <=0, and feasibility at OPT forbids <0.
This is the same classical FVS reduction, but we will localize
all scalar breakpoints using single-source queries.

## 3. A single sampled slope threshold is an exact scalar problem

Let (l,r) be a strict interval known to contain lambda*=OPT. For
mean and positive bounded integer times, one may start with
l=-N max_e|c_e|-1 and r=N max_e|c_e|+1 after checking a directed
cycle exists; every simple cycle has transit at least 1 and cost
magnitude at most N max|c_e|. More generally the previous pruning
bracket is also usable if strict, with equality handled first.

For reachable p,v, let
    D_pv = a_pv(r) - b_pv(l) >= 0.
This is exactly the number of integer thresholds
    b_pv(l) < t <= a_pv(r)
whose time-crossing breakpoint B_pvt lies STRICTLY inside (l,r).
The inward derivative choice is important: a breakpoint exactly
at l is excluded by b(l), and one at r is excluded by a(r).
Since the lower envelope is finite, just-right slope at l and
just-left slope at r are constant in some nonempty intervals.

Given one triple (p,v,t) from this set, define B as the unique
point where the canonical time changes from below t to at least
t. Multiple time thresholds may share this same B, harmless.
For a numerical query x compute min/max time among d_pv(x)
minimizers by one O(N) DAG DP:
    if b_pv(x) < t, then x < B;
    else if a_pv(x) >= t, then x > B;
    else a_pv(x) < t <= b_pv(x), hence x = B.
These rules remain true with arbitrary coincident path costs
and arbitrary slope jumps: at B the smaller and larger slopes
are both optimal, and before/after B no optimal path can cross
back across the threshold by concavity.

Crucial point: B can be found EXACTLY in O~(N^(3/2)) operations
without invoking the whole-graph negative SSSP oracle and
without enumerating all k rows. Use standard comparison-based
parametric search for the SINGLE-source DAG SSSP computation
at unknown B, with the preceding O(N) derivative-threshold
numeric comparator.

Detailed parallel tester: fix a topological order of the DAG
with s_p and split into blocks of size at most Bsize=ceil(sqrt N).
In parallel precompute all internal block shortest paths (one
DAG DP per start vertex), work O(N Bsize), span O(Bsize) up
to logs. Propagate the source row in block order. For each
vertex v in the current block,
    dist(v)=min_u(entry(u)+dist_internal(u,v)),
where u ranges over its block; entry is minimum relaxation
from earlier blocks or the source seed. This is exact since
no directed path can leave a block and later return in a
topological order. Work O(N Bsize), polylog depth per block.
Relax crossing arcs with parallel grouped minima, O(N polylog)
total work. Thus parallel work W=O~(N^(3/2)), span
D=O~(sqrt N). Every finite value and every comparison on a
branch is affine in lambda; infinities have structural handling.
When two affine forms are identical, tie-break consistently
(the same affine slope/time). At a nonidentical crossing root x,
use the O(N) numeric derivative comparator; if equal, return B.
Batch each layer's comparison roots, median-based rank search
needs O(log N) numeric comparator calls per layer and
polylog overhead per comparison. Total W polylog + D*N polylog
= O~(N^(3/2)).

Why a root must be found: Once all comparisons have been fixed,
if no comparison equality exposed B, all nonidentical comparisons
have the same outcomes in a nonempty open interval containing
B. The chosen shortest path's affine function then represents
d_pv throughout that interval. But the derivative threshold
definition says d_pv has a genuine slope jump at B, contradiction.
Numerical comparison equality uses *both* min and max time;
the simulated shortest-path branch can choose either tie
consistently because if a nonidentical tie is at B we immediately
learn B. This gives exact termination, not precision bisection.

## 4. Uniform random threshold pivot localization

At each iteration compute all k source rows' inward time slopes
at l and r (O(kN), can retain untouched endpoint arrays). Let
    M = sum over reachable (p,v) D_pv.
For 0/1 times M<=O(k N^2), and polynomially bounded integer
times still M polynomial in N. If M>0, sample uniformly one
of the M triples (p,v,t) by cumulative-count selection of p,v
and a uniform integer threshold offset in its range. Use §3 to
find exact breakpoint B. Compare B to the true global OPT by
one numeric original-graph HLLZ call on c-B*t:
- If negative cycle, B>OPT; set r=B.
- If feasible, verify potential and check zero-slack directed
  cycle. If such exists, B=OPT, recover and finish.
- Else B<OPT; set l=B.
Strict bracket is preserved. Recompute inward slopes at new
endpoint via k numeric DAG DPs. All threshold copies at B are
removed, including other p,v thresholds of the same B.

Conceptually sort the finite multiset of all remaining threshold
copies by their actual breakpoint, retaining equal values as
separate copies. Uniform triple selection is uniform rank in
that multiset, even though we never sort it. On any pivot whose
rank is in the middle half, whichever strict side contains OPT,
at most 3M/4 copies remain; ties can only shrink further.
This event has probability at least 1/2 conditioned on all
history. Equivalently E[M_next|M]<=3M/4+O(1).
For M=1 the sole rank is removed. Standard geometric tail/epoch
argument shows O(log(M_initial+1)) expected pivots to M=0,
with no numerical magnitude dependence. No path/cycle sampling
assumption is needed here; every sampled object is resolved
exactly. All costs signed arbitrary real, times bounded integer.

At M=0, for EVERY reachable p,v, d_pv has constant derivative
in the entire open interval (l,r). Thus its value is one affine
function, not merely an approximation. Compute all k DAG
distances at midpoint m=(l+r)/2 with witness original cost/time
pair (same pair for all tied optima, since otherwise an actual
slope jump at m). Then fix these affine coefficients for each
macro arc p->q. The true macro graph agrees with this affine
macro graph throughout (l,r), including unknown OPT.

Use ordinary min-plus repeated squaring to determine negative
cycles in the k-node affine macro graph: pad zero self loops,
compute shortest closed walks of length <=k; negative diagonal
iff negative cycle exists. Work O(k^3 polylog k), span polylog.
Simulate at unknown OPT via exact parametric search, comparing
candidate roots by full original nearlinear HLLZ equality test.
Roots outside (l,r) already have known orientation. If equality
at OPT return. Otherwise completed fixed branch gives open
interval around OPT with same decision, impossible because
macro feasibility changes across OPT, and macro affine
coefficients valid throughout bracket. Extract original optimal
cycle from final feasible potential and zero-slack cycle; no
need expand all macro paths.

Total expected complexity:
    O~(N^(3/2) + k N + k^3) plus original HLLZ subpower factors.
This follows since each of O(log N) slope pivots costs
O~(N^(3/2)+kN+N^(1+o(1))), and final macro test cost is
O~(k^3+N^(1+o(1))). Space can be bounded by parallel work;
storing slope arrays takes O(kN), block APSP O(N^(3/2)).

## 5. Plug into weak-expander pruning

Use the previous verified weak-ED/compressed-return-route
framework, with multiplicative active-edge progress:
    phi = Theta(N^(-1/2)),
    H0 = ceil(N^(1/2) log^C N)
for a large fixed C. All maximal active pieces refinements freeze
one sparse direction S and one ordered opposite D, never unfreeze.
Global |S|=O(phi N polylog N)=O~(sqrt N).
Stop when active internal edges <=H0. All cycles in remaining
graph use either an S arc or an active internal arc, since after
removing both types the explicit quotient ordering is a DAG and
there are no remaining internal arcs. Therefore choose F as
the set of tails of all nondeleted S arcs and all nondeleted
active internal arcs. k=|F|=O~(sqrt N). Remove ALL outgoing arcs
of F (even if D); this is permitted and yields a DAG. Original
cycle/ratio preservation from pruning holds.

Costs:
- Weak ED, exact integer maxflow and compressed full-cutmatching
  path embeddings: N^(1+o(1))/phi=N^(3/2+o(1)).
- Sampled birthday routes and explicit verification: N^(3/2+o(1)).
- Successful threshold/matching batches O~(1/phi)=O~(sqrt N) by
  multiplicative progress. Each O_eta'(N^(1+eta')) from fixed
  epsilon Matoya + HLLZ and bracket O(log N) tests (poly bounded
  integer times). Total N^(3/2+eta'+o(1)).
- Final new slope-rank FVS solver:
  N^(3/2)+kN+k^3 = N^(3/2+o(1)).

For any fixed eta>0 choose eta'<eta and absorb all polylogs and
subpower factors. No hybrid local mu computation, weighted
parallel SSSP, or unresolved parallel negative SSSP is required.
For nonnegative integer times in [0,N^C] with no zero-time cycle,
the earlier bounded ratio gap argument supplies O(log(NR))
threshold tests (T0>=1,T1<=N^C); slope copies still polynomial,
so identical 3/2 exponent.

## 6. Extensions and boundaries

For arbitrary real transit times, d_pv slopes may take
exponentially many distinct sums of path times; the integer
threshold sample is unavailable. Do not replace it by uniform
real sampling: narrow slope jumps could then receive arbitrarily
tiny probability, so no strongly polynomial pivot count.
The previous 5/3 algorithm handles the polynomial intrinsic
transit-ratio regime for arbitrary real times.

A possible broader use of the new slope-rank primitive is when
all possible path-time sums belong to a SUPPLIED polynomial-size
ordered multiset with efficient rank/select, even if its values
are arbitrary reals. If the multiset contains every attainable
slope between inward endpoint times, count its entries in each
interval (b(l),a(r)] and sample uniformly from their union.
Any such threshold is crossed at a genuine path-slope jump;
same exact derivative comparator works even if threshold is not
itself attainable. Thus the proof generalizes to polynomial
cardinality+efficient rank/select time dictionaries. Concrete
two- or fixed-dimension real time bases may admit lattice
counting/Frank–Tardos compression, but that rank/select routine
should be specified separately before claiming this extension.

The conditional verification status is unchanged: Matoya's
weighted assignment result is a recent preprint with author's
Lean development not independently replayed here;
https://hexagonmath.org/pdf/2612.06996v1. HLLZ arbitrary-real
negative SSSP https://arxiv.org/abs/2607.19346v1 is used only as
numeric decision and certificate extraction. The extra randomized
pivot solver itself uses elementary exact DAG DP and comparison
parametric search; all sampled comparisons can be checked.

