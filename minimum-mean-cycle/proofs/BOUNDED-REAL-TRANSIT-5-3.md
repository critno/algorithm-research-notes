# Bounded real transit ratio extension of the 5/3 theorem

Corollary to WEAK-ED-HYBRID-SCC-7-4.md and
MULTIPLICATIVE-PROGRESS-5-3.md.

Input arbitrary real costs c_e and nonnegative real transit t_e,
with no zero-transit directed cycle. Let N=O(n+m), and if cycles
exist define
    T0 = min_{simple directed cycle C} max_{e∈C} t_e >0,
    T1 = max_e t_e.
Assume R=T1/T0 <= N^C for some fixed C. This includes the usual
case when all strictly positive transit times have polynomially
bounded max/min ratio, but also permits arbitrarily tiny positive
individual times if such edges cannot themselves form an entire
tiny-transit cycle. There is no restriction on real cost spread.

The same conditional exact Las Vegas strongly polynomial bound
O_eta(N^(5/3+eta)) holds for each fixed eta>0. For arbitrary
unbounded R this proof has log R dependence and is not a strongly
polynomial theorem of the claimed exponent.

## 1. Intrinsic transit bounds

Find T0 by sorting distinct arc transit times and binary searching
the smallest threshold whose induced subgraph has a directed cycle
(using SCC). This takes O(N log N) comparisons/operations. If the
graph is acyclic return no cycle. Every simple directed cycle has
time at least T0 and at most N T1. Every directed closed walk
decomposes into simple cycles, so for any such walk W,
    hops(W) <= (N/T0) time(W).
These facts suffice for pruning; individual edge times can be zero.
Initial port splitting still uses zero-time zero-cost auxiliaries,
retains original positive cycle time, and introduces no zero-time
cycle, since one cannot move from outgoing to incoming ports of a
different vertex except via an original arc. T0 may be computed
before splitting. All subsequent deletions and induced SCC
subgraphs retain the global lower bound T0 for any cycle.

## 2. Modified assignment gap and pruning

At U>OPT, use the same shifted real assignment instance with zero
dummy loops; its minimum cost F<0 is the cost of a vertex-disjoint
cycle cover (some vertices may choose dummy loops). Write
delta*=U-OPT>0.

An optimal simple cycle C can be used as one component of the
cover, remaining vertices dummy loops. Therefore
    -F >= delta* time(C) >= delta* T0,
which gives delta* <= -F/T0.
Every actual cycle in the cover has shifted cost >= -delta* time.
The total transit across the real cycles of a cover is at most N T1.
Hence F >= -delta* N T1, or delta* >= -F/(N T1).
The bracket has ratio at most N R, even if F is arbitrarily close
to zero due real cancellation.

Use O(log(NR)) original HLLZ threshold tests to get feasible L
with OPT-L<=Delta, where choose
    Delta = (-F) T0 / (4 N^3 T1^2)
          <= delta* T0/(4 N^2 T1).
Indeed the original interval width is at most -F/T0, so the ratio
to Delta is at most 4 N^3 R^2. Compute feasible potential at L.
Retain arcs with shifted reduced slack <= N T1 Delta.
Every optimal simple cycle survives since total slack
(OPT-L)time(C)<=N T1 Delta.

Each sampled witness has positive transit and ratio>=U. Its total
slack >=delta* time(W). If all its edges survived pruning, then
    total slack <= N T1 Delta hops(W)
                <= (N^2 T1 Delta/T0) time(W)
                <= (delta*/4) time(W),
a contradiction. Thus witness destruction and the multiplicative
active-edge charge are identical to the original theorem. ED,
compressed path ropes, sampling and all flow capacities are
independent of real times; one rope stores the exact time sum.

The extra O(log(NR)) factor in oracle batches is polylog N
under the stated promise. More precisely all recursive calls
use the same ORIGINAL global T0 and T1 (known valid lower/upper
bounds), so log R is computed/charged against original N, not
against the smaller local subproblem size.

## 3. Replace local Karp by recursive exact solving

The final hybrid tester only requires the local optimum mu_J and
attesting potential for each cyclic SCC J of G0=G minus S.
For arbitrary real times there is no 0/1 transit Karp DP, but
we can recursively run the exact same 5/3 algorithm on each J.
All positive time bounds remain valid, and no zero-time cycle
can appear in a subgraph. Every recursive child J has size
(vertices+arcs) O(H0), with sum of child sizes O(H0), where for
a parent of size M we choose
    phi=Theta(M^{-2/3}), H0=ceil(M^{2/3} log^C0 N).
Use a sufficiently large fixed C0 to permit all simultaneous
probability/retry checks; global N is retained. Do not split ports
again on already bounded-degree graphs. The cost of SCC and
local attesting potentials is nearlinear in child total size.

For local M below log^D N with sufficiently large fixed D
(e.g. D>6C0+10), use ordinary min-plus parallel repeated
squaring negative-cycle tester with O(M^3 polylog M) comparison
work and polylog depth, simulated by exact parametric search
with HLLZ (or direct Bellman-Ford) numeric oracle. This works for
arbitrary real times with positive cycle totals and has no
bit-length/precision dependence: all decisions compare affine
functions in lambda, and every candidate comparison root is
tested exactly. If feasible potential has zero-slack cycle,
lambda is exact; otherwise determine side of optimum. For
acyclic base report no cycle. Its cost M polylog N is negligible
in the global total.

Above the base cutoff, O(H0)<=M/2 (enlarge D if needed). The
recursive children are vertex-disjoint induced SCCs of their
parent, hence their total graph sizes are <=parent size as well.
At any recursion level the sum of node sizes is <=O(N); with
r=5/3+eta>1, sum M_i^r <= (sum M_i)^r = O(N^r).
The depth is at most O(log N) (indeed O(log log N) before
polylog cutoff by M -> O(M^{2/3}log^C0 N)). Nonrecursive work
per node is O_eta'(M^{5/3+eta'} polylog N) with subpower factors
from black boxes, all choosing the same fixed eta'<eta/2.
Alternatively the sum child^r is bounded by (M/2)^r per node,
geometric domination after accounting for disjointness.
Base leaves sum sizes O(N), each polylog N overhead.
Using slack eta to absorb subpower/polylog and recursion-depth
factors, total O_eta(N^{5/3+eta}).

After the local mu_J are available, reweight internal arcs at
mu_J. At global lambda*=OPT<=mu_J, those weights remain
nonnegative because t_e>=0, exactly as in the earlier hybrid
SCC tester. All symbolic comparisons stay affine with arbitrary
real transit coefficients. The final macro decision and exact
cycle recovery via attesting potential are unchanged.

This establishes a broader restricted arbitrary-real ratio-cycle
theorem, not unrestricted arbitrary-transit-ratio improvement.
The same black-box conditional verification status as the 5/3
mean theorem applies.

