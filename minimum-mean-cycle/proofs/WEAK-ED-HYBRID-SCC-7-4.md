# Compressed weak-expander batches and residual-SCC finishing: 7/4 refinement

Private research supplement to ORIGIN-SAMPLING-EXPANDER-9-5.md and
EXPANDER-BIRTHDAY-CYCLE-PRUNING.md. Preserve earlier 9/5 proof independently.
This is conditional on the correctness and stated bounds of the recent
arbitrary-real weighted matching (Matoya, fixed epsilon) and negative-SSSP
(HLLZ) black boxes. No historical parallel-HLLZ invariant or conjectural
directed expander routing is used.

## 1. Statement and bound

For a directed graph of n vertices, m arcs, arbitrary real arc costs and
unit transit times, put N=O(m+n). On the exact real arithmetic model, for
every fixed eta>0, the conditional exact Las Vegas strongly polynomial
running time is O_eta(N^(7/4+eta)). In particular this is subquadratic
in n for sparse graphs. The same algorithm works directly with transit
times in {0,1} provided the zero-time arc graph is acyclic.

As in the prior proof, split unbounded degrees into balanced directed
input/output port trees. Their auxiliary arcs have cost/time 0, original
arcs time 1. The total size is N, bounded degree. Zero-time cycles are
impossible. Every directed closed walk has positive transit; any simple
cycle has transit at most N and hops at most N. Closed walks project to
original closed walks; original cycles lift, so optimal cost/transit
ratio is unchanged. Initially test for cycles. Handle self-loops normally.

Use phi=N^(-a), a=1/2, and stopping threshold H0=ceil(N^b), b=3/4.
Choose phi rational with reciprocal integer and within constant factor.
Let H denote the number of currently active internal arcs, H' the
number after a partition refinement. Active arcs are those whose
endpoints lie in the same currently unprocessed piece. Refined crossing
arcs are frozen forever (still usable in the original residual graph),
with one sparse direction S (exception set) and the opposite direction
D. Distinct active pieces never merge. Delete arcs only by the feasible
potential certificate of the prior matching-gap pruning lemma.

The new components are:
- Weak decomposition by exact integer maxflow, with only compressed
  flow-path witnesses. Setup per batch H^(1+o(1)), not H/phi.
- Sampling return routes in the PRE-partition active piece. Such routes
  may traverse newly frozen crossing arcs, but never older frozen arcs.
- Final hybrid SCC tester: remove only S, not the remaining active
  internal arcs. Its nontrivial SCCs have total size h=O(H0).
  Their local optima give a fixed nonnegative reweighting at the global
  optimum, so they can be traversed as blocks during parametric DP.

## 2. Weak decomposition with parent graph provenance

Source: F. et al., Improved Directed Expander Decompositions,
https://arxiv.org/html/2507.09729v1, Theorem 5.1 (general demand branch,
time O(T F(n,m))), Remark 5.22 and §5.5, Theorem 6.1 and proof.
For each current active parent graph H_root, remove isolated vertices;
fix integer d(v)=2 deg_{H_root}(v), bounded by a constant, for the
whole recursive decomposition of this batch root. Restrict d to each
recursive subgraph rather than recomputing it inside the recursion.

Theorem 5.1 on current recursive graph K returns disjoint sequential
cuts C_j of conductance at most 3phi in K minus previous C_i, with
each d(C_j)<=2d(K)/3. Either the total removed d mass exceeds a
constant fraction of d(K), or the remaining A=K minus union C_j has
d|A mixing in the ORIGINAL K with congestion O(log^2 N/phi).
Recursively decompose each C_j, and in the early termination case also
recurse on the remainder. In the mixing case mark A as a terminal
piece with pointer to its parent K. There is at most ONE terminal
mixing piece A from each recursion node K. Every child that recurses
has d mass <=(1-c)d(K) for an absolute c>0. Thus recursive depth
O(log N). Isolated singleton cells need no routes; if a singleton
has internal self-loops, each such origin itself is already closed.

For each C_j cut in its current remainder, freeze all crossing arcs;
put the sparser direction into S. Opposite direction is D. Order the
two sides accordingly, recurse on each side, and concatenate orders.
After all batch refinements, removing all S leaves an acyclic
quotient on current active pieces. This explicit order avoids relying
on merely the acyclicity of the raw D subgraph.

The global |S|=O(phi N polylog N) proof uses the smaller-side
incidence-token charge of the previous theorem. Each cut's sparse
edge capacity <=3phi min(d(side),d(remainder)). Use d weights
fixed within this recursion; each incidence token is charged only
when its cell mass is at least halved. Across batches, d(v) is
recomputed from remaining active incidence, hence only decreases;
the partition only refines. At most O(log N) charges per initial
incidence. No arc is ever reclassified or unfrozen.

Theorem 5.1 explicitly permits exact maxflow for general d; it does
not require the degree-demand bounded-height branch H/phi. The
cut-matching iteration count T=polylog N. Exact flow uses no input
real costs, only d and congestion capacities. Initial capacities
polynomial in N. If weighted bisections of partially-deleted demands
create dyadic halves, scale by an extra factor 2 per round: d_t is
the min of integer-scaled in/out marginal amounts, so dyadic
denominators grow by at most 2 per round. Consequently log U is still
polylog N. Chen-Kyng-Liu-Peng-Probst Gutenberg-Sachdeva,
https://arxiv.org/abs/2203.00671, exact maxflow with integer capacity
bounds can handle general U with extra logarithmic dependence on U.
Thus each flow costs H^(1+o(1)) (allow polylog N factors). For
polynomial bounds, deterministic alternative
https://arxiv.org/abs/2309.16629 also suffices. The proof is strong
polynomial in real-weight input since these numerical ranges arise
only from N. Path decomposition for weighted partial flows is by
the compressed algorithm in §4; it keeps multiplicities as weights,
not unit-expanded copies.

At each recursion level all K are vertex-disjoint, total edges O(H),
and all nonisolated vertex counts O(H). Over O(log N) levels, setup
H^(1+o(1)). Record cuts and verify sparsity and order by attributing
each crossing arc to first split (LCA, or scan per recursion level).
Abort and retry if verification fails.

## 3. Fresh *full* matchings on a terminal near-expander

Given terminal piece A mixing in its parent K with congestion
kappa=O(polylog N/phi), construct an auxiliary directed Eulerian W
on A with exact vertex in/out degree T d(v), T=polylog N, using
the no-deletion case of FLL's cut-matching. The bisection uses only
vertices A and weights d|A. For each bisection solve the two
opposing flow problems in the whole K, allowing zero-demand
intermediate vertices K\A. Original arc capacities ceil(kappa)
(or larger known bound). Since d|A mixes in K, both full flows
are feasible for any such bisection. No partial deletion/cut step
occurs. If infeasible under a bad Monte Carlo certificate, reject
this trial. A vertex split over the bisection has integral portions
since the total d(A) is even; a same-vertex routed portion can be
a zero-length loop.

The FLL cut-player and potential convergence are statements about
the matching matrices, so are unchanged by which network supplies
the guaranteed full matchings. With no removals they certify that
their union W is a constant-expander w.r.t. d with high probability
(the same Claim 7.6 embedding/matrix argument). Each matching is
weighted by integral flow; split endpoint portions preserve
one incoming and one outgoing d(v) per round (counting both
directions together). Full W is Eulerian. Its stationary law is
pi(v)=d(v)/d(A)=Theta(1/|A|) when |A|>=2. The lazy walk on W
mixes pointwise in L=polylog N by the argument in the prior
ORIGIN-SAMPLING-EXPANDER-9-5.md: P*P is reversible, its offdiagonal
dominates the symmetrized lazy transition, and conductance is at least
inverse-polylog. Chernoff/birthday routing uses this mixing only
as a success-probability estimate, not as an unverified correctness
premise.

Each edge of W is represented by a simple integral flow path in K.
Time to construct all W and compressed embeddings over this batch
is H^(1+o(1)): the number of parent graph occurrences per edge
is O(log N), at most one A per parent K, and each K requires
polylog N exact maxflows. The global embedding congestion for
one batch is O(polylog N/phi), multiplied by at most O(log N)
from the overlap of parent graphs across recursive levels.

## 4. Exact nearlinear compressed flow-path decomposition

Input: an integral directed feasible s-t flow on O(q) arcs and
vertices, possibly including circulations, with nonnegative arc
amounts. Source s has no entering arcs, sink t no leaving arcs.
Each matching is one such flow with auxiliary source/sink arcs.
We need an implicit list of s-to-t SIMPLE path witnesses with
their multiplicities, summing to the flow value and never exceeding
any supplied edge amount. Standard dynamic-tree decomposition
suffices, but explicit listing of every path's edges would cost
q/phi.

Maintain a forest of chosen positive-residual-flow arcs, orientation
from child toward parent, represented by ordinary link-cut trees
(LCT). Store each selected edge as its own edge-node if convenient.
All unselected positive outgoing arcs of each vertex are scanned
by monotone adjacency pointers. Ignore zero-flow arcs. Start at s,
look up its current represented-tree root r.

- If r=t, expose the s-to-root path. Let gamma be its minimum
  residual amount. Emit the immutable sequence of edges, weighted
  gamma, and subtract gamma from all edges on that path. Cut all
  edges that became zero.
- Otherwise, if r=s and there is no outgoing positive arc left,
  the entire source flow has been emitted; ignore residual
  circulations. For any other r reached along a nonempty positive
  path from s, conservation implies a positive outgoing arc exists.
  Since r is a represented root none is selected as its parent.
  Take such an unselected edge e=(r,w). If w is in a different
  represented tree, link e. If w is in the same tree, the edge
  e and path w-to-r form a simple directed cycle. Subtract the
  minimum of its arc amounts from this cycle without emitting it.
  Cut all zero selected edges; if e still positive, some selected
  edge on w-to-r became zero, so now e can be linked without
  forming a cycle. If e zero, discard it.

Each subtraction zeroes at least one original arc, so there are
O(q) path and cycle subtractions total. Each original edge is
linked at most once and is cut only when its residual amount reaches
zero. Monotone outgoing scans, root/find, path-min, range subtraction,
argmin selection and cut/link all need O(q) amortized-O(log q)
LCT operations. Positive residual flow conservation is maintained
outside s,t. Emitted path multiplicity is integral; the sum on
each original arc is bounded by its original supplied flow.
All emitted paths are simple because the selected forest has no
cycle. Their number is O(q), independent of flow magnitudes.

To SNAPSHOT paths without listing edges, augment standard LCT
auxiliary splay nodes with an immutable binary concatenation rope
representing their current in-order edge sequence. Each edge-node
has a permanent leaf. Vertex-nodes contribute empty strings.
Every changed-child/pull operation constructs at most two new
concat nodes from existing immutable child ropes and that node's
leaf, omitting empty children. Each rotation, access, link and cut
performs only O(1) such changes per elementary operation. Lazy
reversal is just an orientation bit on the rope reference (reverse
the sequence order, not the directed edge identities). Path min
and subtraction update residual amounts in mutable LCT aggregates
only; the immutable rope describes edge identities. Each rope
stores its length, first/last original-edge endpoints, and real
cost/time sums (supersource/sink arcs have zero sums and no
original-edge metadata). Exposing s-to-root yields its whole
sequence rope; reverse order if necessary for s-to-t orientation.
Keep one root reference and gamma when emitting. No copying of
the old rope nodes. Total O(q log q) allocated immutable concat
nodes, from the standard LCT amortized operation count, and
O(q log q) time. These ropes form a shared DAG rather than an
explicit list of paths. Full-flow W gives endpoints from the
artificial source/sink arc metadata; a no-original-edge path
is a loop. Since a W source supplies at most d(v)=O(1) in this
full rerun, split gamma into unit copies at constant factor cost.
For the earlier partial-flow weak decomposition keep gamma
compressed, with its dyadic denominator O(polylog N) bits.

When an occurrence of a W arc is actually selected in a return
walk, its rope is expanded by an ordinary recursion/stack over
concat nodes and leaves, honoring orientation. Every nonempty
internal node has two nonempty children, so the unfolded traversal
cost is O(number of edge leaves), regardless of rope nesting or
sharing. Omit artificial source/sink leaves. Retain total
length/cost/time and verify edge endpoints. Because only sampled
walks are expanded and we impose a congestion cap with early
abort, total expanded size in a batch is O(H polylog N).

## 5. Why parent-network return routes still pay for pruning

After the weak partition, let H' be the total internal arc count.
If H'<H/2, commit the verified cuts and skip the oracle: a constant
fraction of active arcs have just frozen. If H'<=H0, commit cuts
and stop. Otherwise origin-sample each INTERNAL arc independently
with p=phi, retaining each sampled origin e=(u,v).

Within its new terminal piece A, construct v-to-u return route
via the W birthday method from earlier proof. Forward walks from
v and backward walks from u collide in O(sqrt(|A|) polylog N)
time. Return embeddings are allowed anywhere in A's recorded
parent K. All of K lies within a PRE-batch active component.
Therefore NO route contains any edge frozen before this batch.
They may use edges that the present weak partition is about to
freeze. This is intentional.

For any original edge f in this batch, each parent occurrence
accounts for congestion O(polylog N/phi). Endpoint start
multiplicity is bounded by d(v), so the same stationary-law
first-moment argument from the prior proof bounds the expected
load from all possible origins (including the origin arc itself)
by O(polylog N/phi). Summing over O(log N) parent occurrences
preserves this bound. Sampling p=phi before generating walks
makes expected load polylog N. Per-origin multiplicity is at most
O(polylog N): each W route contains O(polylog N) simple embedding
paths, each of which contains f at most once. Independent random
seeds across origins conditional on W yield, by bounded-variable
Chernoff, simultaneous load O(polylog N) with high probability.
Total sampled count is Theta(phi H') w.h.p since H'>N^b and b>a.
Verify sampled count upper/lower bounds, actual directed closed
walks, positive time, and original-edge occurrence loads. Abort
before generating too many walks, or as soon as any expanded edge
counter breaches its cap. Attempt cost H^(1+o(1)) plus
O(phi H' sqrt(N) polylog N); expected O(1) retries.
(The full matching and walk success probabilities can be amplified
to hold across all polynomially many components/trials. Any trial
that passes direct checks is sufficient for correctness.)

Set U to minimum ratio among sampled actual closed walks. Test U
on the current residual graph, retaining even inter-piece frozen
edges; if feasible, exact. Otherwise invoke Matoya's weighted
assignment as previously, with fixed eta'>0, on shifted weights
to obtain F<0 and signed gap bracket -F/N<=U-OPT<=-F. Refine by
O(log N) HLLZ threshold tests to feasible L with
OPT-L<=Delta< -F/(2N^3), and compute feasible potential at L.
Delete each edge with slack>N Delta. Every optimal simple cycle
survives. Every sampled witness is destroyed, by exactly the
prior argument: total slack at least (U-OPT)*time, if all edges
survive total slack at most N Delta*hops <= N^2 Delta*time.

Each witness destruction is attributed to one deleted edge. If
that edge is internal in the new partition, it has just left the
active measure by deletion. If it is crossing the new partition,
it has just left the active measure by freezing (whether also
deleted or not). There is no third possibility, because each route
stayed inside a PRE-batch active component. Congestion cap implies
Omega(phi H'/polylog N) DISTINCT edges have left the active
measure THIS batch. In later batches none of these edges can
appear in a witness, even if frozen edges persist in the residual
original graph. This proves the same amortized progress as the
strong-ED version without requiring return routes to stay inside
their new leaf.

Thus sum H over heavy batches <= O(N/phi polylog N) (and light
batches charge to freezing). New weak setup time total
N^(1+a+o(1)), rather than N^(1+2a+o(1)). Sampling generation
amortizes to N^(3/2+o(1)), charging sqrt(N) per active edge
destroyed. #oracle batches <= N/(phi H0)*polylog N =
N^(1+a-b+o(1)). Matoya plus HLLZ O_eta'(N^(1+eta')) per batch
up to logs, hence oracle total O_eta'(N^(2+a-b+eta'+o(1))).

## 6. Hybrid final parametric tester (only S, not active arcs)

At the stopping point, current residual graph G (with all frozen
nondeleted arcs, internal active arcs, S) still contains every
initial optimum simple cycle. Let G0=G minus S. Its quotient on
current pieces is acyclic by the maintained cut order. Compute
SCCs of G0. Every nontrivial SCC is contained in one current
piece, so all its internal arcs are ACTIVE, not frozen. If an SCC
is a singleton with a loop, count that singleton as cyclic as
well. Total number of internal cyclic-SCC arcs <=H0 and total
number h of vertices in cyclic SCCs <=H0. Let k be distinct tails
of surviving arcs S, k<=|S|=O(phi N polylog N).

Compute the exact minimum local cost/time ratio mu_J in each
cyclic SCC J. For the port-tree transformed graph, times are
0 or 1, with acyclic zero-time subgraph. This version of Karp
costs O(|J|*(|J|+m_J)): conceptual length-one transition
u->v is any zero-time path, then one time-1 arc, then any
zero-time path. Take its minimum cost. The conceptual graph is
strongly connected, because J is strongly connected and all
cycles have positive time; any u-to-v walk can be extended to
use a positive arc and split into these transitions. Every
conceptual cycle expands to an actual closed walk with equal
cost/transit; an actual cycle splits into transitions, giving
an equal/lower conceptual ratio. Minimum ratios agree. Standard
Karp on the conceptual graph takes |J| rounds. Implement one
round by topological min-distance closure along zero arcs,
all time-1 relaxations, then another zero closure. Set d_0(s)=0
and others infinity, applying the initial zero closure only
inside the first transition (so conceptual d_0 is correct).
All numerical costs exact real. Summed work O(H0^2).
Compute an attesting feasible potential pi_J for c-mu_J*t by
HLLZ and verify it. Global OPT<=mu_J for all J. At any lambda
<=min mu_J, the reweighted internal arcs
c_e-lambda*t_e+pi_J(u)-pi_J(v)
are nonnegative, since t_e>=0.

For exact equality test at candidate lambda, run original
nearlinear HLLZ on G with shifted weights. If infeasible, lambda
>OPT. If feasible, verify potential and test zero-slack SCC for
a directed cycle. Because every cycle has positive transit,
zero-slack cycle exists iff lambda=OPT. If no such cycle,
lambda<OPT. If G0 contains no cyclic SCCs, min mu_J=+infinity.
Otherwise test min mu_J first, returning immediately if equal.
For subsequent parametric simulation, lambda*=OPT is known
strictly below this upper bound; if comparing at a value above it,
the answer is known without running Dijkstra on a negative graph.

For each removed-tail vertex p and formal parameter lambda,
seed each head v of removed arc e=(p,v) with value c_e-lambda*t_e
(min over same p,v). Compute distances through G0 from these
seeds to every removed-tail q. Call result M_pq(lambda).
As earlier FVS reduction, any negative cycle using S splits
at S arcs into this macro graph of k vertices. Conversely any
negative macro cycle expands into a negative closed walk in G.
For lambda below all local mu_J, no cycle avoiding S is negative.
Thus macro graph negative cycle decision exactly equals original
decision over this parameter interval. At lambda*, if k=0
an optimum lies in G0 and has already been found; likewise test
min mu_J separately to cover optimum not using S.

The following parallel comparison algorithm computes all M_pq at
lambda. Take a topological order of SCC condensation. Each
nontrivial/cyclic SCC is a dedicated block. Between them, maximal
runs of ordinary singleton vertices are partitioned into blocks
of at most B vertices. All cross-block arcs go forward. There
are O(N/B+h) singleton blocks including short remainders, and
O(h) special blocks. Precompute internal distances of all
ordinary singleton blocks by DAG DP for each starting vertex:
work O(BN), depth O(B) up to logs, all blocks in parallel.

For each k source label p, propagate entry labels in topological
block order. For a singleton block, use
D_p(v)=min_{u in block}(entry_p(u)+internalDist(u,v)).
This min reduction takes O(B^2) work per source per block and
polylog depth. For a cyclic SCC J, reweight as above; compute
distances with initial labels entry_p(v)-pi_J(v) using Dijkstra
with a virtual super source. Subtract their finite minimum so
artificial initial arc costs are nonnegative; all internal
reweighted costs nonnegative at lambda*. Add the minimum back
and restore pi_J(v). If all entries infinite, all labels
remain infinite. (Sign convention: reweighted distance
seed'=entry-pi; restored D=seed'+pi.) Every source p runs in
parallel. Dijkstra's sequential work AND span O(m_J log|J|)
plus initialization, so across all SCC blocks total
O(H0 polylog N) span, O(k H0 polylog N) work. This uses no
parallel negative SSSP. The minimum across finite entry labels
is itself a parallel affine comparison.

Relax cross-block arcs for every p from finished labels, with
parallel grouped minima into future entry labels; total
O(kN polylog N) work, polylog depth per block. Finish all
M_pq. Macro negative cycle detection by min-plus repeated
squaring with padded zero self loops takes O(k^3 polylog N)
work, polylog depth. Zero diagonal deficit means negative
closed walk of at most k edges, equivalent to a negative cycle.

All comparisons in these computations are signs of affine
functions of lambda on their branch: only sums of weights,
potential constants, minima, reachability/infinity and
Dijkstra key comparisons. The local optima/potentials are
computed numerically before symbolic simulation and held
constant. Batched parametric search resolves all comparisons
per parallel layer by median of comparison roots, O(log N)
original HLLZ oracle calls per layer, with O(polylog N)
overhead per comparison. Detect equality immediately by the
zero-slack test. If no equality root is encountered, a complete
fixed branch defines an open lambda interval with the same
decision; it cannot straddle the optimum (the true decision
changes there). Since lambda* lies strictly below the tested
local upper bound, standard exact parametric search concludes
the optimum. Recover an original optimal cycle using final
attested potential and a zero-slack directed cycle, projecting
through port trees.

Ignoring polylogs, work and depth are
W = O((k+1)N B + k H0 + k^3),
D = O(B + N/B + H0).
Use B=ceil(sqrt(N/max(1,k))). Work + N^(1+o(1)) D plus
local computations gives hybrid time
   O~(N^(3/2) sqrt(max(1,k)) + N H0 + H0^2 + k H0 + k^3),
where the tilde also permits N^{o(1)} from the HLLZ tester.

## 7. Balancing

a=1/2, b=3/4, k<=N^(1/2) polylog N, H0=N^(3/4).

- Weak ED + compressed full witness setup: N^(3/2+o(1)).
- Sampled birthday generation: N^(3/2+o(1)).
- Exact matching/negative-test batches: N^(7/4+eta'+o(1)).
- Hybrid final path DP and tester:
  N^(3/2)*sqrt(k)=N^(7/4+o(1)),
  NH0=N^(7/4),
  H0^2=N^(3/2),
  kH0=N^(5/4+o(1)),
  k^3=N^(3/2+o(1)).

Pick eta'<eta and absorb polylogs/subpower factors in the final
positive eta reserve, giving the stated fixed-eta
O_eta(N^(7/4+eta)) time conditional on the cited black boxes.
This result is not a claim about arbitrary unbounded transit
times: the assignment-gap factor and local Karp reduction rely
on time in {0,1} and no zero-time cycle (or appropriately bounded
integer transit after adjustment).

## 8. Verification boundaries

Matoya real weighted perfect matching, source
https://hexagonmath.org/pdf/2612.06996v1, states fixed-epsilon
O_epsilon(m^(1+epsilon)); author's accompanying Lean development
has not been independently replayed here. HLLZ real negative
SSSP https://arxiv.org/abs/2607.19346v1 used only numerically,
never its conjectural parallelization. FLL weak partition
probability and full-matching mixing are used only in expected
work/retry analysis: actual cut counts, walk endpoints, edge
loads, gap oracle certificates and final feasibility/witness can
be verified. Do not claim independently established unconditional
record until these current black-box sources are vetted.


