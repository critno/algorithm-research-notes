# Elementary ordered-head-width algorithm, alternate rank recovery

Addendum to OPTIMAL-RANK-JUMP-RP.md and
NESTED-BOUNDARY-SLAB-OPTIMIZATION.md.

## 1. End-to-end width bound without nearlinear flow black boxes

In split detour graph H, define
    b* = max_q min_{S containing all copies i<=q,
                     excluding copies i>q} |head-boundary^+(S)|.
This is an intrinsic ordered head-boundary width, and by the
submodular uncrossing proof in NESTED-BOUNDARY-SLAB-OPTIMIZATION.md
one optimal nested family realizes all individual minima.
The following simpler algorithm gives deterministic exact weighted
RP in O~(N(b*+1)) using only Dijkstra, ordinary integral augmenting
paths, and linear graph traversals. It does not need the one-shot
MCF rank construction, and is adaptive even if b* unknown.

Recursively split current index interval at midpoint q. In current
piece K, find an ordinary minimum directed VERTEX separator Z
between all present low source copies (i<=q) and high sink copies
(j>q), with ALL vertices including terminal copies deletable.
Use usual vertex splitting: capacity1 arc v_in->v_out for each
K vertex; other original arc connections capacity N+1; super
source connects low source incoming ports, high sink outgoing
ports connect super sink, capacity N+1.
Min cut finite (all vertices cut). Unit-vertex capacity ensures
integral flow. Compute maxflow by repeated ordinary augmenting
paths (BFS/DFS residual traversal), each augmentation at least1,
until no augmenting path. If separator size z, at most z
augmentations + final search, O((z+1)N_K) work. No unknown
bound needed to stop. Max cut may include source/sink terminal
copies; they can be pivots (the corresponding detour endpoint
fixed). Chosen vertex cut by residual reachability verifiable.

For current K and q, restrict any globally minimum head-boundary
cut's boundary at q to vertices present in K. It separates low
sources from high sinks: any path crossing its underlying
S_q->complement must first enter a boundary head. Thus local
optimum z<=b(q)<=b*, even though K may be a smaller artificial
piece and the min separator does NOT force low sink/high source
memberships. This comparison holds without computing global cut.

Process all detours through Z locally via two Dijkstras/pivot and
sparse prefix/suffix minima; exact candidates for all failure
indices in I. Delete Z. In K-Z let R reachable from surviving
low sources. All high sinks outside R and no outgoing arc from
R to complement. Any remaining forward detour connecting low
to high would be impossible (captured via Z). Every surviving
low-low detour stays R (starts low), every high-high stays
outside (if entered R could not exit to high sink).
Recurse on R with low interval, complement with high interval;
discard irrelevant terminal copies (they are sources/sinks only,
never interior). No additional cross-half distances needed.
Every optimal detour captured at one separator or descendant,
and eventually same-index endpoints cannot be valid forward
detour, so base stops.

Depth O(log(l+1)); graph pieces disjoint at each depth, all
boundary terminal records inherited locally. Per-node cut+RP
work O~((1+z)N_K), so adaptive total
    O~(sum_nodes (1+z_nu)N_nu) <= O~(N(b*+1)).
Graph weights remain original real nonnegative (or feasible
potential + reduced nonnegative); only maxflow capacities
integers. This is a useful self-contained headline for
small ordered head width; b* can be Theta(n) in general.

If desired, choose min with the ordinary per-failure baseline
or attachment area by running both with time budgets, no
assumption on b*. If cut augmentation too expensive, stop
and use an independent exact algorithm; no correctness loss.

## 2. One-shot rank MCF and alternative nested-cut contraction

The stronger ranking-based volume/slab bounds still use one
nearlinear integer mincost transshipment from the earlier
appendix. Weighted variant: replace each unit jump weight by
nonnegative integer pivot-work estimate w_v bounded polynomial
in N. Minimize sum_v w_v(x_v-y_v); dual balance supplies w_v
at X_v and demands w_v at Y_v, cap total+1, same proof.
Weighted head-boundary coverage submodular, so optimal weighted
rank simultaneously optimizes every weighted boundary cut.
If w_v dominates actual local pivot work, weighted hub burden
of uniform block size B is <=sum_v w_v J_v/B in expectation,
deterministically choose shift of no greater weighted burden
by weighted circular sweep. Local block work O~(NB), balance
sqrt(N sum w_v J_v). In adaptive nonuniform Monge DP replace
N*b(q) by weighted boundary burden at q, block term unchanged.
If w_v all N, recover global pivot estimate. Be explicit about
what valid pivot-work upper bound is supplied, do not assume
cheap pivots without localization.

Classic source/sink-monotone parametric minimum cut has nested
solutions (Gallo-Grigoriadis-Tarjan and related work; modern
review/implementation ALENEX 2025,
https://arxiv.org/abs/2410.15920). Thus don't claim a new
unqualified "all nested cuts" theorem. The single integer MCF
rank reduction is a convenient proof/algorithm, with RP-specific
width/volume coupling.

Alternative rank computation via balanced nested-cut contraction:
construct cap w_v arc Y_v->X_v and huge-cap X_u->Y_v,X_v->Y_v
constraint arcs on auxiliary cut graph, pin X terminal copies
by scheduled index. Compute inclusion-minimal mincut at median
q (reachable source residual set). By monotone nesting, for
lower indices contract outside S_q to sink; for upper indices
contract S_q to source. Unknown vertices split disjointly; each
original arc can appear in at most two subproblems per level
(once its endpoints are separated, each surviving endpoint copy
follows its corresponding descendant; fixed-fixed arcs can be
ignored for cut selection). Compactly recover first inclusion
rank of each X; O(log l) levels, O(N log l) total input size
up to parallel arc aggregations. Nearlinear maxflow per
subproblem gives nearlinear optimal ranks, even without MCF.
For polynomial integer weights use known exact integer
maxflows; arbitrary real weights require appropriate current
real maxflow theorem. This contraction approach is also why
the basic nested terminal mincut result should not be sold as
new by itself.

## 3. Stable bad-region epochs

Independent small improvement to area sweep (§4 of integrated
note). Across consecutive failure indices, if active bad vertex
set, active internal edge set, and actual min entry/exit labels
of active vertices are identical, the unfiltered Bad(q) value
is identical. Maintain event lists as before, but compare exact
minima before/after all same-index candidate insertions/expiries;
a candidate change need not change the minimum. If vertex or
edge activation changes, mark epoch change. If label changes
only for inactive vertex, no active-graph change. Thus compute
one Dijkstra per maximal stable epoch, interval offer its
Bad value while direct U_q may vary independently. Bound
    O~(N + sum_epoch [#active vertices + #active internal arcs]).
Events still O(N), heap expiries once. This can beat raw
area for persistent large bad regions. For filtered area
threshold U_q varying across cuts, either use per-cut filtered
method or unfiltered epoch method, choosing lower estimated
work; do not assume threshold-filtered active sets constant
when only unfiltered graph stable.

