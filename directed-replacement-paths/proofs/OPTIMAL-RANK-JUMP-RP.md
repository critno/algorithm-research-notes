# Optimal rank-jump slab covering for adaptive directed RP

Further independent supplement to ADAPTIVE-RP-INTEGRATED.md §11.
Removes any numerical weight-spread assumption from the slab method
by parameterizing a computable path-compatible forward-jump volume.
Does not give a uniform subquadratic bound in worst case.

## 1. Rank slabs with per-vertex jump bands

Use the split detour graph H of integrated note: remove P records,
source S_i and sink T_i copies of each p_i, core off-P vertices.
Direct source-to-sink records can be processed by plain interval
minimum first and removed. Let N=size, l=number of P edges.

Assign ANY integer rank x(v) in [0,l] to each H vertex, with
x(S_i)=x(T_i)=i. No relationship to original edge weights needed.
For each vertex v define
    J_v = max(0, max_{(u,v) in H} [x(v)-x(u)]).
Let Jsum = sum_v J_v.

Choose positive integer block size B and shift sigma mod B.
Boundaries are integers T=sigma+jB; slabs [T,T+B). Declare v a
hub iff there is a boundary T with
    x(v)-J_v < T <= x(v).
For J_v=0 no hub. For J_v>=B, always hub. A uniform shift among
B integers gives hub probability min(1,J_v/B). Deterministically
select a shift with at most
    sum_v min(1,J_v/B) <= Jsum/B
hubs: for each vertex with J_v<B, the shift residues satisfying
condition are one cyclic integer interval; add interval endpoint
events, sort O(N) events and choose min-coverage shift. Vertices
with J_v>=B contribute all shifts. Handle integer half-open
conventions exactly; all ranks in [0,l].

If directed edge u->v crosses a boundary upward, x(u)<T<=x(v).
By definition J_v>=x(v)-x(u), hence x(v)-J_v<=x(u)<T<=x(v),
so v is a hub. Therefore a hub-avoiding path cannot cross ANY
boundary upward. An admissible forward detour S_i->T_j, i<j,
has increasing endpoint ranks; if it avoids hubs, they must
lie in the same slab, and the entire detour stays in that slab
(exiting upward impossible, exiting downward could not return).
Any failure q covered by such detour has p_q,p_{q+1} in same
slab. There are at most B-1 such failures in each slab.

Process all hub-through detours via 2 SSSPs/hub on original H
and prefix/suffix interval minima. If hub is source/sink copy,
one endpoint is fixed but the pivot formula remains valid.
For remaining hub-free detours, process each slab's subgraph
and each failure with both endpoints in it by one local
multi-source Dijkstra (allowed sources i<=q, targets j>q).
All candidates valid. Every optimal detour is either hub-covered
or found by its slab. Graph sizes across slabs disjoint.

Total O~(N(1+B+#hubs)) time, at most
    O~(N(1+B+Jsum/B)).
Take B=max(1,ceil(sqrt(Jsum))) (if exceeds l use baseline),
so O~(N(1+sqrt(Jsum))). Note if Jsum=0 then no forward
detour can move to larger index; direct arcs already handled.
This bound is for arbitrary real weights, no spread restriction.
Worst case Jsum=O(Nl) and no generic improvement. Can get
actual deterministic hub count by choosing shift optimizing
it rather than using sum upper bound. Also substitute local
attachment-inversion/filter algorithm within slabs, if cheaper.

## 2. Nearlinear optimal linear jump-volume ranking

Minimize Jsum over all path-compatible integer rankings. Introduce
variables x_v (ranks) and y_v representing minimum of x_v and
incoming predecessor ranks. Linear program:

    minimize  sum_v (x_v - y_v)
    subject to 0<=x_v,y_v<=l;
               x(S_i)=x(T_i)=i;
               y_v<=x_v;
               y_v<=x_u for every directed arc u->v.

For fixed x, objective minimized at
y_v=min(x_v,min predecessor x_u), hence objective precisely
sum J_v. No incoming predecessors means y_v=x_v.
Feasible solution exists (arbitrary permitted x, y=0).
All inequalities are difference constraints after adding
reference root potential p_R=0, so their matrix is the transpose
of a directed node-arc incidence matrix; fixing one variable
and coordinate integrality imply integral optimal vertices.
We can obtain integral optimum directly via min-cost flow dual,
as follows.

Construct constraint graph K with nodes R, X_v, Y_v and arcs
expressing p(head)-p(tail)<=cost:
- X_v->Y_v cost 0, and X_u->Y_v cost 0 for all original u->v;
- R->X_v,R->Y_v cost l; X_v->R,Y_v->R cost 0;
- for fixed terminal X_v=i, add R->X_v cost i, X_v->R cost -i.
Duplicate constraints harmless. Costs all integers in [-l,l].
The graph is feasible in potential sense by the LP feasibility,
so it contains no negative-cost cycle.

Give every X_v one unit supply, every Y_v one unit demand,
R balance0 (supply = outflow-inflow). Feasible transshipment
routes X_v->Y_v directly. The LP dual is min-cost transshipment
on these constraint arcs, with objective value F<=0 and primal
optimum -F. Derivation: for nonnegative flow f with out-in=b,
and any feasible p, sum b_v p_v =
sum_arc f_arc(p_tail-p_head)>= -sum_arc f_arc cost_arc.
Equality holds when all positive-flow arcs tight.
Use finite arc capacities M=2|V(H)|+1: since no negative
constraint cycles, a mincost uncapacitated feasible flow can
be decomposed into supply-demand paths and cycles, discard
cycles without worsening objective. Total supply |V(H)|,
so an optimal cycle-free flow fits capacities M. Thus capped
and uncapped optimum values coincide. All integer capacities,
costs and demands polynomial in N. Use nearlinear exact
integer minimum-cost flow (Chen et al. arXiv:2203.00671,
or deterministic arXiv:2309.16629). This is not real-weight
MCF (original weights never enter).

For rank recovery, take optimal flow f. Form residual constraint
graph with every original forward arc (including capped
saturated ones) and reverse arc of cost minus original cost
for every f_arc>0. It has no negative cycle: f is also optimal
for uncapped transshipment, and any such cycle could augment
some positive amount without violating nonnegativity, strictly
decreasing cost. Compute integer shortest-path potentials p
from virtual all-zero super-source (using nearlinear integer
negative SSP). Then all forward arcs meet constraints; every
positive-flow arc also has reverse constraint, hence tight.
Subtract p_R and read integer x_v=p(X_v)-p_R, y_v similarly.
Fixed ranks and box bounds follow. Complementary slackness
sum b p=-F proves exact optimum. This also supplies a certificate
of optimum rank-jump parameter if desired.

Thus Jsum* (minimum feasible rank-jump volume) is computable
in N^(1+o(1)) time, integers only. Actual weighted RP time
    N^(1+o(1)) + O~(N(1+sqrt(Jsum*))).
This is a structural input-adaptive upper bound independent
of real weight magnitudes. In particular Jsum*=O(N) gives
O~(N sqrt N). Note optimize linear Jsum, not nonlinear
min/shift hub count; actual selected hubs may be much smaller,
especially if few vertices have huge jumps. Can evaluate
multiple block sizes by counting actual hub coverage and slab
sizes, then choose smallest estimated work. No claim that
linear-jump optimized ranking minimizes that nonlinear cost.

## 3. Relationship and limitations

This is a purely combinatorial label-coordinate generalization
of modulo-layer hitting sets (Harada–Terao 2026 for unweighted
RP) and of real-distance slabs in integrated note. Input ranks
need only respect order of terminal copies; there is no metric
geometry assumption. The min-cost flow optimization is a
new structural parameter computation in this research run;
prior art for optimum "rank jump" parameter still needs screen.
Related ordered multicut and directed layout measures exist.

The value Jsum* can be Theta(Nl). Example many independent
core vertices each reachable in one arc from S_0 and with
one outgoing arc to T_l: on each two-edge path x(S_0)=0,
x(T_l)=l, its positive rises total l, but the common sink
lets many final jumps share a single head. To force many
distinct expensive heads, use disjoint sources/sinks spread
far apart, e.g. for i=0,...,l/3 each disjoint core path from
S_i to T_{i+2l/3}; each path's distinct internal/sink heads
contribute at least its span, total Theta(l^2) with N=Theta(l).
Conversely such instances have very cheap direct/pivot methods;
Jsum* is only one adaptive parameter, not a universal hardness
measure. Use minimum of available adaptive bounds.

One may also fix block labels and seek a small head set hitting
all paths that cross forward between distinct blocks via ordered
minimum cuts, using the symmetric orientation analogue of §10
in integrated note. Min truncated objective sum min(1,J_v/B)
with free ranks is nonlinear and not claimed solved by the
above LP. The stated linear optimization is exact.

