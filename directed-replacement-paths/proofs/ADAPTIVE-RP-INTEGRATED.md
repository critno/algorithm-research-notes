**Literature-status update (Dec 26, 2026):** Alman–Vassilevska Williams, arXiv:2610.06783v1, Corollary 39 and Section 5.3, refutes the polynomially bounded integer minimum-weight clique hypotheses invoked in the historical reductions below. The reductions remain valid implications, not live hardness barriers. The algorithms and proofs below are unchanged.

# Adaptive exact directed weighted replacement paths by attachment inversions

Private research checkpoint, December 26, 2026. This note gives structural/output-sensitive exact algorithms. No claim that the unrestricted arbitrary-real weighted directed replacement-path problem has been solved, and no priority/novelty claim until more literature checking. Primary context: Chechik and Nechushtan, Simplifying and Unifying Replacement Paths Algorithms in Weighted Directed Graphs, ICALP 2020, DOI https://doi.org/10.4230/LIPIcs.ICALP.2020.29, describes directed weighted RP, known DAG/planar/replacement variants and reductions to shortest cycles. The directed path-comparison lower bound cited there does not rule out the restricted/adaptive bounds below.

## 1. Problem, potential, and path detours

Let G be a directed graph with arbitrary real edge weights, no negative cycle, and a supplied simple shortest path P=(p_0=s,p_1,...,p_k=t), edges e_q=(p_q,p_{q+1}) indexed by q=0,...,k-1 (edge records, so other parallel edges are distinct). Compute every d_q=dist_{G-e_q}(s,t), including infinity. We report distances, not an explicit length-O(n^2) collection of output paths. For nonnegative weights, all required shortest-path routines are ordinary deterministic Dijkstra. For signed weights, require a supplied feasible potential, or use an exact negative-real SSSP result to obtain one; do not silently assume deterministic nearlinear signed SSSP. Vertices not reachable from s or not reaching t may be discarded initially because they cannot occur in any replacement path.

Compute d_s(v), d_t(v) (directed distances from s and to t), and D=d_s(t). Reweight w'(u,v)=w(u,v)+d_s(u)-d_s(v)>=0. All P edges have reduced weight zero. In this normalization the shortest s-v distance is 0, and shortest v-t reduced distance g(v)=d_s(v)+d_t(v)-D>=0. Entire original s-t path length equals D plus its reduced length. All later algorithms work on these nonnegative reduced weights, with d_q=D+minimum reduced candidate.

A standard detour fact: any finite replacement distance has a witness consisting of P prefix p_0..p_i, an internally off-P detour p_i→p_j with i<=q<j, and P suffix p_j..p_k. Given any path avoiding e_q, choose the first visit to a P vertex to the right of q, and the last prior P visit to its left. Interior of that segment avoids P. Replace prefix and suffix by their shortest P subpaths without increasing length; these avoid the failed e_q. Any constructed walk avoiding e_q and possibly repeating vertices may be simplified by deleting nonnegative reduced cycles, preserving avoidance. Direct detour arcs between P vertices are allowed if they are not a P edge. Skip exact P edge records when offering crossing-edge candidates.

## 2. Tight attachment indices

For each off-P vertex v define:

- a(v): the smallest index i for which some shortest s→v path follows P up to p_i and then a path with all further vertices off P.
- b(v): the largest index j for which some shortest v→t path consists first of an off-P path to p_j and then P suffix.

Such indices exist for every relevant off-P vertex: use a shortest path and its last/first P vertex, and normalize its P portion. For P vertices set a(p_i)=b(p_i)=i. These chosen extremal paths are shortest and avoid e_q whenever a(v)<=q for the forward path, or b(v)>q for the backward path. They need not form a common globally unique shortest path tree; only a per-vertex safe shortest witness is needed. If ties matter, extremal choices simultaneously minimize all bad intervals among admissible shortest witnesses.

Compute a by taking the off-P directed tight-edge graph w'=0, giving a boundary seed i at v for every tight arc p_i→v, and SCC-condensing this graph; propagate minimum seed index in topological order. These are precisely all last-P attachment choices along shortest paths. Compute b in reverse on the graph of arcs tight for suffix distance, w'(u,v)+g(v)=g(u); seed j at v for every such arc v→p_j; propagate maximum index in reverse topological order. Each operation is linear after exact distances and arc tightness tests. Zero cycles cause no issue because SCC condensation handles them, and a simple tight reach path supplies each witness. On acyclic G, a(v)<=b(v): otherwise the two attachment paths p_a→v→p_b and P subpath p_b→p_a give a directed closed walk, impossible in a DAG.

For a cut q define
    L_q={v:a(v)<=q},
    R_q={v:b(v)>q},
    B_q=V\(L_q∪R_q)={v:b(v)<=q<a(v)}.
Only off-P vertices can be in B_q. Each vertex is bad for exactly the half-open integer interval I_v=[b(v),a(v)) if a>b; otherwise I_v empty. For every non-P arc (u,v), a safe cross-edge candidate of reduced cost
    w'(u,v)+g(v)
is valid for all cuts in [a(u),b(v)) when the interval is nonempty, by concatenating safe shortest prefix to u, the given arc, and safe shortest suffix from v. Vertex overlap candidate g(v) is also valid for q in [a(v),b(v)); include it explicitly. Compute all such range-chmin offers by an ordinary segment tree or interval sweep, O~(m+n). Call result Cross(q), possibly infinity. This gives optimal replacements whenever B_q empty, and may already give optimal values on cuts with bad vertices.

## 3. Exact bad-region formula

For v∈B_q define the best entry and exit label
    A_q(v)=min_{(u,v)∈E, a(u)<=q} w'(u,v),
    Z_q(v)=min_{(v,u)∈E, b(u)>q} [w'(v,u)+g(u)].
Minimum of an empty set is infinity. The shortest s-to-u prefix reduced cost is 0, which explains the first formula. Entries and exits are safe by the attachment-index inequalities. Let internal shortest path distance D_{B_q}(x,y) be in the induced graph G[B_q] with reduced weights. Set
    Bad(q)=min_{x,y∈B_q} A_q(x)+D_{B_q}(x,y)+Z_q(y).
This is computed by a nonnegative shortest-path run with super-source entry edges and super-sink exit edges; allow x=y, use distance0.

Claim: exact replacement distance is
    d_q = D + min(Cross(q), Bad(q)).

Proof: all Cross candidates are valid replacement walks. Every finite Bad candidate likewise concatenates a safe shortest prefix, entry arc, path through bad region, exit arc, and safe shortest suffix. Since B_q is off-P, these middle arcs cannot contain e_q. Thus no candidate falls below true minimum. Conversely, take an optimal replacement path. Along it choose the first vertex y∈R_q, then its last strictly preceding vertex x∈L_q (exists because s∈L_q, t∈R_q and s∉R_q). All vertices strictly between x and y lie outside both L_q and R_q: first-R and last-L conditions. Thus if x,y adjacent, Cross gives a path of no greater cost; their actual arc is not e_q because the witness avoids it. Otherwise the middle segment is in B_q with one entry and exit edge, and Bad has cost at most that of the same middle segment plus the safe shortest prefix/suffix, which cannot exceed the witness. This proof also handles repeated zero cycles by simplification. In particular, if Cross is not optimal, some bad vertex in the cut's interval is on an optimal detour; this is the weaker witness fact used for pivot-based alternatives below.

## 4. Sweep implementation and adaptive area bound

Sweep q increasing from 0 through k-1. Vertex v is active exactly on I_v. An original arc (u,v) is internal to B_q exactly on I_u∩I_v; a half-open interval or empty. Construct two start/end events per nonempty vertex/edge interval; maintain active vertex and active arc adjacency lists with doubly linked lists/indices or equivalent constant-time insertion/removal. Process all events at a cut in O(number events). If same-time start/end, use endpoint convention [left,right). The total number events O(m+n). In active adjacency, enumerate only active arcs; do not scan all original arcs from each active vertex repeatedly.

Entry labels only receive new candidate w'(u,v) when q reaches a(u); thereafter valid forever, so maintain the minimum online with one event per arc. Exit label candidates are valid until b(u), so precompute for each v the sorted list of thresholds b(u) and suffix minima of w'(v,u)+g(u), maintaining a pointer as q advances; alternatively use a heap with one expiry per arc. O~(m+n) preprocessing and total updates. For active vertices only, use current finite entry labels as init distances, and min of resulting dist(v)+exit label as answer. Dijkstra uses an implicit super-source/sink or explicit O(|B_q|) star edges. Initialize only active vertices or touched timestamps, not the full n-sized graph each cut. If no active vertex, skip.

Thus the deterministic work on nonnegative input is
    O~(m+n + sum_v |I_v| + sum_(u,v) |I_u ∩ I_v|).
In bounded-degree sparse graphs, the last term is O(sum_v |I_v|). More generally <= sum_v deg(v)|I_v|. Each bad interval length is computable in a preprocessing pass, so this is an adaptive actual-instance guarantee, not a promise requiring recognition. It may be quadratic in worst case; it is nearlinear if the total weighted attachment inversion area is O~(m+n), even if Theta(n) vertices are bad. It gives nearlinear for DAGs, an already known case, and also graphs with arbitrary many cycles but aligned shortest attachments or only short inversions. If P path length is k, output O(k) already subsumed. For signed weights with provided potential the same deterministic bound; without it add the cost of obtaining exact distances and verifying no negative cycle (e.g. the July 2026 nearlinear Las Vegas real SSSP source theorem if used).

## 5. Bad pivot and SCC localization (alternative adaptive bound)

Let B be all vertices with a(v)>b(v), b=|B|, and let Q be union of their cut intervals (q_bad=|Q|). For any cut where Cross is strictly suboptimal, Section3 shows an optimal detour through a pivot v∈B with q∈I_v. For each pivot v, run forward/reverse Dijkstra on the off-P graph, and form sparse lists A_i(v)=minimum reduced cost p_i→v detour prefix from internal off-P graph, B_j(v)=minimum reduced cost v→p_j detour suffix. Each boundary arc p_i→x or y→p_j is processed once per run, grouping by attachment index; absent indices default infinity. For fixed v, min_{i<=q} A_i(v)+min_{j>q} B_j(v) is piecewise constant with O(#boundary records) change points. Merge sorted lists/prefix/suffix minima and range-chmin over their constant intervals, restricted to I_v if desired. Every candidate is valid. This yields O~((b+1)(m+n)). Alternatively run numeric replacement queries only for q∈Q, O~((q_bad+1)(m+n)), or use area sweep. Choose minimum bound.

Localization by original SCC: for bad v, the paths p_a→v→p_b with a>b and the P segment p_b→p_a show that v and all P vertices p_b..p_a belong to one original SCC C. The P vertices of an SCC are contiguous in P (otherwise P would leave and reenter a condensation component). Thus every bad interval is internal to one SCC, and each cut's nonempty B_q is confined to its own original SCC. This already localizes the area sweep automatically.

For pivot runs, localize all shortest detours through bad v∈C to C−V(P) plus external arrival/exit labels. A detour can visit C only once as a contiguous segment. Compute globally, once, forward distances from all P boundary arcs to off-P vertices while disallowing P as internal vertices, and reverse distances to any P vertex. For a local off-P x∈C, external arrival is the min reduced distance over any cross-SCC entry (u,x), u off-P outside C, of global sourceDist(u)+w'(u,x), plus any direct arc p_i→x with p_i outside C and reachable from P. Such a path prior to crossing cannot visit C (condensation no return) and cannot start at a P vertex at or after C: otherwise P's forward route plus this return would put the source in C. So every external-arrival source has index earlier than the first P index of C. External exit label is symmetric: global reverse sink distance via an outgoing cross-SCC edge, or direct arc to P outside C; any reached P index must be later than C. No witness through C leaves and reenters, so these external label summaries are exact for all cuts internal C. Ignore nonexistent arrivals/exits. Treat external arrival as a sentinel P index immediately BEFORE C's P segment, and exit immediately AFTER, thus always allowed at internal cuts. A shortest detour through bad v factors into arbitrary external arrival or internal P entry, internal off-P walks within C, and internal P exit or external exit. Forward/reverse Dijkstra for each pivot use only C−P, with local real and sentinel boundary labels.

Similarly, for a cut q in the union of bad intervals in C, run a local detour Dijkstra with all allowed internal/sentinel entries and exits; it captures every detour through bad vertices in C, while Cross handles any optimal detour with no bad witness. Thus choose per SCC C the minimum of #bad vertices b_C and #bad cuts q_C, each local run proportional to its internal vertices/arcs plus cross incidence and P boundary records. Off-P weak connected components within C can further localize independent detours. The area sweep may be cheaper than this; its exact bound is known ahead. The weighted total bound is
    O~(m+n + sum_C min(b_C,q_C)·(n_C+m_C+boundary_incidence_C)).
This is in addition to independent smaller-area and separator-profile possibilities; choose the best proven cost estimate.

## 6. Supplied off-path separator profile

Independently of attachment badness, all directed detours can be accounted for through recursive undirected separators of the off-P graph. In a component H, choose separator X so H-X splits into smaller weak components. Every detour p_i→p_j whose interior visits H either visits some x∈X, whose exact best detour-through-x candidates are computed by the pivot procedure restricted to H; or all its off-P vertices lie wholly in a child. Recurse. Direct arcs between P vertices already handled. No P query index pre-splitting per component: sparse entry and exit lists avoid O(k) cost for each pivot. At any recursive level, internal edges and P boundary records of distinct pieces are disjoint, and all levels have O(log n) if balanced. A supplied tree decomposition of off-P undirected underlying graph with bag width t yields balanced separators of at most t+1 vertices using weighted bag-tree centroids. Assign each retained graph vertex to one bag containing it; take bag-tree centroid by assigned vertex counts; remove its extant graph vertices. Every remaining vertex occurrence subtree lies in one bag-tree component, so recursive graph pieces can be assigned without copying vertices/edges. Scan all remaining bags at each depth; if given O(n) bags, O((t+1)n log n) overhead, more generally add decomposition representation size times log n. Total deterministic O~((t+1)(m+n)) for nonnegative reduced weights and supplied O(n)-bag decomposition. Handles high-treewidth HOST graphs with arbitrary P attachments: only the graph after removing P needs bounded treewidth. More generally exact adaptive separator-profile sum over components H of |X_H|·(vertices+edges+boundary incidence), plus ordinary recursion/decomposition overhead.

The same separator procedure can be applied ONLY to SCC-local off-P graphs containing bad vertices, using exact external sentinel labels and restricting final detours to internal SCC cuts. It is valid to compute all local detours (even through good vertices) because they produce safe candidates; Cross handles detours never needing a bad pivot. Choose cheapest method per local component when practical.

## 7. Optional offline batching of bad-region sweep

The dynamic bad formula also permits a simple fixed-block compression. For any block J of consecutive cuts, let U_J be vertices active at least once. Let Z_J be those with nonconstant activation or entry/exit labels within the block, and S_J the remaining constant active vertices. (Vertices never active omitted.) All S_J-internal arcs fixed. Include source/sink portals with their constant incident S_J arcs. For each portal in Z_J plus source/sink, compute shortest paths through S_J-only interior to all portals by one Dijkstra in stable core with boundary records. Portal-portals direct arcs retained; dynamic entry/exit arcs involving Z_J kept separate. For each q∈J, retain active unstable portals and their incident compressed arcs; shortest source-sink distance equals exact bad-region answer since every path decomposes through stable interior between portals. The setup costs O~((|Z_J|+1)(m(U_J)+|U_J|+boundary)), and each cut O~((|Z_J|+1)^2) in dense portal graph. If |Z_J|=0 one stable Dijkstra suffices for whole block. This is another useful event-sensitive alternative when large stable regions persist across many cuts; not a general subquadratic bound. Never choose it if its cost exceeds direct area sweep.

## 8. Status

The key structural parameter is the inversion of extremal shortest-path first/last attachment indices, not merely graph density or total number of cycles. The elementary exact bad-region formula and active interval area bound appear useful and can be implemented with ordinary priority queues. Existing DAG replacement methods, shortest path tree crossing observations, replacement-to-shortest-cycle reductions and bounded-width distance methods are acknowledged; independent novelty screening remains incomplete. Do not characterize these adaptive bounds as a new universal RP exponent.



# Additional integrated results and sharpened bounds

The preceding sections include independently derived attachment-inversion
area, SCC localization, separator recursion, and stable-block variants.
This merged supplement adds lower-bound filtered edge area, ordered-cut
parameters, and real-distance slab covering. It also records literature
and conditional barriers. No unrestricted subquadratic claim.

## 9. Strongest output-sensitive attachment area

Recall the normalized reduced weights w'(u,v)>=0, original shortest
length D, g(v)=d_s(v)+d_t(v)-D, extremal shortest attachments a,b, and
bad intervals I_v=[b(v),a(v)). Direct vertex/cross-edge offers from
Section 2 give certified upper bound U_q=Cross(q) on reduced RP.
They are valid replacement walks, not approximations with uncertain
feasibility. The area formula sees all active bad vertices and all
internal edges, but many can be discarded based on lower bounds.

Any complete s-t walk through v has reduced length >=g(v). Any walk
through arc e=(u,v) has reduced length at least
    LB_e=w'(u,v)+g(v) >= max(g(u),g(v)).
The first endpoint inequality is the suffix-distance triangle inequality;
the second uses w'>=0. If g(v)>=U_q, no detour through v can strictly
improve the already VALID upper candidate. Likewise if LB_e>=U_q for
an internal arc. Ignore such vertices/arcs when computing Bad(q), take
min with U_q. Equality may safely be ignored. If U_q already exact no
improvement needed. Otherwise every vertex/edge on an actual optimum
replacement path has lower bound <=opt<U_q, so its original bad middle
segment from the splicing proof survives all filtering. Replacing its
prefix/suffix by valid globally shortest attachments still supplies an
optimal candidate. No filtered result can underestimate, since every
candidate has an actual avoiding walk. Infinity is handled naturally.

To realize a genuinely output-sensitive bound rather than scanning all
the discarded intervals:
- Each nonempty I_v is represented by O(log l) canonical nodes in a
  segment tree over failed index q. Sort each node's records by g(v).
  A query (q,U_q) visits O(log l) ancestor-node lists and reports precisely
  their prefixes with g(v)<U_q. Each qualifying vertex appears exactly
  once for that point despite canonical interval decomposition.
- For each tail u, put internal intervals J_e=I_u intersect I_v of its
  outgoing arcs into analogous sparse segment-tree lists keyed by
  (u,canonical-node). Sort each list by LB_e. An adjacency query from
  settled u with q,U_q reports precisely active arcs satisfying LB_e<U_q,
  with polylog overhead plus output size. Both endpoints automatically
  qualify by lower-bound dominance. Sparse dictionary or sorted keys
  avoid an O(n*l) table. Construction O(N log l) records, O~(N) time.
- Maintain entry/exit minima by ordinary one-event-per-arc start and
  expiry mechanism from §4, regardless of whether vertex reported at a
  particular q. Access only for reported vertices. Initialize local
  Dijkstra only on reported vertices (timestamp arrays); query outgoing
  interval lists only on settling a vertex, optionally stop at U_q.

This gives exact deterministic
    O~(N + sum_q #{v:q in I_v, g(v)<U_q}
          + sum_q #{e:q in I_tail intersect I_head, LB_e<U_q})
time and O~(N) storage. It subsumes the basic area bound, whereas the
simpler unfiltered sweep of §4 has linear working space. Direct U_q may
be strengthened by ANY valid witness (pivot, separator, slab, etc.);
filtering with a smaller certified upper only decreases reported size.
A bad pivot v can also be discarded globally if no q in I_v satisfies
g(v)<U_q (use range max of U over its interval). The SCC localization
and separator choices apply unchanged.

Path reporting: store argmin direct records and tight attachment
witnesses. A selected bad-region path can be reconstructed by rerunning
its local shortest-path computation with predecessors, then attaching
the chosen valid shortest prefix/suffix and deleting cycles. Do not
promise all paths in the distance-only bound: explicit output may
contain Theta(n*l) edges.

## 10. Ordered backward-detour cuts

For this independent parameter, create split detour graph H by removing
P edge records and making source copy S_i (only outgoing incidence)
and sink copy T_i (only incoming incidence) for p_i. Core vertices are
off P. Any S_i-to-T_j path is internally off P; reduced prefix/suffix
are free. Process direct non-P forward arcs by their interval offers;
discard direct backward/equal arcs (never useful), so every remaining
backward detour S_i->T_j with i>j has at least one core vertex.
Let kappa be the minimum number of core vertices hitting every such
backward detour. This is an ordered directed multicut/Linear Cut type
parameter. No claim that the optimization is easy exactly.

### 10.1 Given a transversal (general pivot tradeoff)

Evaluate all detours through z in a chosen core set Z by two SSSPs in
ORIGINAL H:
    min_{i<=q} dist_H(S_i,z) + min_{j>q} dist_H(z,T_j).
This is an exact minimum among all detours through pivot z, after
simplifying if concatenation repeats a vertex. Sparse per-index records
give piecewise-constant prefix/suffix minima and range-chmin updates
as in §5. Cost O~((|Z|+1)N).

If Z hits all backward detours, no backwards path remains in H-Z.
Trim unreachable vertices, and assign rank(v)=maximum index i of an
S_i reaching core v, via SCC condensation. For source S_i rank=i and
sink T_j rank=j. Rank is nondecreasing along every arc: for incoming
sink arcs, max reachable entry <=j precisely because no backward path.
Any source reaching v has index<=rank(v), any sink reachable from v
has index>=rank(v) (otherwise a backward path exists). All admissible
forward detours cross some rank<=q to rank>q edge. The cheapest global
entry distance to its tail is from a safe source, and cheapest exit
distance from head is to a safe sink. Thus two multi-source SSSPs and
per-edge range-chmin on rank interval yield all avoiding-Z detours in
O~(N). Combined algorithm exact in O~((|Z|+1)N).

In fact for ANY core set Z, pivot-through-Z plus attachment-inversion
algorithm on H-Z is exact; one may remove wide intervals, recompute
shortest attachments, choose best estimated |Z|N + residual filtered
area. A transversal is sufficient, not necessary. This is much weaker
than requiring the whole host acyclic: off-P subgraphs may have many
arbitrary SCCs. If off-P set Z makes the original full graph a DAG,
then indeed all backward detours disappear.

### 10.2 Nearlinear logarithmic-approximation to transversal

Recursively handle an interval I of ordered terminal indices. Split
at midpoint q. In current graph K, find a minimum CORE vertex cut
Z_nu from all present high-index source copies (i>q in I) to all
present low-index sink copies (j<=q in I). Use usual split-vertex
unit-capacity core arcs, all other/terminal edges capacity N+1, super
source/sink. Min cut finite, since direct backward terminal arcs
removed. Exact integer maxflow with polynomial capacities (Chen et al.
https://arxiv.org/abs/2203.00671 or deterministic
https://arxiv.org/abs/2309.16629) gives nearlinear N_nu^(1+o(1)) time.
Delete actual chosen core vertices. Compute R as all vertices
reachable from high source set after deletion. No arc R->complement;
all high sources in R; all low sinks outside.

All remaining high-half backward paths stay entirely in R (start
high, cannot leave). A high target not in R is unreachable from those
sources. All remaining low-half backward paths stay in complement
because they end at low sink outside and cannot leave R once entered.
A low source in R cannot reach low sinks. Recurse on high half in R,
low half in complement; ignore irrelevant terminal copies (they
cannot be internal vertices). Induction covers all pairs.
Depth O(log(l+1)); pieces vertex-disjoint at each level. Restriction
of one globally optimal kappa-cutset to any piece suffices for that
piece's demands, so local min cut size <=size of that restriction.
Sum per depth <=kappa, union |Z|<=kappa ceil(log_2(l+1)).
Graph work per depth N^(1+o(1)), hence total nearlinear.
This gives exact RP after pivot processing in
N^(1+o(1))+O~((kappa+1)N), hiding log l. The approximation is to
structural parameter, not to path distances. Cut feasibility verifiable
by reachability. Linear Cut FPT literature is acknowledged in §12.

### 10.3 Stronger local recursion without global pivots

At node K,I, process detours THROUGH Z_nu using local pivot procedure
and inherited sparse boundary records; then delete cut. The only
forward cross-half detours have low source to high sink. Reverse
multi-source shortest paths from all high sinks in K-Z_nu give best
cost for each low source; prefix minima over low indices update cuts
q'<=q. Forward from all low sources gives best cost to each high
sink; suffix minima over high indices update cuts q'>=q. At middle
cut both formulas agree. These are whole cross-half class, independent
of which side a detour traverses. Avoid global l scans by sparse
records/range updates.

Same-half forward detours must stay in the corresponding piece
(R for high starts, complement for low ends) by the same no-outgoing
reachability proof. Recurse on disjoint pieces. Every forward detour
covered (local pivot, cross-half, or child). Exact time
    O~(sum_nu (1+|Z_nu|) N_nu)
plus the nearlinear maxflow preprocessing per level, with N_nu
including local terminal and boundary records. Often better than
kappa*N since cut costs paid only on their local piece.
For max local separator O(sqrt N) this gives O~(N^1.5) restricted
bound; not universal because a root separator can be large.

## 11. Deterministic real-distance slabs and bounded spread

Independent extension of the unweighted modulo-layer hitting-set idea.
Use original coordinate x(v)=d_G(s,v) on trimmed graph, inherited by
both split terminal copies. Let J=max_{arc(u,v)} max(0,x(v)-x(u)).
By shortest path inequality J<=max original weight; every tight
shortest path arc increases x by its length, so x(v)<=nJ.
Assume J>0 for grid; J=0 cases use other adaptive algorithms.

Choose period L>=J, common shift sigma in [0,L), boundaries
T_i=sigma+iL, slabs [T_i,T_{i+1}). Hub band [T_i,T_i+J) in each
slab. Select all H vertices in hub bands, including terminal copies
allowed (a pivot at start/end terminal is still valid).
A uniform shift has expected hub count <=|V(H)| J/L; find deterministic
shift with no larger count by circular-interval sweep of residues
x(v) mod L. Each vertex contributes one circular interval of shifts
of length J, count changes only at endpoints; choose minimum interval
(and handle half-open equality). Real arithmetic quotient floor
bounded by x/L<=n, so binary search over bounded integers computes
residues with O(log n) comparisons even without floor primitive.
If L=J all vertices hubs; choose baseline if unhelpful.

Any directed path crossing a grid boundary T UPWARD hits a hub:
at the crossing edge, tail x<T and head x>=T, head x<T+J
because coordinate increase<=J. Without hub no upward crossing.
Forward detour endpoints p_i,p_j with i<j have nondecreasing
x coordinates. Therefore hub-avoiding forward detour must begin
and end in same slab AND never leave it: exiting upward already
hits, exiting downward must later cross upward to return.
This also holds if equal endpoint coordinates (zero P weights).
Process every hub pivot globally by 2 SSSPs and interval minima.
Any remaining detour crossing failure q has p_q and p_{q+1}
in its single slab by endpoint order. For each slab, restrict H
to it (can remove hubs), and for each failure whose both endpoints
lie there compute local multi-source shortest path from S_i,
i<=q, to T_j, j>q. No other slab can supply a hub-avoiding witness.
Min over valid candidates exact.

Let N_slab local graph size and l_slab count failures with both
endpoints in slab. Complexity
    O~(N(1+#hubs) + sum_slab l_slab*N_slab).
This is a data-dependent bound even when P has zero edge weights.
Can substitute attachment-inversion/ordered-cut solver in each slab
using its restricted source/sink sets when faster.

If ALL P edges have weight at least delta>0, each slab contains
<=1+L/delta P vertices, hence l_slab<=L/delta. With J/delta<=n
choose L=Theta(sqrt(n J delta))>=J (approximate constant-factor
square root via bounded integer comparisons suffices); hubs <=N J/L.
Since slabs disjoint and #vertices O(n), time is
    O~(N(1+n J/L+L/delta)) = O~(N sqrt(n J/delta)).
Otherwise use baseline O~(Nl); also take min with that baseline
on shorter P. In particular arbitrary real weights in [c,C]
imply J/delta<=C/c, giving O~(N sqrt(n C/c)), but only min P
weight matters (off-P zero weights allowed), and max original arc
weight can be much bigger than J. For J/delta=n^(1-eps), sparse
exponent 2-eps/2. No algebraic dependence on integer magnitude.
This extends layering concept of Harada–Terao Oct 2026 unweighted
bound (check novelty of weighted extension before priority claim).

Alternative random-hop cutoff: if max original arc weight W, an
optimum detour of <=h hops has reduced excess <=Wh. A bad v
(a>b) has g(v)>=original P length from b to a >=(a-b)delta,
because its cheapest attachments form a backward excursion.
Restrict bad search to vertices g(v)<=Wh, retains all short-optimum
witnesses and costs O~(N(1+Wh/delta)). Long canonical detours hit
by random hubs at rate O(log n/h), O~(Nn/h) time, balancing
h=sqrt(n delta/W). This is Monte Carlo high probability; the
deterministic slab version avoids random proof and replaces W by
possibly much smaller J, so prefer the latter.

## 12. Literature/conditional barrier screen

Existing work and caveats:
- Gotthilf & Lewenstein 2009 arbitrary-weight directed RP
  O(mn+n^2 loglog n), APSP-based:
  https://www.sciencedirect.com/science/article/abs/pii/S002001900800361X
- Hershberger, Suri, Bhosle 2007 path-comparison lower bounds
  (model-specific), single-detour normalization:
  https://citeseerx.ist.psu.edu/document?doi=d72a365e1ebb9078bfecdaf9278ac305963435b8&repid=rep1&type=pdf
- Chechik & Nechushtan ICALP 2020 weighted directed RP,
  https://doi.org/10.4230/LIPIcs.ICALP.2020.29 (shortest-cycle
  reduction, integer algebraic method, planar O(n log n));
  existing directed DAG/restricted algorithms:
  https://www.sciencedirect.com/science/article/abs/pii/S0167637704001373 .
  Empty-inversion DAG nearlinear consequence itself not novel.
- Roditty–Zwick unweighted directed randomized O~(m sqrt n);
  Alon/Chechik/Cohen deterministic, ICALP 2019
  https://doi.org/10.4230/LIPIcs.ICALP.2019.12 .
  Harada–Terao 2026 modulo layers https://arxiv.org/abs/2610.24817 ,
  deterministic O(m sqrt n) directed unweighted one failure.
  Our real-coordinate upward-jump argument is an extension, not
  a claim to invent modulo-layer covering.
- Sedeno-Noda, Second shortest simple paths in directed graphs:
  a crossing decomposition and a span-adaptive exact algorithm,
  SSRN 7118647 (2026), abstract mentions forward/cross/backward
  detour span adaptation for 2-SP. Full paper inaccessible in this
  screen; investigate overlap before any priority claim; 2-SP
  only returns minimum replacement rather than all failures.
- Linear ordered multicut: https://arxiv.org/abs/1407.7498 .
  Our cut recursion uses ordered source/sink copies; not a claim
  about approximation for unrestricted directed multicut.

General sparse hard barrier, verified primary reductions:
- Agarwal & Ramachandran https://arxiv.org/abs/1611.07008 ,
  Lemma 8.2 gives MWC <= 2-SiSP (hence RP) by zero-weight P,
  split original vertices joined by zero arcs and positive Q
  attachments. Nonnegative MWC input -> nonnegative RP output.
  Lemma 8.3 gives sparsity-preserving ANSC equivalence.
- Lincoln/Vassilevska Williams/Williams
  https://arxiv.org/abs/1712.08147 , Hypothesis1.1 and Theorem1.3:
  Min-Weight (2l+1)-Clique on polynomial nonnegative integer
  weights implies conditional no O(n^2+mn^(1-eps)) for RP at
  m=Theta(n^(1+1/l)), for any fixed l and positive eps.
  If fixed-eps O(N^(2-eps)) on STRICTLY sparse directed
  nonnegative graphs were available, subdivide each input arc
  into two arcs (one original cost, one zero), including P records.
  Graph size Theta(m+n)=Theta(m), edges linear in new vertex
  count, shortest P subdivides, failure of either half of original
  P arc equivalent to deleting it. For sufficiently large FIXED l,
  eps>1/(l+1), hence m^(2-eps)=n^((1+1/l)(2-eps)) < n^(2+1/l).
  This gives positive exponent slack in Theorem1.3, contradicting
  its corresponding clique hypothesis. Conditional only, not
  universal lower bound. In particular structural/weight-spread
  guarantees are consistent: hard reduction uses zero P weights
  and large attachment costs. No SETH assumption needed.

Novelty status: no explicit extremal shortest-attachment inversion
interval + edge intersection area + lower-bound filtered area result
found in the screened primary references, but older DAG/restricted
algorithms and the SSRN span-adaptive preprint require deeper
comparison. Claim rigorous adaptive research candidate, not
unqualified priority or universal exponent improvement.

