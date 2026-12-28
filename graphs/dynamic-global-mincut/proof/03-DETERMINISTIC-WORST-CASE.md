# Deterministic Õ(n^{12/13}) worst-case updates for exact fully dynamic global minimum cut (simple graphs)

**Main theorem.** On an unweighted undirected simple graph with a fixed set of n≥2 vertices, under arbitrary online insertions and deletions, the exact value of global edge connectivity can be maintained deterministically in Õ(n^{12/13}) **worst-case** update time and O(1) value query time, in the standard word-RAM data-structure model with polynomial initialization on the empty graph. This is a deterministic algorithm for all connectivity values, including disconnected states, against any adversary. No explicit cut witness, multigraph version, or near-linear space bound is asserted. The preceding result 02 established the same bound amortized. This proof strengthens it to worst-case.

This proof extends 02 by replacing graph-vertex peeling (which can have large worst-case adjacency scan) with bounded-degree copies, gradual cancellation of conservative degree counts, and a sparse exact quotient enumeration based on monotone singleton extraction. Static expander decomposition and short-lifetime mincut oracle constructions are done in overlapping background stages. The degree reduction fiber is a plain hypercube; it neither approximates cut weights nor introduces virtual weights into original-graph cuts.

## 1. Primitives

Use the exact small-cut algorithm of de Vos–Christiansen (Algorithmica 2026, arXiv:2405.09141v3, Theorem 5) and the July 2026 short-lifetime mincut oracle of Kenneth-Mordoch–Krauthgamer (arXiv:2607.10689v1, Theorem 2.1), as in 02 Sections 1–2. The latter initializes on a connected weighted quotient Q in Õ(|E(Q)|) time, supports individual ±1 updates in polylog time and exact mincut queries in Õ(|V(Q)|) for c0 λ(Q) updates. Its Lemma 2.7 and Appendix B give a sequential maximal k-forest packing in k n^{o(1)} worst-case time via deterministic dynamic MSF of Chuzhoy et al. (FOCS 2020, arXiv:1910.08025 Corollary 6.2), using equal weights and the insertion/deletion semantics in July Appendix B, and the union changes by at most two edge records per input edit (02 Section 2 proves this, do not assume the union's λ≤k; its average degree gives λ<2k).

We use two further deterministic primitives:

* Chuzhoy–Gao–Li–Nanongkai–Peng–Saranurak, arXiv:1910.08025, Corollary 7.7: expander decomposition of any simple unweighted graph with m' edges, desired conductance φ=n^{-Ω(1)}, intercluster edge count Õ(φm'), and Õ((m'+1)^{1+ζ}) time for any constant ζ>0 (fix the parameter r sufficiently large and ε=φ polylog n; see 02 Section 1 for precise relation). Here and below the polylog exponents can depend on ζ but not on n.
* Meierhans–Probst Gutenberg–Saranurak, *Expander Pruning with Polylogarithmic Worst-Case Recourse and Update Time*, arXiv:2504.00544v1, Theorems 1.3 and 6.4, https://arxiv.org/html/2504.00544 : given a φ-expander graph K on m' edges and an online sequence of at most a sufficiently small φ m'/polylog(m'+2) edge deletions, maintain a monotone set A of pruned vertices such that K_t[V\A] is a ψ-expander for ψ≥c1 φ/log^4(m'+2), with Õ(φ^{-2}) worst-case update time and at most Õ(φ^{-2}) vertices newly pruned after any individual edge deletion. Fix explicit constants c1>0 and the polylogarithmic deletion-limit constant/exponent from this theorem. We need **only** the stated worst-case count of newly pruned vertices and conductance, not an unstated stronger cumulative volume guarantee. The short lifetime below is chosen conservatively in exactly this way.
These bounds are in ordinary word-size operations. The worst-case pruning paper's short deletion limit and worst-case vertex bound hold even for highly non-uniform input degrees; the expansion claim uses the induced current unpruned graph.

## 2. Bounded-degree fiber and initial clustering

Fix one dynamic graph X on the original n vertices, with at most M edges, and fix φ=n^{-Ω(1)} and ζ>0. All constructions in this section concern a coarse generation starting at a static snapshot X0, with m0 edges. A generation may prepare in the background while a previous one remains usable. For the moment suppose it receives at most O(φ³m0+1) real graph edits to X (up to a universal constant factor). Define T to be the number of edits received so far. Its base consists of initial edges never deleted since its snapshot; an edge deleted and later reinserted is considered a new non-base edge, not a resurrected base edge. Let I(v) count insertions since this snapshot, including temporary ones later deleted. Set d0(v)=deg_X0(v) and d*(v)=d0(v)+I(v)≥deg_X(v), monotonically nondecreasing.

For every initially non-isolated original vertex v, take a fiber F_v of f_v=2^{ceil(log2 d0(v))} copies, indexed by binary strings of length log2 f_v, with all edges of the hypercube on those strings. Assign the d0(v) incident original edge endpoints injectively to distinct copies. Each initial original edge between u and v gives one expanded physical edge between their assigned copies. Thus the expanded graph has O(m0) vertices, O(m0 log n) edges, and degree O(log n). The fibers and all physical endpoint assignments are static for this generation. Later base deletions delete the corresponding one expanded physical edge; inserted edges are not added to the expanded graph. In particular, fiber hypercube edges are never deleted by the original edit stream. Ignore isolated original vertices in the expansion; they stay singleton classes.

The elementary hypercube edge expansion inequality is
`
|∂_{F_v} A| ≥ min(|A|,f_v−|A|)
`
for every subset A of copies. Proof by induction on cube dimension: when |A|≤f/2, write sizes a0,a1 in its two dimension-halves, each of size b=f/2. The crossing count is at least min(a0,b−a0)+min(a1,b−a1)+|a0−a1|. If both a_i≤b/2 the first two terms alone sum to |A|; otherwise, say a0>b/2, then a1≤b/2 and that expression is b≥|A|. The complementary case is symmetric. For f=1 the inequality is vacuous.

Compute a deterministic φ-expander decomposition of the expanded graph, calling its copy clusters U0; let b0=Õ(φm0) denote total expanded crossing edge count (m0 log n extra edges is absorbed). Call v initially assigned if at least .95f_v of its copies lie in one cluster U0, and assign it to that unique cluster. All others are unassigned. Two useful facts:

1. Total initial degree Σ_bad d0(v) of unassigned original vertices is O(b0). Inside each fiber, if its largest cluster contains ≥f/2 but <.95f, the internal cube boundary of that class has ≥.05f edges. If every cluster contains <f/2, summing cube boundary over classes gives ≥f, counting each crossing cube edge twice. Thus f=O(b_v), where b_v is the number of crossing fiber edges for this fiber. These fiber edge sets are disjoint.
2. Among assigned fibers, the total number of copies outside their assigned cluster is O(b0): for a fiber with ≥.95f in U0, its complement in the fiber has size r≤.05f and cube boundary at least r. Each original edge endpoint uses only one copy, so the number of original edge endpoints whose copies are outside the assigned cluster is O(b0).

Retain conservative original edges at initialization exactly when their two endpoints are assigned to the same cluster U0. The number not retained is O(b0): edges incident to initially unassigned vertices are charged by point 1; if endpoints are assigned to different clusters, either the physical expanded edge crosses those clusters, or at least one of its endpoint copies is outside its assigned cluster, charged by point 2. **An initially retained edge need not itself be contained in the induced expanded cluster graph.** This is harmless; it is a genuine initial physical edge. The conservative counts are used only in the original graph, while expansion is used only to bound the number of original vertices in a smaller-side cluster portion.


## 3. Gradual pruning, conservative degrees, and robust cores

### 3.1 Maintain surviving copy clusters

Maintain the deterministic worst-case pruning algorithm separately for each initial copy cluster U0, receiving every deletion of an initial physical expanded edge whose endpoints both lie in U0. (It is valid to give all these deletions even if pruning has already removed an endpoint.) Refine any initially disconnected induced cluster into its connected components, retaining expansion and never increasing intercluster edge count. Singleton clusters need no pruning. For other clusters U0 the number of copies is at most twice the induced edge count m_U.

Let K_U=floor(c2 φ m_U/log^{C2}(m0 log(n+2)+2)) be a permitted conservative deletion limit from the 2025/26 pruning theorem, with sufficiently small c2 and sufficiently large constant C2. When K_U≥2, at the time the counter of internal deletions reaches floor(K_U/2), start a planned dissolution of U0: process its static list of copies, marking O(1+|U0|/K_U)=Õ(1/φ) copies unavailable per further internal deletion (including this first one), and finish the whole list by the K_U-th deletion. This does not alter the pruner's actual graph or vertex set. It only removes copies from our bookkeeping of available copies for original vertices, as described below. The pruning algorithm continues processing deletions within its valid limit until all copies have been marked unavailable. Afterwards no original vertex remains assigned and eligible in this cluster and it can be ignored altogether. If K_U<2, perform the entire planned dissolution on its first internal deletion without invoking an invalid pruning call; |U0|=Õ(1/φ) in this case. The cost per edit of this extra schedule is Õ(1/φ), and the total number of scheduled unavailabilities over clusters which ever start the schedule is Õ(T/φ) (charge each scan of a cluster's list to the Ω(K_U) deletions before its schedule starts, or to one deletion in the small-limit case).

A copy is available if it is in its original assigned cluster, has not actually been pruned from it and has not been marked unavailable by this planned dissolution. We maintain a Boolean availability flag, clearing it when either event first happens. Each actual output of the pruning algorithm adds Õ(φ^{-2}) newly pruned copies after one deletion, hence each real edit to X triggers at most Õ(φ^{-2}) newly unavailable copies total, and across T edits the total is Õ(T/φ²). This very crude cumulative bound suffices; there is no inference from a worst-case *vertex* count to a worst-case scan of the initial original adjacency of those vertices. For a still-used cluster, the actual surviving graph K_t[U], with U its unpruned copy set, has conductance ψ≥c1 φ/log^4(m0 log(n+2)+2). The available copies in this cluster form a subset of U; scheduled unavailability does not compromise the actual expansion.

### 3.2 Assigned support W and scan-before-removal rule

For each initially assigned original vertex v, keep it in the support W_U of its initial assigned cluster U0 precisely while it satisfies both:
`
(number of its available copies in U0) ≥ .9 f_v,
I(v) ≤ .05 d0(v).
`
Reference degree d*(v)=d0(v)+I(v) therefore satisfies d*(v)≤1.05d0(v) for every v∈W. Both support criteria are monotone under generation operations, so a vertex can leave at most once.

Maintain a pointer into the static array of d0(v) incident original edge records for every initially assigned v and a current conservative degree a(v). At initialization a(v) counts the retained original edges defined in Section 2. Disable an initially retained edge at most once, permanently for this generation, whenever either (i) its physical base edge is deleted, or (ii) it is reached by either endpoint's static scan pointer. Disabling decrements both endpoints' conservative degrees if the edge was still counted. We keep disabled flags per original initial edge identity. We never enable an edge again, and never add a later inserted edge into these conservative counts.

Each event that clears an available copy of v, and each original edge insertion incident to v, advances v's scan pointer by up to **40 initial edge records**, disabling any still-retained edge encountered. Only currently supported vertices need perform this work (initially unassigned or already removed vertices have no retained active records). When the event causes support membership to fail, process the scan first, then remove the vertex from W_U. Its pointer is by then exhausted: at initialization at least .95f_v copies were available, so failure of the .9f_v criterion requires more than .05f_v≥.05d0(v) distinct lost-copy events, and failure of the insertion criterion requires more than .05d0(v) incident insertions. Either type alone affords >2d0(v) scan budget. Thus all of the vertex's retained incident edges have been disabled *before* it actually exits the support. In particular its support exit has no large adjacency scan and requires no recursion. Counts at vertices elsewhere in W are already updated by the gradual scanning steps.

Each a(v) is the degree in a conservative subgraph of the current original X, using only base physical edges whose two endpoints are in its current support W_U. Edges may have been disabled earlier than necessary; that is intentional. a(v) is monotone nonincreasing. The core of U0 is the set
`
R_U(t) = {v∈W_U(t): a(v)≥.8 d*(v)}.
`
As a(v) only decreases, d* only increases, and W only shrinks, each core loses members monotonically during its generation. A membership deletion may be triggered by a conservative degree decrement, a rise in d*, or a support exit, and costs a polylogarithmic label update and insertion into the extracted-vertex list specified below. **There is no trim cascade**: degree counters depend on W (support), not on which core members pass the .8 threshold. Removing a vertex from the core without removing it from W does not cause its neighbors' conservative counts to change.

This scan-before-removal rule directly bounds worst-case work per real X edit by Õ(φ^{-2}), including only polylogarithmic persistent-map overhead: one input deletion of a base edge disables at most one retained edge plus triggers at most one cluster-pruner call; a non-base deletion disables none; a real insertion triggers at most two pointer scans and d* increases. Each actual or planned copy loss advances a pointer by ≤40 records. A disabled edge decreases at most two counters and hence triggers at most two membership checks. The number of actual/planned copy-loss events per edit is Õ(φ^{-2}). No high-degree original vertex ever induces an unbounded one-step scan.

### 3.3 Exact quotient size

Define the partition P_t by contracting each nonempty R_U(t) to one class, every other original vertex being a singleton. We first prove that the number of **actual** physical edges between classes, not an approximate sampled count, is Õ(φm0+T/φ²).

Initially inactive conservative edges are O(b0). Across the generation, every later disabled retained edge is charged either to one actual base deletion or to one scanned initial edge record; total scanned records ≤40 times the number of relevant copy-loss and insertion-endpoint events, at most Õ(T/φ²). Hence the number of missing initial original edges from all conservative counts is O(b0)+Õ(T/φ²).

The total initial degree of original vertices outside W initially is O(b0) by the hypercube argument. If an initially assigned vertex subsequently leaves W, it receives more than .05d0(v) counted copy-loss or insertion events while supported. These counted events are disjoint across vertices, so total initial degree of later support departures is Õ(T/φ²). This bounds the original degree volume of all vertices that are outside W at the current time.

For a vertex v still in W but outside R, a(v)<.8d*(v) (if it exited the core earlier, monotonicity implies this inequality still holds), so
`
.2 d0(v) ≤ d0(v)−a(v)+.8 I(v).
`
Summing over these vertices, the missing initial edge incidence is at most twice the number of initially inactive and later disabled original edges, and Σ I(v)≤2T. Their total original degree volume is therefore also Õ(b0+T/φ²). The original degree volume outside cores is altogether Õ(b0+T/φ²).

Every actual edge crossing different partition classes either has an endpoint outside cores or connects vertices assigned to different initial clusters. In X0, edges with different initial cluster assignments were among the initially non-retained edges O(b0). Edges incident to current noncore vertices contribute at most their total current degree, bounded by original degree volume plus Σ I(v)≤2T. All additional non-base edges number at most T. Thus the physical quotient edge list has size Õ(b0+T/φ²+T)=Õ(φm0+T/φ²). If the generation has age T=O(φ³(m0+1)+1), this is Õ(φm0+1/φ²). Under the parameter assumption M≥φ^{-3}, it is Õ(φM) at every time, without any connectivity premise.

### 3.4 Exact strong cut safety

Suppose X_t has minimum degree δ with ψδ≥10, where ψ is the c1 φ/log^4 bound above. Consider any nontrivial cut S of size ≤λ(X_t)+.01δ≤1.01δ. As in 02, every original vertex v has at most .505d_X(v) incident edges crossing S: moving it to the other side remains a proper nonempty cut, so decrease cannot exceed .01δ.

Lift S to a cut of **all initial copies** by placing each entire fiber F_v on the side of v. Fiber edges never cross it. Every remaining base expanded physical edge is a true present original edge, hence the lifted cut has at most 1.01δ edges in the expanded base graph. Fix a still-used cluster U, and let Y be the smaller-volume side of the lifted cut in its actual unpruned induced expanded graph (if the cut doesn't split U, preservation there is immediate). By expansion, vol_{K_t[U]}(Y)≤1.01δ/ψ. A surviving copy cluster considered here means actual pruning output, not our bookkeeping-available subset.

Every supported original v assigned to U whose fiber lies on side Y has at least .9 f_v available copies in U∩Y. Since v∈W, δ≤d_X(v)≤d*(v)≤1.05d0(v). In the high-degree regime (δ>2) we have f_v≥2, so take the perfect matching of any fixed dimension of its hypercube. At most .1f_v of these matching edges can touch one of the unavailable copies; at least .4f_v are entirely among the .9f_v available copies. Both endpoints lie in U∩Y and neither matching edge was deleted (only original physical edges are deleted). They contribute at least .8f_v≥.8δ/1.05 to the actual induced unpruned volume of Y. Different original fibers have disjoint such volume contributions.

It follows that the number of supported original vertices of U on side Y is at most
`
(1.01δ/ψ)/( .8δ/1.05 ) <1.33/ψ.
`
No lower bound on the degree of every individual copy is needed. If v∈R_U were on this smaller side, then among its a(v)≥.8d*(v) conservative neighbors, at most .505d_X(v) are across the original cut. It therefore has ≥.295δ distinct conservative neighbors in its own cut side inside W_U (the original graph is simple). This contradicts |W_U∩Y|<1.33/ψ≤.133δ. Thus no core intersects the smaller side, every R_U lies wholly on one original cut side, and every nontrivial cut within λ+.01δ is exactly preserved by P_t.

The use of fibers is solely to spread the bookkeeping work; base edges remain exact, and the lifted cut uses one copy of each original base edge regardless of which copies or clusters are currently available. Insertions are accounted for by d* and the support criterion and do not need to enter the expander at any point. There is no circular dependency between safe-core membership and expansion.


## 4. Sparse exact quotient extraction from immutable roots — no DCS

A crucial simplification follows from monotonicity of the cores. Within one coarse generation, let P_0 be its partition **at its own static graph snapshot** after computing its initial cores. Let f_0 be the static original-vertex-to-class map. P_t only refines P_0 by detaching original vertices into singleton classes. No cores merge, and a vertex never moves between two nonsingleton classes. Keep each initial core's permanent label, even when it later has only one member. Assign every original vertex a distinct singleton label. We can use O(log n)-bit names by generation-local IDs, offset from the singleton IDs; frozen map roots and dense snapshot IDs remain independent of subsequent generation names.

Maintain two persistent dictionaries for the current generation:
* Cross0 consists of **all currently present physical X edges** whose endpoints have different initial f_0 labels. At static initialization compute this list by scanning X0 once. On each subsequent physical insertion/deletion, determine membership by two static map lookups, then insert/delete that edge record in the dictionary if and only if initially crossing. This includes new edges even if they were not present in X0, and does not depend on available copies, conservative edges, W, or the current core membership.
* Extracted consists of all original vertices removed from their initial cores since this generation started. Insert v once at core exit, together with changing its live class label to its singleton label. No edge list is scanned at that event. Initially singleton vertices never appear in Extracted.

Maintain the current physical graph X in a persistent ordered edge dictionary and persistent per-vertex adjacency dictionaries, for example a sparse persistent outer segment tree mapping v to its persistent balanced neighbor tree. Each physical insertion/deletion updates both adjacency trees and the edge dictionary in polylogarithmic time; a snapshot of their root pointers takes constant time. All original vertices initially isolated have an implicit empty adjacency tree and implicit singleton label. Keep an ordinary current minimum-degree structure (zero if any isolated vertex exists).

### Exact snapshot lemma

The list of edges crossing the current partition P_t is exactly
`
Cross0 ∪ {e currently present in X_t with an endpoint in Extracted}.
`
Proof: if endpoints had different initial classes they cannot later become identified because P only refines. An edge with at least one extracted endpoint is certainly crossing because that endpoint is now an original singleton. Conversely suppose a physical edge crosses at present but did not initially cross according to the fixed f_0 map. Its endpoints started in the same initial core; they would still have the same class unless at least one endpoint was extracted. This applies to edges inserted long after the static snapshot too because classification is by fixed labels, not initial edge existence.

To enumerate the exact current physical quotient at an immutable time t, traverse the frozen Cross0 dictionary and, for every v in the frozen Extracted dictionary, traverse its frozen current adjacency tree. Each enumerated edge is a genuine physical crossing edge. Each appears at most three times (one Cross0 occurrence and one incident list per endpoint). Deduplicate by original unordered vertex pair, and map each endpoint by the frozen current class map. Aggregate parallel edges by summing unit capacities. Every quotient edge has its exact physical weight, with loops absent. Auxiliary cube edges and conservative-edge flags do not enter this enumeration.

When λ(X_t)>0 (the only time we request such a snapshot), all original vertices have positive degree, and the summed current degree of extracted vertices is at most twice the physical crossing edge count, since every edge incident to an extracted vertex crosses. Therefore the number of extracted vertices to iterate is also at most twice that count. If the quotient has r≥2 classes, every original class has at least λ(X_t) crossing physical edges, so r≤2|E(Q_t)|/λ(X_t) and all class IDs appear among the enumerated endpoints. Dense-index these labels by sorting/dictionary lookup; no n-vertex list is needed. If the physical quotient is empty, connectedness of X_t implies exactly one class, whose quotient mincut is taken as +∞.

Thus from promised-connected states, exact quotient enumeration and dense indexing costs Õ(1+|E(Q_t)|)=Õ(φM), where the last bound is Section 3.3. Taking frozen root snapshots itself costs O(1), and enumeration can be arbitrarily suspended and resumed even while the live graph and labels continue to evolve or an entire coarse generation is retired. **There is no dynamic cutset or virtual-star data structure at all.** This avoids an n^{o(1)} hidden factor for the major snapshot work, and avoids any synchronization of temporary global edge deletions.

## 5. Background coarse generations

Schedule in units of external input edits. Each such edit causes at most two edits to X for a capped NI instance or one if X is original, and constant factors account for this. Maintain a global persistent physical graph dictionary/adjacency index as in Section 4, continuously for X. Its current root is maintained independent of individual coarse generation data structures. Take immutable roots to traverse the graph at past snapshot times.

Let ζ>0 be a fixed small constant, ultimately ζ=.005. At preparation start s with m_s current physical edges in X, take immutable graph roots and set
`
τ_s=max(1,floor(φ³(m_s+1)/C))
`
for any fixed sufficiently large universal C. Begin to prepare a fresh coarse generation with its static graph snapshot X_s.

* **Initialization interval.** Over the next τ_s external edits, execute a predetermined budget of Õ((m_s+1)^{1+ζ}/τ_s) static computation per edit. Traverse the immutable edge snapshot, construct initial fibers and copy cluster decomposition, initialize its pruning structures on all non-singleton clusters (their empty-deletion initial state uses linear or polylog overhead in cluster size: all deletion/prune batches are initially empty and flows initially zero), conservative retained edge records, scan pointers, available-copy counters, W and core labels, static f_0 and live f maps, empty Extracted dictionary, and the initial Cross0 dictionary. The old generation continues receiving edits and serving snapshot requests. The new generation queues all chronological X-edits since s, while the global X dictionary and all live structures are kept current. The new generation's initialization only sees its immutable static graph snapshot, not mutable global adjacency roots.
* **Catch-up interval.** During the following τ_s external edits, replay queued X-edits into the new generation in chronological order, processing up to a fixed constant number per external edit (six suffices for backlog ≤2τ_s and ≤2 newly arriving edits per step). Replay updates its base deletions, pruning, d* counters, conservative counts, labels, Cross0 and Extracted dictionaries. No replay into the global physical graph index is necessary because it receives the real X-edits live; the generation-specific base graph, counters and dictionaries were built on X_s and need their own chronological replay. Insertions/deletions of the same edge are handled with the precise base-vs-nonbase convention from Section 2. Each replayed edit has worst-case cost Õ(φ^{-2}) as proved in Section 3. A burst of a constant number of replays per real input edit preserves this bound.
* **Publish** this generation at s+2τ_s and start preparing its successor immediately. The old generation no longer receives actual updates after publication of its successor. Any already-running micro-epoch snapshot job retains the immutable roots that it needs, which are independent of the old mutable pruner and may be traversed at any pace while the new generation runs. On the initially empty graph, start with the implicit empty published generation and begin preparing its successor at time 0.

For a generation started at s, its age when eventually replaced by the successor is 2τ_s+2τ_(s+2τ_s)=O(φ³(m_s+1)+1) external edits. X gains/loses at most two edges per external edit, and consequently the edge counts plus one at consecutive start times are within a constant factor: if φ³(m+1) is large, τ is a small fraction of m+1; if it is small, τ=1 and only O(1) edges change in an interval. Thus the total number T of X-edits to a generation while it is preparing, catching up, and live is O(φ³(m_s+1)+1), precisely the size-charge assumption in Section 3.3. No stage assumes actual λ is high until a snapshot is requested. No actual input state must wait for a rebuild.

The static work is Õ((m_s+1)^{1+ζ}), including expanded graph size O(m_s log n), deterministic expander decomposition, initialization of static pruning data structures, and all degree/counter/map/cross-edge arrays. Each generation considers only initially nonisolated vertices; if m_s=0, all sets are empty/default. At most two generations are undergoing live mutable maintenance (one published and one being prepared or replayed). Frozen roots retained by micro-epoch jobs are just immutable maps/adjacency roots and do not require keeping the old mutable pruner alive. Memory reclaim for old data can be done gradually using the initialization budget (or retain at most a constant number of still-relevant versions and reclaim expired records incrementally). No n-entry reset is needed at each coarse generation. The static budget per external edit is
`
Õ(M^ζ φ^{-3}),
`
using τ_s=Ω(φ³(m_s+1)) even in the rounded tiny-size case, and continuous live/replay work is Õ(φ^{-2}) per external edit. This is a worst-case distributed bound, not a total-time amortization argument.

All persistent physical graph, Cross0, Extracted and label snapshots used by the micro-epoch construction in Section 6 can be traversed concurrently. No DCS copy pool, graph-locking step, or special condition on how many coarse-generation publications occur inside a micro-epoch is required.


## 6. Background micro-epochs, exact frozen quotient and replay

Fix an instance's scale L (its X is the original graph or a simple NI certificate). Define grid interval q=max(1,floor(cL)) external edits, with c sufficiently small that 4c≤c0/2 and 8c≤.005. In the final algorithm L is polynomially large, so q≥4 for sufficiently large n. At every grid boundary t0, after the global exact original λ_{t0} has already been computed, activate a snapshot job for this instance if and only if λ_{t0}≥L/2. Such an X has λ(X_{t0})≥L/2 (its cap, if any, is at least 8L), so δ(X_{t0})≥L/2. Choose φ sufficiently large relative to L that ψ δ(X_{t0})≥10 (ψ is the pruning conductance from Section 3). The continuously maintained coarse structure is valid at this snapshot time and its current partition P=P_{t0} preserves all nontrivial near-minimum cuts of X_{t0}.

At this boundary save the current immutable Cross0, Extracted, physical adjacency and class map roots. We need not make any explicit copy of their contents. The graph, all future updates, and the live coarse generation remain fully usable. The snapshot job has two stages and finishes by the next grid boundary.

**Enumeration and oracle build stage.** During the first floor(q/2) external edits, use Section 4 to enumerate the exact physical quotient X_{t0}/P at the frozen state, deduplicate its crossing edges, map class endpoints and aggregate unit weights. This is standard interruptible computation on immutable dictionaries. Initialize the July oracle on the resulting quotient Q in this same interval. If Q has one original class, store +∞ and no oracle is needed. The work is Õ(φM), so a predetermined Õ(φM/L) time budget per edit suffices for this stage (choose large constant and polylog factors). The quotient node IDs refer only to frozen original class labels. Coarse generation retirement during this computation causes no problem: frozen immutable roots survive without keeping the retired mutable generation active.

**Replay stage.** Queue X-edits arriving since t0 until the oracle is built. During the remaining ≥q/2 edits, replay queued edits to the frozen exact quotient using the immutable original-to-frozen-class map, ignoring loops. Apply up to a constant number of queued X-edits per external update (e.g. six against at most two new arrivals); the initial backlog is ≤2floor(q/2), hence it is exhausted by the end of the grid interval even while new edits arrive. Each such edit costs polylog time. The newly caught-up oracle is now published and further quotient edits are applied live. Each live edit to a graph that has more than one active oracle or construction job is sent to their relevant constant number of queues or maps. The actual physical graph and coarse data structures are never paused or partially updated by this work.

**Lifetime.** We answer from the latest published oracle until the next is published. At any relevant query time the used frozen snapshot has age ≤2q external edits, thus at most 4q single-unit edits of X, since each external edit changes X by at most two edges. If initially r≥2, λ(Q_0)≥λ(X_{t0})≥L/2. By choice of c this is within the July oracle lifetime c0 λ(Q_0). The quotient stays connected at the query times because λ(X) can decrease by at most 4q. For a nontrivial minimum cut S of the current X_t,
`
|∂_{X_t0}S|≤λ(X_{t0})+8q≤λ(X_{t0})+.01δ(X_{t0}).
`
The first inequality is the one-unit Lipschitz bound for both the cut and optimal value. The robust partition P at t0 therefore preserves S. Each live/caught-up quotient equals exactly X_t/P, regardless of how the current coarse partition changed. As before,
`
λ(X_t)=min(δ(X_t), λ(X_t/P)).
`
Original singleton cuts are handled by δ, every other optimum by the preceding preservation, and no quotient cut falls below the true value because it is a real original cut. If the snapshot quotient has one class, take its mincut as +∞, and the same reasoning proves the minimum degree gives the optimum. Maintain δ(X) separately with an ordinary degree heap and implicit degree zero for isolated vertices.

The snapshot quotient has Õ(φM/L) vertices, so querying a live exact oracle after every external edit costs Õ(φM/L) worst-case, including the value query itself; then store the resulting exact value for O(1) user-facing queries. This is affordable along with the construction budget of the next oracle. An inactive grid cell starts no job, and no oracle from an over-age snapshot is ever used. The choice of active grid cells consumes no extra initialization of the coarse structures. Section 7 ensures the selected instance always has a live published valid oracle.

Combining Sections 3–6, every external edit costs
`
Õ(M^ζ φ^{-3}+φ M/L)
`
in the coarse and micro-epoch structures of this instance (plus the maintenance of X itself). This is a worst-case budget with no hidden amortized primitive. It includes all continuous label/physical graph index maintenance, coarse initialization and chronological replay, snapshot enumeration, static exact oracle construction and replay, live updates, and exact value computation. Initial large static graph copies are not hidden: initially X is empty and the cited dynamic blackboxes may have their standard polynomial empty-state initialization. Thereafter coarse generations activate continuously and the only snapshots made are immutable small quotient enumerations. Inactive periods need not support exact values in this instance, but they still maintain the size guarantee and all worst-case budgets.

## 7. All scales and exponent

Use the same global selection strategy as 02:
* Low T0=ceil(n^{1/13}), k=4T0, maintain its sequential maximal NI union and apply deterministic dVC Theorem 5 with upper-bound parameter 2k via Section 1. Cost Õ(√n k^{5.5}+k n^{o(1)})=Õ(n^{12/13}). Select if last exact original value <T0, so the new value is below k and equals that of the NI union. Disconnected states are allowed and report zero through the exact low interface.
* Middle dyadic scales L from T0 up through the first scale above H=ceil(n^{4/5}), with k=ceil(8L) maximal sequential forest packing J_L (simply use original if k≥n, immaterial for large n), cap M=O(nL). Maintain each coarse structure continuously from the empty graph. Take φ=max(n^{-1/4}, C log^C'(n+2)/L), where the absolute constant and fixed log exponent ensure ψ L≥20 despite the 2025/26 pruning conductance loss. φ<1 for sufficiently large n. The selected band when previous λ∈[L,2L) has new true λ<8L, hence equal to λ(J_L). Its preceding grid boundary t0' (from which the latest completed oracle was published) is within 2q+1 external edits of the present query. Thus λ_{t0'}≥L−2q−1≥L/2 by the unit-change Lipschitz bound, so that preceding job was active and has completed by the query time. The current cell's activation is also determined solely from its already-known prior exact value.

  Per-instance cost, including exact queries for every usable active oracle, is
  `
  Õ(L n^{o(1)} + M^ζ φ^{-3} + φ n).
  `
  Here L≤O(n^{4/5}), M≤n², φ^{-3}≤n^{3/4}, and φn=max(n^{3/4},Õ(n/L)). With fixed ζ=.005 the M^ζ φ^{-3} term has exponent at most .76; the NI term n^{.8+o(1)} is also strictly below 12/13; hence the entire bound is Õ(n^{12/13}) (the only n^{o(1)} factor is attached to a strictly smaller exponent and is absorbed into the slack).
* High instance directly on original graph, M=n², L=H, φ=n^{-3/10}; here ψL grows polynomially and exceeds 20. Its preceding grid snapshot is similarly available whenever the previous original λ≥H, and it returns exact original λ_t. Worst-case cost
  `
  Õ(M^ζ φ^{-3}+φ n²/H)
  =Õ(n^{9/10+2ζ}+n^{9/10})=Õ(n^{.91}),
  `
  strictly below n^{12/13} for ζ=.005.

At each real edge edit update all instances, choose low/medium/high based on the previously stored exact value, compute the selected exact new value, and store it. Then process any new grid starts for the current graph state with this new exact value. Grid schedules do not depend on threshold crossings, and coarse-generation schedules are independent of connectivity. The first q-grid interval cannot need an instance of scale L≥T0 because starting from the empty graph the original λ cannot reach L in q≪L edits. The preceding-grid age bound resolves subsequent threshold entries including oscillations. Induction proves every selected value is exact. Sum the low bound, O(log n) deterministic middle worst-case budgets and the high budget. The result is Õ(n^{12/13}) worst-case update time, followed by O(1) stored value query. No hope of a bound from amortized DCS or amortized MSF is being used: snapshot enumeration is output-sensitive on immutable roots, and the only dynamic forest backend in the worst-case proof is the n^{o(1)} worst-case deterministic MSF with the no-gratuitous-forest-change update semantics of July Appendix B.

## 8. What is new and what remains

The ordinary expander-core method of 02 can peel many edges when it removes a vertex, so a low-recourse pruner alone does not give a worst-case bound. The bounded-degree copy gadget and scan-before-removal counters eliminate that bottleneck: losing a small fixed fraction of copies or insertion budget certifies that every initial conservative incident edge had enough prior events to be cancelled gradually one by one. The support (copy-defined) and core (degree-defined) are distinct to avoid trim cascades. The second simplification is exact enumeration of crossing physical edges using the immutable initial-class-crossing list plus adjacency lists of extracted singleton vertices. It makes no use of approximate cut weights, virtual forest edges, DCS, or sampling, and prevents a mass adjacency rewrite when a high-degree vertex is detached. Independent background coarse and micro-epoch clocks then avoid synchronous rebuild costs.

Compared with the July 2026 randomized Õ(n^{12/13}) worst-case update/query theorem, we match its polynomial and polylog-hidden exponent deterministically while storing each current exact value (O(1) public query). 02 is a simpler amortized proof with the same numerical bound. The low-to-medium crossover still occurs at L=n^{1/13}; the numerical exponent itself is not reduced. Improving the low polynomial dependence on λ, or contracting more aggressively below φ≈polylog/L, remains the main avenue for further improvement. The cited fast local flow certificates inside 2025/26 pruning suffice as a blackbox; we do not assume an unproved all-real-capacity flow or mincost theorem.
