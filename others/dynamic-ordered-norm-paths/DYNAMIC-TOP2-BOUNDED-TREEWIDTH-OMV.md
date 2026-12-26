# Exact dynamic Top-2 on bounded-treewidth graphs: square-root algorithm and matching OMv-conditional barrier

Research manuscript, Dec 26, 2026. This is independent of the earlier growing-k lower bound and approximate Top-k profile algorithm.

## Abstract and main theorems

Given a fixed directed graph with nonnegative weights, let OPT_2 be the minimum, over directed s–t paths, of the sum of the two largest edge weights on the path, padding a path with fewer than two edges by zero. The edge weights may be changed online one at a time. Only the scalar optimum is requested by a query.

**Theorem 1 (exact dynamic Top-2 upper bound).** Let an underlying undirected width-w tree decomposition with O(N) nodes be provided for a fixed directed graph of total size N=|V|+|E|. Terminals s,t are fixed and all edge weights are finite nonnegative reals. For every integer B in [1,N], there is a deterministic data structure with preprocessing O_w(N log(B+2)), space O_w(N), worst-case weight update O_w(B log(B+2)), and scalar query O_w((1+N/B) log(B+2)). Here constants depend only on treewidth, not numerical ranges. In particular B=Theta(sqrt N) gives O_w(sqrt N log N) update and query. The same proof applies to a fixed bounded-state selection problem on a degree-three factor tree whose local factors each select at most one weighted object, with any globally feasible object set and a min-Top-2 objective.

**Theorem 2 (matching conditional lower bound for k=2).** Assuming the Online Boolean Matrix-Vector Multiplication conjecture (OMv, HKNS STOC 2015), for every fixed epsilon>0 no data structure with polynomial preprocessing can simultaneously achieve amortized O(N^{1/2-epsilon}) updates and O(N^{1/2-epsilon}) scalar queries for exact dynamic Top-2 paths. This holds even on a fixed *directed two-terminal series-parallel graph*, indeed a simple DAG where every s–t path has exactly four edges, with nonnegative integer edge weights bounded by O(sqrt N), only single-edge weight changes, and fixed s,t. Randomized bounded-error data structures can be amplified in the usual way. By adding k-2 forced constant heavy edges, the lower bound holds for every fixed integer k>=2. Thus k=2, not merely k growing with N, already destroys the polylogarithmic update/query regime unless OMv is false.

Theorems are in the ordinary comparison-addition/real arithmetic model for the upper bound and ordinary O(log N)-bit word RAM (or any model in which the stated OMv conjecture is interpreted) for the lower bound. Neither statement allows unbounded-bit integer packing in unit time. Width-w decomposition can be supplied; its discovery is not part of the stated preprocessing complexity. The lower bound is conditional, not a claimed unconditional cell-probe lower bound.

**Tradeoff.** Theorem 1 gives updates about B and queries about N/B, for any B. For B=N^alpha, 0<alpha<=1/2, this full polynomial-exponent tradeoff is conditionally sharp: no simultaneous O(N^{alpha-epsilon}) updates and O(N^{1-alpha-epsilon}) queries, under the rectangular OMv form of HKNS. For B>sqrt N, the present lower proof does not settle the analogous full tradeoff.

## 1. A general min-Top-2 identity

This is the main simplifying observation; it is independent of paths and treewidth.

Let F be a nonempty family of feasible subsets of a finite universe E with weights w_e>=0. Define:
- D = min_{P in F} max_{e in P} w_e, with the max of an empty set zero;
- for each e, B_e = min_{P in F, e in P} max_{f in P minus {e}} w_f, with empty maximum zero, and B_e=infinity if there is no feasible set containing e.

Then
  OPT_2 = min(2D, min_{e : B_e < D} (w_e+B_e)).             (1)

If F is empty, return infinity separately. If D=0, a bottleneck-optimal feasible set has objective zero and (1) returns zero.

Proof for D>0:
1. A bottleneck-optimal feasible set has both largest weights at most D, so OPT_2<=2D.
2. Whenever B_e<D finite, choose a feasible set attaining B_e while containing e. Since its maximum is max(w_e,B_e)>=D, necessarily w_e>=D>B_e. Thus its unique largest edge is e and its Top-2 value is exactly w_e+B_e. Every term in the right-hand minimum is at least OPT_2.
3. If OPT_2<2D, choose an optimum feasible set, with largest a>=D and second-largest b. Necessarily b<D, hence a is unique, say e. Then B_e<=b<D and w_e+B_e<=a+b=OPT_2. If no such strictly improved optimum exists, OPT_2=2D.

This proves (1), including one-edge paths via empty second maximum. The expression is not valid if the condition B_e<D is carelessly removed. The strict inequality is what implies the marked edge is genuinely the largest and makes all other information unnecessary. An optimum witness is either a bottleneck-optimal feasible set in the 2D case or a marked-free bottleneck witness for the minimizing e.

## 2. Finite-state factor-tree representation

We record the exact interface used by the algorithm, so it is not necessary to maintain an exponential family of actual paths.

A factor tree T has maximum degree three and O(N) nodes. Every tree edge ab has a finite state variable taking at most S possible values (S depends only on the fixed width or fixed selection problem). Each node v has a finite admissibility table of local choices for the tuple of incident states. The global assignment is feasible iff the shared state agrees at both ends of every tree edge and each node makes an admissible local choice. Some factor nodes own one physical edge/object e of the original graph, and each permissible local choice declares whether e is selected; each object is owned once. A selected e contributes its nonnegative weight w_e; an unselected edge or a factor owning no edge contributes zero. No local choice contributes another variable cost. Boundary/root acceptance is encoded by local admissibility. The number of local choices per tuple is bounded as a function of S. Inactive/infeasible combinations have value infinity. The set of selected objects in a feasible assignment is a feasible set P in F (duplicates among assignments are harmless).

Such a representation for s–t simple paths in a supplied width-w decomposition is standard finite-state tree DP; for clarity an explicit construction exists as follows. Add s,t to every bag, increasing width by at most two, and use a rooted binary nice decomposition with one directed edge-introduce event per graph edge. It has O_w(N) nodes; no edge is introduced twice. Track for each bag vertex its selected in-degree and out-degree (at most one), and the connectivity of selected directed path fragments meeting the bag. Partial solutions must be disjoint unions of directed path fragments with no directed cycle, with fragment endpoints on the bag. Directed endpoints and degrees suffice to reconstruct which fragments may be concatenated; equivalent full partitions of bag vertices with oriented endpoint data are also valid. An introduce-edge factor chooses whether to take the edge, updates degrees and merges directed fragments, rejecting degree overflow and cycles. Introduce/forget-vertex and join factors enforce agreements; forgetting an internal vertex is allowed if it is unused or already has both incident degrees and no fragment disappears without meeting the bag. Terminals remain in bags; constrain their final degrees to (0,1) and (1,0), and accept exactly one connected directed s–t path with no disconnected component. Joining two children checks connectivity and degree sums on their common bag, then rejects newly formed cycles. Because the bag contains O(w) vertices and all connections have finite combinatorial types, the number of states and transitions is a function of w only. Each valid global assignment selects exactly a directed simple s–t path; each such path gives a valid assignment. The factor at an edge-introduction node is the unique owner of that edge. The topology, admissible state tables and ownership are fixed through all weight updates. Positive weights are not required for the path construction.

One can alternatively use any exact existing width-w path DP interface. The algorithm below is generic for the stated factor tree, without assumptions about associativity of a global explicit hinge profile.

For minimax costs, choose at each local factor the minimum appropriate local contribution over its admissible local choices. The global objective for each assignment is the maximum of all selected local contributions. Thus ordinary DP messages are min–max (min chooses a feasible compatible assignment, max combines disjoint components). The identity for max over no selected costs is zero. The infinity convention covers incompatible states.

## 3. Partition the fixed factor tree into small clusters with constant boundary

Choose B>=1. We need a partition into connected factors (clusters) of size O(B) with at most three incident intercluster tree edges, and O(1+N/B) clusters. This can be constructed in linear time before any weight updates.

Here is an elementary proof. Root the degree-three tree at a leaf or subdivide at a root so that it has at most two children per node. Mark nodes whose rooted descendant subtree has size at least B. The marked nodes form a connected rooted subtree, unless the entire tree is smaller than B (make one cluster). A terminal of the marked subtree has its whole original subtree of size at least B and at most 2B-1, since its at most two children are unmarked. These terminal subtrees are mutually disjoint. Make each such subtree one cluster. Every marked branch node with two marked children is a singleton cluster; there are at most the number of marked terminal nodes minus one. The remaining marked nodes lie on unary marked chains. Associate each chain node with itself and its entire unmarked side subtree, if any; each item has <=B nodes. Greedily concatenate consecutive items into connected clusters by closing a cluster after it reaches at least B nodes (so size <=2B-1). A possible final leftover on each chain has size less than B. Each such unary cluster has at most a parent and child intercluster edge. The number of terminal, branch and leftover clusters is O(1+N/B), as branching count and number of unary chains are bounded by the disjoint terminal-subtree count. All full unary clusters have size >=B and are disjoint. Every original node is assigned once; so the number and size bounds follow, and all cluster boundaries are at most three ports. For fixed-width nice decomposition sizes hidden O_w are harmless (one can choose B over factor nodes instead of graph size).

Contract each cluster to a node of a macro tree. Because clusters are disjoint connected pieces of a tree, their quotient is again a tree. Its maximum degree is at most three, and it has M=O(1+N/B) nodes. Each physical edge owner lies in exactly one cluster. On a single-edge update, only its owner cluster's *local* tables need rebuilding; macro messages are recomputed at the next query.

## 4. Cluster tables and all marked-free local profiles in linear work

For cluster C, label its p<=3 boundary state ports, and let sigma denote a tuple of their possible values. There are at most S^3 tuples. Keep the following:
- D_C(sigma): the min bottleneck cost of any locally feasible assignment of C conditional on these fixed boundary states.
- For each physical edge e owned by C, b_{C,e}(sigma): min bottleneck over locally feasible assignments conditional on these boundary states and selecting e, *ignoring e's own weight* but counting every other selected edge. It equals infinity if no such assignment exists.

Boundary states constrain the local tables on boundary factors and do not themselves incur edge costs. A selection assignment on C can be infeasible globally; this is handled by macro messages later.

For each fixed sigma, D_C is computed by one bottom-up min–max tree DP on the cluster. All b_{C,e} for that sigma are computed in the same asymptotic work, not one DP per e. Compute directional min–max messages on every internal factor-tree edge of C (bottom-up followed by top-down). A message from u to v at shared state a is the best bottleneck cost of the u-side component of that internal edge conditional on a and the fixed exterior ports incident on that side. The recursion enumerates the constant local state/choice table at u, combines the local cost with incoming messages from its other neighbors by max and takes min over compatible possibilities. All messages in both directions are computed in O_S(|C|), since degree and table sizes are constant. To obtain b for a factor u owning e, inspect all incident-state tuples and local choices which take e, apply the fixed boundary conditions on any ports incident on u, and combine by max the already computed incoming messages from its internal neighbors, with local cost ZERO (edge e ignored). Then take min. Incoming messages do not include u or e, so this is precisely the local optimum with e selected and its weight removed. Its time is O_S(1) per owned edge. D_C can equivalently be obtained at any chosen cluster node using its ordinary local cost and all incoming messages. Thus all numerical table entries and marked-free profiles for a fixed tuple cost O_S(|C|), and all tuples cost O_S(|C|).

For each (C,sigma), discard infinite b records, and sort pairs (b_{C,e}(sigma),w_e) by their first coordinate. Store a prefix minimum of w_e and a static interval minimum tree on w_e+b_{C,e}(sigma). If a witness edge ID is desired, retain the attaining index in both aggregates. Ties of equal b need no special ordering; lower/upper bound searches will include all equal endpoints appropriately. The arrays enable the query
  L_C(sigma;x,D)
    = min_{e owned by C : max(x,b_{C,e}(sigma))<D}
          [w_e + max(x,b_{C,e}(sigma))]                  (2)
in O(log(B+2)) time.
If x>=D (including infinity), return infinity. Otherwise split finite sorted records into b<=x and x<b<D:
- b<=x contributes x + min w_e on the prefix;
- x<b<D contributes min(w_e+b) on the open interval.
Take the minimum; empty ranges contribute infinity. This uses ordinary numerical comparisons, not rounding.

Cluster table rebuild time is O_S(|C| log(B+2)) and space O_S(|C|). A singleton branch node owning no physical edge may have empty profile arrays, which pose no problem. Summing over all clusters gives O_S(N log(B+2)) preprocessing time and O_S(N) memory. A weight edit rebuilds exactly one cluster, of size O(B); all other clusters' tables remain valid. Their *external* messages change, but not their local tables. This is why no linear-size global envelope is maintained.

## 5. The global macro query

Every macro state assignment consists of port assignments on the intercluster tree edges, with neighboring port states agreeing. Ordinary min bottleneck of the selected global feasible set is computed by treating D_C(sigma) as a local min–max cost table at macro node C. The local optimal assignments in different clusters independently combine after port states agree. Therefore reroot min–max DP on the macro tree computes D of Section 1 in O_S(M). Again compute messages in both directions. If the graph has no feasible path, D=infinity and return infinity. If D=0, return zero.

For each cluster and sigma, define x_C(sigma) = min bottleneck of a feasible assignment of all nodes *outside* C conditional on the specified port states, excluding all costs owned by C. Upon deleting C, its incident macro edges lead to independent components. Consequently x_C(sigma) is simply the max of the incoming macro messages at the specified individual port state values. For no outside component, x_C=0. All such values are obtained in O_S(M).

Now fix one physical edge e owned by C. Its globally marked-free bottleneck B_e (Section 1) satisfies exactly
  B_e = min_{sigma} max(b_{C,e}(sigma), x_C(sigma)).       (3)

Proof: Any global feasible assignment selecting e decomposes into local and outside assignments with one common sigma. The bottleneck with e ignored is the max of the bottlenecks of these disjoint ownership regions, each at least their corresponding optimum. Conversely, finite locally optimal and outside-optimal assignments for that sigma concatenate to a global feasible assignment selecting e, and they share only the prescribed port states. This realizes their max. Minimize over all sigma. Existence of optima follows from the finite factor choices.

For each e with B_e<D there is some sigma attaining (3) with max(b,x)<D; and conversely any such tuple guarantees B_e<D. Since w_e is fixed, min over feasible (e,sigma) of w_e+max(b,x) is exactly min_{e:B_e<D}(w_e+B_e). Thus by (1) the exact query answer is:
  min(2D, min_C min_sigma L_C(sigma;x_C(sigma),D)).      (4)

Every term of the auxiliary minimum is genuinely an achievable Top-2 value: the global marked witness at that tuple has all non-e costs below D, so w_e>=D. There is no relaxation to a path which fails to contain e or whose larger edge was incorrectly ignored. Equal b or x to D are excluded, correctly accounted for by 2D.

Computing (4) requires O_S(M log(B+2)) time. Theorem 1 follows. Marked witnesses can be reconstructed if needed by storing local and macro backpointers or rerunning the relevant DPs, in O_S(N) time (the theorem's scalar query time does not include listing an entire path). This also works for undirected paths represented by the corresponding finite-state DP, and any fixed bounded-state feasible family as stated.

For TTSP specifically, this proof can be implemented even more simply using its binary series/parallel expression tree. Each expression node has a select bit. A selected series node selects both children; a selected parallel node selects exactly one; an unselected node selects neither. The root is selected. Leaves own edges. This is a two-state factor tree, so constants are tiny and the same cluster algorithm applies. An alternative direct view is that B_e for a leaf equals the max of all series-sibling bottlenecks along its rootward path; parallel ancestors impose no sibling cost. The general factor-tree proof subsumes this view and avoids a dynamic range-max or envelope data structure.

## 6. The exact k=2 OMv reduction

Primary reference for the conjecture: Henzinger, Krinninger, Nanongkai, Saranurak, "Unifying and Strengthening Hardness for Dynamic Problems via the Online Matrix-Vector Multiplication Conjecture," STOC 2015, https://arxiv.org/abs/1511.06773 ; author-hosted full text https://people.csail.mit.edu/virgi/6.s078/papers/omv.pdf, especially Theorem 2.2 (polynomial preprocessing allowed and rectangular gamma-OMv form). The result here is a new explicit reduction, not a claim that HKNS studied this objective.

Let M be an n x n Boolean matrix available for preprocessing. For an arriving Boolean vector v, output every Boolean row product (Mv)_i before seeing the next vector. The usual OMv conjecture and HKNS Theorem 2.2 imply that even with arbitrary polynomial matrix preprocessing, O(n^{3-delta}) total online time for n vectors, for any fixed delta>0, is impossible.

Construct an s–t directed TTSP graph with n parallel column branches indexed j. Each starts with one gate edge of weight 0 when v_j=1 and weight G=100n when v_j=0. After the gate, the branch is n internally disjoint parallel 2-edge directed paths indexed ell=1,...,n. The two weights of path ell in column j are:
  a_{ell,j} = 8n - 2ell - M_{ell,j},
  b_ell = 4ell.
All column branches join at a common vertex r. Append a single edge from r to t, whose weight is changed to x_i=4i when querying row i. There are Θ(n^2) vertices and edges, and no original edge is used in another branch. Every s–t path has exactly four edges: a gate, one two-edge choice, and the last selector. The graph is simple and acyclic by construction, and its underlying undirected graph has treewidth at most 2: the parallel and series composition is two-terminal series-parallel.

For an active column j, gate weight zero, and every path choice ell, the largest weight is a_{ell,j}, because 8n-2ell-M>=6n-1>=4n, and both b_ell and x_i are at most 4n. Thus its Top-2 value is
  a_{ell,j}+max(4ell,4i).
If ell=i this is
  8n+2i-M_{i,j}.                                       (5)
If ell<i, the value is 8n+2i + 2(i-ell) - M_{ell,j} >= 8n+2i+1.
If ell>i, the value is 8n+2i + 2(ell-i) - M_{ell,j} >= 8n+2i+1.
Hence the exact optimum of an active branch is its ell=i choice, and only that choice achieves (5). Disabled columns have gate G=100n, hence Top-2>=G>8n+2i regardless of their internal paths.

It follows that, including the case that all columns are disabled,
  OPT_2 < 8n+2i  iff  there exists j with v_j=1 and M_{i,j}=1.
The answer is precisely (Mv)_i. All graph weights are nonnegative integers bounded by 100n and can be manipulated in O(log N)-bit words.

For each of n online vectors, perform n gate-edge updates (or fewer if some gates do not change). For each row i, perform one selector-edge update and one scalar Top-2 query. There are O(n^2) updates and O(n^2) queries in total; matrix-dependent graph construction and hypothetical data structure preprocessing are polynomial in n. Since N=Θ(n^2), hypothetical update/query times O(N^{1/2-epsilon}) both give total online time O(n^{3-2epsilon}) up to input/output bookkeeping O(n^2). This contradicts HKNS under OMv. If randomized data structure guarantees per-operation correctness only, use independent repetitions and majority (or amplification appropriate to its correctness specification) with O(log n) factor so the polynomial-length simulation has error at most 1/3. If only amortized times are promised, total sequence time suffices for the same contradiction.

For every fixed k>=2, prepend k-2 forced edges of some weight H>100n, say 1000n. Each path must take them; its Top-k value is then exactly (k-2)H + its original Top-2 value. Thus subtract the known additive constant to solve the k=2 instance. The size increase is constant for fixed k; the graph remains TTSP of treewidth <=2. In particular this lower bound is not dependent on the earlier growing-k=Θ(sqrt N) reduction.

### Rectangular refinement

Use a p x q Boolean matrix, with p row choices per column and q columns. Replace n by p in all weight formulas. Graph size N=Θ(pq), preprocessing polynomial. Per vector, q gate updates, p selector updates, p scalar queries suffice. For p<=q, total time per vector is
  O(q U(N)+p Q(N)+p+q).
For fixed alpha in (0,1/2], take p=N^{alpha} and q=N^{1-alpha} up to constant factors/rounding; equivalently choose a fixed polynomial aspect ratio p=q^{alpha/(1-alpha)}. If U=O(N^{alpha-epsilon}) and Q=O(N^{1-alpha-epsilon}), then both qU and pQ are O(N^{1-epsilon}). The overhead p+q is also strongly sublinear in pq for fixed positive alpha and 1-alpha. This contradicts rectangular gamma-OMv with polynomial preprocessing (HKNS Theorem 2.2, choosing polynomially many vectors). It proves the tradeoff statement. The selector itself needs a weight update per row; when p>q this obstructs directly proving the symmetric tradeoff with slower updates than sqrt N.

### Relation to approximation and exact k=1

The Top-2 lower bound distinguishes objectives differing by ONE on a scale Θ(p). It does not rule out (1+epsilon) approximation for constant epsilon. Earlier independent dynamic multiplicative Top-k result with polylogarithmic update/query on TTSP is therefore consistent. For exact k=1, ordinary bottleneck min–max factor-tree DP can be maintained in polylogarithmic time using balanced contraction/rake-compress of the constant tables. Theorem 2 demonstrates a real change at k=2 under OMv.

## 7. Verification and literature status

Lightweight checks performed independently in JS:
- For 350 random TTSP expression trees with 2..13 leaves, arbitrary weights in [0,50], randomly chosen B in [1,5], and two subsequent random point updates per tree, the macro-boundary decomposition and formula (4) were checked against enumeration of all s–t path sets. Local tables in this check were built by enumerating compatible selection-bit assignments, not by the optimized reroot implementation. All 1,050 graph-state comparisons passed, including tied/zero weights, series and parallel nodes, and deep unbalanced shapes. This verifies the algebraic composition numerically, not a benchmark of the final optimized data structure.
- For n=1..18 and 70 random Boolean M,v pairs each, explicitly enumerated all n^2 candidate paths for each row, sorted their actual four edge weights, and compared the exact Top-2 threshold test with Boolean matrix-vector multiplication. All 11,970 row checks passed.

Literature screen (Dec 26, 2026): terms "dynamic 2-sum shortest path", "dynamic k-sum shortest path", and series-parallel largest-edge-sum variants surfaced classical static partial-sum optimization, but no exact dynamic matching square-root upper and lower result located in this pass. The static objective is not new: *The partial sum criterion for Steiner trees in graphs and shortest paths*, EJOR, https://www.sciencedirect.com/science/article/abs/pii/S0377221796001130 (its own abstract reports an O(|E|+n log n) static 2-sum shortest-path algorithm for an undirected fixed pair, and treats paths shorter than p by summing available edges). That source must be credited for the classical objective; the precise new contributions here are dynamic finite-state marked-free decomposition and the explicit OMv reduction. The named "top-k shortest paths" (enumerating k shortest different paths) and lexicographic bottleneck shortest paths are distinct problems and do not imply these results. Novelty beyond the targeted search is not asserted; manuscript is private. The OMv conjecture is used explicitly as a conditional premise, not assumed proven.

## 8. Practical interpretation

The two-state TTSP implementation is a clean OI-worthy dynamic problem: keep the decomposition tree, group connected clusters of size about sqrt N, per cluster hold a constant number of ordinary bottleneck tables and sorted marked-free records. A weight change rebuilds only one cluster; a query runs two small macro-tree DP scans and O(number of clusters) binary searches/range minima. All arithmetic is simple min, max, addition, comparison; no giant numerical domains, epsilon grids, explicit global profile, or heavy multidimensional geometric machinery. The lower-bound graph uses only one adjustable threshold and one gate per matrix column, showing why the exact objective remains genuinely difficult even for k=2 and four-edge paths. Upper and lower are tight in polynomial exponent for balanced update/query time (up to logarithms in the upper bound) assuming OMv.


## 9. Optional exact arbitrary-terminal queries

The square-root upper bound also supports a query specifying any ordered pair of distinct vertices s,t, rather than fixing the pair in preprocessing. This extension does not rely on adding query terminals to every bag. Use an empty-root nice tree decomposition of the fixed graph. Every vertex v has exactly one highest occurrence in the rooted tree of bags containing v (that set is connected), and therefore exactly one final forget event on the edge just above that occurrence. At that factor enforce the required final selected degree pair: a nonterminal is unused (0,0) or has (1,1); current source has (0,1), current sink (1,0). All other degree and connectivity transitions are independent of query terminals.

The underlying undirected selected-edge graph is maintained as a forest. Each factor tracks selected in- and out-degree (at most one) of every boundary vertex, and the partition of the incident selected bag vertices into connected components of the selected forest. An introduced edge is forbidden if it creates an undirected cycle or violates degree caps. A join of two edge-disjoint child forests intersects only at their common bag vertices. For each child connected component with at least two common bag vertices, replace it by any tree joining exactly those bag vertices; singleton boundary components need no edges. The union of the original child forests has a cycle iff the union of these replacement trees has a cycle, counting parallel edges distinctly. To see this, components of each child are trees; after deleting off-bag pendant parts and suppressing internal branches, all their connecting paths form a tree on the retained terminals with possible Steiner vertices. Replacing the tree by another tree on the same boundary set preserves which other child components it connects and the cycle rank of the union: if its boundary has r>=1 vertices, adding its tree to an existing graph increases edges minus vertices by r-1, and decreases component count by the number of connected components it merges; both depend only on the r shared vertices, not the internal tree. Equivalently union-find each replacement tree's edges and detect redundant joins. Thus the partition and degree tests at join exactly enforce acyclicity; the result partition is the connectivity of the merged bag vertices. Edges are distinct physical choices, so anti-parallel selected arcs that would constitute a directed 2-cycle produce an undirected multigraph cycle and are rejected.

When forgetting a vertex, check its final degree at that vertex's unique highest forget event, remove it from the bag partition, and retain connectivity among remaining vertices in its component. A component entirely disappearing from the bag may be discarded from the state: by tree decomposition connectivity, no future selected arc can attach to it, and its degree conditions and acyclicity have been checked (or were inherited). No global completed-path marker is required.

At the empty root, any feasible selected-set assignment is a disjoint union of directed simple paths, because the undirected selected graph has no cycle and every vertex has in/out-degree <=1. Every nonempty component has one initial vertex of degree (0,1) and one final vertex (1,0). All degree checks together permit exactly one such ordered pair, namely the queried s,t. Thus there is exactly one nonempty component and it is an s–t directed path. Conversely any directed simple s–t path satisfies the constraints. This constructs a fixed finite-state factor-tree interface for arbitrary terminals: the only terminal-dependent admissibility entries are at the two vertex forget factors (their flags tell which degree patterns are accepted).

Maintain tables normally with a fixed default terminal flag assignment, which may even mark every vertex ordinary (global feasible selection empty, but local tables remain valid). For a query (s,t), temporarily change the flags at their unique forget factors to source and sink; rebuild their at most two owner clusters using Section 4, run the ordinary macro query, and restore the changed flags/tables. These local modifications cost O_w(B log(B+2)); restoration costs the same. Scalar arbitrary-pair query time is therefore O_w((B+1+N/B)log(B+2)), weight update and preprocessing/space are unchanged. For B=Theta(sqrt N) this remains a square-root bound. If s=t and zero-edge paths are allowed, immediately return zero. The exact OMv lower bound applies already to fixed terminals and therefore applies as well to arbitrary-pair query version. The asymmetric tradeoff with B>sqrt N is not claimed for arbitrary-terminals since the query itself rebuilds clusters.

This extension is useful if topological queries vary, but not required by the main fixed-pair theorem. No shortest-path oracle with dynamically changing topology is implied.

