
# Nearlinear multi-resource path approximation in dense implicit piecewise-linear cost graphs

Private standalone theorem and reduction, Dec 26 2026. This is an application of our existing exact-price multi-budget path theorem A to a new input representation, not an unconditional new proof of theorem A. No public publication.

## 1. Statement

Let V have n labeled vertices. Each allowed directed original arc (i,j) has a vector of d+1 additive nonnegative real or integer weights w(i,j): d resources and one price. The graph may be complete offdiagonal. Cost matrices are given by their first row and first column, and a sparse list of all nonzero mixed second differences across their common supplied row/column orders. Row and column order can differ as long as each position is associated with its physical vertex label. A union-core record holds the position in the n-1 by n-1 mixed-difference grid and its d+1 dimensional vector. Let delta be the number of distinct positions. The individual signed mixed differences need not be Monge; their cumulative values and the row/column base reproduce every given arc weight. Optional allowed-column interval lists per row are charged by their list length t (for complete graph plus excluded self, t=O(n)).

There is a deterministic construction in O((d+1)(n+delta+t)log(n+2)) arithmetic/data operations of a directed graph H with O((n+delta+t)log(n+2)) nodes and arcs, with d+1 NONNEGATIVE additive weights on every expanded arc, such that:
* for every legal original arc i->j, some path from original i to original j with no other original vertices has exactly its weight vector;
* every expanded path segment between consecutive original vertices projects to a legal original arc with exactly its vector;
* for all original endpoints s,t, original path optimum under any given d budgets and price objective equals the expanded path optimum under the SAME budgets/price.

Consequently theorem A applied to H yields its usual price-exact, budget-(1+epsilon) enlarged guarantee on the original dense implicit graph, without enumerating n² arcs. Running time is the construction cost plus theorem A on N,M=O((n+delta+t)log n); e.g. if theorem A is (C/epsilon)^O(d) (M+N log N) polylog(nW,1/epsilon) in its bounded-integer version, the transferred bound is (C/epsilon)^O(d) (n+delta+t) polylog(nW,1/epsilon). Preserve the precise model assumptions of the invoked theorem. In particular this reduction introduces no numerical dependence beyond a polynomial-factor weight-range increase in the integer model, and no extra multiplicative approximation. It is useful when delta=O(n) or O(n log n), or more generally delta=o(n²).

## 2. Original matrices via sparse grid differences

Use position ranks i,j. Let
 Delta(r,c)=w(r+1,c+1)-w(r,c+1)-w(r+1,c)+w(r,c)
 (coordinatewise).
Define row vector R_i=w(i,1) and column vector S_j=w(1,j)-w(1,1).
Telescoping gives
 w(i,j)=R_i+S_j+sum_{r<i,c<j} Delta(r,c).
Only supplied union-core events Delta are nonzero. The representation is **not** low rank in general; rank can be n even with linear core (e.g. distances on a line).

Sweep rows in their supplied order. Maintain array X(j) for the cumulative core term of the current row. Initially all zero. On passing row boundary r, for every nonzero Delta(r,c), add its vector to suffix j>c. This creates exactly n row versions with O(delta) suffix updates.

## 3. Exact shared-path encoding

Represent all array versions by a standard path-copying persistent segment tree with lazy vector range-add tags; O(n+delta log n) created tree nodes. No propagation to old versions: when range update fully covers a copied node, add its event to that node's lazy tag; for partial updates copy the visited nodes and keep their old tags while changing pointers to updated children. Root-to-leaf inclusive tag sum at column j equals X(j) in that version. All stored version nodes are immutable.

Make every persistent node a vertex of H. For an internal node, its arcs to its two children each cost its own tag. A leaf vertex belonging to column j has an arc to common exit_j of cost its own tag. Thus a downward path from a version root to exit_j pays precisely that version's root-to-leaf tag sum. Sharing a persistent subtree causes no cost or correctness issue: the subtree encodes identical local tags/child pointers and a fixed rank interval; it cannot exit upward or enter a different version root. Every reachable leaf corresponds to one correct column within the entered subtree. No weighted shortcut between unrelated roots is introduced.

Install a private entry_i vertex for each original row/physical vertex i. Original i has one outgoing arc to entry_i of cost R_i. To authorize the legal columns, decompose their rank interval union (excluding physical self rank if needed) into the usual segment-tree canonical nodes in version i. For each such subroot x add entry_i->x with cost equal to the sum of tags of ancestors STRICTLY ABOVE x in version i. This is the part of full root-to-leaf path skipped by entering deeper. The original version-tree path visits O(log n) boundary nodes per interval while collecting this exact offset. For complete graph without self loop, legal columns are at most two intervals. If self is allowed, simply enter whole version root at cost zero. For independent orders, excluded self column is the inverse column position of the physical vertex, not necessarily rank i.

Every common exit_j has exactly one outgoing arc to corresponding original physical vertex j, with cost S_j. All other arcs are internal entry->tree->exit. The auxiliary subgraph is a DAG, so an uninterrupted path from one original vertex to the next necessarily traverses its own entry, a single legal version subroot, a descending path to one leaf, its matching column exit, then that original vertex. The cost is exactly
 R_i + ancestor tags + remaining downward tags + S_j = w(i,j).
Conversely, every legal (i,j) has its canonical subroot and downward path.

Therefore the graph has no extra original-vertex transitions and no missing legal transition; this remains true even when many arcs of different original edges share physical auxiliary gadget edges. Shared paths do NOT alter additive path cost: each traversal pays the tag of its own segment. We do not use or assume independent capacity on the shared gadgets or that a tree pays shared edges per original arc.

## 4. Nonnegative expanded weights with zero potentials at original terminals

The representation uses SIGNED mixed differences and column bases, so raw gadget-edge weights can be negative in any coordinate. We need a nonnegative-resource, nonnegative-price instance for theorem A. Ordinary feasible reweighting could change original budgets by an endpoint-dependent constant; we avoid that completely.

Fix any coordinate k, including price. For all original vertices set h_k(i)=0. Within the auxiliary DAG, let h_k(x) be the shortest partial path cost from ANY original vertex to x where the path enters once and visits no other original vertex. Initialize all original entry arcs from zero seeds and propagate through the DAG in topological order; exit-to-original arcs are not used to start another segment in this computation. Delete any auxiliary vertex inaccessible from all such entries (it participates in no legal original segment). This gives finite h_k for all remaining auxiliary nodes, and is O(|H|) time for this coordinate.

For every original-entry and internal auxiliary arc u->v, shortest DAG induction gives
 h_k(v) <= h_k(u)+w_k(u,v).
For an exit-original arc u->j, choose an attaining partial path to u from some original i. Adding u->j forms a legal complete original segment, hence its total coordinate value h_k(u)+w_k(u,j)=w_k(i,j)>=0, since each original LEGAL resource or price is nonnegative. But h_k(j)=0. Thus the same inequality holds on exit-original arcs too.

Define each expanded arc's new weight in this coordinate by
 w'_k(u,v)=w_k(u,v)+h_k(u)-h_k(v)>=0.
Do this independently for all d+1 coordinates. Different coordinates may use different attaining partial paths (irrelevant). They all have zero potentials at EVERY original vertex and satisfy their inequalities on the same shared DAG topology. For any path segment from original i to original j, the sum telescopes, so all coordinates are simultaneously unchanged:
 sum w'_k(edge) = old segment cost+h_k(i)-h_k(j)=w_k(i,j).
No original budget shift. The price objective also unchanged exactly, so no issue from scaling epsilon after a change of potential.

If original weights have bit-bounded integers and condensed data computed from them, mixed differences/base entries have magnitude O(W), and a gadget path/potential sums a polynomial number of such vectors in n (delta<=n²). Hence all new integer coordinate magnitudes are bounded by W times a polynomial in n. The bit-length changes by O(log n), within the original theorem A's polylog(nW) factors. For exact arbitrary reals the construction uses only additions, subtractions and comparisons as appropriate.

## 5. Path projection and theorem A

Expand every arc of an original feasible s-t path to its legal gadget realization. This may be a walk if auxiliary persistent nodes are revisited in different segments. Since all expanded weights are nonnegative in every coordinate, loop-erasing it produces an expanded simple path that does not increase ANY budget use or price. Therefore expanded optimum under the original budgets is <= original optimum.

Conversely, a path in H from original s to original t uniquely splits at its appearances of original vertices. By Sec3 and Sec4 each segment is a legal original arc and carries the exact vector. It projects to an original walk with identical summed resource uses and price. Removing any original-vertex repeated cycles cannot increase any coordinate or price since all original legal edges nonnegative. This yields a legal original path. Consequently original optimum <= expanded optimum, proving equality for each arbitrary resource-budget vector.

For the result of an approximate budget solver, the same projection and optional cycle erasure preserves price <= exact-budget expanded optimum = exact-budget original optimum, and each resource <=(1+epsilon) original budget. This applies to theorem A's exact price and simultaneous budgets without modifying its guarantee.

We emphasize the model is ADDITIVE resources per original edge. A symmetric norm of the LIST of individual edge weights generally is not invariant under splitting an original edge into auxiliary edges; no automatic transfer to that edge-list MinNorm model is claimed by this reduction.

## 6. Concrete naturally sparse families (not merely a representation promise)

### A. Piecewise-linear displacement tariffs
Let each city/vertex v have a position x_v on a line. More generally two physical ordering coordinates a_i,b_j for origin/destination, each nondecreasing in its respective supplied order. For each resource or price choose a piecewise-linear function phi_k with K_k breakpoints, and nonnegative legal edge values
 w_k(i,j)=alpha_{k,i}+beta_{k,j}+phi_k(a_i-b_j).
This represents asymmetric travel tariffs, fuel/time/price rates changing after distance thresholds, per-origin fees and per-destination fees, etc. Coordinates a,b orders must be common across dimensions (functions and fees may differ). The price and resources need not all be convex. Assuming the resulting legal edge values nonnegative, prior reduction applies.

Every continuous piecewise-linear function is affine plus sum of K_k hinge functions gamma*max(0,a_i-b_j-tau). Affine terms are row/column separable, core empty. For one hinge, its mixed difference can be nonzero only if the intervals [a_i,a_{i+1}] and [b_j+tau,b_{j+1}+tau] have a positive-length overlap. More precisely Delta=-gamma times overlap length: the difference along a is gamma times length of a interval to the right of b+tau; subtract at b_j,b_{j+1}. For two ordered interval partitions with disjoint interiors within each list, the number of positive-length overlaps is O(n) (two-pointer sweep; zero length intervals ignored). Thus each breakpoint produces O(n) core positions computable by linear sweep and values by exact arithmetic. Total union-core delta=O(n sum_k K_k) and can be assembled by sorting/merging lists; first row/column O(n sum K) straightforward. Constant number of breakpoints per fixed resource gives linear core (for d variable, O(d n) if each K=O(1)). Functions with O(log n) breakpoints give O(n log n) core per dimension. Same hinge support is a monotone chain of overlapping cells, so the optional chain-emulator variant can further attain linear graph size for constant total number of distinct breakpoints.

Special cases: w_k(i,j)=alpha_i+beta_j+c_k|x_i-x_j|, directional mileage/toll w_k=alpha_i+beta_j+c_k(x_j-x_i)_+, piecewise-linear total-trip cost with multiple rate thresholds. Nonnegative coefficients are sufficient but not necessary if actual legal costs stay nonnegative. Distance matrices on the line typically have full ordinary rank despite O(n) mixed core, so this is not a trivial low-rank assumption.

A different line resource family: underlying cumulative resource F_k along a corridor, nondecreasing with physical position. Travel resource |F_k(x_i)-F_k(x_j)| plus handling fees. With x-order fixed across dimensions, each weighted absolute difference core O(n) (for a=b physical sorted locations, only adjacent interval overlaps on core diagonal). Arbitrary per-segment rates yield arbitrary real weights without expanding the corridor intersections.

### B. Overlap of non-nested intervals
Let vertices be intervals [l_v,r_v] with both endpoint orders nondecreasing in the same supplied rank (proper/non-nested order; ties okay). Resource or penalty depending on
 len([l_i,r_i] intersection [l_j,r_j])
 = (r_i-l_j)_+ - (l_i-l_j)_+ - (r_i-r_j)_+ + (l_i-r_j)_+.
Each of the four hinges has O(n) mixed core by the same overlapping-interval argument. Linear combinations with row/column fees, nonnegative final values, and piecewise-linear displacement functions on endpoints also have O(n) union core per constant number of hinge terms. This models interaction/travel compatibility depending on overlap lengths rather than purely point distance. Arbitrary nested intervals do not automatically share a common endpoint order; no O(n) core guarantee there.

### C. Piecewise rectangular tariff zones
For each coordinate additive surcharge supported on rank rectangle [a,b]×[c,d], the mixed core has at most four nonzero corner positions. A sum of K such rectangular condition charges plus arbitrary row/column fees therefore has union core O(sum K). This represents dense trips with geographic origin-destination policy rectangles or segmented tariff tables. Signs arbitrary as long as resulting actual resources and prices are nonnegative. Rectangles can be specified directly without ever materializing the dense matrix.

## 7. Further caveats and applications
The exact shared-path encoding also preserves directed shortest paths and negative cycles before potential transformation, arbitrary vertex deletions of original vertices, and ordinary row/column cost updates through single entry/exit charge arcs. For mean cycle set one unit transit per original-entry edge and zero on all other gadget edges; cycles project to closed walks and preserve ratio. If both cost and positive transit matrices have sparse joint core, encode them jointly; transit coordinate can use the zero-terminal feasibility potential when original transit nonnegative, preserving all cycle totals. Arbitrary real transit exact optimization still requires a suitable min-ratio algorithm.

In an acyclic bipartite source/target variant, uncapacitated transshipment (flow amount times each path cost) is likewise preserved because flow decomposes into legal source-target paths; matching with unit margins needs no independent per-pair cap. However shared gadget edges do NOT preserve arbitrary independent original-edge finite capacities, individual-edge failures, or original per-arc arborescence cost when sharing would pay an edge only once. No such claims. Prior unit-Monge distance emulator graphs are related and must be cited in novelty discussion; this note focuses on signed multidimensional mixed differences and the exact zero-endpoint-potential transfer.

