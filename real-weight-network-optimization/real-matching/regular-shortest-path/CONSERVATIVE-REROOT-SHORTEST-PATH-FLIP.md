# Reroot-and-flip shortest path operation on conservative undirected graphs

## Natural dynamic model

Initially undirected loopless G has real conservative costs c (every simple cycle nonnegative) and source s0. An operation selects a new source t in same connected component, chooses a shortest simple path P from current source s to t under current weights, flips the sign of every edge cost on P, and sets source=t. Query asks current shortest simple distance from current source to any vertex v. Ties may be arbitrary.

After a single original SSSP computation d0(v)=d_c(s0,v), all subsequent distance queries are simply

  d_current(s,v) = d0(v)-d0(s),

and the graph remains conservative after every operation. Thus source moves and scalar distance queries require O(1) numerical work if actual path/edge signs need not be output. Unreachable vertices outside the component remain unreachable; moves restricted reachable.

The relationship is a direct consequence of classical optimal T-join / conservative residual theory (Sebő and related work, e.g. Shortest paths in conservative graphs, Discrete Mathematics 2000, https://www.sciencedirect.com/science/article/pii/S0012365X0000128X). This is a natural dynamic-model corollary, not a new general SSSP breakthrough.

## Proof from T-joins

A T-join is an edge subset J whose odd-degree vertices are exactly the even-cardinality set T. Let F(T) be its minimum original c-cost, infinity if none. Symmetric difference of edge subsets corresponds to addition of odd-degree sets modulo2. For a fixed optimal T-join J define residual weights w_J(e)=-c(e) for e in J, and c(e) otherwise. Then for any edge subset Q,

  c(J triangle Q)-c(J)=w_J(Q).

Adding a simple cycle modulo2 preserves odd set T, so every simple cycle has w_J>=0 by optimality of J. Conversely if w_J conservative, J optimal: the symmetric difference with any other T-join is an even-degree subgraph, decomposable into simple edge-disjoint cycles, each residual nonnegative.

For vertices s,t, any edge subset with their two odd vertices decomposes into one simple s-t path plus edge-disjoint cycles. In conservative w_J its minimum cost equals d_{w_J}(s,t). Therefore

  F(T triangle {s,t})=F(T)+d_{w_J}(s,t).

Indeed every new T-join differs from J by such a subset, and toggling a residual shortest path attains the bound.

Initially J=empty is optimal for T=empty because original c conservative. After a sequence of operations, J is the symmetric difference of all selected paths (exactly the edges whose signs flipped an odd number of times); it is an optimal T-join with T={s0,s} (empty if s=s0), by induction and the formula above. Current weights are exactly w_J, hence conservative. Since original c conservative, F({s0,v})=d0(v) (the empty set cost0 for v=s0). Apply toggle formula with current s and request v:

  d_current(s,v)=F({s0,v})-F({s0,s})=d0(v)-d0(s).

This proves the assertion independent of which tied shortest paths were chosen. If s=t the update is empty and identity.

## Constructive path output

For arbitrary explicitly maintained J, one shortest current s-v path can be obtained from an original shortest s0-v path Q_v: the residual subgraph J triangle Q_v has two odd endpoints s,v and total residual cost d0(v)-d0(s). Decompose it into an s-v simple path plus cycles. Cycles residual nonnegative, and the path cannot beat the known distance, so all those cycles have zero residual cost. Remaining path is shortest. This may scan large J, and is not an output-sensitive guarantee for arbitrary externally chosen tie sequences.

If initial weights are nonnegative, choose a fixed ordinary shortest-path tree rooted at s0, and let Q_v be its tree path. Maintain the invariant J=Q_s by choosing the update path Q_s triangle Q_t, which is precisely the simple tree path from s to t. Its current residual cost is d0(t)-d0(s) as wanted; it is a shortest path by theorem, and toggling it gives J=Q_t. Thus there is a deterministic constructive implementation: initial Dijkstra + SPT, subsequent updates just change the stored current root; query weight sign of edge by ancestor/path membership in SPT, and output any chosen update/shortest path along the tree with O(length+log n) time (or O(length) after standard linear LCA setup). Off-tree edges never flip in this selected implementation, but scalar distances correct even when all original graph edges are considered.

General conservative c: if each original {s0,v}-join optimum is unique and no zero cycles, let Q_v be that unique shortest simple path. Then after any shortest update J=Q_s (since optimal T-join unique). Moreover Q_s triangle Q_t is exactly one simple s-t path: if also residual cycles occurred, taking just its residual shortest path would attain the same optimal join cost but yield a different optimum {s0,t}-join, contradiction. Therefore the chosen path output is the symmetric difference alone. One can enforce this situation while preserving primary shortest costs by lexicographically adding positive secondary integer edge weights (all original cycles then strictly positive in lex order; choose independent random integers from [1,poly(m,n)] and use the Isolation Lemma plus union bound over n original shortest path families for high-probability uniqueness). All selected residual lex-shortest paths remain primary-shortest, since primary is first coordinate; actual primary weights flipped as prescribed. Do not claim deterministic uniqueness at constant bit complexity from exponentially large symbolic powers; the random tie-breaking model or a supplied generic unique-path promise is sufficient.

Under that chosen tie rule, represent all original Q_v via one precomputed critical matching cycle witness tree of the sparse split graph (see DYNAMIC-CONSERVATIVE-UNDIRECTED-SSSP.md). An original path's incident edges at any vertex can be recovered by querying the designated target-root matching mates of its two split copies (constant number of O(log^2 n) mate queries; if a mate is a negative-edge gadget, follow its opposite gadget endpoint). The projected matching uses no extraneous cycles under strictly positive lex cycle weights: an added cycle could be deleted and replaced by zero internal pairs/gadget pairs, reducing cost. Thus queried incident edges are exactly those of Q_v. To output current shortest path Q_s triangle Q_t, at each visited original vertex get incident edges of each Q via these queries (each list size<=2), take local symmetric difference, follow its unique next edge (excluding predecessor). Result O((length+1) log^2 n), and update only stored source s. Membership/sign query for a given physical edge similarly O(log^2 n). This path-output result uses the matching representation's initial preprocessing and a canonical chosen perturbation, whereas distance identity needs neither uniqueness nor a specified tie policy.


