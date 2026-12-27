# Local exact dynamic arborescence and weight-split reoptimization

## Result and relationship to previous work

A rooted directed graph has arbitrary real arc costs. Maintain a minimum-cost spanning out-arborescence under single-arc weight changes, insertions, and deletions, on sequences in which the arborescence remains feasible. There is an exact data structure with O(m+n) space and the following adaptive amortized bound per update:

  O((p+1)(log^2(2n)+log(2m))),

where p is the number of element vertices settled in a specified truncated reverse Dijkstra search in the OLD graphic/partition matroid exchange graph. No explicit dense exchange graph is constructed. The number of changed tree arcs is at most p. Some updates require no search; the algorithm does not claim a sublinear WORST-CASE bound on p, which may be Theta(m+n). Scalar optimum queries take O(1); the actual change list is available after an update, and the entire maintained tree can be listed in O(n).

The arborescence problem and its optimum-dual representation are classical. Yilin Liu, "Exact minimum-cost arborescences under a single arc failure" (https://hexagonmath.org/pdf/2611.00665v1, November 2026) gives a static exact failure oracle via exchange cycles (Lemma 2.1), including a sparse exchange graph and dual potentials. His exchange-cycle lemma is our main combinatorial starting point, and his static result is not claimed as new here. The new part is a single-weight-change update of BOTH matroid weight-split prices from one REVERSE shortest prefix, including membership-changing pivot and further weight change, together with an implicit dynamic reverse-graph search based on sorted partition rows and a range-min link-cut tree. The abstract price lemma applies to any weighted common-basis problem for two matroids; the efficient local implementation specifically uses the graphic/partition structure.

We count exact real arithmetic, comparisons, and ordinary pointer/word operations. No integer scaling or bound on cost magnitude is required. Standard link-cut tree operations have logarithmic amortized complexity; their extra heap bookkeeping below adds a logarithmic factor. The bound assumes arcs have distinct identifiers and insertion/deletion of edges is within a fixed vertex set.

## 1. Weight splitting and the exchange graph

Let M1,M2 be matroids on ground set E (truncated to the same desired common-basis rank). Let B be a common basis, minimizing the sum of original weights c, and suppose we have a weight split c1+c2=c such that B independently minimizes c_i among all bases of M_i. Call this an optimum split.

Form the bipartite directed element exchange graph with vertices E, one side B and the other outside B. For a in B, e outside B:
* graphic-type arc a -> e exists if B-a+e is an M1 basis, with length c1(e)-c1(a);
* partition-type arc e -> a exists if B-a+e is an M2 basis, with length c2(e)-c2(a).

Every length is nonnegative. For selecting witness paths use an additional secondary coordinate 1 on each directed arc, and compare distances lexicographically (real cost, hop count). Every nonempty cycle is lexicographically positive. We use the primary coordinate alone for the price updates.

The usual matroid basis-exchange criterion says that if all M_i exchange differences along this graph are nonnegative, B is an individually optimal M_i basis for split cost c_i. One proof uses a bijection from any other basis J's outside elements to B minus J along valid single exchanges; it exists by the usual Hall argument on fundamental circuits, and summing the inequalities proves optimality.

### An initial split for rooted arborescence

Discard loops and arcs entering the fixed root r. M1 is the graphic matroid on the underlying undirected multigraph; M2 is the partition matroid with capacity one for each nonroot head. A common basis of size n-1 is exactly a rooted spanning arborescence.

A conventional Edmonds minimum-arborescence computation gives a laminar optimal dual y_S: costs obey
  c(e)>=sum_{S: e enters S} y_S,
where non-singleton y_S>=0, every chosen tree arc is tight, and for every non-singleton dual cluster S, T[S] is connected. Singleton prices may have either sign. Define p_v=sum_{S containing v} y_S and set
  c2(e)=p_head(e), c1(e)=c(e)-p_head(e).
All arcs of a given M2 row have equal c2 cost. For any non-tree e=(u,v), any tree arc a on the undirected T-path u-v lies in every dual set containing both u and v (because T[S] is connected). Tightness of a and nonnegative non-singleton multipliers show
  c1(e) >= -sum_{S containing both u,v} y_S
         >= -sum_{S containing both endpoints of a} y_S
          = c1(a).
Thus T is an MST under c1, and the split is optimum. This is the potential argument in Liu's Section 4 interpreted as a full weight split. It can be computed once from a conventional optimum and its contraction hierarchy.

## 2. The shortest cycle forcing either membership change

Fix any element z in E. Let tau_lex be the lexicographically shortest directed cycle through z in the exchange graph (infinity if none), and tau its primary cost. Then tau equals the minimum increase in original basis cost to change membership of z; a shortest cycle exchanges exactly its B-side vertices for exactly its outside-side vertices, gives such an optimum common basis, and minimizes the number of replacements subject to the optimum cost.

Liu's Lemma 2.1 states this for a deleted basis element. Here is the common proof, including a forced outside element. Write the cycle as t arcs from B to outside interleaved with t reverse arcs. Its vertices are distinct, since a shortest closed walk containing z can discard any positive cycle not needed for z. Each outside vertex is labeled by itself. For 0<eta<=1/t, define
  x=(1-t eta) 1_B + eta sum_{graphic arcs a->e on cycle} 1_(B-a+e).
Using the partition-type exchange pairs instead gives the same x, by the equality of head/tail multisets around the cycle. Hence x lies in both matroid base polytopes and by the common-basis polytope integrality theorem, is a convex combination of common-basis vectors.

The primary objective difference of x is eta times the cycle cost; its sum of coordinates outside B is eta t. If z in B, then x_z=1-eta, so exactly eta total convex-combination mass avoids z; if z outside B, x_z=eta, so exactly eta total mass contains z. All bases (including the remainder of the mass) have lex-nonnegative objective (cost diff, |J minus B|) by old optimality. Thus at least one membership-changing basis has lex objective no bigger than the cycle (using its second coordinate t, which is half the hop count).

Conversely, for any membership-changing common basis J, after contracting B intersect J, the fundamental-circuit exchange neighbors of a subset of J minus B span that subset, giving a bijection to B minus J in each matroid by Hall. The two bijections produce vertex-disjoint exchange cycles of total primary cost c(J)-c(B) and total t=|J minus B| outside vertices. Exactly one contains z. Other cycles have positive lex length, so the cycle containing z is no worse than the total. This proves equality at the optimum. In the first convex combination, every basis keeps B outside the chosen cycle and can add only outside vertices on the cycle, by coordinates equal to one or zero. A supported optimum for a shortest cycle must use exactly t outside vertices as otherwise its lex objective is strictly smaller, contradiction. Thus it is exactly the basis obtained by exchanging the entire cycle. This proves witness correctness and the minimum-change property.

## 3. Update the split from reverse shortest distances

We consider the only two nontrivial finite weight changes:
(1) decrease c(z) of an outside element z by delta>0;
(2) increase c(z) of a B element z by delta>0.
The other two directions preserve the old basis and are handled by simply changing c1(z).

Let d(x) be the primary-coordinate old shortest distance from x TO z in the exchange graph (infinity if unreachable). We compute via reverse Dijkstra. Set
  tau = min_{z->y} [length(z,y)+d(y)],
  sigma = min(delta,tau).
A shortest cycle through z is obtained by that closing arc and a shortest y->z path (with hop tie-break). Both tau and d use OLD costs/split.

First make only the cost change of magnitude sigma, entirely within c1(z). In case (1) this reduces all graphic arcs entering z by sigma. In case (2) it reduces all graphic arcs leaving z by sigma. Now define a vertex potential shift D:

  H(x)=max(0,sigma-d(x)), interpreting infinity as H=0.
  Case (1): D(x)=H(x) for x!=z and D(z)=0.
  Case (2): D(x)=H(x) for every x, hence D(z)=sigma.

After changing c1(z) by the initial magnitude, set
  c1_new(x)=c1_modified(x)-D(x),
  c2_new(x)=c2_old(x)+D(x).

Their sum has exactly the desired cost change of magnitude sigma. Both types of exchange arcs now have length old_length + D(tail)-D(head), minus sigma for the modified arcs.

For every ordinary arc x->y not involving the special handling at z, the reverse shortest inequality d(x)<=ell(x,y)+d(y) and ell>=0 give ell+D(x)-D(y)>=0. In case (1), a modified entering arc a->z has
  ell-sigma+D(a) >= 0
because d(a)<=ell(a,z). An unmodified outgoing arc z->y has
  ell-D(y) >=0
because ell+d(y)>=tau>=sigma. These cover all remaining arcs in case (1). In case (2), modified arc z->e has
  ell-sigma+sigma-D(e)=ell-D(e)>=0
by the same tau bound. Other arcs satisfy the ordinary reverse triangle inequality because D=H everywhere. Thus B independently minimizes both new split costs at the threshold sigma.

If delta<=tau, B remains optimal after the whole requested change, and this is the updated split. If delta>tau, then sigma=tau is finite. Take a lex-shortest cycle through z from Section 2. Along its path toward z every suffix is shortest (otherwise concatenate the first arc and a better suffix and discard cycles to obtain a shorter cycle through z). All prefix/suffix costs are nonnegative and bounded by tau. Direct substitution therefore shows every arc of this cycle is now tight (zero primary length): for internal arcs D(x)-D(y)=d(y)-d(x)=-ell; the first/last special arc also has zero reduced cost by the defining equality for tau. This remains true when tau=0.

Exchange all elements on this cycle to obtain B'. By Section 2 it is a common basis; by tightness it has exactly the same c1_new cost AND c2_new cost as B, so it is individually optimum for both split costs. It changed membership of z. Now apply the remaining delta-tau of the weight change to c1(z) only. In case (1), z is now selected and decreasing its cost preserves its optimum membership in M1; in case (2), z is now outside and increasing its cost preserves the M1 optimum. M2 optimum is unchanged. Hence B' and the resulting split are exact for the requested full change.

This is a dynamic certificate, not just a new tree: subsequent updates can use the same split invariant. No new full laminar dual is required. Only vertices with d(x)<sigma can have nonzero price shift D, except for the already known special z. This is why a local search prefix suffices.

## 4. A genuinely truncated reverse search

Use lex lengths (primary nonnegative cost, secondary hop 1). Start reverse Dijkstra at z. Until discovering tau<delta, no cycle of primary cost>=delta can trigger a pivot, so stop once the next tentative primary distance is at least delta. This also ensures every d<delta is known. When a candidate shortest cycle of primary cost<delta is found, reduce the cap to its lex length and stop once the minimum tentative lex distance is at least that cap. Any not-yet-seen closing arc has nonnegative primary length and hop 1, so cannot yield a better cycle. Every vertex of primary distance <sigma is settled before the stop. If the true tau is below delta, a witness closing vertex with distance at most tau (and lex shorter than its cycle) is necessarily reached before any vertex with lex distance >=the true shortest cycle. Therefore the actual number p of settled vertices is that of the local reverse prefix, not an unrelated earlier larger radius.

If z is outside B in the arborescence exchange graph, its only outgoing original arc is to the current tree arc b_v entering its head v; once b_v is settled we get tau from that arc. If z belongs to B, each settled outside edge e is tested for whether its fundamental undirected tree path contains z. When yes, the original outgoing arc z->e exists and gives a candidate tau_lex=d_lex(e)+ell_lex(z,e). Maintain the smallest such candidate. Store predecessor pointers in the reverse search, so the optimum cycle path is directly recovered. Every selected cycle vertex has been settled, hence its number of replacements is at most p.

If delta equals the shortest cycle primary cost, retaining the old basis is optimum and avoids any change; our strict pivot condition handles this directly.

## 5. Reverse graphic search without enumerating fundamental paths

For arborescences, a non-tree arc e=(u,v) has exactly one partition-arc outgoing to b_v in the original exchange graph, and graphic arcs incoming from every tree arc on the undirected path P_T(u,v). Thus reverse search has two kinds of relaxation:

A. Settled b_v -> all outside arcs with head v, length c2(e)-c2(b_v).
B. Settled e -> every tree atom a on P_T(u,v), length c1(e)-c1(a).

### A. Sorted deferred row relaxation

For each head v store a balanced BST of outside arcs entering v, keyed by (c2(e),arc id). During a search, the only possible reverse predecessor of an outside edge e is b_v. Once this row's tree vertex b_v settles, enumerate only its first still-unsettled outside edge, inserting one candidate in an outside minheap of size O(n) (one candidate per settled row). When that row candidate is popped as the smallest unsettled outside edge, advance its iterator to the next edge in the row and insert that next candidate with distance d(b_v)+c2(e)-c2(b_v). All unseen candidates in its row are no better than its pending candidate, since c2 is nondecreasing and the common hop increment is one. Thus the global minimum over row heads is exactly the Dijkstra minimum amongst outside vertices. No up-front scan of a high-indegree row is needed. If z itself is outside and was settled as the initial source, skip it when its own row reaches it; this is the only exceptional already-settled outside vertex because all other outside vertices have exactly one possible row predecessor.

The row data is not modified during a search. Afterward change only affected entries' keys (erase/insert) and the membership changes to B. This costs O(log(2m)) per affected outside edge.

### B. Pathwise min relaxations

Subdivide each current tree arc into an edge atom a with static real key c1(a); original vertex nodes are not candidate atoms. Use a link-cut tree for the current undirected tree. Each active (unsettled) candidate atom a stores a tentative quantity
  Y(a)=tentative primary distance(a)+c1(a),
with the corresponding secondary hop and predecessor, or infinity initially. Its actual tentative lex label is Y(a)-(c1(a),0). A settled e has reverse edges to every tree atom on P_T(u,v), so it applies the uniform path cap
  Y(a) <- min_lex(Y(a), K),
  K=(d_primary(e)+c1(e), d_hop(e)+1)
to all ACTIVE atoms on that path. Store witness e with the cap. This is exactly the desired simultaneous relaxation.

In an auxiliary splay subtree maintain:
* static maximum c1 over all candidate tree atoms, independent of search;
* active maximum c1 over its unsettled candidate atoms (minus infinity when none);
* minimum actual tentative lex label of its active atoms;
* a lazy minimum cap K and its predecessor witness (with ties resolved consistently).

A whole-subtree cap updates its aggregate minimum to
  min_lex(old_min, K-(active_max,0)),
and stores the minimum of old and new lazy cap. It also updates the node's own active local value. This is valid because the minimum of K-c1(a) over the active atoms is attained at maximum c1(a), with identical secondary hop. Stale tags propagate to children before ordinary rotations/descents. Settling an atom is a point operation making it inactive; no later path cap affects it until the next search. Vertex nodes never participate. Standard path expose/makeroot supports the uniform cap; the aggregate is commutative under path reversal.

Store one heap entry for every auxiliary splay root with finite active-subtree minimum. The auxiliary roots partition the physical node set, so the minimum of this heap is the global smallest tentative tree label. To extract, push tags while descending its aux tree by minimum label (compare left subtree, own value, right), then splay the chosen atom and mark it inactive. The monotone descent followed by splaying costs logarithmic amortized work, before heap bookkeeping.

### Global heap maintenance and cheap reset

In a splay operation remove the old aux-root key (if present), initialize/push its epoch and lazy data as usual, perform rotations with ordinary local aggregates, then insert the new root with its current key if finite. During a preferred-path splice in access, remove the affected x and attached-last aux-root keys before splicing and insert x's recomputed key and the detached-right new aux root (if any) afterward. The detached subtree's tags were propagated from x before the splice. Child aggregates and lazy tags remain correctly attached to their subtree members. Thus only O(1) heap updates per standard aux-root-changing operation/splice are needed. Alternatively updating on each rotation is still within the same amortized bound. The underlying link-cut access analysis gives O(log n) amortized rotations/splices/path operations; indexed heap updates cost O(log n) each. Global-min extraction and path caps are therefore O(log^2 n) amortized.

No O(n) initialization is needed at a new search. Increment a search epoch and reset the indexed heap logical length to zero (timestamp its per-node positions). Tentative labels of all atoms are now logically infinity and active flags true on current tree atoms. At the first touch of an auxiliary tree from an old epoch, assign a lazy CLEAR tag to its root: reset its min to infinity, its active max to the STATIC max, discard its old cap, and set own candidate active if applicable. Before descending/rotating, propagate CLEAR into children, using the same constant-time operation. Before joining auxiliary trees initialize either stale root. Standard lazy propagation ensures that an old visited tag never reaches the current search. Reversal and clearance commute with the commutative aggregates; static max is always kept accurate. Untouched old-epoch aux roots are logically at infinity and absent from the fresh heap. The heap positions use the same epoch mechanism, so no array scan is required. During post-search price updates and link/cuts no search labels need be maintained; clear them at the next epoch.

To test whether a settled e's path contains a distinguished tree source z, mark that one tree atom and add a Boolean OR mark to the standard splay aggregates. Its occurrence on the exposed path is read in O(1) after exposure; remove the point mark after the search. No static Euler tour rebuild is needed.

All predecessor/settled arrays for outside elements can likewise be timestamped. Tree lazy caps can remember the outside predecessor e; extracting an atom retrieves it. Lex hop count guarantees simple shortest paths and well-founded predecessor reconstruction. Every physical tree atom or outside candidate is settled once.

## 6. Completing one dynamic update and bounds

After the reverse prefix, compute D only for elements actually settled with distance<sigma (and the source exception in Section 3). Change c1,c2 on those elements:
* for a changed tree atom, update its static c1 in the link-cut tree;
* for a changed outside edge, update its BST row key c2;
* record the original cost adjustment of z.

If a cycle pivot is needed, its path gives the list of old tree atoms to delete and outside arcs to add. Cut the old atom links; link the added edge atoms between their endpoints. The resulting set is an undirected tree by Section 2's common-basis proof. Update b_v for each changed head and move each removed/added arc between its outside row and its tree membership. Then apply the remaining weight change of z as in Section 3. No graph-wide decomposition or dual rebuild is needed.

Every settled tree vertex causes at most one row-open operation and one tree extraction. Every settled outside vertex causes one path cap/expose, at most one row advance, and O(1) other work. Candidate cycle checks use the already exposed path. The number of price-adjusted elements is at most p+1; the pivot swaps at most p tree elements. Thus the total amortized update time is
  O((p+1)(log^2(2n)+log(2m))).
In particular if the old certificate breaks only on a small local reverse prefix, the update time depends on that prefix, not the total graph size. Space is O(m+n): edge records and prices, membership and row trees, link-cut atoms/vertex nodes (isolated outside edge atoms are optional), indexed aux-root heap, outside row-head heap and timestamped predecessor arrays.

We maintain the sum of original costs in the chosen common basis; a pivot's changes update it by its explicit lists. Thus scalar optimum query is O(1), or report the list of changed edges, or enumerate the whole T in O(n).

### Insertions, deletions, trivial directions, and feasibility

* Increasing an outside edge's cost or decreasing a selected tree edge's cost preserves its old membership optimum; adjust c1 alone. The split still certifies both matroid optima. No reverse search is needed.
* Delete an outside edge directly from its row/records. The old basis remains optimum and feasible.
* To insert a new arc e=(u,v) (v!=r, u!=v), use the current weight split and choose temporary c2(e)=c2(b_v) and temporary c1(e)=max_{a in P_T(u,v)} c1(a), read by a link-cut path maximum. The artificial total c0 makes the old tree an individually optimal basis for both matroids even with this added element. If the desired cost is >=c0, put the excess in c1(e), insert directly, no search. If the desired cost is lower, insert at c0 and apply the already proved outside-element decrease update.
* To delete a selected edge z, run reverse Dijkstra with unbounded delta until finding its shortest membership-changing cycle or exhausting reachability. If tau finite, apply the finite threshold pivot and then delete the now-outside element. This keeps exact optimum and optimum split on the surviving graph. If tau is infinite, Section 2 proves no surviving arborescence exists; report infeasibility. The dynamic continuation bound is stated on feasible sequences. Rebuilding on a later restoration of feasibility is a separate issue.

This extra sensitivity proof concerns independent or sequential updates to a maintained optimum. It is different from Liu's static preserver of all single-edge failure answers computed from one fixed initial basis: here we maintain an optimum *and* a weight split after each change, so the next change can use the same method without recomputing a global dual. In the worst case a reverse prefix can contain all O(m+n) element vertices, so this is an adaptive amortized theorem, not an unconditional polylogarithmic dynamic arborescence algorithm.


## 7. Sharper local implementation with top trees: worst-case logarithmic factor

The link-cut/global heap implementation in Section 5 is one way to realize the needed dynamic path cap. A cleaner alternative removes its extra logarithmic factor. Use the balanced dynamic top trees of Alstrup, Holm, de Lichtenberg, Thorup, "Maintaining Information in Fully Dynamic Trees with Top Trees" (https://arxiv.org/abs/cs/0310065, ACM TALG 2005), with O(log n) height and O(log n) worst-case link, cut, and expose updates by O(log n) local joins/splits. Use an edge leaf for each selected physical tree arc, so subdivision atoms are merely conceptual in this implementation.

A cluster's spine is the path between its two boundary vertices if it has two, otherwise empty. Partition its edge leaves into spine and off-spine parts. For each part maintain the static maximum c1, active maximum c1, and minimum actual tentative lex label. Store a lazy minimum cap K on the spine only. The whole cluster minimum is the minimum of the two part minima.

For two clusters joined in a standard top-tree merge, the parent spine consists of the whole spines of exactly the children on its boundary-to-boundary path. All other child spine leaves, as well as both child off-spine parts, belong to the parent's off-spine part. This follows from the cluster-boundary condition: entering/leaving a child from the parent spine occurs only through its two boundary vertices (including any externally exposed endpoint), so a nonempty traversal of the child spine is the entire spine. The aggregate maxima/minima are consequently recomputed in O(1) by choosing the contributing child parts. Before a split, push the parent's lazy spine cap to those children whose spines contributed. A spine cap changes its tentative minimum to min(old_min,K-(spine_active_max,0)), as previously, and composes by minimum with the previous cap. Off-spine labels are untouched by this operation.

After expose(u,v), the root spine is precisely P_T(u,v), so a uniform reverse-graphic relaxation is a single spine lazy cap. The global tentative minimum on tree atoms is always available at the root across both parts. Descend the balanced cluster hierarchy, pushing tags and comparing the two children's full minima, to locate a minimum leaf in O(log n) worst-case time; mark it inactive and pull affected ancestors. A marked distinguished-source edge has an OR marker aggregate on the spine, likewise read after exposure. A point update of c1 or membership in active candidates can push/pull along the O(log n)-height cluster path.

At the beginning of each search, the maintained tree has one top root. Apply a whole-cluster CLEAR tag to that root in O(1): reset both active maxima to their static counterparts, clear their minima to infinity, and erase old caps. Before later splitting a cleared parent, first push CLEAR to both children, then any new spine cap to contributing spines. This resets everything logically without an epoch scan. All cluster transformations preserve lazy history by the same push-before-split/merge invariant. No auxiliary global heap is needed. Between searches, cut/link and static updates can operate on old labels (which are discarded by the next CLEAR).

The sorted partition-row BST and row-head heap take O(log(2m)) worst-case per relevant candidate. Thus the local theorem strengthens to

  O((p+1) log(2(m+n))) WORST-CASE arithmetic/word time per update,

with linear space. The number of touched cluster nodes is O((p+1)log n), and p is the settled reverse-prefix count in the earlier theorem, not the potentially entire graph. This bound is adaptive, not a polylogarithmic worst-case claim independent of p.

### Simultaneous monotone split-price floors within a partition row

There is another useful observation independent of the top-tree implementation. For any outside element e of head v (other than the reverse-search source if outside), its only entering arc in the reverse graph is from b_v. Therefore
  d(e)= d(b_v) + c2(e)-c2(b_v).
Whenever d(b_v) finite, define K_v=sigma-d(b_v)+c2(b_v). The price adjustment for every outside e in that row is exactly
  c2_new(e) = max(c2_old(e), K_v).
If d(b_v) is infinite, no change is made. For an outside source z of head v, even its special D(z)=0 agrees with this floor: the outgoing original partition arc z->b_v gives a shortest-cycle total >=sigma, hence d(b_v)+c2(z)-c2(b_v)>=sigma, i.e. c2(z)>=K_v. Thus no exception to the row floor is required.

All row keys remain in their old nondecreasing order under a floor. One may maintain each row as a balanced implicit sequence tree of edge records ordered by numeric c2 (ties arbitrary). Split by searching the first key >=K_v; lazily assign K_v throughout the prefix; join it before the suffix. Point lookup/removal by edge node pointer with parent links and lazy-push, sorted insertion, and iterator successor all take O(log(2m)) worst-case. The original cost c(e) is stored separately, so c1(e)=c(e)-c2(e) is recovered when needed. This replaces all individual outside price-key updates by one prefix floor per relevant settled row. If d(b_v)>=sigma then K_v<=c2(b_v)<=every outside key, so that row has no floor effect.

This refinement is not needed for the local bound, but makes bulk rebuilds especially simple and avoids any sorting after a full shortest-path reoptimization.

## 8. A separate sub-sorting full-mode worst-case update algorithm

The split update lemma also yields a straightforward global reoptimization bound using fast nonnegative real SSSP. This algorithm may be run alone, maintaining only the current optimum T and its split-price arrays; it does not require the dynamic top tree and sorted row structures. Thus the following worst-case bound does not depend on an unproved linear-time initialization of a particular dynamic-tree implementation.

Use Liu's static Alon-Schieber tree-path set-union blocks (his Section 4, https://hexagonmath.org/pdf/2611.00665v1), now in the reverse direction. The O(n)-space scheme gives O(alpha(n)) query blocks per tree path and O(n) stored block gates. The blocks form a DAG with arcs to their two constituent sub-blocks, terminating at singleton original tree-edge atoms. An alternate scheme uses O(n log* n) blocks with constant query count. Build the structure for the OLD current tree at every update, and compute M_Q=max_{a in Q} c1(a) at every nonempty block by bottom-up recursion. Every block in the decomposition of P_T(u,v) consists of tree edges on that fundamental path.

The combined reverse exchange graph need not store the m outside vertices:
* for each outside e=(u,v), add an arc from its head-tree atom b_v to each nonempty query block Q of P_T(u,v), with primary cost
    c(e)-c2(b_v)-M_Q
  and secondary hop count 2, label e;
* a block Q has arcs to its sub-blocks R of primary cost M_Q-M_R, secondary hop 0; singleton blocks identify with or connect at zero cost to their physical tree atom.

Every primary cost is nonnegative: c2(e)>=c2(b_v) by partition optimality and c1(e)>=M_Q by graphic optimality. A path from b_v down to atom a via e's labeled arc realizes exactly the two original reverse exchange arcs b_v->e->a, with cost c2(e)-c2(b_v)+c1(e)-c1(a) and secondary hop 2. The block graph's walks project/lift to the corresponding exchange walks.

If the distinguished source z is a tree atom, start there. If z outside, introduce one additional source vertex with arcs to the query blocks of P_T(z), of cost c1(z)-M_Q, hop 1, label z. A shortest path that later visits z logically can omit the nonnegative cycle (strictly positive secondary hop), so this representation still gives the desired shortest distances to current tree atoms. Recover all outside distances by the unique row-predecessor formula in Section 7, with d(z)=0 if z is outside. Scan O(m) arcs to find the closing-cycle minimum (for an inside z, tree-path membership is a constant-time subtree cut test after one rooted DFS; for outside z there is one outgoing partition arc). Use the split update and pivot of Sections 2-3.

There is no need to make the SSSP black box accept infinitesimal/lex weights: first compute primary real distances, then in the tight-arc subgraph (arcs satisfying the primary distance equality) run a linear-time secondary integer shortest path computation with weights 0,1,2 (a three-bucket Dijkstra / 0-small-integer shortest path algorithm). The secondary distances and predecessors give minimum original exchange-hop choices. Zero-hop arcs occur only in the acyclic block-subset DAG, so a consistent predecessor tree can be recovered with no extra cost. Expand each labeled two-arc transition along its chosen block descent to retrieve the original exchange cycle. The outside-vertex distance formula applies to pairs (primary,secondary), adding (partition reduced length,1).

In the linear-size block scheme let A=O(n+m alpha(n)), N=O(n). In the constant-query scheme A=O(m+n log* n), N=O(n log* n). The graph may have parallel arcs; for a simple-graph SSSP implementation keeping the cheapest of any parallel arcs is possible by radix grouping endpoint IDs in O(A+N) word work, with ties by secondary length. Preserve the label of a chosen representative for witness recovery. Loops with irrelevant positive length may be discarded. Arc construction takes O(A+N). All split-price updates, tree swaps, next fixed-tree DFS, and original arc cost bookkeeping take O(m+n) arithmetic.

Duan et al., "A Faster Directed Single-Source Shortest Path Algorithm" (ICALP 2026, https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.ICALP.2026.81) give a deterministic algorithm for nonnegative real directed SSSP of time
  S(A,N)=O(A sqrt(log N)+sqrt(A N log N loglog N)).
Using this official result yields the full-mode exact dynamic update bound
  O(m+n+min(S(O(n+m alpha(n)),O(n)), S(O(m+n log* n),O(n log* n)))).
In particular for m=Theta(n) it is o(n log n). The later preprint "Fixed-Depth Bootstrapping for Directed Shortest Paths" (https://arxiv.org/abs/2611.36521) states the bound O(N+A sqrt(log N)(loglog N)^(1/4)); substituting that theorem gives the corresponding further improvement if one chooses to rely on that preprint.

The construction is deterministic and handles arbitrary real arc costs; the compressed graph has only nonnegative real primary weights because of the maintained split. The initial arborescence/dual can be computed conventionally. Each subsequent weight update or feasible deletion/insertion is exact and newly certifies the split. This is a worst-case sub-sorting reoptimization from one initial optimum on sparse graphs, not a claim of a sub-sorting algorithm for computing the first optimum from scratch.

### Hybrid implementation qualification

If one uses a dynamically maintainable balanced top-tree implementation that admits bottom-up O(n) initialization from an arbitrary tree (linear static top-tree construction is described, e.g., in ITU report 2001-4, Appendix A: https://en.itu.dk/-/media/EN/Research/About-ITU-Research/Technical-Reports/2001/ITU-TR-2001-4-pdf.pdf), then a local/full hybrid can additionally attain the minimum of the local-prefix time and the full-mode worst-case bound up to constants. Run the local search with an effort cap at the full-mode bound, before modifying actual split or tree. If it exceeds the cap, abandon the temporary labels and run full-mode reoptimization. All rows can be rebuilt in O(m) by the monotone price floors and the fact that each changed head loses/gains at most one tree arc: scan the old sorted row once, skip its newly selected element, insert the old selected arc into its correct sorted position, and build a balanced sequence tree linearly. Build the new top tree and static aggregates from scratch. This qualifies only when the chosen dynamic top-tree representation itself is linearly initializable; mere existence of a static cluster hierarchy would not prove that implementation detail. The separate global full-mode algorithm above needs no such qualification and the separate local algorithm in Section 7 remains valid regardless.


## 9. Optional reconstruction of a classical corner/laminar dual from any optimum split

The maintained weight split is already a compact certificate. If one also wants the traditional Edmonds dual sets, they can be recovered from tree-edge split costs without rerunning an arborescence optimizer.

Because B is minimum separately in each matroid, shift c1 by a common constant and c2 by its negative so that max_{a in T} c1(a)=0. Write h_a=-c1(a)>=0 for each tree edge. Let p_v=c2(b_v). For arbitrary e=(u,v) outside T, partition and graphic optimum give
  c(e)>=p_v+c1(e)>=p_v+max_{a on P_T(u,v)}c1(a)
       =p_v-min_{a on P_T(u,v)} h_a.
For a in T equality holds with h_a.

Build the connected-component hierarchy of the undirected tree when edges are added from highest h to lowest, merging an entire equal-height batch simultaneously. Give each internal cluster S a nonnegative weight y_S equal to its formation height minus its parent's formation height (root height zero; omit zero weights if desired). The total y_S over clusters containing both u and v is exactly min_{a on P_T(u,v)}h_a, the merge height of their least common cluster. Every cluster induces a connected tree subtree.

Temporarily allow clusters containing the graph root r. Define singleton price y_{v}=p_v-sum_{nonsingleton S containing v} y_S for every nonroot v. The inequality above says precisely
  c(e)>=sum_{S entered by e} y_S
with tree arcs tight, since singleton prices plus cluster prices containing the head equal p_v and common-cluster prices are subtracted.

To remove inadmissible nonsingleton root-containing sets, drop their y_S multipliers and simultaneously decrease each p_v of v in S by y_S. For an arc with both endpoints in S this changes neither its inequality RHS nor its slack; an arc entering S from outside loses y_S on the RHS and stays feasible; other arcs are unaffected. There is no chosen tree arc entering a connected subtree containing r from outside: a vertex's unique root path must lie inside such a subtree. Thus all tree arcs remain tight. Recompute singleton prices from the adjusted p values and the remaining clusters. Every remaining nonsingleton cluster is root-free, connected in T, and entered by exactly one T arc, so complementary slackness proves a valid optimum Edmonds cut dual. Singleton prices may be arbitrary real, as required by indegree equalities.

The hierarchy can be explicitly constructed in O(n log n) comparisons by sorting the n-1 tree heights and merging components; leaf prices and root-containing cluster removal take linear work on the hierarchy. This reconstruction is optional, not an O(n log n) hidden term in the local or full-mode update theorems: the split certificate, or checking the above tree-path max inequalities directly, suffices for subsequent updates. In particular a certificate is available in compact form even if explicit hierarchy heights would have to be sorted.

## 10. Independent small-instance numerical check

The mathematical weight-split/pivot mechanism was implemented separately using an explicit bipartite exchange graph and ordinary reverse lex Dijkstra, and compared against exhaustive enumeration of all rooted arborescences. On 150 random graphs with n=3..6 and 100 random single integer cost changes each (15,000 sequential updates, 4,492 actual membership-changing pivots), every resulting optimum value and tree feasibility matched brute force, and every graphic and partition exchange inequality for the updated split was nonnegative. This checks the price update/shortest cycle logic, not an empirical benchmark or implementation of the top-tree primitive.


## 11. Arbitrary batch changes in one incoming row: one pivot and one local reverse search

A stronger result holds when all changed arcs enter the same nonroot vertex v, including multiple cost changes and insertions/deletions. Let k be the number of arc records changed in that row. The entire batch admits at most ONE common-basis pivot, and our local dynamic top-tree implementation supports it in

  O((k+p+1) log(2(m+n))) worst-case arithmetic/word time,

where p is the size of a single (possibly negatively seeded) reverse shortest-path prefix defined below. Space stays linear. This is better than making k separate shortest-path changes; even if many arc costs reverse ordering, only one final row choice must be selected.

This theorem also holds at the abstract level for weight-split matroid intersection where M2 is a capacity-one partition matroid and the batch affects one block. The actual implicit top-tree implementation uses M1 graphic and is for arborescences.

### 11.1 Preparation

Let b=b_v be the currently selected tree arc entering v. Keep b for the moment even if it is scheduled to be deleted. Delete any other outside arcs in this row that are scheduled for deletion, preserving the old optimum and split. Add each new arc safely at artificial cost c1^safe(e)+c2(b), where c1^safe=max current c1 on its fundamental tree path (Section 6). This maintains the old split and basis optimum.

Make all desired finite cost changes in the row entirely in c2, leaving c1 fixed. Write r_e for the resulting c2(e) of each outside row arc, and r_b for the resulting c2(b). Each changed outside row key can be corrected in its ordered row data structure as an ordinary point remove+insert. At this stage B might no longer minimize the partition costs in row v; all other partition rows and graphic prices are still individually optimal. In the reverse exchange graph, the only arcs whose nonnegative property might now fail are the arcs

  b -> e     for outside elements e of row v,

of primary length s_e=r_e-r_b. This is essential: all changed exchange arcs share the SAME reverse tail b.

Suppress these outgoing arcs of b from the ordinary reverse graph. All remaining reverse arcs have their old nonnegative weights. Define d'(x) as the shortest distance using one of the seeds e at initial lex label (s_e,1) and then a path in the suppressed graph. Equivalently, start at b, take one changed-row outgoing arc, and never take such an arc again. b itself may be the endpoint of a returning path, but has no outgoing arcs in this search. Let tau be d'(b)'s primary cost, or infinity if no seeded path reaches b.

A multi-source Dijkstra with possibly negative initial distances is valid because all subsequent graph edges are nonnegative: subtract the smallest seed cost as a global offset, and it is exactly the usual nonnegative super-source initialization. The secondary hop count is still one per original exchange arc.

### 11.2 Exact price update if b is kept

If b is not scheduled for deletion, define sigma=max(0,-tau), interpreting sigma=0 when tau>=0 or infinity. Temporarily raise each outside row arc's cost (and c2) by sigma, while leaving b's cost unchanged. This raises every seed by sigma and shifts all finite seeded distances upward by exactly sigma, because the graph traversed after seeding has no changed row arcs. The minimum returning-cycle cost is now nonnegative.

Define a potential q:
  q(x)=min(0,d'(x)+sigma) for x!=b, and q(b)=0.
For unreachable x take q(x)=0.

Every remaining ordinary reverse arc x->y has nonnegative length ell, hence d'(y)<=d'(x)+ell for finite labels, and q(y)<=q(x)+ell (the min-with-zero truncation preserves this inequality). This also holds for arcs entering b because the returning distance is now nonnegative and q(b)=0. Every reintroduced changed-row reverse arc b->e has length s_e+sigma and satisfies q(e)<=s_e+sigma=q(b)+s_e+sigma, because the direct seed is a candidate distance.

Therefore define
  c1_new(x)=c1(x)+q(x),
  c2_new(x)=c2_temporary(x)-q(x).
For an original exchange arc x->y (the opposite orientation to the reverse graph), its new reduced length is old/temporary length +q(y)-q(x), which is nonnegative by the reverse inequality. All graphic and partition exchange inequalities hold, so B is individually optimum in both matroids for the temporary row costs.

If sigma=0, no temporary change was necessary, and B with this split is optimum for the actual desired batch. If sigma>0, the seeded shortest returning path to b has negative original total tau, hence temporary total tau+sigma=0. Together with its virtual first seed arc it forms a shortest lex exchange cycle through b. Its remaining path is a shortest seeded path in a nonnegative graph after initialization, with no repeated vertex (all ordinary arcs have positive secondary hop and nonnegative primary). Every prefix distance after the uniform shift lies at most zero because its final shifted value is zero and remaining arcs have nonnegative weights. Thus along the winning path q is exactly its shifted primary prefix distance, and every arc of the cycle is tight in the new split, including the seed arc.

In the full temporary exchange graph, every shortest simple cycle through b must take exactly one outgoing changed-row arc and thereafter stay in the suppressed graph until returning. Thus the chosen cycle is also shortest through b under the temporary costs, with minimum hop tie-break. Apply Section 2 to pivot on this cycle and obtain B'. The two split costs of the basis are preserved exactly because the cycle's exchange arcs are tight, so B' is independently optimum in both matroids for the temporary costs. In particular it selects a new outside element e* from row v (traversing the seed's arc in the original orientation on return).

Now undo the temporary raise: subtract sigma from c2 and total cost of EVERY element of the row that was outside BEFORE the pivot, including the newly selected e*. The old b is now outside but was not temporarily raised, so its cost is left unchanged. This operation preserves partition optimality of B': selected e* and all competing old-outside row elements decrease equally; the competing old b does not decrease. Graphic split prices are unchanged during the restoration. The restored sum of split prices equals the requested costs on every element. Hence B' and this updated split are exact for the whole desired row batch, using just one cycle pivot.

No other row ever needs a new selected element except as part of this one cycle.

### 11.3 A strictly local stopping rule

The negative-seeded reverse search need not compute all d' values. If b is kept, execute Dijkstra while the next minimum tentative PRIMARY coordinate is negative. If b settles with a negative value tau, stop immediately (using the lex tie-break ensures the winning cycle is minimum-hop). At that point all vertices with d'<tau were already settled; those with equal primary tau have q=0 after shift. The only nonzero price shifts are exactly vertices with d'<tau, so all are known. If no negative b is settled before the next tentative primary is nonnegative or the heap empties, then tau>=0 or infinity; sigma=0 and every nonzero q corresponds exactly to an already settled negative vertex. Hence the subset of settled labels always suffices for the price update. Neither numerical scale nor full graph scan is involved.

If all seeds are nonnegative initially, the old split with changed row c2 is already optimum, and the search is unnecessary.

### 11.4 The row-price updates reduce to monotone floors

For an outside e in a row w!=v, its unique possible reverse predecessor is still b_w, so
  d'(e)=d'(b_w)+c2(e)-c2(b_w).
Consequently after assigning q,
  c2_new(e)=max(c2_old(e), c2_old(b_w)-d'(b_w)-sigma),
where an unreachable b_w gives no change. If d'(b_w)+sigma>=0, there is no actual floor effect because every outside row key is initially >= its selected key. A tree atom b_w itself changes by -q(b_w) in c2 and by q(b_w) in c1.

For an outside edge e in the modified row v, its only reverse predecessor b has been suppressed, so d'(e) is exactly its own seed r_e-r_b (there are no other incoming arcs to e). Its FINAL c2 after the temporary raise, potential update, and eventual restoration is
  max(r_e,r_b-sigma).
The old b has q(b)=0 and remains at price r_b until its possible deletion. Thus the price update in the modified row is a simple floor after its k initial point modifications. This formula already includes the temporary raise/restoration algebraically: intermediate temporary costs need never be physically written to every row edge. In the case sigma>0 the new selected e* has final row key r_b-sigma, all other old-outside elements are at least that value, and old b is at r_b>=r_b-sigma.

In every other row the update is also a monotone floor on its old ordered keys; no sorting is needed. Apply those floors only to rows whose b_w has d'(b_w)+sigma<0, all of which were settled. c1 for outside elements is always the actual desired total cost minus the lazily represented c2 value. For tree elements, update their stored split and static top-tree c1 values individually if q!=0.

### 11.5 Deleting the old selected arc b

If b is scheduled for deletion, we must find the best returning cycle regardless of primary sign. Initially keep b with an arbitrary finite temporary r_b and run the same seeded reverse search until b is settled, even if its label is nonnegative. If it is unreachable, the shortest-cycle lemma applied after the safe insertions/outside deletions proves that no feasible basis avoiding b exists.

Otherwise let tau be its found real primary cost in this initial seeded search. Artificially increase r_b by tau+1 (this can be a decrease in arithmetic value if tau<-1; the only requirement is the stated offset). Since every seed was r_e-r_b, this shifts all seeds and d' values by -(tau+1); the new minimum returning-cycle cost is exactly -1. Now apply Sections 11.2 and 11.4 with sigma=1. The q potential for x becomes
  min(0, d'_initial(x)-tau).
This is computable from exactly the prefix already settled before b; all remaining nodes have no price adjustment. The resulting optimum necessarily pivots away from b (negative primary returning cycle after the artificial adjustment). Restore all previously outside row costs as above and delete the now-outside b; its artificial value is irrelevant. The final costs of all retained arcs are the requested actual values. This handles selected deletion in the same ONE reverse search.

For the kept-row update, the row floor threshold was r_b-sigma; for the forced deletion calculation it equals the original temporary r_b+tau. The other rows similarly use c2(b_w)-d'_initial(b_w)+tau. These are convenient direct formulas that avoid materializing artificial row offsets.

### 11.6 Local dynamic implementation and complexity

The reverse graph after suppressing b's outgoing arcs is exactly the old implicit reverse graph with one row disabled. Dijkstra's heap contains a pending sorted seed from the modified row (by r_e-r_b), in addition to the usual pending deferred outside candidate from each ordinarily settled head row. Process one seed at a time and advance its row iterator on pop. This is correct since all outside edges of v have only that direct seed as a path into them, and seeds are sorted; the suppressed b has no ordinary row expansion if reached.

For the remaining graph use the same top-tree path cap on every settled outside arc, and sorted deferred-row relaxation on every other settled tree element. All path lengths are the existing nonnegative graphic and unchanged partition prices; no negative edge is processed except the initial seed's label offset. The top-tree CLEAR, active candidate records, and lex predecessor logic are unchanged. The first selected b returning trace, or lack thereof before the cutoff, gives the stopping rules above.

Preprocessing k changed edges in the row (including safe insertions via one tree-path maximum query, outside deletions, and actual row-key point edits) uses O(k log(m+n)) worst-case. The p settled tree/outside vertices use O((p+1) log(m+n)) work as in Section 7. Price corrections use one O(log m) lazy prefix floor per relevant settled tree row plus the modified row, and point tree-price updates; cycle recourse is at most p and its cut/link/member moves are O(p log(m+n)). Restore costs via the algebraic row floor, with no individual pass over a large row. The final objective sum accounts for both changed input costs of selected edges and the explicit chosen cycle pivot. Overall the stated O((k+p+1)log(2(m+n))) worst-case local bound holds.

### 11.7 Separate global full-mode bound for row batches

For a large row where k log m is unattractive, one may separately use the plain-array full-mode algorithm of Section 8. After linear preprocessing of all row changes, use the reverse compressed basis/block graph with all labeled arcs out of b's row suppressed; add a new super-source linking to the path-query blocks of every old-outside element e of row v, with primary cost (s_e-s_min)+c1(e)-M_Q, original secondary hop 2, where s_min=min_e s_e. This arcs simulates the initial seed b->e followed by the first reverse graphic arc e->a, with a nonnegative combined primary cost. Thereafter all arcs are nonnegative, so the same fast real SSSP theorem applies. Restore the common s_min offset on the obtained distances, and recover distances to any outside e of row v from its direct seed; other outside distances by their unique head predecessor. The resulting split proof and pivot are those above. All array scans and costs are linear beyond construction of the path-block graph and SSSP. Thus the sub-sorting sparse worst-case update bound also applies to an entire row batch in this separate plain-array implementation. Maintaining a local row structure after full mode is possible by rebuilding the modified row (its arbitrary input perturbations may reorder keys); the full-only theorem does not include that sorting cost. No unrestricted many-row batch one-pivot claim is made.


## 12. Capacity-b partition-block changes: a valuated-matroid steepest-descent extension

We now generalize the one-head result to weighted common bases of a graphic matroid (possibly rank-truncated) and a partition matroid with arbitrary fixed capacities. The updated block A has rank b. A batch of k finite weight changes confined to A can be optimized using at most b strict row-membership-improving pivots, each chosen by a single nonnegative multi-source reverse search, together with one final no-improvement search. The true iteration count is at most the number of elements of the initial block selection missing from a nearest final optimum block selection.

With a dynamic spanning tree/forest for the graphic basis, and the sorted rows and top-tree path-cap mechanism of Sections 5 and 7, the local arithmetic bound is

  O((k+b+sum_i p_i) log(2(m+n)))

over the entire block update, where p_i counts settled element and hub vertices in the reverse prefix of iteration i, including the final no-improvement search. Space is O(n+m). This is a parameterized local bound, not a claim that b or the prefixes are always small. The number of weight edits in a block does not multiply the number of exchange searches. For b=1, Section 11's direct one-pivot proof is simpler.

The abstract weight-split and row-swap argument applies to arbitrary two matroids when the second is a partition matroid. The efficient compressed searches require the first to be graphic, or another matroid with an appropriate implicit exchange oracle. For a rooted arborescence the incoming partition capacities are of course all one; larger capacities describe more general graphic/partition common-basis optimization such as color-quota spanning trees, not ordinary out-arborescences.

### 12.1 Conditional optimum as a valuated matroid on the changed block

Let E=A disjoint_union R and fix all other partition capacities, totaling r-b, where r is the desired common-basis rank. Truncate M1 to rank r if required. Let P be the partition matroid on R, of rank r-b. For S subset A of cardinality b, define

  F(S) = min cost of an M1 basis J with J intersect A=S
         and J intersect R a basis of P,

with infinity if infeasible. All current weights (including the desired changed costs in A) are included.

F is a valuated matroid (with the min-cost convention). To see this, extend P^* from R to E by loops on A, and form the valuated matroid union of:
* M1 with its additive basis-cost valuation c;
* P^* with identically zero basis costs.

The total rank is r+(|R|-(r-b))=|R|+b, and it is attained because some feasible common basis exists: partition R union S as J union (R minus J), disjoint, where the latter is a P^* basis. Every union basis of the form R union S thus decomposes into an M1 basis of rank r and a P^* basis of its full rank, occupying only R; the R-part of the M1 basis is the complementary P basis. The valuated-union cost is exactly F(S). Contract all of R (an independent set, since contained in one such union basis) to obtain a rank-b valuated matroid on A with these values.

We use standard closure of valuated matroids under union and contraction; cf. Husic, Loho, Smith, Vegh, "On complete classes of valuated matroids", TheoretiCS, https://theoretics.episciences.org/14792/pdf (closure results in Section 3 and Appendix B), changing their max convention to min if necessary. For a valuated matroid, the steepest-descent algorithm which repeatedly takes a strictly improving single exchange minimizing the new objective terminates at a global minimum, and the number of iterations is the distance to a nearest optimum, |S minus S*|, at most b here. See Murota's discrete convex analysis and the exact real-valued M-convex steepest descent theorem in "Time Bounds of Basic Steepest Descent Algorithms for M-Convex Function Minimization and Related Problems", JORSJ 64 (2021), Theorem 2.3, https://www.jstage.jst.go.jp/article/jorsj/64/2/64_45/_pdf . Ties among steepest directions are allowed.

It remains to compute an exact steepest row exchange and maintain a price certificate after each such exchange.

### 12.2 Maintain conditional weight-split optimum

Assign the requested block-A cost changes to c2 only. Then the old B remains optimal individually for M1, and for the partition matroid with its block selection S=B intersect A fixed (other rows still free). Thus B is an exact optimum among all common bases with block selection S. The M1 exchange arc weights and all partition exchange weights outside A are nonnegative.

Suppress all partition arcs involving changed block A. In the remaining reverse exchange graph, seed every outside block element e in A minus S with initial primary distance c2(e) (hop zero or one consistently). All ordinary reverse arcs are nonnegative. Every selected block element f in S is a sink of this suppressed reverse graph, because its original reverse outgoing arcs were precisely the partition arcs to outside elements of A. Every outside block element e has no ordinary incoming reverse arc and thus its distance equals its seed.

Let d(x) denote primary seeded reverse distance, with infinity if unreachable. For each selected block f calculate candidate
  d(f)-c2(f).
Its minimum over f is tau. A path attaining it comes from some seeded outside e, and corresponds to an original exchange path f -> ... -> e avoiding all partition arcs in A, plus the closing partition arc e -> f; its total primary cost is tau.

For a fixed pair f,e, such a path gives the true minimum cost difference to change the block selection from S to S-f+e. We justify this rigorously after constructing the temporary split in the next part (one can also apply the shortest-cycle proof to the restricted matroid allowing only this pair swap and a temporary threshold shift). No claim that arbitrary negative cycles directly produce a common basis is needed.

### 12.3 Turn one multi-source search into a tight best swap

Let L=max_{f in S} c2(f); b=0 is trivial and omitted. Set sigma=max(0,-tau), with sigma=0 if tau>=0 or infinity. Temporarily raise the total cost AND c2 of all currently outside A elements by sigma, leaving their c1 unchanged. This adds sigma to all seeds, hence to all finite seeded distances; all ordinary paths in the suppressed graph stay unchanged.

Define a capped reverse potential
  phi(x)=min(d(x)+sigma,L) for x not in S (selected changed-block elements);
  phi(f)=c2(f) for f in S.
For unreachable x, the first expression equals L. Since each candidate d(f)-c2(f)>=tau>=-sigma, replacing the ordinary capped value min(d(f)+sigma,L) by c2(f) only decreases it. These selected f are sinks in the suppressed reverse graph, so this special replacement cannot violate any outgoing ordinary reverse constraint (there are none). It preserves all their incoming constraints. For all other ordinary nonnegative arcs x->y, d(y)<=d(x)+ell implies phi(y)<=phi(x)+ell by the monotone cap. For every restored temporary reverse partition arc f->e within A,
  phi(e)<=c2(e)+sigma
          =phi(f)+[c2(e)+sigma-c2(f)].
Thus phi is a feasible reverse potential on the FULL temporary exchange graph.

Use the globally shifted potential psi(x)=phi(x)-L<=0 to update
  c1_new(x)=c1(x)+psi(x),
  c2_new(x)=c2_temporary(x)-psi(x).
The shift by L cancels on every exchange arc and in the split sums, so the feasible-potential proof makes B independently optimum for both matroids under the temporary costs. Every selected block element now has c2=L. Every old-outside block element has temporary new c2=max(c2_old+sigma,L), because its seeded distance is exactly c2_old.

If tau>=0, no temporary raise was made, and the block is globally optimized: every full exchange arc nonnegative in the constructed split gives a globally optimum common basis, and the steepest-descent criterion agrees.

If tau<0, choose a lex-minimum-hop path for a steepest pair f*,e*. Its selected sink f* has d(f*)+sigma=c2(f*)<=L. Along the winning seeded path from e* to f* in the suppressed reverse graph, all ordinary primary edge lengths are nonnegative; prefix seeded distances are shortest and hence the shifted prefix values never exceed its endpoint c2(f*)<=L. Therefore the cap does not modify the path's primary values. The special sink potential equals this endpoint value. The restored closing partition arc of the cycle is also tight by direct substitution, so every exchange arc of the winning cycle is tight.

To ensure the entire cycle is a valid common-basis exchange, restrict M2's changed block so that S minus f* is forced, every outside-block element in A except e* is forbidden, and exactly one of {f*,e*} is chosen. B is still a common basis individually optimum under the temporary split in this restricted matroid pair. Its exchange graph has the same other-row partition arcs, and exactly one changed-block partition arc e*->f*. Cycles forcing the membership change of e*/f* are exactly the closing edge plus a path in the suppressed graph. The selected path is shortest for its specific starting seed e* and target f*: if another path for this fixed pair were cheaper (or equal cost with fewer hops), the multi-source lex shortest path would have preferred it. The winning cycle is thus a shortest cycle through f* in the restricted exchange graph. Section 2's cycle lemma ensures that exchanging all its vertices gives a valid common basis B', optimal for the forced new row choice under the temporary costs.

The winning move has original cost difference tau, and realizes the true minimum-cost basis with row S-f*+e*: difference in temporary vs actual cost is the same sigma for every basis of that forced row choice. For any other proposed f,e, its best path plus closing edge is a cycle in the full original-price conditional graph; the corresponding restricted common-basis argument with a threshold shift specific to that pair shows its optimum cost difference equals its shortest such path+edge. In more detail, since B is conditional optimum, all cycles not using a row arc have nonnegative cost; the restricted matroid allows only f/e, hence any simple cycle through that row arc is precisely a single suppressed path plus closing edge. Raise/lower the cost of e until the shortest such cycle is zero; existing unmodified cycles remain nonnegative. An appropriate feasible potential exists by the no-negative-cycle difference constraint criterion. Then the shortest-cycle convex-combination argument proves a basis achieving the threshold, and moving away from the threshold shifts every forced-e basis equally. This verifies the steepest-exchange oracle even for pairs not selected by the multi-source search.

B' has the same c1_new and c2_new temporary weights as B because every cycle arc is tight; hence it is individually optimum for both temporary matroids. Restore the desired costs by decreasing c2 and total costs of every previously outside block element by sigma, including newly selected e*. This need not preserve full partition optimality when b>1, since other retained selected elements did not receive the decrease. But it DOES preserve the conditional split for the new selected block S'=S-f*+e*: this block's partition constraints are again suppressed, all other rows unchanged, and graphic c1 unchanged. Thus the next iteration starts with its required invariant: B' is an optimum for the new fixed row selection S', and its remaining exchange costs are nonnegative.

Continue the steepest descent. The valuated-matroid result bounds the number of strict pivots by b. At the final nonimproving search the sigma=0 split is a full optimum split, ready for future updates in any block.

### 12.4 Local search prefix and monotone row floors

A multi-source reverse Dijkstra starts with arbitrary seeds c2(e); shifting all seeds by their common minimum makes ordinary Dijkstra applicable, as in Section 11. There is no need to compute all distances. Maintain the best discovered primary candidate tau_best (initially 0, updated on settled selected-block sink f by d(f)-c2(f)). A not-yet-settled selected f has d(f)>=the next pending primary minimum and c2(f)<=L. Thus stop once the next pending distance is at least L+tau_best. No unseen f can offer a smaller primary improvement. If tau_best=0, there is no strict improvement. If tau_best<0, it is the true minimum; ties are immaterial for the steepest direction across different pairs, and the selected path itself is lex minimum-hop by Dijkstra. All vertices whose d< L+tau_best are settled. Exactly these can have nonzero psi among non-special vertices, since phi=min(d+sigma,L). Values at equality have psi=0. The selected block sinks have separate known phi=c2(f) even if not settled.

In the updated block, after restoring sigma, the old-outside c2 row values become
  max(c2_old, L-sigma).
Selected block c2 values have been reset to L, and the newly selected e* (when improving) has price exactly L-sigma, because its shifted seed c2_old(e*)+sigma is at most c2(f*)<=L. All of these are simple monotone floors plus selected-point normalizations.

For every other partition block W, let C_W=max_{f currently selected in W} c2(f). Full conditional partition optimality gives c2(e)>=C_W for each outside e in W. In the reverse exchange graph factor its complete bipartite row arcs through a hub h_W:
* selected f -> h_W cost C_W-c2(f) (nonnegative, hop zero);
* h_W -> outside e cost c2(e)-C_W (nonnegative, hop one).
The sum is exactly the original partition reverse exchange weight. All outside e in W have unique ordinary row-hub predecessor, so d(e)=d(h_W)+c2(e)-C_W. Hence their new c2 prices under psi=phi-L are
  max(c2_old(e), C_W+L-d(h_W)-sigma).
If the hub is beyond the settled prefix, the floor has no effect. All such rows retain their old sorted order. Selected elements in other blocks are point-updated according to their settled d, or not at all when psi=0.

Maintain for each other block a selected-key BST (to know C_W) and sorted outside-key implicit sequence supporting floors as Section 7. During reverse search a settled selected f relaxes its ordinary hub (unless in the modified block, where it is a candidate sink); each hub may get several decreasing tentative labels, handled by an indexed heap or conventional stale-entry heap. On settlement, its outside candidates are deferred one at a time by the sorted row, exactly as before. Modified-block seeds are also deferred by their own sorted row. Thus outside and hub enumeration costs are proportional to settled prefix size plus one pending candidate per touched row. Each settled outside element does the same dynamic graphic fundamental-path cap. Restore actual prices through the lazy row floors; update tree static c1 values at affected selected vertices and link/cut the chosen cycle.

A useful aggregate bound: on the first iteration at most b selected elements of A need normalization to L. If b>1 and a pivot occurs, the b-1 retained selected elements have price L and only the newly selected element may have price L-sigma<L. Thus the next L is unchanged, and at most that ONE selected element requires normalization on the next iteration. For b=1 the only selected element is itself the max, so no extra normalization is needed. Across all iterations the number of selected-block-specific price point updates outside the settled prefixes is therefore O(b + number of pivots), not b^2. The selected-price BST can enumerate precisely the keys below its maximum.

With k initial edge-cost changes (c2 point changes), <=b improving searches plus the final one, and p_i settled vertices each, this gives O((k+b+sum_i p_i)log(2(m+n))) worst-case for the fixed-vertex graphic/partition structure. The p_i count includes hub vertices as well as element vertices and all cycle witnesses are in their prefixes (apart from the virtual closing arc). Each pivot's edge changes are O(p_i).

### 12.5 Full-mode compressed implementation and membership edits

The same argument can alternatively use a full multi-source reverse SSSP per iteration with the static tree-path blocks of Section 8. For an ordinary block, combine the nonnegative hub->e and graphic e->Q transitions into hub->Q of length c(e)-C_W-M_Q, carrying label e and hop one (the preceding selected-element->hub carries hop zero; add graphic-hop one to that combined length's secondary count, hence total two for the whole transition). For a changed-block seed e, a super-source arc to each query block Q has primary cost c2(e)-min_seed+c1(e)-M_Q, nonnegative, and graphic hop one. Distances to outside elements are recovered from the corresponding seed or hub formula; a selected changed-block element is a sink. Blocks' downward arcs telescope as previously. After the uniform seed shift, ordinary nonnegative real SSSP and a tight-arc secondary shortest search provide exact lex paths. Distances to forbidden/unreachable elements can be capped as in the proof.

If M1 is a rank-truncated graphic matroid and the chosen basis is only a forest rather than a full spanning tree, an outside edge joining two different basis components can exchange with EVERY basis edge (B+e is independent in the untruncated matroid, and all its size-r subsets are bases after truncation). Treat its fundamental path as a special all-atoms cap/query. A full-mode universal path block over all singleton atoms serves such queries, with max c1 and telescoping arcs in O(n) additional size. For local mode one can maintain a heap over root clusters of the basis-tree forest and apply a global cap by an additional forest-global lazy cap tag on all components, but that requires an extra implementation argument; the claimed local bound here is for a connected full graphic basis (or full rank componentwise, where cross-component original edges cannot occur). The abstract and full-mode rank-truncated theorem does not need the local forest-global extension.

Insertions into the modified block can be introduced first with safe c1=max fundamental exchange weight and c2=max current selected c2 in that block, keeping old B optimal; then give them their actual cost by the block update. Outside deletions can be performed before the batch. If selected elements are to be deleted, retain them artificially until after optimization with a penalty greater than any possible total-cost difference (e.g. assign each forbidden selected element a temporary total cost (2r+1)(1+max absolute kept cost)). If any basis avoiding them exists, every optimum of this temporary instance avoids them, because kept bases have absolute cost at most r times that max and any forbidden-selected basis has larger cost. Run the block optimization (still <=b swaps), report infeasibility if any forbidden element is retained, otherwise delete all now-outside forbidden elements. This is strongly polynomial arithmetic, not a cost-scaling loop; the global max can be maintained separately by a balanced tree if dynamic implementation requires it.


## 13. Local forest support for rank-truncated graphic matroids

The local implementation in Section 12.6 can indeed support forests and the all-atoms exchanges of a rank truncation with no extra logarithmic factor. Add a balanced binary outer aggregation tree with a leaf for each current component top-tree root. It stores, over ALL edge atoms in those components, static max c1, active max c1, and minimum tentative label. A uniform lazy cap K over the entire outer subtree updates min exactly as before using active max, and keeps a whole-subtree cap tag. At the start of a search, CLEAR at this one outer root logically resets every component's active/tentative state. This handles disconnected and isolated components without scanning.

Before performing an expose or point operation in one component, push outer tags along the O(log n)-height route to that component leaf, apply them to its current top-tree root, carry out the usual O(log n) top-tree operation, and update the outer leaf's root pointer and aggregates. A global minimum extraction descends the outer aggregation tree and then the selected component's top tree (O(log n) total). Link/cut changes only the affected component leaves; before merging/splitting push their pending global tags, then replace them with the new component roots. All these steps are worst-case logarithmic with ordinary balanced aggregation trees and worst-case top trees.

In a component top tree, support a whole-cluster lazy cap in addition to its spine-only cap. A whole cap updates BOTH spine and off-spine minima using their respective active maxima and pushes to both child clusters on split; a spine cap pushes only to child spines contributing to parent spine. The two minimum-cap operations commute and can be composed independently; CLEAR resets both and precedes later caps. This is enough to receive the outer tree's whole-component tags.

If a non-tree physical edge joins two different components of the current rank-r basis forest, its fundamental exchange circuit in the rank-r truncation comprises all selected edge atoms, because adding it produces an independent set of size r+1 in the untruncated graphic matroid. Reverse graphic relaxation from this edge is the same uniform K update on the entire outer root. A safe maximum c1 for introducing such an outside edge is the outer static global maximum. Connectivity tests and path exposures for same-component edges remain top-tree operations. The case r=0 is trivial (empty common basis). Thus the local capacity-b arbitrary partition-block update theorem covers the general rank-truncated graphic/partition common-basis problem, including disconnected basis forests, with the same stated bounds. No analogous implicit exchange implementation for arbitrary matroids is asserted.


## 14. Dynamic single-unit transfer of partition quotas

Another natural operation changes the desired partition counts rather than costs. In a weighted common-basis problem of graphic M1 and partition M2, suppose the current prescribed counts have an optimum basis B with optimum split. Remove one unit of quota from block A and add one unit to a different block C, keeping total basis rank fixed. There is an exact reoptimization using one local reverse multi-source Dijkstra prefix, or one full compressed nonnegative SSSP, and at most one pivot. Its updated common basis has a valid new weight split for the new quota vector. The local time is O((p+1)log(2(m+n))) worst-case, with linear space, using Sections 7,12,13. This includes blocks with zero initial or final quota. Infeasible requested quota vectors are reported; continued dynamics assumes a feasible state.

This addresses a natural colored weighted spanning-tree problem: prescribed exact numbers of chosen edges of each color, and an online operation transferring one unit between two color counts. No numerical scaling, recomputation of an entire quota-constrained spanning tree, or assumption of unique optimal costs is needed.

### 14.1 Exchange paths and an auxiliary laminar partition matroid

Write q_A>=1, q_C for the old counts. If there is no selected element in A or no outside element in C, the transfer is infeasible. Otherwise create an auxiliary laminar partition matroid M2^+ with constraints
  |I intersect A| <= q_A,
  |I intersect C| <= q_C+1,
  |I intersect (A union C)| <= q_A+q_C,
and the old capacities on all remaining blocks, keeping total basis rank r. Since A,C are disjoint subsets of their combined block, these are laminar matroid capacities. Any basis of size r obeys the old quotas in all other blocks and has combined count q_A+q_C, so its A,C counts are either the old pair or the requested new pair (q_A-1,q_C+1).

At the old B, this auxiliary matroid's exchange graph differs from the old partition exchange graph only by NEW arcs e_C->f_A, where e_C is an outside element of target block C and f_A a selected element of source block A (original orientation). Other block exchanges remain exactly the old same-block ones. In reverse orientation the new arcs go from these selected A elements to outside C elements.

Retain just the OLD reverse exchange graph, whose arc lengths are nonnegative under the maintained split. Seed every outside target-block C element e with primary distance c2(e), hop zero. The seed is a formal distance offset, not a physical edge in the old exchange graph. Let d0(x) be the minimum seed-plus-old-reverse-path length to x, with secondary original arc hop counts and infinity for unreachable vertices. For any selected source-block f in A define its closing candidate
  d0(f)-c2(f)
with secondary count of the path plus one for the new cross arc. Let tau_lex be minimum over those candidates including the hop tie-break, and tau its real coordinate.

A seeded path from outside C element e to selected A element f in the reverse graph, followed by a new reverse cross arc f->e, is exactly one cycle with one NEW partition exchange. Its primary length including the actual cross arc cost c2(e)-c2(f) is d0(f)-c2(f), i.e. the above candidate. A shortest path in the old reverse graph can be simple by nonnegative primary costs and positive secondary hop; the resulting cross cycle is therefore simple. If all candidates infinite, there is no cycle with one new cross arc. In particular there is no common basis of the requested new quota, by the converse exchange-bijection argument below.

### 14.2 Temporary price shift and tight cycle

Temporarily subtract tau from c2(e) and total cost for EVERY element e in target block C (selected and outside). This keeps all old same-block partition exchange lengths unchanged and all graphic lengths unchanged. Each new cross arc in the reverse graph now has cost c2_old(e)-tau-c2_old(f). Thus the least length of a cycle with one cross arc is zero. We construct a full feasible split for M2^+ at B, including any other cycles.

Let L=max selected c2 in source block A and define
  phi(x)=min(L,d0(x)-tau), phi(unreachable)=L,
  psi(x)=phi(x)-L <=0.
For all ordinary old reverse arcs, the shortest-path triangle law and nonnegative arc lengths imply phi(y)<=phi(x)+old_len(x,y). For a selected f in A, the minimum candidate property gives d0(f)-tau>=c2(f), and L>=c2(f), so phi(f)>=c2(f). For an outside e in C, the seed gives d0(e)<=c2(e), hence phi(e)<=c2(e)-tau. Therefore every new reverse cross arc f->e obeys
  phi(e)-phi(f) <= c2(e)-tau-c2(f),
its temporary cost.

Define the temporary new weight split
  c1_new(x)=c1_old(x)+psi(x),
  c2_new(x)=c2_temporary(x)-psi(x).
The sum is exactly the temporarily adjusted objective. An original-orientation exchange arc obtains new reduced length ell+psi(head)-psi(tail), which is nonnegative by the corresponding reverse-potential inequality. Hence B independently minimizes c1_new in M1 and c2_new in M2^+.

On the minimum candidate's lex-shortest path, each shifted prefix distance is at most its final shifted distance c2(f)<=L, because ordinary path arcs are nonnegative. The cap does not change those path labels. The start outside target e is a root seed of the chosen predecessor path, so its distance equals c2(e). At f the shifted distance equals c2(f). Consequently all original cycle arcs (including the new cross) are tight in the temporary split.

### 14.3 Whole cycle is exactly a valid quota transfer

Use the convex-combination technique from Section 2 (Liu's exchange-cycle lemma), now for one-cross cycles. Take the lex-shortest cycle with one NEW cross exchange, under the temporary costs. Its primary cost is zero. The chosen path from the global min over seeded candidates has the minimum hop among all such cycles because we preserve the lex tie-break over candidates.

Let t be the number of outside elements on this cycle. For 0<eta<=1/t, the usual exchange-basis averaging vector
  x=(1-t eta)1_B+eta sum_{graphic exchanges on cycle} 1_(B-a+e)
lies in the common-base polytope for M1 and M2^+. Indeed the two types of exchange produce identical vectors. This vector has C-count q_C+eta, because the cycle has one extra outside C element and one removed A element relative to its partition matching; every other pairing is within a block. In its convex decomposition into common bases, exactly eta total coefficient lies on bases with requested new quotas (all bases satisfy one of the two counts). Since B is global optimum at the temporary costs, the objective differences (cost, #outside) of all bases are lex nonnegative. Thus at least one new-quota basis has objective no greater than the chosen cycle's cost/hop pair.

Conversely any common basis J of the requested new quotas has a graphic exchange bijection to old B as usual (Hall). Its partition exchange bijection can explicitly use exactly ONE cross arc: in unchanged blocks pair removed and added elements within block; in A there is one excess removed element f, in C one excess added element e, pair that one e to that one f, and pair everything else within its original block. All these pairs are permitted single exchanges for M2^+. The two bijections give vertex-disjoint directed exchange cycles, exactly one containing the new cross arc. All remaining cycles are lex positive under the temporary optimum split. Thus the one-cross cycle is no worse than the basis's total objective difference, and strictly better if another cycle occurs. Since our chosen cycle was the lex-shortest with exactly one cross, the lower/upper bounds coincide. As in Section 2, support of the averaging vector forces the resulting optimum basis to swap precisely the entire selected cycle (all t outside elements, because t is the minimal lex secondary count). This proves both feasibility and exact optimum and does not assume that an arbitrary zero or negative exchange cycle may be pivoted.

Pivot that cycle to obtain B'. It has exactly the requested counts, and since every exchanged arc on the cycle is tight, it also separately minimizes the temporary c1_new and c2_new over M1 and M2^+ respectively. Restrict the partition matroid now to the desired new quota vector, which contains B' and only bases of M2^+. Restore the true original cost by adding tau back to c2 of EVERY target-block C element. Under the fixed new quotas this changes each partition-basis c2 objective by the same (q_C+1) tau, so B' stays individually optimal. Graphic costs stay unchanged. Thus B' and the restored split certify exact optimality for the requested new quotas.

### 14.4 Adaptive reverse prefix and dynamic implementation

Use the OLD nonnegative reverse exchange graph with row hubs from Section 12.4 for arbitrary capacities. Seed every outside target C edge at its current c2 value (shift all seeds by their common minimum for nonnegative super-source initialization if needed). Candidate source-block elements f in A are not sinks in the ordinary graph, unlike Section 12, and their outgoing ordinary arcs are processed as usual. When a selected f in A settles, update the best closing lex candidate (d0(f)-c2(f), hop(f)+1). For a lower bound on any closing candidate still unseen, if the next pending lex label is (d,h), use (d-L,h+1): primary because c2(f)<=L, secondary because every unvisited label is lex >=(d,h). Stop when this bound is lex no smaller than the best discovered candidate; if none is ever found, the request is infeasible. All vertices with primary d0 < L+tau have been settled by the stop, and those are exactly the vertices where psi=min(d0-tau,L)-L is nonzero. Equal primary distance gives psi zero even if some tie cases are processed to finalize the minimum-hop cycle. The selected source f and the cycle path witnesses are settled. No full prefix outside that radius is required.

Every outside vertex in a row W except C has the same unique reverse predecessor hub and deferred sorted enumeration as before, if the row currently has positive capacity. Let C_W=max_selected c2 for such a row. A target-row outside element, however, has TWO possibilities: its own seed, or its ordinary reverse row-hub arc. Both streams can be enumerated lazily in sorted c2 order, because each adds a uniform offset and hop count. Keep at most one pending head from each stream. If an element already settled is encountered (or popped as a stale pending head), skip it and advance that stream; every outside C element can be encountered at most twice, one per stream. Thus deferred Dijkstra still exposes the actual minimum label and has only O(p+1) heap/iterator work, including stale scans charged to settled elements. Rows of capacity zero have no ordinary hub; target C seeds are still available even in that case.

After restoring target cost, the final c2 of EVERY element is c2_old-psi. In an ordinary outside row W!=C, d0(e)=d0(h_W)+c2(e)-C_W, so this is a monotone floor
  c2_final(e)=max(c2_old(e), C_W+L+tau-d0(h_W)).
A capacity-zero non-target row is unreachable and needs no change.

For target C outside e,
  d0(e)=c2(e)+ min(0, d0(h_C)-C_C)
if its hub exists (the two streams); otherwise d0(e)=c2(e). Thus its price update is one uniform floor at threshold
  L+tau-min(0,d0(h_C)-C_C)
(with the min term zero when the hub does not exist). If the hub is not settled, its distance is at least K=L+tau. When K>=C_C the min term must be zero. When K<C_C, the unknown threshold is at most C_C, hence cannot change any outside row key (which is at least C_C). Consequently the needed price floors are computable from the local prefix alone. For each other row, if its hub is not settled, its floor threshold is at most C_W, also having no effect.

All selected element split-price changes are point adjustments for nonzero psi on the settled prefix. All outside changes are the sorted-row lazy floors just described. Use the same top-tree / outer-forest path cap on settled outside elements, retrieve the winning cycle predecessor path (with hub transitions expanded), and pivot/cut/link/row membership moves at most p elements. Decrement and increment the relevant two quota counters; create or retire a row hub if its capacity crosses zero.

The time is O((p+1)log(2(m+n))) worst-case for the maintained local structures. The separate static full-mode compressed-graph approach can use the same seeds with a nonnegative super-source offset and the global fast real SSSP of earlier sections, then bulk scan and restore the split arrays; the same sub-sorting sparse update upper bound applies. For a whole quota-vector change, a sequence of unit transfers gives a bound proportional to half the L1 quota change; a faster general multi-unit batch is not asserted.
