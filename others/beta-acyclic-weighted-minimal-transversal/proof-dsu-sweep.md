# Quadratic-incidence-time weighted minimal transversal optimization on beta-acyclic hypergraphs

Research supplement, 26 December 2026, to proof-canonical-decomposition.md. Uses the positive private-edge recurrence and its canonical component lemma (B).

## Theorem

Let a beta-acyclic hypergraph have n nonisolated vertices, p nonempty hyperedges and incidence size L. Given arbitrary real vertex weights, a maximum-weight inclusion-minimal transversal can be constructed deterministically in O(L^2 alpha(n+p)) arithmetic/comparison time and O(L^2) space. Here alpha denotes the inverse Ackermann factor of ordinary disjoint-set union, and the beta-elimination order need not be supplied. Trivial infeasible empty hyperedges and an empty family are handled separately. In particular, for a strongly chordal graph of n vertices and m edges, its maximum-weight upper clique transversal can be constructed in O((n+m)^2 alpha(n+m)) time. The proof does not assume integral or bounded weights.

The previous direct positive recurrence would evaluate O(np) canonical states independently, trying up to p witnesses per state, at O(np^2L) cost. Instead, the same states are evaluated by incremental DSU sweeps over the hyperedge order, sharing all states with the same selected vertex / candidate witness. Since each original incidence (x,g) induces only one sweep, the total is quadratic in the incidence size.

## 1. Recall the canonical states

Fix a beta-elimination order on vertices, and the corresponding colexicographic order on original hyperedges (greatest vertex of symmetric difference in the larger edge, as in Capelli LICS17). Let H^x_e be the edge family connected to e by an incidence walk through shared vertices <=x and original edges <=_H e. Write Opt(x,e) for the maximum weight of a minimal transversal of H^x_e restricted to [<=x], with -infinity for infeasibility. The main proof shows:

- Exclude x: retain every edge of H^x_e, restrict allowable vertices to S=[<x], decompose into incidence components.
- Select x with private original edge g containing x and belonging to H^x_e: remove every edge containing x, restrict remaining allowable vertices to S=[<x] minus g, and decompose.
- An edge with no allowable vertices makes the branch infeasible. Otherwise for each nonempty residual component K, put z equal to its largest allowed vertex and f equal to its largest original edge. The component is exactly H^z_f with allowed vertices [<=z] (Lemma (B) in the main proof). Its optimum is Opt(z,f), with z<x. Sum the component optima, adding w(x) in the select branch. Maximize over branches.

The lemma depends for the select branch on g being an original hyperedge containing x and every remaining edge not containing x; membership g in the particular current component is needed only for the validity of selecting it as an actual private witness, not for the canonical decomposition proof. Inspect its proof: the tail-nesting argument at any forbidden r uses only r in g and x in g, while r in a residual edge lacking x. The rest of the proof uses canonicality H^x_e of the original component and the omission of x from residual edges. This observation permits computing all residual components even before g is inserted in a sweep; only the output evaluation for a chosen-g branch checks membership of g.

## 2. One sweep for fixed x and witness option

Process vertex x in increasing beta order; all values Opt(z,f) for z<x and all f are already known. Run one sweep for omitting x, and one sweep for each incident edge g containing x. For a fixed option, set S=[<x] in the omit case or S=[<x] minus g in the select case. A residual edge is any edge in the omit case, and an edge not containing x in the select case.

Insert original hyperedges in increasing colexicographic order. Maintain two separate disjoint-set union structures on already inserted original hyperedge identities.

P (parent): insert all original edges. Two edges are united whenever they share a vertex <=x. We implement this by keeping the first inserted incident edge anchor for each original vertex <=x, and on inserting edge h union its identity with each existing anchor for vertices of h at most x, creating an anchor when necessary. After processing e, its P component is exactly H^x_e: it is the collection of inserted edges connected to e through eligible vertices <=x. Other P components also have the canonical form H^x_{e'} where e' is the largest edge in that component, because the entire component lies in the prefix <=e' and any edge reachable by such a prefix walk was inserted and is in the same P component.

D (descendant): insert only residual edges with nonempty restriction h intersect S. Union whenever sharing a vertex in S, using separate first incident anchors for these allowed vertices. When a residual edge has empty restriction, instead mark an infeasibility contribution attached to its P component. Every D component lies entirely inside a single P component, since S subset [<=x] and D edges are P edges. Each D component stores the largest allowed vertex z and largest original edge f in that component; on union update both by maxima. Its associated contribution is the precomputed Opt(z,f). At the end of every insertion step, Lemma (B) ensures this value is exactly the optimum of the current residual component.

Each P component maintains two quantities: the sum of finite D contributions therein, and the number of infeasibility contributions. These latter include residual edges whose restriction is empty and D components whose Opt(z,f) equals -infinity. A pair of such quantities is easy to add on union of P components. The value represented by the component is the finite sum if the infeasibility count is zero, and -infinity otherwise.

### Updating the aggregates

When inserting each original edge h, first create a singleton P component with zero aggregate and perform all its P unions via vertices <=x. Each P union adds the old two pairs of aggregates; this is valid so far because present D components may remain separate even after their parent P components are joined. At this point all P connections induced by h are made.

If h is not a residual edge, there is no D work. If residual but h intersect S empty, increment the infeasibility count of the P root containing h. Otherwise create a singleton D component with z=max(h intersect S) and f=h. Add its contribution Opt(z,f) (or one infeasibility unit) to the P root containing h. For every u in h intersect S, perform the appropriate D union with the first residual incident edge anchor at u. Before a successful D union, subtract the old two component contributions from their common P root, update the D maxima z and f, then add the new contribution Opt(z,f), or an infeasibility unit. Both components have the same current P root because the P unions were completed first and S subset [<=x]. This preserves the P aggregate invariant by elementary bookkeeping.

During the sequence of D unions for one newly inserted edge, a temporarily incomplete D component might not yet equal a full connected component from Lemma (B). This causes no issue: associate to it the tabulated numerical quantity Opt(z,f) as defined, and subtract exactly that quantity if the component changes. Once all unions for this edge finish, every D component has its true connected-component meaning, so the aggregate at evaluation time is exact. Infeasible contributions are handled through integer counts rather than arithmetic on infinity.

## 3. Evaluating all canonical states in one sweep

After fully processing edge e, read the aggregate of the P root containing e. This root is exactly H^x_e, and the D components contained in it are precisely the residual components prescribed by the recurrence for this option.

- Omit-x sweep: this aggregate is the omit-x branch value for Opt(x,e).
- Select-x with g sweep: evaluate this branch only if g has already been inserted and Pfind(g)=Pfind(e), i.e. exactly when g belongs to H^x_e. In that case add w(x) to the aggregate (unless infeasible), and maximize Opt(x,e) with this candidate.

No branch is omitted: every private-edge option is an original edge incident to x, and for each e exactly the options belonging to its canonical component are evaluated. No invalid branch is added, because the check g in H^x_e ensures the designated witness really exists in the current original edge family. The correctness of every aggregate uses the main lemma at the end of each insertion; before g belongs to the component, the computation remains structurally meaningful by the observation in Section 1 but is not taken as a candidate.

Record only the winning option (omit or a specific original edge ID g) for each state. The child component lists can be recovered later, so no need to retain any sweep DSU state after finishing that sweep.

## 4. Time and space of the DP

For one fixed x and option, reading the original hyperedges and testing membership in S and whether an edge contains x takes O(L) time; membership in g is through one stamped array. P and D both process at most L incidences, so the total number of union/find operations is O(L+p). The aggregate work and state evaluations are constant per relevant union or inserted edge. Thus one sweep costs O(L alpha(n+p)) by standard union-find. Each sweep's arrays, anchors, disjoint-set metadata, and stamps require O(n+p+L) space, reusable across sweeps.

The total number of sweeps is n + sum_x deg_H(x) = n+L. Since every vertex is in a nonempty edge, n<=L, and p<=L. The time for the DP is O(L^2 alpha(n+p)). Its table has np<=L^2 entries, each a real weight and a winning option, so the DP table fits O(L^2) space. All weight operations are additions, subtractions for aggregate maintenance, and comparisons; no dependence on magnitudes appears. True finite aggregates sum disjoint component weights, while temporary contributions during an insertion may sum polynomially many tabulated weights. Thus intermediate rational bit lengths remain polynomial in the input bit length, as required by the conventional strongly polynomial model.

## 5. Constructing a beta-elimination order in O(pL)

For completeness, one can obtain the elimination order within the quadratic incidence budget using only elementary set-pair counters.

At any point, let the residual set of each original edge mean its still-undeleted vertices. For each unordered pair of original edges e,f maintain the two cardinalities of their residual differences e minus f and f minus e. They are incomparable exactly if both cardinalities are positive. For every remaining vertex v maintain bad(v), the number of incomparable edge pairs in which v belongs to both edges. Then v is a nest point (its incident residual edges form a chain under inclusion) exactly when bad(v)=0.

Initially compute all edge pair differences and, for each incomparable pair, increment bad of its common vertices. Use sorted original incidence lists and merge scans. The total size of all pair scans is sum_{unordered e,f}(|e|+|f|)=(p-1)L. Maintain a queue of currently zero-bad vertices. Beta-acyclicity ensures an available vertex until all are deleted.

Upon deleting a nest point x, mark it deleted and stamp original edge identities containing x. For each such edge e, iterate edges f not containing x, and decrement the appropriate directional difference counter for the unordered pair e,f. Each pair differing on x is updated exactly once, because x belongs to just one of the two edges. If the pair was incomparable but one difference just became zero, it becomes comparable forever under additional vertex deletions. At that moment scan the original intersection e intersect f and decrement bad for vertices not yet deleted. Insert vertices that reach bad=0 into the queue. Pairs both containing x or both lacking x have unchanged difference counts; the removal of x itself from an intersection is irrelevant since x is deleted.

Each original incidence (x,e) generates O(p) pair updates, so their total is O(pL). Each incomparable pair becomes comparable at most once, and the intersection scans can be implemented by sorted-list merge costing O(|e|+|f|) for that pair, whose sum is O(pL). The initial list sorting and queue bookkeeping also fit O(L^2), with n<=L. The pair count arrays use O(p^2) space. The maintained invariant is exact: bad(v) counts all and only currently incomparable pairs of residual incident edges. No new incomparable pair can arise from deletions. Thus removing zero-bad vertices yields a valid beta-elimination order, or correctly reports failure if the input was not beta-acyclic.

Colexicographic edge order can then be constructed by partition refinement in O(n+p+L) time: start with all hyperedges in one ordered block, scan original vertices in REVERSE beta order, and split each current block into those edges not containing the current vertex followed by those containing it. Only blocks touched by incidences of the current vertex need inspection. Maintain edge-to-block handles and linked lists; moving the containing edges costs O(1) per incidence, and each touched-block split costs O(1) extra. Empty sides are omitted. After all vertices, duplicate edges have identical patterns (can be coalesced) and the ordered list is exactly the required colexicographic order.

## 6. Reconstructing the actual optimum without storing all branches

After the table is computed, start separately at each original connected component, with its highest vertex x and highest edge e, so the state H^x_e describes exactly that component. To recover a state's solution, compute H^x_e by incidence BFS restricted to connecting vertices <=x and original edge rank <=_H e. Retain the original edge IDs and scan their incidence lists. For each visited original vertex, its incident edge list sorted by colex rank can be scanned only through e; all such edges are reachable from the current component and thus part of H^x_e. The cost is O(sum_{h in H^x_e}|h|) after linear or counting-sort preprocessing of incidence lists by edge rank. Use timestamps for visited arrays to avoid an O(L) reinitialization at each state.

Apply the recorded winning option, add x if selected, and run component BFS on the residual edge family with allowed vertices as in the main proof. This identifies canonical child states and their original edge families, and has the same incidence-linear cost in the current state family. Recursive child edge families are disjoint subfamilies of the parent's original edges, by Lemma (B). Along every recursion branch the highest allowable vertex strictly decreases. Hence at each recursion depth the sum of incidence sizes of all calls is at most L, and there are at most n depths. Total reconstruction time O(nL)<=O(L^2). Connection to a private edge and all minimality properties follow from the positive recurrence proof; the actual chosen vertex set is recovered simply by collecting the selected x in every recursive call. Because children use disjoint eligible vertex domains, no chosen original vertex is collected twice.

Total time including order construction and output is O(L^2 alpha(n+p)), and memory O(L^2). For the strongly chordal clique-incidence application use L<=n+m_G as proved in the main note. The genuinely new ingredients are the canonical private-witness decomposition of that note and the paired incremental DSU aggregate sweep here, not a new counting algorithm.
