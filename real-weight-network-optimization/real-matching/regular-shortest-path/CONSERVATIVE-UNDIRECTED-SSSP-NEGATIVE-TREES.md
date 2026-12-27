# Exact adaptive shortest simple paths in conservative undirected graphs with few negative trees

## Scope and attribution

Let G be undirected, loopless, arbitrary real edge weights, conservative meaning every undirected simple cycle has nonnegative cost (negative 2-edge edge retracing is not a cycle in this definition; parallel distinct edges may form a genuine length-two cycle). Find shortest simple paths from a fixed source s. Negative edges form a forest (otherwise all-negative cycle); let k be number of nontrivial components of this negative forest. Let L be total leaves of those trees.

Subset dynamic programming over negative trees is a known idea in the broader *nearly conservative digraph* setting; see László Király, Shortest Paths in Nearly Conservative Digraphs, arXiv:1409.7033 (2014; https://arxiv.org/abs/1409.7033), for APSP and FPT results. Below is an undirected single-source formulation with O(m+nlog n) per subset, using linear-time tree min-plus transform and exact multi-source Dijkstra, and a related leaf-parameter conservativeness test. Do not claim to invent the negative-tree subset method.

## SSSP theorem

Given conservativeness, exact all-target shortest simple path distances computable in O(2^k(m+n log n)) real arithmetic/comparison time, O(2^k n+m) space. k=1 gives near-linear, independent of number of negative edges; combine with Gabow conservative SSSP weighted factor method O(|E^-|(m+n log n)) or polynomial general bound when advantageous. Recover chosen path with at most O(kn) witness expansion (plus path output), not claimed output-sensitive O(path length).

### Normal form

For u,v in same negative tree T, its unique T-path Q has every edge negative. Any other simple u-v path P has symmetric difference with Q consisting of edge-disjoint cycles (even-degree multigraph; parallel edge IDs distinct). Each cycle nonnegative. Thus w(P\Q)+w(Q\P)>=0, and w(P)−w(Q)>=−2w(Q\P). If P≠Q, at least one Q edge is missing (a simple path with same endpoints containing all Q must be Q), so RHS>0. Consequently Q is unique shortest simple u-v path.

For a shortest s-t simple path, if it first and last visits T at u,v, replace its entire intervening segment by Q. Outside segments contain no vertex of T by choice of first/last, so replacement simple; strict improvement unless intervening segment already Q. Thus every shortest simple path visits each negative tree along at most one contiguous negative path; a single vertex is allowed. Between such segments only nonnegative edges.

### DP and tree transforms

Let G+ be graph of nonnegative edges. Index negative trees T_j, j=1..k. Define dp[S](v) as minimum cost walk from s to v using exactly the marked trees S each as one contiguous simple path, with nonnegative-edge segments in between. A zero-length tree visit may mark a tree without using a negative edge; harmless. Nonnegative segments may pass through vertices of other negative trees without using their edges. The minimum here is among such walks, not claimed simple.

dp[empty] ordinary SSSP on G+. For nonempty S, define initial labels for final nonnegative segment:

  g_S(v) = min_{j∈S : v∈T_j} min_{u∈T_j} (dp[S\{j}](u)+w_{T_j}(u,v)),

infinity if no such j. Then dp[S] is multi-source Dijkstra on G+ initialized with g_S. Initial finite labels may be negative, but edge weights nonnegative so Dijkstra valid. This is precisely last-marked-tree decomposition.

For fixed T_j arbitrary labels a(u)=dp[...](u), values min_u(a(u)+signed tree-distance(u,v)) computable O(|T_j|): root tree; postorder best down(v)=min(a(v), min_child(w(v,child)+down(child))); preorder compute best origins outside each child by taking minimum of a(v), the parent-side candidate, and siblings (exclude that child), adding edge weight. Use best two candidates or prefix/suffix minima; signed edge costs fine because each unique path is counted exactly once, no backtracking. Store minimizing origin for witnesses if desired. Trees vertex-disjoint, total all j∈S size O(n) per subset. Hence total stated bound.

Return min_S dp[S](v). Every shortest simple path has normal form, hence included. Conversely each represented walk traverses any negative edge at most once. Erase repeated-vertex closed subwalks: every simple cycle nonnegative by conservativeness, and any two-edge retracing of the same edge must be nonnegative because a negative edge appears only once. Decomposing erased closed subwalks into simple cycles and immediate retraces shows no cost increase. Result simple path, proving no represented walk undercuts true simple optimum. Witness obtained by storing tree origin and previous subset labels plus Dijkstra predecessor path, expanding at most k+1 nonnegative simple segments and at most k negative tree segments then loop-erasing. Handle disconnected vertices by infinity and unreachable states.

## Detecting conservativeness by additional leaf parameter

First detect cycle entirely in negative-edge graph, immediate negative certificate (all its edges negative). If negative subgraph forest, can detect any remaining negative simple cycle in O(L·2^{k−1}(m+n log n)) time (k=0 trivial, L total leaves). This is efficient for one/few negative paths (L<=2k) and more generally few leaves; no unconditional general near-linear negative-cycle claim.

### Negative cycle normal form

If a negative cycle exists, choose one C minimizing number of nonnegative edges on cycle. Suppose for some negative tree T, C∩T has two or more disjoint connected pieces in the edge/vertex intersection (isolated visits count). Since T is connected, find T-path joining distinct pieces with internal vertices not on C: e.g. take shortest-in-edgecount path joining two distinct intersections, then no interior C vertex except possible within endpoint piece, which can be shortened. This path consists solely of negative edges. The endpoints divide C into two paths; both contain at least one nonnegative edge (otherwise they lie in same negative forest component and connect original pieces along intersection). Add connector to each C arc to make two genuine simple cycles. Sum their costs w(C)+2w(connector)<0, so one negative, and both use strictly fewer nonnegative edges than C. Contradiction. Thus C visits each negative tree in at most one connected path segment. At least one segment has a negative edge, as otherwise C nonnegative.

### Testing each tree and leaf

For each tree T_j and each leaf a of it, define positive metric D_j(u,v)=sum of absolute negative weights along unique path. Run above subset walk DP excluding T_j completely from allowed negative trees, on G+ with all source vertices u∈T_j initialized to label D_j(u,a), not single s. Check every target v∈T_j: if best over subsets is <D_j(v,a), report negative cycle.

Soundness: some source u-to-v represented walk W avoiding negative edges of T_j has actual cost w(W)<D_j(v,a)−D_j(u,a)<=D_j(u,v) by triangle inequality. Append T_j's negative path from v to u, cost −D_j(u,v). The closed walk has negative total and uses each negative edge at most once. Decompose into simple cycles and same-edge retraces; all retraces nonnegative, so a genuine negative simple cycle exists and can be extracted from expansion. If u=v, appended path empty, same conclusion.

Completeness: choose negative cycle C in normal form, pick T_j where its segment has endpoints u,v and at least one negative edge. Orient other C arc from u to v; it uses each other tree at most once so present in DP. Its cost <D_j(u,v). Pick leaf a on side of u after deleting first edge of u-v tree path (such leaf always exists, including u itself if leaf); then D_j(v,a)−D_j(u,a)=D_j(u,v). The test at v succeeds. All strict comparisons exact.

Each test O(2^{k−1}(m+n log n)); L tests. If k=0 all cycles nonnegative; if one negative path, two leaf tests plus SSSP near-linear. A general tree may have many leaves, so this does not prove conservativeness testing near-linear for arbitrary one negative tree.

## Main limitations

Polynomial-in-k generalization without exponential subset needs to avoid repeated use of negative edges; simple k-round walk relaxation can falsely exploit negative edge retraces. This is different from ordinary directed negative-edge SSSP. The ability to solve undirected shortest simple paths even for arbitrary k follows from weighted matching/f-factor algorithms, but those are not near-linear for arbitrary real weights at present.
