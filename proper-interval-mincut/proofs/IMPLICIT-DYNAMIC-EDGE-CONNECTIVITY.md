# Fully dynamic exact implicit edge-connectivity of proper interval graphs

Private proof checkpoint, December 26 2026.

## Theorem

Maintain a family of N intervals whose start and finish orders agree (proper intervals, including unit intervals), with insertions/deletions preserving this property. Interpret the undirected intersection graph implicitly, with unit edge capacities. Its global minimum nontrivial edge cut value can be maintained in deterministic O(log^3(N+2)) worst-case time per vertex insertion/deletion and O(1) value-query time, using O(N log(N+2)) live space. Return a cut descriptor (a singleton or a rank-prefix) in O(1), and enumerate the partition or crossing edges with the usual output cost. Real coordinates are used only in comparisons. Arithmetic on integer ranks and cut counts uses O(log N)-bit words up to a constant factor. We do not claim an algorithm for arbitrary edge updates that violate the supplied interval geometry, or arbitrary edge weights.

## 1. A minimum cut is a prefix cut or a singleton in value

Number vertices 1,...,N in nondecreasing interval-start order, with ties resolved by finish endpoint and unique ID. By properness finishes are also nondecreasing. The umbrella property holds: if i<j<k and ik is an edge, then ij and jk are edges.

Write delta for minimum degree and c(x) for number of edges with one endpoint <=x and the other >x. For N>=2, the global minimum cut value is

    lambda = min( delta, min_{1<=x<N} c(x) ).

Both RHS alternatives are actual cuts, so lambda <= RHS. If the graph is disconnected, some cut between consecutive interval-order components has zero crossing edges: indeed if consecutive vertices i,i+1 are not adjacent, no edge can span their gap by umbrella property; if all consecutive pairs are adjacent the graph is connected. Thus assume G connected, lambda>0.

Take a minimum cut (S,T), with 1 in S. Both induced sides are connected: if S had multiple connected components, its cut is the sum of their individual positive cuts, each at least lambda. If S is a prefix we are done. Otherwise let v be the first T vertex and w the first S vertex after v, which exists. Connectivity of G[S] implies at least one S--S edge from the initial S run to a later S vertex. This edge spans the entire first T run, including w. Therefore every T vertex u in the first T run is adjacent to w (umbrella property). Every other T neighbor u of v is later than w, since v is the first T vertex. The edge vu spans w and so uw is also an edge.

Now the cut contains all crossing edges incident to v, plus for each T neighbor u of v the crossing edge uw. These latter edges are distinct and none is incident to v (u!=v, w!=v). Consequently the cut size is at least deg(v)>=delta. This proves the formula. A minimum cut with value strictly below delta must actually be a prefix (after choosing the side containing vertex 1). At equality, there may be nonprefix minimum cuts, but a singleton descriptor suffices.

The static formula was also tested exhaustively over all connected proper-interval rank graphs through N=10 (4862 cases at N=10), no mismatches; testing is not needed for the proof.

## 2. Updates reduce to two affine ramps and one point insertion/deletion

Maintain the ordered intervals in an order-statistic balanced tree. For each interval, its neighbors form a consecutive rank range around itself; insertion rank and boundaries are found by searching nondecreasing start/finish coordinates (closed model <= and >=; half-open model strict). If inserting a vertex at NEW rank t (1<=t<=N+1), write:
- old left neighbors [l,t-1], or l=t if empty;
- old right neighbors [t,r], or r=t-1 if empty.
Their weights are unit and their old indices are consecutive. Existing degrees of these ranges increase by one; insert the new degree r-l+1 (with the empty conventions, this equals total neighbor count). A usual lazy range-add/min sequence tree suffices.

Maintain each old prefix gap x=0,...,N as point (x,c(x)); boundary gaps c(0)=c(N)=0. Inserting the vertex at t splits old gap t-1 into two new gaps t-1 and t, both initially of the old gap value. Shift every old gap x>=t (and the right split copy) to new rank x+1. Existing edges retain their old crossing contributions at corresponding gaps. The only changes are the new vertex's incident edges:
- left gaps x<=t-1 put new vertex on right; add number of old left neighbors at rank <=x. This is x-l+1 on x in [l,t-1], zero elsewhere.
- right gaps x>=t put new vertex on left; old gap rank x-1; add number of old right neighbors at rank >x-1. This is r+1-x on x in [t,r], zero elsewhere.

Thus maintain a sequence of points with strictly increasing x ranks supporting:
(1) insert/delete point;
(2) contiguous range translation x+=d (d=+1 or -1, globally preserving ordered ranks at full operation);
(3) contiguous range affine y+=a x+b;
(4) interior minimum y and attaining x.

Deletion exactly reverses insertion. Determine its left/right neighbor boundaries before removal and convert right ranks to the post-deletion indexing. Subtract each ramp while the deleted vertex is still at rank t. Then gaps t-1,t (now equal cut value) coalesce, remove one, shift right gaps down by one. All old neighboring degrees decrease by one. No adjacency list of a high-degree vertex is expanded.

The only data structure not handled by a standard range-add/min tree is the affine-ramp minimum. The next section makes this deterministic polylogarithmic.

## 3. Lazy lower hull hierarchy

Use a height-O(log N) balanced sequence tree over the gap points (AVL-style joins/splits, storing size/rank). Each outer node also stores the lower convex chain of all its points, i.e. the vertices of the piecewise-linear lower convex hull, with collinear intermediate vertices removed. Store this chain as a persistent balanced rope of its points ordered by x. The rope supports concat/split in O(log N), sharing immutable subtrees, and records first/last point and a lazy affine tag at every node. We use standard height-balanced tree joins/splits, not randomized treaps; each creates O(log N) new nodes. Reference counts or equivalent garbage collection discard inaccessible versions.

A subtree-wide transform

    x' = x + d,
    y' = y + a x + b

preserves x-order, lower convexity, orientation and the set of hull vertices (it is a vertical shear plus translations). Such tags compose in constant time. Applying it to an entire outer subtree therefore changes its stored hull only by a lazy rope-root transform, and updates its own pending tag; no point enumeration. When a rope is traversed or split its lazy tags are pushed by path copying, applying the composed transform to child first/last metadata. Similarly push outer lazy tags prior to structural edits. If necessary a one-point tag can be normalized as pure translations to avoid accumulating meaningless shear coefficients.

When two outer subtrees are joined, their x ranges are strictly disjoint and ordered. The lower hull of their union is the prefix of the left hull up to a bridge contact p, followed by the suffix of the right hull from bridge contact q. The following explicit bridge routine obtains those contacts in O(log^2 N), using only arithmetic and hull rope boundary metadata. This avoids a linear hull merge.

### Bridge routine

For points u,v with x_u<x_v let slope(u,v)=(y_v-y_u)/(x_v-x_u), compared by cross-products. Let L be the left lower convex chain and R the right chain; slopes of successive chain edges are strictly increasing (or there is one vertex).

For a fixed p in L, define s(p)=min_{q in R} slope(p,q). The minimizer set is contiguous in R (ties possible when the supporting line overlaps a hull edge). Find its RIGHTMOST minimizer by descending the right balanced rope. At a node with two nonempty child ropes, use q=last point of its left child and q'=first point of its right child. The slopes slope(p,q) along R decrease until their minimum and then increase:
- if slope(p,q)>slope(q,q'), the slope to q' is smaller, so a rightmost minimizer lies in the right child;
- if equal, there is a tie at the boundary, so the rightmost minimizer lies on the right;
- otherwise a rightmost minimizer lies in the left child.

The claim follows by the weighted-average identity for slope(p,q') in terms of slope(p,q), slope(q,q'), and increasing consecutive edge slopes of R. Once slopes to p increase strictly across an edge, later edge slopes are even larger and the increase persists. Conversely before a decreasing step they cannot have strictly increased. Metadata gives q,q' in constant time with lazy transforms composed. This descent costs O(log N).

Now choose the FIRST point p in L satisfying

    s(p) <= slope(p,p_next)

with the last point automatically satisfying the predicate. This predicate is monotone along L. To see it, if it holds at p, take a right minimizer q. Since p_next is on or above the line of slope s(p) through p, the slope from p_next to q is <=s(p). Thus s(p_next)<=s(p)<=slope(p,p_next)<=slope(p_next,p_nextnext), so the predicate remains true. As a result find p by descending the left balanced rope: at each internal node, evaluate the predicate for the connecting boundary pair (last point of left child, first of right child); if true go left, otherwise go right. Evaluation uses the O(log N) right-minimizer routine, for total O(log^2 N).

Let p_prev be the predecessor when it exists. Because p is first satisfying, every slope(p_prev,q) is strictly greater than slope(p_prev,p). Hence every slope(p,q) is strictly greater than slope(p_prev,p) by the same weighted-average identity. Consequently

    slope(p_prev,p) < s(p) <= slope(p,p_next)

with absent inequalities dropped. The line through p and its right minimizer q therefore supports L from below (convex edge slopes), and by definition supports R from below. Choose rightmost minimizer q; its next slope is strictly greater than s(p) unless q is last. Taking the prefix ending p and suffix beginning q produces the union lower convex chain, with no redundant new collinear intermediate points, because p is leftmost contact and q rightmost contact. Old internal chain slopes were already strictly increasing.

The one-point and empty cases are immediate. Split the left rope after p, the right rope before q; concat retained portions to make a balanced persistent rope. Work O(log N) beyond the bridge search. No hidden full scans.

### Minimum y

On a lower convex chain, y-values decrease until the minimum and then increase, because x is strictly increasing and edge slopes increase. Descend the rope comparing the two child boundary y-values (or slope sign) to find a minimizing point in O(log N), with ties arbitrary. This is valid after any lazy shear.

## 4. Complexity and output

A sequence range operation is implemented by two AVL splits, lazy transform of the middle tree, and AVL joins. An insertion/deletion uses a constant number of analogous splits/joins. The split/join algorithms change O(log N) outer nodes, each requiring one O(log^2 N) bridge merge after its children become valid. Pushing an outer pending tag costs O(1) root changes; rope tags do not introduce extra search depth. Therefore each operation costs O(log^3(N+2)) worst-case arithmetic/comparisons.

For an insertion, isolate old gap t-1 by splits, create the two rank-distinct copies, lazy shift the old right part, and join; then apply the two affine range ramps. For a deletion, subtract ramps, isolate equal adjacent gaps, remove right copy and shift remaining right part before joining. Thus no union merge is asked to process overlapping x ranges. Initial gaps at 0,N are kept, but excluded from the global mincut's prefix minimum. One can visit the O(log N) canonical outer subtrees covering ranks 1..N-1, querying each hull minimum in O(log N). This costs O(log^2 N), absorbed by update; cache the value and a minimizing rank after each operation. Likewise cache minimum degree and its attaining vertex via lazy min tree. Hence O(1) value and descriptor query. A prefix descriptor can store the actual boundary interval ID if desired. N<2 uses the chosen convention of no nontrivial cut.

A live outer tree has O(N) nodes. The sum of its subtree sizes is O(N log N), bounding total hull-chain lengths across all live stored hulls. Each rope, even ignoring any sharing, is linear in its chain length; persistent shared nodes cannot increase the total reachable-node count above that sum. Structural operations temporarily create O(polylog N) paths or retain O(log N) split fragments, still within O(N log N) live space when inaccessible versions are released. With reference counting, deleting a unique large unreachable rope might itself cost large time; to retain worst-case update guarantees use lazy garbage collection/deferred decrements charged to creation, performing O(polylog N) work per operation. Alternatively state amortized update for naive eager reclamation, and worst-case work excluding reclamation; a bounded-space garbage collector can be deamortized by doing a fixed multiple of allocation work per update. All other algorithmic update work is worst-case O(log^3 N). In ordinary node RAM, each unreachable node's eventual reclamation has constant cost, so amortized bound is immediate; deterministic live (reachable) space is O(N log N).

Output of crossing edges: for a singleton iterate contiguous neighbor rank interval. For prefix x, determine first left interval i whose finish intersects the start of vertex x+1 (binary search on finish order), then only left intervals i..x can contribute. For each, find last right neighbor by start-coordinate predecessor search, enumerate its suffix of crossing neighbors. Each processed left interval contributes at least one crossing edge; total O(log N + lambda log N) by a naive rank dictionary, or O(log N+lambda) with two monotone linked-list pointers: start right endpoint pointer at x+1, advance to last neighbor across all processed left vertices monotonically (finishes increase), enumerate crossing neighbors by linked list. If lambda=0, return empty after boundary test. Partition of course takes O(N) explicit output time.

## 5. Literature and scope

Targeted searches for proper/unit interval graph edge connectivity / minimum edge cut did not locate a prior statement of this precise formula or dynamic implicit-rank structure; absence of a search hit is not a novelty proof. Existing related work includes dynamic interval graph representation and dynamic vertex connectivity (J.-H. Kim, 2016, DOI 10.6109/jkiice.2016.20.2.415), a different quantity, and general dynamic exact minimum cut algorithms on explicit graphs (e.g. arXiv:2612.37916, low edge connectivity), which do not directly model insertion of a single interval changing Theta(N) graph edges. The data-structural bridge is a standard convex-hull merge idea given self-contained above, not a new computational geometry claim.

The model here is implicit proper geometry, unweighted simple edges. It is not arbitrary interval graphs, arbitrary overlap weights, or a general dynamic edge connectivity breakthrough. The structural formula and dynamic affine hull are also natural algorithmic contest material independently of academic novelty.
 
### Explicit deamortized reclamation bound

For completeness, take N to bound live size over the operation sequence (or one size epoch), S=C N log(N+2) a bound on reachable nodes, and A=C' log^3(N+2) a uniform bound on the number of allocations and dropped root references per operation. All nodes have O(1) outgoing references. Queue a delayed reference-count decrement whenever a root or child pointer is dropped; process it by actually decrementing, and when count reaches zero reclaim that node and enqueue decrements for its children. Persistent nodes are acyclic. Intermediate unreachable roots are never reused except if still held by an explicit live root. Process at most K A queued decrements after each update, stopping early if queue becomes empty. K is a sufficiently large constant.

At the start of any maximal busy queue period, there are at most S reachable nodes, plus O(A) newly allocated nodes and pending root drops of its first operation. Across t further updates, every decrement task can be charged to either a dropped root reference (O(A(t+1))) or a child pointer of a node present at busy-period start or newly allocated (O(S+A(t+1))). A node is reclaimed at most once, and each of its child pointers causes at most one task, including delayed tasks. Thus total work generated in that period is at most C''(S+A(t+1)). If the queue was never empty during t complete processing budgets, K A t work was actually performed; for K>C'' by a fixed factor this implies t=O(S/A+1). The number of extra unreclaimed nodes allocated since busy-period start is at most O(A(t+1))=O(S+A). Hence actual physical space is O(S) (for small N adjust constants). This proves worst-case O(log^3 N) updates and O(N log N) total storage, not just reachable storage, with bounded deferred reference-count work. If desired use a maximum-size parameter N over the sequence; ordinary grow/shrink epochs give a live-size amortized variant. No synchronous traversal of an entire discarded hull is required.

