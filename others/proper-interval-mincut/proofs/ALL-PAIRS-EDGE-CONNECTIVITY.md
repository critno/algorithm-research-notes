# All-pairs edge connectivity in proper interval graphs

Private extension to IMPLICIT-DYNAMIC-EDGE-CONNECTIVITY.md, December 26 2026.

## Theorem

For an unweighted proper interval graph in its common endpoint order, let d(v) be vertex degree and c(x) the capacity of the rank-prefix cut {1,...,x}. For any distinct vertices s<t,

    lambda(s,t) = min { d(s), d(t), min_{s<=x<t} c(x) }.

Here lambda(s,t) is the minimum number of edges separating s and t, equivalently the maximum number of edge-disjoint s-t paths. In the dynamic implicit interval model, the degree and affine-hull data structures from the companion proof maintain all requisite information in O(log^3 N) worst-case update time and O(N log N) space, and answer any local edge-connectivity query with an actual minimum-cut descriptor in O(log^2 N) time. This supports arbitrary pairs, not only global connectivity; the descriptor is either one terminal singleton or a rank prefix separating the terminals.

## Proof

The upper bound is immediate: both terminal singleton cuts, and all prefix cuts between terminals, separate s,t.

If the graph is disconnected, its connected components are consecutive in the umbrella order: any nonadjacent consecutive pair separates all vertices on opposite sides, and if every consecutive pair is adjacent the graph is connected. If s,t disconnected, some c(x)=0 between them. Otherwise restrict to their component; its internal prefix cuts and vertex degrees agree with those in the full graph because the other components lie entirely outside. We prove the connected case.

Assume the connected graph has umbrella adjacency: edges ik with i<j<k imply ij,jk. Let (S,T) be a minimum undirected s-t cut, s in S and t in T. Both sides induce connected subgraphs. Indeed any component of S not containing s can be moved to T; it has no edges to other S components and at least one edge to T, so the cut would strictly decrease. Symmetric for T.

### Claim 1: an interleaved vertex pays its whole degree

Suppose v in S has a T vertex on each side in the order. Let l,r be the closest T vertices before and after v. Since G[T] is connected, some T edge spans v, and its endpoints are at or outside l,r. The umbrella property gives lr an edge (apply it successively to subinterval endpoints), so the whole rank interval [l,r] is a clique.

For every S neighbor u of v with u<v, assign the cut edge ul. If u lies between l and v, this edge exists by the clique; if u<l, edge uv spans l so it exists by umbrella. For every S neighbor u>v similarly assign edge ur; existence follows from the clique if u<r, or umbrella if u>r. Assign each T neighbor u of v its original edge vu. All assigned edges cross S,T. They are pairwise distinct: assigned same-side neighbors include the distinct S endpoint u!=v (and l or r), while all original crossing edges use S endpoint v. Thus the cut capacity is at least d(v). The same argument with colors exchanged applies to v in T within the span of S.

### Claim 2: minimum directed cut with a pinned left prefix and right suffix is a prefix

Orient each edge from smaller to larger rank, preserving unit capacity. More generally, given a forward directed graph with monotone neighborhoods inherited from an umbrella graph, pin all vertices <=s to S, all >=t to T. Let (S',T') be a feasible minimum DIRECTED outgoing cut, chosen with minimum cardinality of S'. Then S' is a prefix.

Suppose not. There is an adjacent inversion i in T', j=i+1 in S'. It lies wholly between s and t, so both vertices are unpinned. Let a_i and a_j count incoming arcs from S' vertices to i/j respectively; let b_i and b_j count outgoing arcs from i/j into T' respectively. Since i in T', j in S', neither the arc i->j nor the nonexistent j->i enters any of these counts. Earlier S' neighbors of j are also neighbors of i by umbrella, so a_j<=a_i. Later T' neighbors of i are also neighbors of j, so b_i<=b_j.

Moving i alone to S' changes directed cut by b_i-a_i; moving j alone to T' changes it by a_j-b_j. These sum to <=0. Both moves are feasible and minimum optimality says both changes are >=0. Hence both are zero. Moving j would strictly decrease |S'| without increasing cut, a contradiction. Therefore there is no adjacent inversion, as claimed.

This argument also extends directly to weighted forward graphs whose ordered edge capacity matrix (zero for absent arcs) is nonincreasing as endpoints move farther apart on either side: capacity(h,j)<=capacity(h,i) for h<i<j, and capacity(i,h)<=capacity(j,h) for i<j<h. It needs these two monotonicities, not capacities depending on a graph-theoretic metric.

### Finish

If the original undirected mincut has capacity >=min(d(s),d(t)), the lower bound is already true. Otherwise its capacity is strictly below both terminal degrees. Claim 1 implies that s cannot be strictly inside the span of T and t cannot be strictly inside the span of S. Since s<t, t in T forces s to be before every T vertex, and s in S forces t to be after every S vertex. Thus the cut is feasible for the pinned directed cut problem of Claim 2.

The outgoing directed capacity of this same partition is at most its full undirected capacity. By Claim 2 a minimum directed pinned cut is a prefix {1,...,x}, with s<=x<t. For a prefix, every undirected crossing edge points forward across the cut, so its directed outgoing capacity is exactly c(x). We conclude

    min_{s<=x<t} c(x) <= lambda(s,t).

Together with the degree alternative and the immediate upper bound, this proves the formula.

The exact pair formula passed exhaustive enumeration of connected proper-interval rank graphs through n=9. The additional forward-only extreme-terminal prefix property also passed separately, but the claims here are proved without relying on tests.

## Dynamic queries

The ordered degree tree gives d(s),d(t) in O(log N), and ranks from interval IDs via their order-statistic nodes. The hull sequence from the companion theorem has lower hulls on every canonical subtree; cover the inclusive gap-rank range [s,t-1] by O(log N) canonical subtrees, and find the minimum y on each lower hull in O(log N) (using its convex order and lazy tags). Take the minimum of these and the terminal degrees, storing the attained element. O(log^2 N) worst-case query. Return the minimizing terminal or gap-rank as the exact separating cut descriptor. If desired enumerate its boundary edges in O(log N+lambda(s,t)) with the same monotone neighbor pointer routine as for global cuts.

An interesting static corollary: given all degrees and prefix capacities in linear time from the sorted interval endpoints, all-pairs connectivity values have an O(N)-space constant-time oracle using a static range-minimum query structure. The formula can be interpreted as a bottleneck path along a line of gap capacities, capped by terminal degrees; it describes local edge connectivity without constructing the dense original intersection graph or a general Gomory-Hu tree.

Scope: arbitrary pair formula is for unit edge capacities, no claim for arbitrary real overlap edge capacities. A targeted prior-work search for proper-interval edge connectivity was inconclusive; this is a mathematical proof, not a priority claim.
