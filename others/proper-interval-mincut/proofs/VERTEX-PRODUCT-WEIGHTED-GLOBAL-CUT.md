# Arbitrary vertex-factor weighted GLOBAL edge cuts

Private theorem extension, December 26 2026. This does not extend the all-pair characterization to weighted graphs.

## Theorem

Let G be a proper interval graph, ordered 1,...,N by common start/finish rank. Assign arbitrary positive real factors a_i, and give each existing undirected edge ij capacity a_i a_j (nonedges capacity zero). Let d_i denote weighted degree and c(x) the capacity of the rank-prefix cut. Then the global minimum cut value is

    lambda = min( min_i d_i, min_{1<=x<N} c(x) ).

Factors need not be monotone. Hence static weighted global edge connectivity can be computed in O(N) arithmetic time from sorted proper interval endpoints and factors, without enumerating all edges. Dynamic arbitrary positive factors admit O(sqrt(N) log(N+2)) worst-case update and O(1) cached global value/descriptor query with O(N) space (N maximum live size, or size epochs with amortized rebuild). If factors are nondecreasing or nonincreasing in interval rank, O(log^2 N) worst-case update suffices using the optimized implicit affine hull.

A zero factor makes its vertex weighted-isolated, so if such factors are allowed and N>=2, the global minimum value is immediately zero. We assume strict positivity in the proof and dynamic coordinates. One may track zeros separately and omit them from the positive-factor structure; a zero-count flag overrides the answer.

## 1. Weighted structural formula

Upper bound obvious from singleton/prefix cuts. If graph disconnected, a consecutive gap separates components, prefix cut zero. Assume connected, so every nontrivial cut has positive capacity. Let (S,T) be a minimum cut, value L>0.

### Opposite colors at the two extremes

Orient all edges forward, from smaller to greater rank, preserving their capacities. Consider minimum outgoing directed cut subject to vertex 1 in S', vertex N in T', choosing a minimizer with minimum cardinality |S'|. We claim it is a prefix.

If adjacent inversion i in T', j=i+1 in S' exists, neither vertex is pinned. Let A_i,A_j be total FACTOR MASS of earlier S' neighbors, B_i,B_j total factor mass of later T' neighbors. The umbrella order ensures A_j<=A_i and B_i<=B_j. Moving i alone into S' changes outgoing cut by

    a_i (B_i - A_i).

Moving j alone into T' changes it by

    a_j (A_j - B_j).

Both changes nonnegative by optimum; divide by their respective strictly positive factors. The sum of the normalized changes is <=0, so both are zero. Moving j to T' violates minimum cardinality tie-break. Hence no inversion and the directed mincut is a prefix.

If original undirected mincut separates the two extremes, label them 1 in S, N in T. Its outgoing directed cut capacity is at most L. The minimum directed extreme cut is a prefix by the argument, and its outgoing capacity equals its undirected capacity (all crossing prefix edges point forward). Thus some c(x)<=L.

This part also proves a useful normalized exchange lemma: for a forward proper-interval DAG with endpoint-factor capacities, a minimum cut pinned to any entire left prefix and right suffix is attained by a prefix between the pins. Arbitrary factor order is fine.

### Same color at both extremes

Relabel so 1,N in S. Thus every v in T has at least one S vertex to each side. For any such v, split S into A (all S vertices before v) and C (all S vertices after v). Both nonempty. All original capacities between disjoint sets denoted E(X,Y). Since A and C are nontrivial cut sides, minimum optimality gives

    E(A,C) + E(A,T) >= L,
    E(A,C) + E(C,T) >= L,
    E(A,T) + E(C,T) = L.

Hence E(A,C)>=max(E(A,T),E(C,T))>=L/2.

Let A' be the set of endpoints in A of edges to C, and C' endpoints in C of edges to A. Their factor masses alpha=sum_{u in A'} a_u and gamma=sum_{u in C'} a_u satisfy

    alpha * gamma >= E(A,C) >= L/2,

since each existing A-C edge capacity is product and the complete bipartite product sum is alpha*gamma. Every vertex in A' or C' is adjacent to v, by umbrella (each edge from A to C spans v). Consequently v's total S-neighbor factor mass M_S(v) obeys

    M_S(v) >= alpha + gamma >= sqrt(2 L),

using AM-GM (or (alpha+gamma)^2>=4 alpha gamma). This holds for every v in T, even when T consists of many disjoint-in-order runs.

Let B=sum_{v in T} a_v. The total cut capacity is

    L = sum_{v in T} a_v M_S(v) >= B sqrt(2L),

so B<=sqrt(L/2). For any v in T, its internal T weighted degree is at most a_v(B-a_v). On the other hand the crossing contribution of all OTHER vertices of T is

    L - a_v M_S(v)
      = sum_{u in T, u!=v} a_u M_S(u)
      >= sqrt(2L) (B-a_v)
      >= a_v(B-a_v),

because a_v<=B<=sqrt(L/2). Adding v's own crossing contribution yields d_v<=L. Thus a singleton of T attains a cut no worse than L. This handles the case of same color extremes and proves the theorem for arbitrary factors.

For unit factors, this is an alternative proof of the global-only statement; ALL-PAIRS-EDGE-CONNECTIVITY.md uses a different local degree injection and is stronger in its unweighted scope.

## 2. Static computation

Two pointer sweeps locate neighbor bounds l_i,r_i. Prefix factor sums P_i=sum_{j<=i} a_j give

    d_i = a_i (P_{r_i} - P_{l_i-1} - a_i).

The change from gap i-1 to i is total weight from i to later neighbors minus weight from earlier neighbors, so

    c(i)-c(i-1) = a_i [(P_{r_i}-P_i) - (P_{i-1}-P_{l_i-1})].

Compute all d_i,c(i) in O(N) once endpoints are in common order.

## 3. Dynamic weighted prefix capacities: same affine hull on cumulative factor

At gap i store point (P_i,c(i)) rather than (i,c(i)). Positive factors give strictly increasing x coordinates, so the optimized implicit hull from OPTIMIZED-IMPLICIT-AFFINE-HULL.md applies verbatim (outer tree indexed by rank, not by numerical x).

Insert factor a at new rank t. Left old neighboring ranks l..t-1; right old t..r, with the empty conventions as before. Let old prefix mass P_{l-1} and P_r be obtained from a rank sum tree in O(log N). Split original gap t-1 into a left point at old P_{t-1} and a right point at P_{t-1}+a, both initially with the old cut value. Shift all old right gap coordinates by +a. Add new crossing contributions:
- at left gaps x=P_i in rank i∈[l,t-1], increase y by a(x-P_{l-1});
- at right NEW gaps x=P_{i-1}+a in rank i∈[t,r], increase y by a(P_r+a-x).
These expressions are exactly the total product weight of the inserted vertex's edges crossing the gap. Outside those rank ranges contribution zero. Each is a contiguous affine shear, plus the coordinate translation and split. Deletion subtracts the same ramps, coalesces equal-valued adjacent gaps and shifts right mass coordinates down by a. Cache min interior y. O(log^2 N) time and O(N) space, exact real RAM arithmetic.

## 4. Dynamic weighted-degree minima

Each insertion of factor a increases the weighted degree of every old neighboring vertex i by a a_i, where its own factor a_i is unchanged. This is a contiguous range y_i+=a x_i if each degree record is (x_i,y_i)=(a_i,d_i). New vertex degree is a times total old-neighbor factor mass. Deletion reverses. A weight change can be executed as deletion+insertion of the same interval, preserving any required factor-order condition.

### Arbitrary factor order: sqrt blocks

Maintain interval-rank blocks of size between B/2 and 2B, with B=ceil(sqrt(N)) (exceptions at ends; split oversized, merge undersized neighbors, if merged oversized split). Within each block, store the actual records and a lazy full-block affine shear coefficient. Build the lower convex chain of points (a_i, materialized d_i) sorted by factor using O(B log B) comparisons/arithmetic, retaining one lowest-y point per repeated factor. This chain suffices for all future full-block shears because shear preserves lower hull and relative heights at equal x.

A full-block update increments lazy factor-slope. Minimum current degree within the block is a minimum linear functional on its static base hull; binary search its ordered edge slopes in O(log B), retaining a minimizing vertex ID. A partially updated block materializes its lazy shift into all records, changes relevant entries, and rebuilds the hull in O(B log B). A contiguous rank range touches O(N/B) full blocks and at most two partial blocks. Insertion/deletion within a block similarly materializes and rebuilds it and O(1) neighbors, using the block size convention. A simple linked array of block sizes suffices to locate affected blocks in O(N/B) scans once ranks are known. Factor prefix sums/neighbor endpoints still use the independent balanced rank tree.

Thus each degree operation costs O((N/B) log B+B log B)=O(sqrt(N) log N). The global degree minimum is found while scanning O(N/B) block minima (or cached in a min tree). Combined with prefix updates gives the arbitrary-factor dynamic theorem, O(N) space. If N varies without a supplied maximum, choose block size from a size epoch and rebuild when size doubles/halves, incurring the standard amortized cost; stated fixed-N bound uses maximum live size.

### Monotone factor order: polylog

If a_i are nondecreasing in rank, the degree records have ordered x coordinates. The implicit affine hull also handles range shear here. For strictly monotone factors, use it directly; for equal factors, define each node's lower chain to retain only the minimum-height point at each x (choose an arbitrary ID on equality). To merge children, their x ranges are ordered but may share one boundary x, which is already represented by only one point in each child hull. Compare the two extreme infimum points at that coordinate, discard the higher (or a chosen duplicate in a tie) from its chain before tangent merging. If one retained chain becomes empty, the parent hull is exactly the other chain. Otherwise the resulting two retained x ranges are strictly disjoint and use the same optimized bridge search, starting cursors clipped to remove the one endpoint, finding its successor/predecessor via one O(log N) implicit descent. This truncation is valid since the discarded point has the same x and no smaller y than the other point, so it can never improve any lower support value of the union. Hidden non-hull points were already unnecessary for lower support. Retained boundary edges still support their respective clipped chains. Store a selector for one-child-only hull nodes; cursor descends automatically there. Extreme lower-chain endpoint metadata now records the chosen point (not necessarily the extreme underlying leaf), with one x per hull vertex. Lazy shear preserves the chosen ordering within repeated factors, and range updates/structural edits rebuild bridges and tied-boundary choices as usual. This is O(log N) per recomputation.

Thus all updates cost O(log^2 N) time, O(N) storage, for monotone factor order. Cache the global min descriptor. Reverse ranks for nonincreasing factors. The prefix hull remains strictly ordered because factors are positive.

## 5. Weighted all-pairs formula is false

Do NOT extend unweighted pair formula to this setting. For closed unit-length-scaled intervals of length 20 and starts [19,29,33,47], factors [15,5,1,6], edges are (1,2),(1,3),(2,3),(2,4),(3,4). Weighted capacities respectively 75,15,5,30,6. Pair s=1,t=2 minimum cut is 86 (S={1,3}, crossing 75+5+6=86); singleton degrees d_1=90,d_2=110 and only prefix between them c(1)=90, so unweighted formula would predict 90. Check all four assignments of remaining vertices: S={1} 90, S={1,3}86, S={1,4}126, S={1,3,4}110.

It fails even for monotone factors: length-20 starts [2,10,14,26], factors [5,7,10,19], same graph edges; pair s=3,t=4 has mincut 295 (S={1,3}, crossing 35+70+190=295) vs min(d_3=310,d_4=323,c(3)=323)=310. Other S={3}310, S={2,3}408, S={1,2,3}323. Thus global thesis here is strictly broader in factor scope but weaker in query scope than unit-capacity all-pairs theorem.

Related primary result, distinct objective: Bonsma's thesis "Sparse Cuts, Matching-Cuts and Leafy Trees in Graphs", Theorem 2.16, shows a sparsest cut minimizing |E(S,T)|/(|S||T|) in unit interval graphs has a prefix optimum (see https://ris.utwente.nl/ws/files/299123195/thesis_Bonsma.pdf, pp. 23–25). Its ordered-set density inequality uses the umbrella property, but it is not the absolute-capacity mincut formula proved here. No novelty assertion until a thorough literature comparison.

