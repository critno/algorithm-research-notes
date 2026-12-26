# Exact positive single-demand sensitivity oracle for weighted tree 2-median

Given a fixed tree of n vertices, arbitrary nonnegative real vertex demands and positive real edge lengths, preprocess in O(n log^2 n) time and O(n log n) space. Query a vertex v and a nonnegative real increment delta. Return the exact optimum 2-median value after increasing only v's demand by delta, and one achieving pair of centers, in O(log^2 n) time. Each query is relative to the same fixed base demands, not cumulatively dynamic. For vertex clients, continuous and vertex facility optima coincide. The result also computes all n forced-first-center 2-median optima within the preprocessing bound. Novelty priority not asserted.

## Oriented edge split gain

Let C(a)=sum_i w_i d(i,a). For each oriented cut component S obtained by deleting edge uv, let u belong to S, A=V\S, W_S=sum_{i in S}w_i, D_S=sum_{i in S}w_i d(i,u), M_S=min_{b in S}sum_{i in S}w_i d(i,b), and preserve a minimizing vertex b_S. Put G_S=D_S-M_S. For any a in A, forcing first center a and assigning S to b_S instead reduces its assigned-demand cost relative to single center a by
G_S+W_S d(a,u).
Indeed d(a,i)=d(a,u)+d(u,i) for i in S.

Let F(a) denote minimum 2-median cost among all pairs containing a. Then
F(a)=C(a)-max_{S: a not in S}(G_S+W_S d(a,u)).
For every split the optimum allowing actual nearest assignment is no worse than the displayed assigned cost, hence F(a) <= each displayed split cost. Conversely an optimal pair with first a and second b can be chosen distinct when n>=2 and partitioned into two connected nearest regions by one edge along the a-b path (ties consistently assigned). Its opposite-side weighted median can replace b, and the displayed split cost is no greater than this pair's cost. Equality follows. A pair attaining the formula is (a,b_S), because otherwise it would have actual cost below F(a), a contradiction. Handle n=1 separately.

All W_S,D_S and C(a) are computed by DFS/reroot. All component 1-median values M_S can be computed in O(n log n) using the standard threshold-on-heavy-arm method: root at a weighted median r, so every proper subtree weight <=W/2. For descendant component T_u its shallowest median follows heavy-by-weight children while their subtree mass >W_u/2; one monotone two-pointer per heavy path or binary lifting along it. For complement V\T_u, the median is r or on the heavy arm of a root branch other than the branch containing u. The affected branch loses all W_u, while its weight before deletion was <=W/2, so its remaining mass <= (W-W_u)/2. Among unaffected branches only the largest (or second if largest is excluded) can exceed half. Follow its fixed heavy arm threshold (W-W_u)/2 by binary search. If all weights zero, choose arbitrary component endpoint. Median costs from base C, subtree depth sums and distances: for z in T_u,
cost(T_u,z)=sum_{i in T_u} w_i d(i,z) = C(z)-[C(u)-D_Tu+W_out d(u,z)].
For z outside T_u,
cost(out,z)=C(z)-[D_Tu+W_Tu d(u,z)].
Use standard LCA or root-distance queries. All in O(n log n).

## Computing all eligible maximum gains

Every oriented record is associated with edge uv, source site u in S and allowed queries in the opposite component A. Standard centroid decomposition of the original tree partitions recursively into connected induced subtrees. At a centroid c of current component H, divide vertices into branches H_1,...,H_d and singleton {c}. Process only original edges still internal to H; all earlier removed edges have already had all eligible relevant interactions handled.

For a nonincident edge uv located in branch H_j, exactly one orientation has c in A, the allowed side. It is eligible for all queries in all other branches and c. The reverse orientation is eligible only in H_j. Across branches, d(a,u)=d(a,c)+d(c,u). Thus emit a line of slope W_S and intercept G_S+W_S d(c,u), colored j, and query it at t=d(c,a) only if query color differs from j. Do likewise for edge incident c with site u!=c and allowed side containing c. For the reverse orientation of an incident edge, site c and allowed queries exactly one branch H_j; directly evaluate its line of slope W_S and intercept G_S for all vertices in H_j. All such evaluations together O(|H|). Every eligible pair with source edge incident c or nonincident source and query outside its branch is processed at this level. Every other eligible pair remains in the unique child component, except that absent or incident edge is never required again. Hence all eligible interactions are considered exactly in their first separation, with exact distances.

Efficient colored cross-max: sort lines by slope and queries by argument in O(|H| log |H|) comparison time. Build a binary decomposition of colors with balanced number of color leaves (including singleton c). At each internal node, construct upper hull of left group's sorted lines and sweep right group's argument-sorted queries through it, and vice versa. Standard monotone hull construction and query scan linear in both lists; equal slopes retain largest intercept and an attaining orientation; ties at equal intersection choose either. Partition the sorted lists stably into descendant groups. Each pair of different colors separates once, so maximum eligible value is found. Total O(|H| log |H|) work. Memory linear per level via DFS, or O(|H| log |H|) transient; use stable partition arrays with disjoint slices and process recursively for linear scratch. Every original vertex/edge appears in O(log n) centroid levels, O(n log^2 n) work. Preserve best orientation for each a. This establishes every F(a) and witness b(a).

## Sensitivity reduction

After a nonnegative increment at v, pair (a,b) has cost baseCost(a,b)+delta min(d(v,a),d(v,b)). Swap minima and use pair symmetry:
OPT(v,delta)=min_a [F(a)+delta d(v,a)].
This identity relies critically on delta>=0; for negative delta, min cannot be swapped with maximum of the two weighted-distance terms.

To answer queries, reuse a standard centroid decomposition. At each centroid c, store one line L_{c,a}(t)=F(a)+d(c,a)t for every a of its current component H. Construct lower hull by sorting slope, retaining source vertex of winning line. For query vertex v, visit its centroid ancestors c, and minimize
min_{a in H}L_{c,a}(delta)+delta d(v,c).
Each term is at least F(a)+delta d(v,a) by triangle inequality and delta>=0. For every a there is an ancestor centroid of query v at which a and v first separate (or one is centroid), hence d(v,a)=d(v,c)+d(c,a), so one candidate attains exact global optimum. This proves equality. Binary search each stored hull in O(log n), O(log n) ancestors. The argmin a and precomputed b(a) return a true optimal pair: if b(a) is closer to v, actual objective can only be lower, which would contradict the exact minimum. Degenerate delta=0 works as well. Store centroid distances for each vertex in O(n log n) space. Total hull preprocessing O(n log^2 n), storage O(n log n).

This query supports arbitrary real update magnitude, not just bounded integer increments, but queries are independent one-point positive perturbations only. Input edge lengths cannot be changed by this oracle.
