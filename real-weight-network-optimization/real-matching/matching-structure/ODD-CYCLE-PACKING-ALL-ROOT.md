# All-root minimum matching with few vertex-disjoint odd cycles

## Result and model

For an undirected loopless graph G on n odd vertices with arbitrary real edge costs, define U(v)=min cost of a perfect matching on G-v (infinity if infeasible). Let k be the maximum number of vertex-disjoint odd cycles in G. The entire array U and a compact recipe for extracting an optimal matching for any feasible v are computable in

  O(T_card(m+n) + T_assign(m+n) + T_consSSSP(m+n) + (k+1)(m+n log n)).

Here T_card is maximum cardinality matching, T_assign is minimum cost perfect assignment in a bipartite graph with arbitrary real costs, and T_consSSSP is directed single-source shortest paths on conservative arbitrary-real graphs. All black-box calls are on O(m+n) input size. In particular if the claimed Dec 2026 Matoya real-weight assignment and associated bounded-integral real-cost mincost-flow transfer are used, and near-linear unweighted general matching is available in its stated model, this gives conditional near-linear time for polylogarithmic k. Without those black boxes the displayed parameter-sensitive bound remains valid. k is not needed by the algorithm. A graph with an odd-cycle transversal of size r has k<=r.

The even case perfect matching version simply omits the artificial critical completion and last search, giving the same dependence, with at most k/2 augmentations after fractional initialization.

## Critical completion

First compute unweighted maximum cardinality matching. If size <(n-1)/2, every U(v) is infinity. Otherwise add vertices a,b and the edge ab of cost 0. Add edges from both a and b to all original vertices, of cost H=4(n+3)R, where R=max(1,max_e |c(e)|). Call this odd graph G+.

G+ is critical (deletion of any vertex leaves a perfect matching): deleting either auxiliary vertex leaves the other able to match the unique free vertex of the known original near-perfect. Deleting an original vertex from that near-perfect either preserves an exact perfect matching on the remaining original vertices, or leaves two free vertices; use ab in the former case and match the two free vertices to a,b in the latter.

For an original v, every matching on G+-v that contains ab costs at most (n-1)R/2 in absolute value, and corresponds exactly to one in G-v. A matching not containing ab has two H edges and remaining original costs with absolute total at most (n-1)R, hence cost >H. Consequently U(v)=U+(v) if U+(v)<H, and infinity otherwise. This uses only additions, comparisons and multiplication by n, no bound on input bit length or dynamic numerical scaling.

## Fractional initialization of structured matching

Add another dummy d adjacent to every vertex of G+ at zero cost. The resulting even graph J has a perfect matching. In its bipartite double cover use one vertex copy on each side, and for each undirected edge uv arcs u_L v_R and v_L u_R of the same cost. Find a minimum-cost perfect assignment P. It is a permutation of the vertices decomposed into vertex-disjoint directed cycles, each of length >=2.

Obtain feasible dual assignment vectors a_i,b_j with equality on P's edges. If only P is returned, let r(j) be its assigned row in column j. Build directed arcs r(j)->i of length c_ij-c_r(j)j for all assignment edges, and add a zero super-source to every row. Any negative cycle would improve P by a cyclic exchange, contradiction. Let a be shortest distances from the super-source; set b_j=c_r(j)j-a_r(j). Triangle inequalities guarantee a_i+b_j<=c_ij, with equality on P. The symmetrized vertex price y_v=(a_v+b_v)/2 is feasible y_u+y_v<=c_uv. Moreover every undirected edge traversed by P is tight: if only one orientation is selected, the two opposite constraints have nonnegative slacks, but summed across P and its reverse the total slack is zero because both are optima and both use every row and column. Thus each selected orientation, in either direction, is tight.

Round even cycles to alternating matching edges, odd cycles to alternating edges leaving a vertex free. For the cycle containing d choose d as free if odd, otherwise its matching edge gets removed when deleting d. The result M is a matching of G+ consisting entirely of y-tight edges; y is feasible on G+. It has at most k+4 free vertices: each odd cycle of J avoiding a,b,d is an odd cycle in G, at most k disjoint; at most 3 cycles use auxiliary vertices; removing d can create at most one further free vertex. Note that the number of free vertices is odd, as G+ is odd.

## Weighted blossom continuation and all-root readout

Use the exact minimum critical matching algorithm of Gabow and Tarjan, Faster Scaling Algorithms for General Graph Matching Problems, Section 1.1 (https://web.eecs.umich.edu/~pettie/matching/Gabow-Tarjan-scaling-general-graph-matching.pdf). Its basic non-scaling Edmonds search accepts a structured matching: a blossom forest and a matching, counts z(B)>=0 for nonroot blossoms, vertex y, dominated edges y_u+y_v-sum_{B containing both endpoints}z(B)<=c_uv, and equality for matched and blossom-cycle edges. In our initialization take singleton forest and z=0, satisfying precisely these conditions. Initial free vertex prices need not coincide: domination and tight-blossom membership are the invariants required for search; the cardinality-priority search does not use a stopping-at-zero-free-price rule.

Each search grows alternating trees, contracts outer-outer odd cycles, expands zero-price inner blossoms, and raises dual prices until discovery of a tight augmentation or complete single blossom with one free vertex. In a critical graph all searches except the last augment one edge; the last absorbs all vertices into a blossom tree. These are the grow/shrink/expand/dual adjustment steps of the cited Section 1.1. Gabow, Data Structures for Weighted Matching and Extensions to b-matching and f-factors (https://arxiv.org/abs/1611.07541), states O(m+n log n) time for a search including these steps and O(n) augmentation; the bound includes the same final nonaugmenting search since its data structure analysis counts grow/expand, outer additions, edge inspections and merges, not the existence of a second free root. No bit scaling is needed; real arithmetic/comparison suffices. Starting from M this uses at most (k+3)/2 augmentations plus one final search (round harmlessly to integers).

Optimal structured tree has all the vertices in the top blossom, each node B odd, each internal child quotient an odd cycle of tight original edges. For any designated free vertex v, recursively match alternate cycle edges avoiding the child containing v, then recur at the chosen endpoint in each other child (and at v in the omitted child). Every edge selected is tight, and every nonleaf B contains exactly floor(|B|/2) matched edges, including root. Thus exact readout simultaneously for all roots:

  U+(v)=sum_{u != v} y_u - sum_{B internal} floor(|B|/2) z(B).

Every competing v-matching uses at most floor(|B|/2) internal edges of B, and root count fixed, so domination and nonnegative nonroot z certify this value. The right side is a shared constant minus y_v. All values in linear time and per chosen v recover a matching of G+ in O(n), then strip ab (the inequality U+(v)<H ensures every optimum actually uses ab).

## Application: prescribed laminar one-entry constraints

Apply to each odd quotient of the laminar constrained matching DP in LAMINAR-QUOTIENT-MATCHING.md; invoke even-case solve at root. The transformed edge weights include child profiles and may be arbitrary real. Discard nonexistent ports rather than infinite costs. Let k_max be maximum odd-cycle packing number over these quotient graphs. Sum quotient edges <=m, sum quotient vertices=O(n); hence entire constrained optimum and witness in near-linear time times O(k_max+1), plus black-box costs as above. If each quotient admits small OCT, this strengthens exponential enumeration to linear dependence on packing number. The prescribed family is not discovered by this result.
