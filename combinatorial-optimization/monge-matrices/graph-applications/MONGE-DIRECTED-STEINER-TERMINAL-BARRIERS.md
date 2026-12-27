# Exact directed Steiner trees with ordered Monge terminal barriers

## Main theorem

Let V={1,...,n} in a fixed order, r in V a root, and T any required terminal set. Every ordered pair u!=v is an arc with nonnegative real cost W_uv. A finite completion W is Monge in the same vertex order on rows and columns: W_ac+W_bd <= W_ad+W_bc for a<b,c<d. Diagonal values are not arc costs. Call a required terminal j **good** if W_jj <= W_ij for every i!=j. All optional vertices and the root may have arbitrary diagonal values. Let h be the number of required terminals not good; exclude r from T if present.

There is a deterministic exact O(3^h n) comparison/arithmetic algorithm with O(2^h n) working space, including an optimal physical Steiner arborescence, given unit-cost matrix oracle and the ordered Monge searches used in the earlier linear SSSP theorem. In particular if every required terminal is good, arbitrary optional costs and arbitrary r are allowed, and the runtime and space are linear. A natural fully good example is W_ij = a_j + f(x_j-x_i) for x_i increasing, convex nonnegative f minimized at zero, arbitrary nonnegative arrival fee a_j. General optional entries need not belong to this family: the only hypotheses are finite Monge completion, nonnegative actual arcs and the terminal-specific column conditions. This is not a general unrestricted directed Steiner result.

## 1. Uncrossing a terminal barrier

Among minimum-cost feasible Steiner arborescences choose one minimizing the sum of rank lengths |u-v| of its arcs. Such a choice exists since finitely many trees. Let u->v be an arc and let a required good terminal j strictly between u and v. Monge, applied to the two rows u,j and two columns j,v (or their reversed simultaneous order), gives
 W_uj + W_jv <= W_uv + W_jj.
Since j is good, W_uj >= W_jj, so W_jv <= W_uv.

If j is an ancestor of u (including the root possibility), replace u->v by j->v. This is still an arborescence, no cost increase, and strictly shorter rank length.

Otherwise j is not the root and has a tree parent p. Delete p->j, insert u->j. This is acyclic since u is not a descendant of j, and all vertices stay attached to the root. Now replace u->v by j->v. At this point j is a child of u, so is outside the subtree of v (j and v are distinct children of u); the second replacement is valid even when j was initially a descendant of v. The two new edges cost no more than the two old edges because W_pj >= W_jj:
 W_uj + W_jv <= W_uv + W_jj <= W_uv + W_pj.
The new rank lengths sum to |u-v|, while the old sum was |u-v|+|p-j| > |u-v|. Again contradict minimality.

Thus no optimal chosen tree edge crosses a required good terminal in its interior. The proof does not need any condition on diagonal of either endpoint or optional vertices. It also does not require strictly positive costs.

## 2. Independent closed intervals

Sort the good required terminals g_1<...<g_k (a scan suffices). Make the closed blocks [1,g_1], [g_i,g_{i+1}] and [g_k,n]; no good terminals means one block [1,n]. Coincident rank endpoints can be retained as singleton blocks, or removed when empty of nontrivial arcs. Consecutive blocks share exactly one boundary terminal; all arcs of a minimizing tree lie inside one block by Section 1.

If r is strictly between boundaries of a unique central block, each block to its left has its RIGHT endpoint as local root, each block to its right has its LEFT endpoint as local root, and the central local root is r. If r itself equals a boundary good terminal (when r was included separately as a good barrier), the adjacent blocks both start at r and orientation is left/right outward. Each local required set consists of all original required terminals in that block, except the local root. Edges outside all required terminals need not be pruned specially: blocks with no additional local target have empty optimum.

Why exact decomposition holds: in the union of the blocks, crossing from one block to the next requires their single shared vertex, so the path from global r to any vertex of an exterior block enters that block at its nearer-root boundary. A simple path to any local terminal cannot leave and reenter the same block via the same boundary; leaving via the other endpoint cannot return except via that endpoint itself because the block-incidence graph is a path. For the central block, simple paths to its vertices stay in it. Thus the minimizing tree restricted to each block contains sufficient local paths from the prescribed local root, and local optimum sum is <= tree cost. Conversely a collection of local rooted arborescences reaches all global terminals when united, by induction outwards from the central block. Their edge sets are disjoint (blocks intersect only at vertices); nonnegative costs allow us to extract a rooted tree of no greater cost. Equality follows. In fact their union is already a tree if each local tree contains its required shared endpoints and no unused outside vertex is duplicated.

Each noncentral block has at most one good terminal target (its farther endpoint), central block at most two good endpoints, and each contains at most h bad terminals. Sum of block sizes <= n+k <= 2n, including the two exterior blocks. Constant-size exceptional cases r=n, r=1, empty T use the obvious conventions.

## 3. Directed Steiner DP inside each block

For a block I with t required vertices, for each subset S of these vertices and every v in I define F_S(v) as minimum cost of a directed Steiner arborescence rooted at v reaching S. F_empty(v)=0. For S={a}, F_S(v)=D_I(v,a), obtained by reverse SSSP. For larger S define
 H_S(x)=min over nonempty proper A subset S [F_A(x)+F_(S minus A)(x)],
 F_S(v)=min_x [D_I(v,x)+H_S(x)].
These recurrences are exact: any solution can be pruned of irrelevant leaves, and the common initial path from v up to the first branch (or the first terminal encountered) ends at x. At x split the remaining target set into two nonempty parts from distinct child subtrees, possibly one part={x} when x is a target. The root-to-x path and the two child witnesses have disjoint arcs, giving lower bound by the displayed recurrence. Conversely combining any shortest path and two subtree witnesses reaches all targets; take a rooted tree from the union, nonnegative costs ensure its cost is at most the formula. If v itself is a terminal, allow x=v and one part={v}. The singleton and zero-terminal cases are explicit.

Compute H_S in O(2^|S| |I|) directly, but compute the second recurrence by a SINGLE reverse-graph arbitrary-seed shortest-path closure with seed H_S(x). Transposing Monge preserves Monge and interval restriction preserves it. The aligned Monge linear SSSP primitive from LINEAR-ALIGNED-MONGE-ARBORESCENCE.md Section 7 (or the sharper two-reverse-bound proof) already works with arbitrary initial labels: by choosing an attaining starting seed then a shortest path, the same constant directional-closure/full-matrix-vector template computes the multisource vector. It uses ordinary ordered triangular totally monotone online searches and two triangular static SMAWK searches; it does not introduce a new unordered super-source into the cost matrix. For recovery, annotate each seed with its origin and choose lexicographically minimum-hop optimum; a final full relaxation yields witnesses with decreasing hop count to a seed. Ties between a direct seed and an equal path may stop at the seed.

Summing the subpartition counts yields O(3^t |I|) time and O(2^t |I|) table space; retain attaining partition and seed-path parent data for witness. Recursively expand a final chosen state: its binary partition tree has at most 2t-1 nodes since nonempty parts are disjoint, each with path length <=|I|. Thus recovery O(t |I|), within stated bound. Deduplicate edge union or DFS directly, retaining each only once in the final reachability tree. No claim of a new general Steiner subset DP; the contribution is barrier uncrossing and implicit linear Monge evaluation.

Since t<=h+2 per block, sum of these costs O(3^h n), and working space O(2^h n). When h=0 each block is a one-target shortest path or has zero targets, except the central block which may have two. For two targets a,b the formula reduces to min_x D_I(r,x)+D_I(x,a)+D_I(x,b): three linear SSSP runs (one forward and two reverse) and one minimum scan suffice. This proves exact linear runtime and witness in the all-good case.

If the set of good terminals is not given, compute minimum of each actual off-diagonal column via the two static triangular Monge searches and compare to completion W_jj, all O(n). If every vertex has minimum diagonal, Section 1 applies even to optional included vertices, so canonical optimum is just the oriented chain of its selected vertices; each mandatory consecutive gap can instead be solved by one directional Monge DAG closure. The stronger terminal-only hypothesis does not imply this chain property for optional vertices and uses unrestricted within-block shortest paths.

## Scope

No literature novelty claim for general Monge Steiner trees is made. Existing Monge SSSP and online search primitives, and standard directed Steiner Dreyfus-Wagner DP, are reused exactly. Without the good-terminal property the two-edge exchange may increase cost by W_jj-W_pj; arbitrary finite completion diagonal does not suffice. The barrier parameter is supplied by the actual matrix oracle, not by assumed signs of fictitious loops. A sparse monotone legality mask extension is possible by lex penalty only if the terminal diagonal's penalty is a column minimum as well and actual secondary costs remain nonnegative; omitted here.
