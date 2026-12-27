# FPT-linear exact directed Steiner trees with few additive Monge types

## Statement

Consider the directed Steiner arborescence problem on a complete aligned Monge matrix of arbitrary real nonnegative offdiagonal costs, arbitrary root and arbitrary terminal subset. Completion diagonals may be arbitrary, including negative. All queries cost O(1). Let p be the number of maximal contiguous additive row classes: two rows in the same class differ by a constant over every column. Let q analogously count additive column classes. Put s=p+q. There is a deterministic exact f(s) n comparison/arithmetic algorithm, including optimal physical arborescence output, with f(s)=2^{O(s^2 log(s+2))}. Space f(s)+O(n) suffices by enumerating templates sequentially and storing only their small assignment DP and the best witness.

In particular the result is linear in n for a fixed number d of distinct real offdiagonal cost values, with f(O(d^2)) parameter dependence, or fixed bounded nonnegative integer costs. No requirement that diagonal completions are minima, or that optional vertices are zero-covered. Costs and magnitudes may be arbitrary reals, no integral arithmetic assumption.

## 1. Detecting and factoring additive classes

Adjacent row difference W_(i+1,j)-W_(i,j) is nonincreasing in column j by Monge. Hence it is constant iff its first and last values agree. A scan comparing the nonincreasing sequence W_(i,n)-W_(i,1) identifies the p row classes. Transpose gives q column classes. These operations use O(n) matrix entries. Choose representative i_R per row class R, j_C per column class C. Define a_i=W_(i,1)-W_(i_R,1), b_j=W_(1,j)-W_(1,j_C), K_RC=W_(i_R,j_C). Then for every entry, including the fictitious diagonal,
 W_ij = a_i + b_j + K_(R(i),C(j)).
The partition into full types (R(i),C(i)) is a common interval refinement with at most p+q-1 nonempty classes. K requires p q queries. Row offsets and column offsets can be signed even though every actual arc cost is nonnegative.

If there are only d distinct actual offdiagonal values, for interior row i the endpoint difference W_(i,n)-W_(i,1) belongs a set of at most d² reals; only the two endpoint rows can involve a fictitious diagonal. Its monotonicity ensures at most d²+2 runs, so p<=d²+2; similarly q<=d²+2. For nonnegative integer costs <=W there are at most 2W+1 interior difference values. No discovery of all distinct matrix entries is needed.

## 2. An optimum is a small core and direct terminal leaves

Remove root r from required set T if present. Fix any optimum original arborescence A. From each additive row class used by A, choose one vertex h minimizing a_h among A's vertices in that class (tie arbitrary); denote all selected representatives H, |H|<=p. They may be actual required terminals, optional vertices or r. Keep all vertices with offset at least a_h in their class; classes not used by A absent. This restricted graph contains A. For each t in T minus H, define
 B_t=min_{h in H} W_ht.
Here every h differs from t, so actual arcs exist. If u->t is any actual arc with u allowed, its row class representative h has a_h<=a_u and same K component, hence W_ut>=W_ht>=B_t. Modify only columns of these nonhub required vertices t by subtracting B_t; no other columns modified. The resulting graph W' is still row-additive and has nonnegative actual costs. Every nonhub required t has a zero-cost arc from some h.

For any feasible original Steiner tree in the restricted graph, its original cost equals its W' cost plus sum of B_t, since each required t!=r has exactly one parent. Take a rooted subtree P of A consisting of the union of root-to-h paths for h in H. Nonnegative W' implies its reduced cost <= reduced cost of A. Once P reaches H, add the zero arcs h->t for required t not already in P. P extended by these leaves is a valid Steiner tree; costs cannot exceed original optimum. In particular an optimum of this form exists. This argument chooses H from an original optimum only for an existence proof; its actual values are not known.

## 3. Bound the core size independently of n

Every leaf of P is in H (unless singleton root). There are at most |H|-1 vertices of outdegree >=2. Explicitly distinguish r, all H, and all branching vertices; the number distinguished is at most 2p. The paths between them have only nondistinguished, degree-one internal vertices.

Suppose such a path contains two internal vertices u,v of the same additive row class, u before v, separated by at least one intermediate w (first successor of u). Let y be the successor of v. Since w!=v, v->w is an actual arc of the restricted graph, of nonnegative W' cost. Row additivity survives the column modifications, so
 W'_uw = W'_vw + (a_u-a_v) >= a_u-a_v.
Consequently the W' cost of the whole u-to-v segment (nonnegative edges) is at least a_u-a_v. But also
 W'_uy = W'_vy + (a_u-a_v).
Thus replacing the entire u...v->y portion by u->y cannot increase reduced cost. The tree stays acyclic: it shortcuts along an existing directed path, dropping only internal nonhub vertices with no other core children. No required hub removed, and any removed nonhub required terminals are reattached afterward by their zero arcs. Every operation strictly reduces core size. Repeat until no row class occurs at nonadjacent internal positions on a distinguished path. Each row class then occurs at most twice, and if twice the two occurrences are adjacent. Therefore each such path has at most 2p internal vertices. The distinguished tree has at most 2p-1 paths, so
 L=2p+(2p-1)2p=4p²
is an upper bound on total core vertices. The singleton-root case is also covered. Branch and hub choices may overlap, but can only reduce the bound. Note we need only row classes for compression, not column classes, and never rely on a fictitious self edge (the nonadjacent condition ensures w!=v).

There consequently exists an optimum original solution consisting of a rooted core of at most L vertices, followed by one direct attaching edge for every required terminal outside its core. Every such attachment's parent can be selected among H, choosing the cheapest outgoing arc from H. In particular, among terminals sharing a column class C, the same representative h in H minimizes W_ht=a_h+b_t+K_(R(h),C) whenever t is outside core. This is independent of the terminal's own b_t. The optimum produced above has this property (choose deterministic tie). Feasible solutions generated by the algorithm below need not ensure that their selected hubs are actual row-wise minima; the existence theorem guarantees at least one optimal enumerated template.

## 4. Enumerate and optimize small templates

Enumerate all abstract rooted trees on <=L labelled slots, plus for each slot (i) one full type (R,C), (ii) whether its assigned vertex belongs to T, (iii) whether it is a designated hub. Fix root slot to physical r, not a member of T. Designated hubs can be any nonempty subset, or simply allow all core slots; allowing all is equivalent for correctness, since the structural optimum is included and extra available choices may only improve. The singleton case uses root as hub. For every column class C choose one hub slot g(C) to attach all terminals of C outside core. This yields at most
 L^{O(L)} (p+q)^{O(L)} 2^{O(L)} L^q
templates, bounded by 2^{O(s² log(s+2))}. Filter infeasible flags/types and root type. For each column class C let N_C count all T in C and M_C count slots flagged T with that column class. If M_C>N_C reject. Counts of attached leaves outside core are N_C-M_C.

Given distinct actual assignment x_i to each slot i with its specified full type and terminal flag, template cost is
 sum_(i->j core edge) [a_(x_i)+b_(x_j)+K_(R_i,C_j)]
 + sum_(t in T) b_t - sum_(j flagged T) b_(x_j)
 + sum_C (N_C-M_C) [a_(x_g(C))+K_(R_g(C),C)].
The middle difference accounts exactly for b_t of the direct terminal leaves; the core edges already contribute all incoming costs of core terminals. This formula is valid even if root physical r is not an optimal hub, and even if some nonhub core vertices are terminal leaves. All attachments go to distinct vertices outside core, so no loops or cycles. The template is a physically valid rooted Steiner arborescence when all slots receive distinct permitted vertices. The displayed objective, after collecting terms by slot, is a fixed constant plus a sum of independent slot scores alpha_i a_v + beta_i b_v, with coefficients determined solely by template. All numbers computed exactly; constants include the known K and sum_T b.

Fix root assignment and include its score in constant. Process physical vertices other than r one by one in a subset DP over the nonroot labelled slots, either skip vertex or assign it to any compatible currently unoccupied slot, adding its slot score. Standard 0/1 recurrence by fresh layer (or descending popcount) yields exact cheapest distinct assignment in O(n L 2^L) time and O(2^L) numeric space. To recover without n times 2^L storage, one may instead keep for each slot its L cheapest compatible vertices by scanning and maintaining a size-L list in O(n L²) time. The union has <=L² vertices. There exists an optimum assignment using only this union: if a slot currently takes a vertex outside its L cheapest list, at most L-1 other slots consume list vertices, so replace with some unused listed vertex of no higher score. Repeat. Then run subset DP on this bounded candidate set with backpointers O(L² 2^L) space, store optimal physical IDs for the best template. The same proof works for ties with fixed index tie order. Root excluded from these lists. If any slot cannot be assigned, template infeasible.

Choose minimum finite template cost, and emit its physical core edges plus one edge from chosen hub to every original terminal outside core according to specified column class. This is O(n) output recovery. Every candidate is valid, and Sections 2-3 guarantee an optimum candidate, hence exactness. Total time 2^{O(s² log(s+2))} n and space O(n)+2^{O(s²)}. All cost comparisons/additions/multiplications by integer slot degrees or terminal counts are strongly polynomial, no weight range dependence.

## 5. Scope and simpler XP when only p bounded

If p fixed but q unbounded, an immediate exact XP follows by enumerating the actual H=(n+1)^p choices, restricting each class to offsets >= representative (empty if absent), rejecting if root/T excluded, subtracting the nonhub terminal baseline, and solving Steiner to H via usual subset DP with linear Monge multisource closure. Cost O((n+1)^p 3^p n), no need q. The FPT-linear theorem above instead assumes bounded p+q to guess a common attachment hub per column class and separate the slot objective. Without that condition, attaching costs can vary across all terminal columns; no claim of FPT in p alone yet.

This result is on complete aligned matrices. The nonnegative actual costs used in the shortcut argument must be preserved in the reduced graph; our per-required-column shift ensures exactly that. It does not imply the result for arbitrary sparse Monge masks or independently permuted rows/columns. The class decomposition and structural proof are elementary; the only algorithmic subroutine in the main FPT theorem is finite subset assignment. No novelty claim for the known general directed Steiner subset DP in the XP alternative.
