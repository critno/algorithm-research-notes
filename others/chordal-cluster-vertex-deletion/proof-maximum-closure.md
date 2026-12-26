# Faster exact Cluster Vertex Deletion on chordal graphs by subtree closure

Research manuscript, 26 December 2026.

## Abstract

For a chordal graph with nonnegative real vertex weights, we optimize the weight of an induced disjoint union of cliques. This is the weighted Cluster Vertex Deletion problem in retention form. Cao and Li (arXiv:2604.20457, April 2026, Section 3) solve the problem in O(n^7) time by clique-tree dynamic programming and submodular minimization. Their dynamic program can instead be implemented by maximum weight closure. The key is to telescope the subproblem values on the clique tree, turning the residual cost of choosing one clique into a sum of nonnegative penalties of tree nodes covered by its vertices. A second observation eliminates the anchor vertex required by the previous formulation. Writing I for the total incidence count of maximal cliques and vertices, I <= n+m, the resulting algorithm is deterministic and strongly polynomial, with O(min{n I^2, I n^{omega+o(1)}}) arithmetic time for arbitrary real weights. For polynomially bounded integral weights the bound is I^{2+o(1)}. In the unweighted case a shared incremental matching implementation gives O(I^2) deterministic time and O(n+m) space. A Las Vegas algebraic implementation is developed in Section 7 and further accelerated in proof-lookahead-rank.md to O(n^{omega-1+o(1)} I) expected time for unit weights.

## 1. Problem, notation, and clique-tree preliminaries

Let G=(V,E) be a finite undirected chordal graph, with n vertices, m edges, and nonnegative weights w(v). We seek a maximum-weight subset S such that G[S] is a cluster graph, meaning that its connected components are complete graphs. Its complement is a minimum-weight Cluster Vertex Deletion set. Negative weights in the retention formulation are harmless: an optimum can omit every negative-weight vertex, since the feasible property is hereditary. The problem discussed here is not Cluster Editing, which has different complexity.

A chordal graph admits a clique tree T whose nodes are its maximal cliques; for each original vertex v the nodes containing v form a connected subtree T_v. In particular uv is an edge of G exactly when T_u and T_v intersect (for distinct u,v). We root T at an arbitrary maximal clique R. For disconnected G, solve its components separately, or join the clique trees by edges with empty separators. Write T_K for the descendant subtree of clique-tree node K, including K; define h(v), the home of v, as the unique highest node of T_v.

Define G_K as the induced subgraph on vertices whose homes lie in T_K. This is exactly the subproblem in Cao–Li: the union of vertices of all maximal cliques in T_K, with the parent clique of K removed (there is no parent for R). Indeed, T_v crosses the cut between K and its parent exactly when it contains both endpoints of the cut; this happens exactly for vertices present in T_K but whose home is outside it. In particular every T_v with h(v) in T_K is wholly contained in T_K.

Let psi_K be the optimal retained weight in G_K, and let

    B_K = sum_{J child of K} psi_J,
    L_K = psi_K - B_K.

The subgraphs G_J of distinct children J have no edges between them: their vertices have subtrees lying in disjoint descendant branches. They partition G_K after removing the vertices with home exactly K. Therefore their optimal solutions can be joined, and L_K >= 0. This nonnegativity is essential to the closure network below; it does not require any special property of the weights beyond retention feasibility.

The total vertex-clique incidence count I = sum_Q |Q| = sum_v |T_v| is at most n+m. To see this, take a perfect elimination ordering. The first vertex v of each maximal clique Q has every other member of Q among its later neighbors, which form a clique; maximality forces Q to equal v and all of those later neighbors. Distinct maximal cliques thus have distinct such witness vertices, and summing their sizes is bounded by the sum of 1 plus later degree over all original vertices, which is n+m. Standard chordal graph algorithms construct this representation in O(n+m) time.

## 2. Exact residual decomposition

Fix K and a nonempty clique C in G_K that intersects the maximal clique K. Since every vertex of G_K appearing in K has home K, C includes a vertex with home K. As every clique is contained in some maximal clique Q, C is a subset of Q for some descendant Q in T_K. Its union of subtrees

    U(C) = union_{v in C} T_v

is connected, contains Q and K, and lies in T_K. A vertex x of G_K lies outside N[C] (the closed neighborhood of C) if and only if T_x is disjoint from U(C). Such a connected T_x lies in precisely one fringe branch T_Z: a node Z outside U(C) whose parent belongs to U(C), together with its descendants. Conversely every vertex with home in T_Z has T_x wholly within T_Z, so survives. Thus G_K-N[C] is exactly the disjoint union of the subgraphs G_Z of fringe nodes. There are no edges between these subgraphs. The optimum residual weight is

    sum_{Z fringe of U(C)} psi_Z
    = B_K - sum_{Z in U(C), Z != K} L_Z.                 (1)

The equality telescopes: sum the identities psi_X=L_X+sum_child psi_Y over nodes X in U(C), canceling psi for all internal child nodes. Removing K's own identity gives (1).

Any induced cluster solution either has no vertex of home K, or has a single component C meeting K (since two retained vertices in K are adjacent). In the former case its best value is B_K. In the latter case the remaining components must avoid N[C], and (1) gives their optimum value. Hence

    L_K = max(0, max_{cliques C in G_K meeting K}
                       [w(C) - sum_{Z in U(C), Z != K} L_Z]).       (2)

This formula directly proves the original clique-tree dynamic program, without a submodularity argument.

## 3. Eliminating the anchor condition

Process nodes bottom-up. Suppose all proper descendant L_Z are known exactly. For any descendant maximal clique Q, allow arbitrary C contained in Q and G_K, including the empty subset. Define its profit by

    p_K(C)=w(C)-sum_{Z in U(C), Z != K} L_Z.

If C is nonempty and misses K, its connected union U(C) has a unique highest node H strictly below K. All vertices of C belong to G_H, and C intersects H. Applied at H, the already-established equation (2) shows

    w(C)-sum_{Z in U(C), Z != H} L_Z <= L_H.

Consequently p_K(C)<=0. The empty subset has profit 0 as well. It follows that maximizing over all subsets of each descendant Q, with no anchor restriction, returns the exact L_K: any strictly positive maximizer must meet K. Moreover no Q need be considered unless it contains a vertex with home precisely K. Indeed a subset meeting K necessarily contains such a vertex.

Call the pair (K,Q) relevant if Q contains an original vertex having home K. Each pair can be charged to one incidence (v,Q) with h(v)=K, so the number of relevant pairs is at most I.

## 4. Maximum closure implementation

For a relevant pair (K,Q), let A=Q intersect V(G_K). A can also be described by taking vertices v in Q whose home is equal to or below K on the ancestor path to Q. Build a bipartite directed closure network. Left vertices are all v in A, with gain w(v); right vertices are tree nodes Z in the union of their T_v, with penalty L_Z for Z!=K, and penalty zero for K. For each v in A, impose the implication v selected => every Z in T_v selected. There are no other implications. For a fixed left selection C, the least costly right selection is U(C); because right penalties are nonnegative, choosing further nodes cannot improve the value. Thus the maximum weight of a closed set is exactly max_{C subset A} p_K(C).

The standard reduction adds arcs from s to left vertices of capacities w(v), implication arcs v->Z of capacity M strictly larger than sum_v w(v), and right-node arcs to t of capacities L_Z (zero at K). A minimum cut has value at most sum_v w(v) and cannot cut an implication arc. Therefore the total left weight minus maximum flow is the desired profit. This also gives a maximizing C from the source side.

Set I_Q=sum_{v in Q}|T_v|. Each closure network has O(n) nodes and O(I_Q) arcs, at most I. Building it by scanning eligible vertices and their global subtree lists costs O(I_Q). Computing eligibility costs at most O(|Q|) by known home depths and an ancestor test. Clique-tree traversal enumerates relevant pairs by scanning the vertices of each Q and deduplicating homes with stamps in total O(I) time. If b_Q denotes the number of distinct home nodes among vertices in Q, then b_Q<=|Q| and

    sum_Q b_Q I_Q <= sum_Q |Q| I_Q <= I^2.               (3)

Hence applying Orlin's strongly polynomial O(N M)-time max-flow algorithm separately to each network gives O(n I^2) deterministic arithmetic time. Alternatively the deterministic strongly polynomial maximum-weight closure algorithm of Dadush, Orlin, Sidford and Vegh (arXiv:2510.20368, Corollary 1.2) takes N^{omega+o(1)} per network, giving I n^{omega+o(1)} total. Here omega is the matrix multiplication exponent; this implies at most n^{omega+2+o(1)}=n^{4.372+o(1)} at the present bound on omega. The minimum of the two estimates can be attained by choosing a bound based on n,I, or selecting a solver network by network.

For nonnegative integral original weights bounded by n^O(1), all L_Z and M are integers bounded by n^O(1). Deterministic exact directed max flow in M^{1+o(1)} time for polynomially bounded integral capacities (arXiv:2309.16629) instead yields I^{2+o(1)} total by (3); this arithmetic/word bound is not asserted for arbitrary real or arbitrary-length integer capacities. Rational weights can also use the strongly polynomial max-closure bound, without a weight-magnitude factor in the number of arithmetic operations. The ordinary bit-cost of exact rational arithmetic is a separate issue.

## 5. Shared incremental matching for unit weights

In the unweighted case, every w(v)=1, and each L_Z is a nonnegative integer. Fix a maximal clique Q. Consider a fixed bipartite graph with one left vertex per v in Q and one right vertex per clique-tree node Z, with edges v-Z exactly when Z in T_v. It has I_Q edges. A left vertex becomes active at the bottom-up processing of its home. The home nodes in Q all lie on the ancestor path from Q to R, so at stage K (a relevant home) the active left set is exactly Q intersect V(G_K). Each right node has capacity L_Z when known, and zero when unknown. An active left vertex can be matched to at most one incident right node. We maintain a maximum capacitated bipartite matching. Its size is the closure maxflow, ignoring irrelevant right nodes.

Before any new stage, all active left vertices are matched. At a relevant stage K, activate all left vertices with home K. Augment until the matching is maximum, just as in an ordinary alternating-path algorithm. All unmatched left vertices may be simultaneous BFS sources. Let delta_{KQ} be the number of unmatched active left vertices. Because every active T_v is in T_K, all its nodes other than K have known capacities. Node K has capacity zero at this time. Thus delta_{KQ} equals the maximum closure profit p_K for this Q.

Compute all delta_{KQ} using the relevant Q, and set L_K=max_Q delta_{KQ}, or zero if no pair is relevant. Then increase the right capacity of K to L_K, simultaneously in the structures for Q where needed. All active left vertices can now be matched: Hall's capacitated criterion for every subset C of active left vertices is
    |C| <= sum_{Z in U(C)} L_Z.
If C misses K, this follows from the anchor-removal inequality already proved. If C meets K, the deficit using capacities of the proper descendants is <=delta_{KQ}<=L_K. This proves the condition. Augment again to restore saturation.

There is no need to update an explicit data structure of Q when a right capacity changes at a node K not among its relevant homes. Such a change is read from the global L array whenever needed. If K is unknown during an earlier stage, no then-active left vertex touches it (all subtrees of previous active vertices lie below their home). Consequently new right capacities do not invalidate the saturation invariant.

For a *fixed* Q, every successful augmentation increases matching size by one, and no operation decreases it. There are at most |Q| successful augmentations through all stages, and at most b_Q unsuccessful alternating path searches used to detect maximum cardinality in the phases just before capacity installation. One further unsuccessful search per stage would have the same bound; after installation augmentation may simply stop when all active left vertices are matched. Each BFS takes O(I_Q), because every left vertex's adjacency may be scanned at most once and reverse arcs from right nodes lead only to their matched left vertices. Summing using (3) gives O(I^2) deterministic time.

We can obtain O(I+n) storage rather than sum_Q I_Q. Keep the original T_v arrays, the global L array, and for each Q a current assigned right node (or unmatched indication) per left vertex. Rebuild the occupancy and reverse matched lists from these assignments at each Q stage in O(|Q|) time, using global timestamped temporary arrays of size O(n+|Q|) to avoid clearing n entries. During a BFS, when first visiting a right node, if its occupancy is less than its L capacity an augmenting path ends there; otherwise traverse its list of assigned left vertices. Update lists along the augmenting path. This represents all Q networks implicitly and stores O(I) total assignments. The rebuilding costs sum_Q O(b_Q|Q|)<=O(I^2), and per-search costs remain O(I_Q).

## 6. Reconstruction and certificates

During the dynamic program record a winning maximal clique Q_K whenever L_K>0. To reconstruct G_K, if L_K=0 take the optimal solutions in its children. Otherwise rerun its closure network for Q_K with the computed L_Z of descendants and zero at K, obtain a maximizing left set C, and recurse on the fringe subtrees of U(C). Equation (1) proves exactness, and the union of all output C consists of the retained clique components. The set U(C) includes the path from K to Q_K, so no later recursive subproblem can contain this same Q_K. Distinct reconstruction clique-tree nodes have disjoint branches or descendant regions avoiding earlier chosen Q_K; hence each Q is used at most once in a positive reconstruction. This gives reconstruction time within the bounds above, including O(sum_Q |Q| I_Q) for the simple unit matching solver. Any implementation can instead find each reconstruction cut independently by integral or real max flow, as applicable.

There is also a useful global upper-bound certificate. Suppose all L_Z>=0, and for every maximal clique Q we check the single final capacity network with *all* vertices v in Q active and sink capacities L_Z everywhere, including the root. If it admits a flow saturating every source demand w(v), then for every clique C in G,

    w(C) <= sum_{Z in U(C)} L_Z.                         (4)

This follows by summing the capacities of right nodes adjacent to C, or by the cut constraint. For any induced cluster solution, distinct components C_i cannot have U(C_i) intersecting, because an intersection node would contain a pair of vertices from distinct components, making them adjacent. Thus summing (4) over components gives an upper bound sum_Z L_Z on the objective of *every* feasible solution. A feasible retained set of exactly this weight proves optimality, independently of how the L_Z were found.

In the deterministic algorithm the inequalities (4) were proved stage-by-stage. Also the global root value telescopes to psi_R=sum_Z L_Z. This certificate will be useful for converting the randomized rank implementation below to Las Vegas. For integer weights the final saturation checks use one static exact max-flow instance per Q, rather than one per relevant pair.

## 7. Optional faster algebraic unit-weight implementation

The preceding matching scheme requires its size (not a witness) at each stage; use dynamic rank to maintain this size. Fix Q with q=|Q|. For the right node Z, introduce L_Z independent unit clones when L_Z becomes known. In any exact run their total number across the entire clique tree is sum_Z L_Z=psi_R<=n. The clones adjacent to each v in Q are those of nodes Z in T_v.

Use a q-row matrix. Initially include one identity column e_v per inactive left vertex, no clone columns. When v activates replace e_v by zero. Each clone introduced at right node Z adds a column with independent random field entries in exactly its incident left rows and zero elsewhere. Include entries in inactive rows as well: the identity columns currently span those coordinate axes, so row elimination proves

    rank(matrix) = number of inactive rows
                 + rank(clone matrix restricted to active rows).

The generic rank of the latter bipartite adjacency matrix is its maximum matching size: nonzero minors require a matching, and a minor on a matched set has a determinant polynomial containing a distinct nonzero matching monomial. Evaluating over a sufficiently large finite field preserves all successive *correct* matrices with high probability by Schwartz-Zippel and a union bound. Along the all-correct execution path column updates and capacities are determined by the input, even if an erroneous earlier rank would have changed the future. One can therefore apply the union bound to this deterministic correct path; the dynamic rank algorithm itself is also robust to output-adaptive updates.

The matrix can be padded by zero rows and columns to a fixed square of side q+n, representing at most n clone additions; at most q identity columns are deleted. A rank-sensitive dynamic rank theorem of van den Brand, Kumar and Zhang (arXiv:2605.09917, Theorems 1.1 and 1.2) supports column updates with z changed entries in soft-O(r^{1.528}+z) time and preprocessing soft-O(nnz+r^omega), where r is current rank; rank is always at most q. Since z<=q, each Q costs soft-O(q^omega+(n+q)q^{1.528}), and summing gives

    soft-O(n^{1.528} I),

using omega-1<1.528 at present. The total possible column insertions across Q is O(n^2); constant-size bookkeeping per such update and per relevant pair also fits. To generate clone columns, precompute for each Q and Z the incident rows, which costs O(sum_Q I_Q)<=O(nI), or initialize q entries and test containment using a stored vertex-clique incidence matrix. The latter setup costs O(n^2), also within the bound. No linear-space claim is made for this algebraic variant.

In an execution, abort and restart if a computed L_K is negative, nonintegral or cumulative sum exceeds n. Each attempt then has O(n) clone additions per Q and polynomially many updates. On a correct attempt recover an actual retained set by using at most one static closure network for each Q during reconstruction as in Section 6. Check nonempty/root-meeting conditions whenever reconstructing a positive profit, and fail the attempt if reconstruction cannot proceed correctly. Verify feasibility of the retained set, equality of its weight to sum_Z L_Z, and the global certificate (4) by saturating all Q final networks. For unit weights, static exact integral maxflow with polynomially bounded capacities performs all reconstruction and verification in n^{1+o(1)} I time, since sum_Q I_Q<=nI. Correct inputs to these deterministic computations always succeed. If a rank error occurs, an accepted run nevertheless has an exact certificate and therefore produces an optimum. Choosing independent fresh field/randomness each attempt with constant success probability gives Las Vegas expected soft-O(n^{1.528} I) time. Taking the faster of this and the deterministic bound is useful: for dense graphs this is soft-O(n^{3.528}) rather than O(n^4), while for sparse graphs O(I^2) is preferable.

## 8. References and scope

- Cao and Li, arXiv:2604.20457v1 (April 2026), Section 3. The clique-tree DP and O(n^7) SFM implementation are their results; the telescoped closure reduction, anchor elimination, shared incremental implementation, and certificate-based algebraic improvement are the contributions in this note. https://arxiv.org/abs/2604.20457
- Orlin, Max Flows in O(nm) Time, or Better, STOC 2013. https://dspace.mit.edu/entities/publication/a8e3de96-c2b5-46ed-9ca3-0411c8549317
- Dadush, Orlin, Sidford, Vegh, From Incremental Transitive Cover to Strongly Polynomial Maximum Flow, Corollary 1.2, arXiv:2510.20368. https://arxiv.org/abs/2510.20368
- Deterministic exact max-flow/min-cost-flow for polynomially bounded integer data, arXiv:2309.16629. https://arxiv.org/abs/2309.16629
- van den Brand, Kumar, Zhang, Dynamic Rank, Basis, and Matching, arXiv:2605.09917, Theorems 1.1–1.2. https://arxiv.org/abs/2605.09917

All bounds assume a chordal input graph (or explicitly supplied valid clique tree), not arbitrary graphs. The real-weight algorithms are strongly polynomial arithmetic algorithms; integer almost-linear max-flow requires its own capacity bounds. This is an exact acceleration for an existing polynomially solvable problem. We do not claim a new general-graph Cluster Vertex Deletion approximation factor.
