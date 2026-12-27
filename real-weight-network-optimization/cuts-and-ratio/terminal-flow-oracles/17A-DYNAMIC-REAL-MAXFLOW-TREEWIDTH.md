# Fully dynamic exact real-capacity maxflow on a supplied bounded-treewidth host with random-access flow witnesses

## Theorem

Given a directed host graph and a supplied tree decomposition of width t and O(n) bags, maintain arbitrary nonnegative real capacities on its arcs under point updates (zero means deletion; adding an arc permitted if its endpoints occur together in a host bag). For simplicity preassign every allowed unordered vertex pair to a bag containing it, and represent both orientations by aggregate capacity records. There are O(t^2 n) such pair occurrences even with repetitions; the unique allowed pairs can be deduplicated. Parallel arc records are supported by summing capacities and later splitting aggregate flow deterministically.

A deterministic structure uses 2^{O(t)}n preprocessing operations and space, plus reading and storing initial arc records. It supports in 2^{O(t)} log(n+2) operations:
- a capacity change to any assigned aggregate arc;
- a query for the exact maximum s-t flow value for arbitrary distinct s,t;
- a query for the side of a specified vertex in a consistently chosen minimum s-t cut;
- a query for the exact value of an arc in a consistently chosen maximum s-t flow.

A full optimal flow or cut can be expanded in 2^{O(t)}n plus output time. Real field arithmetic/comparisons suffice, no general maxflow black box is used. Query-specific s,t are temporarily exposed, with all deterministic choices reproducible; multiple arc flow queries at the same graph state and same s,t refer to one common feasible optimum. If individual parallel records must be queried, an additional O(log M) prefix-sum lookup allows deterministic distribution of an aggregate arc flow in a fixed record order. A fixed host decomposition is an explicit assumption; arbitrary insertions violating its bags are not claimed. Infinite capacities may be treated separately; theorem uses finite nonnegative reals.

Underlying ingredients: Hagerup, Katajainen, Nishimura and Ragde, JCSS 1998, known external-flow cut-function projection and static linear algorithms for fixed-width graphs; Alstrup, Holm, de Lichtenberg, Thorup, *Maintaining Information in Fully-Dynamic Trees with Top Trees*, https://arxiv.org/abs/cs/0310065, logarithmic-depth binary clusters with at most two boundary tree nodes. The new useful component is the direct single-exponential cut-table merge and deterministic base-polytope reconstruction supporting random access to a globally consistent flow. This is not yet a definitive priority claim.

## 1. Balanced interfaces

Use the given bag tree, attach a private pendant leaf edge for each allowed aggregate directed arc to its assigned bag, and attach a marker pendant edge for every graph vertex to a chosen home bag. Each marker's leaf carries only its vertex, not a physical network arc. A balanced binary top-tree decomposition of this augmented static tree has O(number of tree edges) clusters, height O(log(n+2)+log(t+2)), and each cluster is a connected subtree of tree edges with at most two boundary tree vertices (nodes also incident to tree edges outside the cluster).

Associate a graph piece with each cluster: all actual physical arc records assigned to pendant edges in that subtree, and the graph vertices appearing at their endpoints, marker leaves, or the boundary bags; unused such vertices are isolated in that piece. For a piece's terminal set K_C, include all graph vertices in the at most two original bag-tree boundary nodes (for artificial pendant leaves there is no extra bag), plus any query-marked s,t whose marker leaf is in the cluster. Size at most 2(t+1)+2. At a leaf one may include endpoints or a marker vertex as additional terminals; their number is constant and they are forgotten at the first appropriate merge. For a parent formed by merging two disjoint tree-edge clusters, their pieces may share graph vertices only in both terminal sets: if a graph vertex appears through bag occurrences or marker/home or assigned-arc endpoints in both pieces, connectedness of its occurrence bags forces it to appear in their shared boundary bag; isolated overrepresented boundary vertices also satisfy the same connectedness argument. Parent terminals occur in the union of child terminals. Any boundary-bag vertex included in the parent also belongs to at least one child's boundary bag. A marked s or t is included along the ancestor path of its marker; if it is physically present elsewhere, but its home marker is outside, connected occurrences make it a natural boundary terminal there. Thus exposing two arbitrary graph vertices affects only O(log n) clusters and adds at most two terminals to each.

All allowed arcs can be preallocated at zero capacity. There are O(t^2 n) aggregate records, with O(t^2 n) marker/bag/arc pendant structure size. The top-tree height is O(log(n+2)+log(t+2)), and the t dependence can be absorbed in 2^{O(t)}.

## 2. Cut tables and updates

For each cluster C, store a table f_C(S), S subset K_C, equal to the minimum directed cut capacity of its piece with terminal intersection exactly S. The terminal cut function is nonnegative submodular and zero at empty/full; as in the companion terminal witness note, its base polytope B(f_C) equals all feasible signed terminal divergences, by the maxflow cut feasibility theorem.

Leaf tables are trivial: for a physical arc u->v, the cut value is capacity iff u is on source side and v is not; if one endpoint is omitted from the designated natural boundary it can be included as a leaf terminal, then forgotten by its parent. Marker and bare tree edge leaves have no arcs, hence zero table.

Let parent terminals be K and child terminal sets K1,K2. Write W=K1 union K2. Since child pieces have disjoint physical arcs and share vertices only in their terminal sets, the pinned parent cut value equals

f_C(S)=min_{X subset W: X intersect K=S} [f_1(X intersect K1)+f_2(X intersect K2)].

Indeed any parent cut induces this X and costs at least the displayed sum. Conversely the chosen child cuts for an X agree on every shared vertex; union is a feasible parent cut of the displayed value. Enumerate all X once, update the corresponding table entry, and retain a deterministically tie-broken minimizing X for each S (e.g. smallest subset in fixed terminal-ID order). This costs 2^{O(t)} operations. All tables at initialization cost 2^{O(t)}n. Any capacity update changes one leaf and O(log n) ancestors. Marking s,t at their marker leaves likewise changes O(log n) ancestors and recomputes tables. Temporary marks can be removed afterwards at the same cost, or kept for repeated same-pair queries.

At the marked root, K={s,t}, maxflow value is f_root({s}) by maxflow=mincut. For a queried vertex v, follow the marker leaf's ancestor path, at each merge propagate the saved minimizing X from the current parent partition and restrict it to the target child terminals. At the marker leaf read the side of v. It agrees with all other local side queries because the stored witnesses define one recursive cut and shared terminals always agree. This is a minimum cut, not necessarily the inclusion-minimal one; the deterministic tie choices are enough for consistency. Full cut obtained by traversing the whole cluster hierarchy.

## 3. Consistent optimal flow reconstruction from cut tables alone

A key advantage over storing explicit graph mimicking networks: no flow witness table is needed at internal clusters. Suppose a particular parent cluster C has a requested terminal divergence b in B(f_C). Denote by b_ext its extension by zeros to W\K. Define the two child cut functions on W by F_i(X)=f_i(X intersect K_i), and F=F_1+F_2. For every X subset W,

b_ext(X)=b(X intersect K)<=f_C(X intersect K)<=F(X),

and its sum is zero, so b_ext belongs to B(F). Each F_i is submodular, zero on empty/full (unused terminals are dummy coordinates). Use the companion tight-face algorithm to express b_ext as a convex combination of at most |W| greedy vectors for F in O(|W|^2 2^{|W|}) operations. To recall, choose the linear objective counting currently tight subsets, greedily maximize it; extend the ray from the chosen greedy vertex through b to the next tight constraint, and recurse on a strictly lower-dimensional face. Exact ratio tests and deterministic tie orders yield one reproducible combination.

A greedy vertex of F is the sum of greedy vertices of F_1,F_2 for the same permutation of W. Removing dummy terminals outside K_i from that permutation gives the usual greedy vertex of f_i, with divergence zeros outside K_i. Thus split every greedy term into its two child vectors, then use its same convex coefficient on each and SUM all contributions within each child. The result is a single b_i in B(f_i) for each child, and their extended sum equals b_ext. In particular shared internal terminals cancel to zero as required. This aggregation is essential: we do not propagate a branching collection of mixtures to deeper levels.

Recursively reconstruct child flows with these single b_i vectors. At a physical arc leaf u->v, a feasible divergence vector necessarily gives flow b_u=-b_v in [0,capacity]; other coordinates zero. If the leaf physical arc is a self-loop take zero. Marker or bare tree leaf has zero divergence and no flow.

Induction proves the combined physical arc values obey all capacities and conserve at non-root terminals, with desired divergence b. To obtain a maximum flow use b=f_root({s})(e_s-e_t) in B(f_root); membership follows because the only positive subset sum is the minimum s-to-t cut value. Every local split is O(2^{O(t)}). Full traversal visits all O(t^2 n) clusters. For one requested arc, only the chain of its leaf's ancestors is needed: compute both child divergence vectors at every stage, keep the selected child's one, recurse. Since the procedure is deterministic and every merge depends only on its requested b and current stored tables, a second queried edge begins with exactly the same implicit root reconstruction and agrees with the same full optimal flow. No full flow is materialized. This proves the claimed update and random-access query bounds.

Optional arbitrary prescribed divergence on r marked vertices: expose their marker leaves (O(r log n) cluster changes), terminal size and time become 2^{O(t+r)}; root table checks subset inequalities and reconstruction produces feasible flow or a cut certificate. This remains a single-commodity signed divergence problem, not designated source-destination multicommodity flow.
