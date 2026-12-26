# Near-linear weighted Upper Clique Transversal on rooted directed path graphs

Research supplement, 26 December 2026, to proof-interval.md.

## Theorem

Given a rooted directed clique-path tree of a graph G (n vertices, m edges), a maximum-weight inclusion-minimal clique transversal can be constructed in O((n+m) log(n+2)) time and space, for arbitrary real weights in the arithmetic/comparison model. Without the supplied representation one adds the time for computing a suitable rooted directed clique-path representation. This accelerates the O(n^5) optimization algorithm of Jaffke, de Lima and Nikabadi (MFCS 2026, Theorem 2); we state the representation preprocessing separately to avoid assuming a recognition bound not needed in the proof.

A rooted directed clique-path tree has a node for each maximal clique and is rooted so that the clique nodes containing any original vertex form a path all going downward, with ancestor top t(v) and descendant bottom b(v). Such a representation exists for rooted directed path graphs. Every clique-tree node must be covered, and a chosen path needs a private tree node to make the chosen clique transversal inclusion-minimal. This is the same private maximal-clique witness condition as for interval graphs.

Let I=sum_v |P_v| be the incidence size. As for any chordal graph's clique tree, I<=n+m: in a perfect elimination order, every maximal clique has a different earliest vertex and is that vertex plus all later neighbors. The supplied representation can be expanded into lists of paths containing each node in O(I) time if needed, and top and bottom endpoints are sufficient for the algorithm.

## 1. Two sufficient boundary identities

Process the host tree from leaves toward its root. At a node t, we will consider paths whose bottom lies in the processed subtree (or a union of already processed child subtrees). A boundary path is a potential selected path that is currently active, meaning it reaches the current frontier, irrespective of whether its own identity has been selected in a particular solution. A selected path not active can have no future node in its path.

We require every processed maximal clique node covered. Selected paths are classified by whether they already have a private witness at one of those covered nodes. No future path can spoil such a private witness: its bottom must lie in a yet-unprocessed branch, and the unique path from that bottom to any ancestor cannot enter a strictly processed branch. At a point just after processing node t, paths not yet introduced have bottom outside T_t, and cannot intersect it either. Thus witnessed paths need never be witnessed again.

Every selected path without a witness must still be active. Also, there can be at most one such unwitnessed active path in a partial solution extendible to a minimal transversal: above the frontier, all active paths have nested upward tails along the ancestor path. If two lack witnesses, the one with the shorter upward tail can have no private node in the future, since the other is selected and contains every node of that tail. If tails are equal the same argument applies to either. This pruning is safe.

Among the active selected paths that already have witnesses we keep only the identity u of the one reaching highest toward the root. Choose a fixed total order on original vertex identities, comparing top endpoints by smaller depth as greater reach, breaking ties by vertex identifier. Let the sentinel bot have minimum reach. All tops in any boundary are on one ancestor path, so a highest identity represents exactly the union of the future coverage of the witnessed active paths. If a witnessed u exists, it prevents an unwitnessed path from having a private witness at every frontier node covered by that represented tail; if u does not exist, no witnessed active path is present.

Use state D(u,w) for the best weight of a partial solution with highest-reach witnessed active path u (or bot) and the only unwitnessed active path w (or bot). The active domains include all possible boundary paths, not just paths selected in a given state. Distinct actual identities u,w are required when both are not bot. States not attainable are -infinity. Keep pointers to a maximizing partial solution. The preceding properties show that the state contains all information about the partially selected paths relevant to future coverage and witnesses. The transition proof below also establishes exactness directly.

## 2. Node and join transitions

### Joining disjoint processed child subtrees

Consider tables A and B for disjoint child regions at the same frontier node, before covering that node. Their sets of introduced original paths are disjoint because a downward path has a unique bottom. A path of one region cannot cover a processed maximal clique in the other. Consequently union of partial solutions preserves all their private witnesses and covers exactly the union of previously processed nodes. Reject unions with two pending unwitnessed paths. Otherwise pending identity is whichever one is present, and the highest witnessed identity is the maximum of the children's u values in the fixed reach order.

Write F_A(u)=D_A(u,bot), and pref_A(u,w)=max_{z<=u} D_A(z,w), where the prefix is in increasing reach order and bot is included. The identities of actual active paths in A and B are disjoint, though both contain the sentinel. Every valid merged state is given by these formulas (use -infinity if an indicated state is infeasible):

- If u is an actual identity of A and w belongs to A or is bot,

      D(u,w) = D_A(u,w) + pref_B(u,bot).

  If u is bot and w belongs to A or is bot the same formula holds, with pref_B(bot,bot)=F_B(bot).

- If u is an actual identity of B and w belongs to B or is bot,

      D(u,w) = D_B(u,w) + pref_A(u,bot).

- If u is an actual identity of A and w is an actual identity of B,

      D(u,w) = F_A(u) + pref_B(u,w),

  and symmetrically if u belongs to B and w is an actual identity of A.

- If u=bot and w belongs to B, use D_B(bot,w)+F_A(bot).

These cases are exhaustive since there is exactly one child owning a non-sentinel u or w. In the first cases the other child must have no pending path and its highest witnessed identity must have reach <=u. In a cross case the child owning w may also have witnessed paths of reach <=u. This proves each maximum and shows that maximizing child witnesses can safely be combined. Multiple children are combined pairwise by the same rule; an empty collection starts with D(bot,bot)=0.

### Introducing paths whose bottom is the frontier node t

After merging children, introduce every path x whose bottom is t, in any fixed order. No processed maximal clique below t can witness x. If we select x it therefore must be the sole pending path, so create a new column

      D(u,x) = D(u,bot) + weight(x)

over the currently available witnessed identities u, including bot. Existing entries remain unchanged (do not choose x). Its new row u=x is initially entirely -infinity. If there were already a pending path and we selected x, both would lack witnesses below t and both have nested upward tails, so the pruned state cannot be part of a minimal full cover. Thus only one newly introduced path can be selected at this step across the whole introduction block. This handles paths whose top equals bottom as well.

### Covering the maximal clique at t

At this point all potential paths covering t have been introduced. Reject D(bot,bot), because t would not be covered. If u=bot and w is actual, the single active selected path is w, so t witnesses it; transfer value D(bot,w) as a candidate to D(w,bot), and invalidate D(bot,w) itself (it is no longer unwitnessed). If u is actual, node t is already covered. When w is actual as well, both selected paths cover t, so w receives no witness here. When w=bot no new witness is needed. All these other states remain unchanged.

### Forgetting paths whose top equals t

After covering t, any path with top t is no longer active above t. Invalidate and discard the column of each such actual w: an unwitnessed path cannot be forgotten. For each row u with top t, transfer its entries to the row bot in all surviving columns, taking maxima. Indeed if u is the highest-reach witnessed active path and its top is t, every witnessed active path in that state has top t and expires now, since all tops are t or ancestors of t. If highest u lies above t, it survives and remains highest irrespective of other forgotten paths. Hence no other row changes. Delete expiring identities from the active domains.

The resulting table represents the region T_t after processing t. Inductively the transitions enumerate every partial selection in the specified state and discard only configurations with no possible globally minimal extension. All retained partial solutions satisfy processed coverage, preserve the existing witnesses, and have exactly the specified pending status. At the root all paths have been forgotten and the optimum is D(bot,bot). A full feasible table witness has covered every maximal clique with a private node for every selected path, so it is an inclusion-minimal transversal. Conversely every global minimal transversal follows the transitions. This establishes exactness.

## 3. Data structure

Use a shared fixed integer rank for each original path identity in increasing reach order, with the sentinel rank 0. A table has one column for each potential active identity w plus sentinel column. For each column store a sparse segment tree over the global ranks of u. Missing entries are -infinity. We need point lookup and assignment/max update, prefix maximum (also return the maximizing witness pointer), and range addition of a constant weight plus its partial-solution pointer. Addition of -infinity invalidates the designated range. These operations take O(log(n+2)) time in a standard lazy sparse segment tree with max aggregates. Represent invalidation by a separate tag. Point assignment pushes any preceding tags on its path and overwrites the value exactly, so empty cells becoming finite later do not inherit past additions incorrectly. Range updates skip absent nodes, and -infinity remains -infinity under finite addition.

A finite entry stores a score plus an immutable pointer to the chosen paths producing this score. An additive tag carries a pointer to a disjoint partial selection from the other region, to be concatenated to all finite entries affected by the tag. Tag composition adds scores and creates an immutable binary concatenation node; range maxima and point comparisons keep the pointer corresponding to their winning value. The same trick supports a scalar lazy offset plus its pointer for the entire table, handled without scanning columns. Point assignments and lookups adjust/attach this offset appropriately. One may implement offsets by normalizing all future values relative to the table's accumulated scalar; in witness pointers, attach the common selected-set pointer on lookup, and on a fresh insertion into a destination table store only the additional portion excluding the table's common offset. Alternatively, carry a persistent sequence of timed offset tags and record the applied tag index per segment root, using binary-lifting for suffix score/pointer composition. Details for the simpler common-pointer handling are given below.

Store the active identity list and its membership/index map. Each operation touching rows of the table can enumerate this list, which counts potential boundary paths, regardless of the finite states in any current row.

## 4. Joining in near-linear total time

Suppose A is the table with a>=b,where a,b are their numbers of actual active identities, and B is smaller. If b=0, B has only the sentinel row and column, so joining simply adds D_B(bot,bot) to the whole A table, using the global offset. If B has no feasible state then the joined table is entirely infeasible. The case a=b=0 is also constant work. Thus empty boundaries do not induce scanning a large table.

Assume b>=1. All mixed entries between actual identities of different child tables can be computed from the formulas of Section 2 using O(1) point or prefix queries each. Compute these in temporary arrays before changing A or B. Also compute all internal B entries, including the new B rows of the sentinel column and the sentinel-row entries of new B columns, using point queries to B and prefix queries to A. There are O((b+1)^2) such entries, bounded by O(ab) when a>=b>=1. We can scan all A and B active ranks and sort the B ranks (O((a+b) log n), also within O(ab log n)).

The only potentially more expensive entries are the internal A states. For each row rank u they receive the same additive term pref_B(u,bot), independent of their column w. As u increases, this term is a step function with at most b+1 intervals: the prefix of B's sentinel column changes only when passing a B active rank or the sentinel. Compute those interval values and maximizing pointers by scanning B's F entries in rank order. Apply each interval as one range add to every existing A column, including the sentinel column. This takes O((a+1)(b+1) log n) time. All computations use the original B values; the mixed and internal B entries were computed before these A changes. Insert the new B columns and rows and all previously computed entries into A's sparse segment trees. Discard B. The merged table is exactly the formula in Section 2, and total work is O(ab log(n+2)).

Handling global common offsets without excessive pointer work:
Each live table may carry a common selected-path set C_0 and score c_0, logically present in every finite entry; these originate only from merges with an empty boundary table (or a previously accumulated common portion). The rest of every state's pointer is to a selection disjoint from C_0. In a nonempty merge A,B, maintain A's common portion; first compute all formulas using A residual scores/pointers stripped of this common portion and using B's full scores/pointers (including its own common portion). Every merged expression uses exactly one A entry as a summand, so this common portion is omitted from every computed new entry exactly once. The lazy prefix additions to A use full B entries, as required. Internal B and cross entries combine residual A with full B, and can be inserted directly without subtraction or pointer deletion. After the merge add back A's common portion in logical scores and output, but do not need to propagate it. Within-table transitions (introduce, cover, forget) use residual values; their common portion remains invariant. Empty-boundary merges append the other full pointer to the common portion. This gives O(1) common-offset overhead per ordinary operation, and avoids needing a persistent suffix data structure.

## 5. Amortized pair charging

Every pair of potential active paths counted in a*b during a nonempty join belongs to different child regions, hence their bottom endpoints have lowest common ancestor at the join node. Both reach that node, so intersect there and are adjacent in G. The pair of bottom regions is combined at exactly one binary merge at that join; after that both paths are in the same region until one expires. Thus the same unordered pair of original paths is counted in at most one such product a*b across the entire computation. Summing these products yields at most m. There are O(n) clique-tree nodes and binary merges, including those with empty boundaries, whose O(1) costs were handled separately.

For introduction of x, the cost to build its new pending column and active identity is O((k+1) log n) when k paths are active. All these k other paths overlap x at its bottom node, and a given unordered pair can be charged to the introduction of the later-introduced path at most once. This includes paths introduced at the same bottom. Thus total introduction cost O((m+n) log n).

At each clique node t, the covering step inspects at most |Q_t| actual active identities, so costs O((1+|Q_t|) log n). Summing over t costs O((n+I) log n)=O((n+m) log n).

When a row or column expires, its surviving entries are folded or discarded by scanning other active identities. For a pair of actual paths such work occurs at the expiration of at least one and they must overlap at that frontier node. Each of the two paths expires once, so each unordered overlapping pair pays at most a constant number of such operations. Sentinel entries charge one per path. Hence total forgetting costs O((n+m) log n). Discarding sparse segment tree storage can be charged to its allocation; point insertions create O(log n) nodes each. All lists, temporary arrays and tree nodes are thus allocated within O((n+m) log n) total budget over the whole algorithm.

Finally, each normal segment operation creates O(log n) immutable pointers at most, including lazy tags. Maximizing decisions choose one feasible state; concatenation nodes always combine sets of original paths from disjoint regions or add one not-yet-introduced path. Use a unique empty pointer and simplify concatenation with an empty side. The final maximizing pointer then expands as a binary tree with one leaf per selected original vertex (shared substructure across discarded states does not duplicate a selected vertex in the final solution). The output expansion costs O(n); total pointer storage O((n+m) log n). This proves the time and space bounds.

## 6. Representation and prior work

The algorithm has been stated for a rooted tree on maximal cliques. It also accepts an arbitrary supplied rooted downward-path intersection representation on a host tree T, even when some host nodes do not represent maximal cliques. A normalized representation can be computed in O(|T|+n) time without enumerating every vertex-path incidence.

For each host node t, compute k_t, the number of original paths containing it, by tree difference accumulation (add one at each bottom, subtract one at the parent of each top if it exists, and accumulate subtree sums). Also count paths whose top is t. For a nonroot t with parent p, the number c_t of paths shared by t and p is k_t minus the count whose top equals t. If Q_t is the set of paths containing t, then Q_t is contained in Q_p exactly when c_t=k_t, and Q_p is contained in Q_t exactly when c_t=k_p. These tests only require the counts. First contract all tree edges with equal endpoint clique sets. In the resulting tree, direct a contraction edge from each node having a strictly containing neighbor to any one such neighbor. Cardinalities strictly increase along these choices, so the chosen edges form a forest whose sinks have no strictly containing neighbor. Contract all chosen edges. A node not corresponding to a maximal clique must have a containing maximal clique at some other node; every path in its clique set contains the intervening tree path, so the first neighbor after equality contraction is strictly containing. Hence the sinks are exactly the maximal clique sets, with each such set appearing only once (equal occurrences of a maximal set have equal sets along their entire connecting path). Contracting a subset node with its superset neighbor preserves the path-intersection graph, because every original path containing the subset node also contains the superset node. Contracting edges in a rooted tree preserves the downward-path property; update each original path's endpoints to their contracted nodes. All counting, edge selection, component contraction, and endpoint remapping take O(|T|+n). Including this normalization, the optimization time from an arbitrary supplied host representation is O(|T|+(n+m) log n). The graph-only recognition/representation-construction cost is still separate.

Jaffke, de Lima and Nikabadi (MFCS 2026, Section 4) already used the highest witnessed active path and single unwitnessed path boundary property. Their introduce/forget/join DP is the antecedent of our transitions; this note's new contribution is the sparse matrix implementation, step-function row updates, and the global charging of actual overlapping-path pairs. It replaces the original O(n^5) table evaluation by O((n+m) log n) optimization time, valid also for arbitrary real vertex weights. It is not a solution to their open questions for permutation graphs, general directed path graphs, or mim-width one.

Primary reference: https://drops.dagstuhl.de/storage/00lipics/lipics-vol386-mfcs2026/LIPIcs.MFCS.2026.99/LIPIcs.MFCS.2026.99.pdf
