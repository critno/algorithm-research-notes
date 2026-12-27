# Fixed-rank and block-local compression of arbitrary planar weighted matching signatures

This supplements the four/rank-two and disk-bipartite mimicking results. It does not claim general nonbipartite planar polynomial-size mimicking.

## Theorem 1 (detect and compress fixed rank after a twist)

Let G be an undirected graph embedded in a disk, with k labeled boundary terminals in cyclic order, arbitrary finite real edge costs, and all nonterminals mandatory. Write f(S) for the minimum cost covering precisely S among terminals and every nonterminal, with infinity for an infeasible state.

In O(k^2) feasibility calls one can either detect that no state is feasible, or test whether some boundary twist R makes all feasible sets S symmetric-difference R have the same cardinality. If so, there is a planar matching mimicking graph of O(k^2) vertices and edges, preserving the cyclic order, and a common additive offset. The construction requires O(k^2) feasibility and exact weighted matching calls to G and poly(k) further operations. No all-root matching oracle is required.

The notion of twist is concrete: attach a zero-cost pendant edge at an old boundary vertex, declare the old vertex mandatory and the new degree-one leaf the terminal. The new terminal is covered exactly when the old terminal was not covered. Keep its location on the disk boundary. A second such step restores the convention. At most O(k) such vertices are needed before or after compression.

### Proof of recognition

Find any feasible S0 (maximize the number of covered mandatory vertices and check that all are covered, e.g. using lexicographic or a sufficient finite bonus). Define the simple graph P on terminals by ij in E(P) iff S0 symmetric-difference {i,j} is feasible. These tests cost O(k^2) ordinary matching feasibility calls, with forbidden terminals removed and required ones mandatory.

If a twist R puts S0 at C=S0 symmetric-difference R and makes all states fixed-cardinality, each edge ij of P has exactly one end in C. Thus P is bipartite.

Conversely, for any bipartite coloring choose one side in each component and take the union C; set R=S0 symmetric-difference C. For any feasible S choose feasible matchings M0 and M_S for S0 and S. Their symmetric difference consists of alternating paths and cycles; each path endpoint is a terminal in S0 symmetric-difference S. The endpoints are paired disjointly. Flipping any one such path in M0 gives a feasible matching for S0 symmetric-difference its pair, so each pair is an edge of P. Since each pair has one end in C, flipping the whole disjoint collection preserves the cardinality of C. This holds for every feasible S. Isolated terminals simply have constant state. Hence the recognition procedure is exact.

### Gallai--Edmonds weighted reduction

After twisting assume all feasible S have the same cardinality r. Any matching saturating all mandatory vertices can be augmented to a maximum-cardinality matching of the whole graph: an augmenting path only changes the status of its two unmatched endpoints, never of a currently matched vertex. Thus it still covers all mandatory vertices. As all feasible states have equal cardinality, every such matching already has global maximum cardinality.

Use the classical Gallai--Edmonds decomposition D,A,C of the unweighted underlying graph (D are vertices exposed in some maximum matching, A=N(D) outside D, C are remaining vertices). Each connected component D_i is factor-critical. Each maximum matching consists of a perfect matching on C, one edge from every a in A into a different D_i, and a near-perfect matching in each D_i leaving the port of that edge, or if there is no such edge, one exposed vertex. In particular every A,C vertex is always matched, so any original terminal outside D is forced covered. This is the standard Gallai--Edmonds structural theorem; we use it for the entire family, not just one optimum.

For each D_i and v in D_i define U_i(v) as minimum cost of a perfect matching of D_i-v. This is finite as D_i is factor-critical. Introduce a mandatory node i for each D_i and a mandatory node a for each a in A, joined by an edge of weight

  min_{v in D_i: av is an original edge} [c(av) + U_i(v)]

whenever such an edge exists. On the A side add one optional leaf t for each boundary terminal t in D_i, connected to i with cost U_i(t). The leaf t is selected precisely when t is EXPOSED in the original matching. All D_i nodes must be matched, and every A node must be matched. A,D_i are opposite colors, and all leaves lie on the A side. The cost of a min-cost perfect matching of G[C] is an additive constant.

For each boundary exposure set E among the old D terminals, this auxiliary bipartite signature is EXACT. A maximum matching covering all original mandatory vertices determines one bipartite assignment: matched a,D_i use their original ports, and unassigned D_i uses its exposed terminal t in E. The contribution of each D_i is at least the stated minimum. Conversely a feasible assignment gives one near-perfect matching at each selected port or exposed t, adds the corresponding original a-v edges, and uses a cheapest perfect matching of C. Components are disjoint, hence the assembled matching has exactly the required exposure set and achieves the bipartite cost. For an unassigned D_i there is exactly one selected t, not arbitrary multiple exposures; if all vertices of D_i are mandatory, it has no optional leaf and must be assigned to A. This also handles single-vertex factor-critical components. A,C terminals are fixed and restored with trivial forced gadgets.

Planarity and boundary order: first add boundary leaves at the D terminals, preserving their embedding and their cyclic order; then delete C and all unnecessary edges, and contract each connected D_i along an embedded spanning tree. Such planar disk contractions preserve the embedding of incident arcs and the locations of the leaves, even if D_i touches the outer boundary more than once. Delete duplicate a-i edges except the cheapest; their common endpoint incidence creates no crossing. The result is an embedded bipartite graph with optional leaves on the same disk boundary in the same relative order. A forced terminal outside D can instead be removed from the auxiliary boundary list, and restored at its original location by a trivial mandatory pendant connection (or an isolated vertex if uncovered after a twist). Contracting components happens only in this existence proof.

### Actual construction does not compute the U_i values

The reduction proves that, after possible complements of terminal coordinates and removal of constants, the family of boundary states is a positroid, and for every beta>0 its positive weighted matching partition functions have a bipartite realization. To see the latter, replace each U_i(v) above by the positive matching partition function of D_i-v and take the port weight to be the sum over ports of the original a-v multiplicative weight times that partition function. The factor for C is its perfect matching partition function. This gives the exact sum for each state, not just the min-cost limit.

Therefore the disk-bipartite mimic theorem (PLANAR-BIPARTITE-WEIGHTED-MATCHING-MIMICKING.md, classical Postnikov--Talaska Le chart) applies to the boundary measurements of the ORIGINAL graph. The cyclic lexicographic feasible bases/necklace can be found with O(k^2) feasibility calls (greedy fixing per cyclic order). The O(k^2) specified nonzero chart-coordinate costs are obtained directly by original weighted matching queries. The Le-chart monomial formulas and zero-temperature limit give the desired real weights in ordinary real arithmetic; no need to compute any U_i(v), no exponential/log evaluation, and no need to build the potentially large auxiliary GE graph. A global complement of exposed vs covered coordinates and the original R is implemented by zero pendant flips, restoring the original terminal states and order. This proves Theorem 1.

## Theorem 2 (block-local compression beyond fixed rank)

Find a feasible S0 and form its pair-toggle graph P as above. Decompose P into biconnected blocks (each bridge is a two-vertex block; isolated vertices are handled separately). For each block B let

  f_B(X) = f(S0 symmetric-difference X) - f(S0),    X subset V(B),

with infinity convention. This is an even, normalized planar weighted matching signature, simply by fixing all terminals outside B to their S0 states and twisting those inside B to make the empty state feasible.

Suppose every block has a planar mimic for f_B of size g(B), with its inherited cyclic terminal order. Then the whole signature has a planar mimic of size

  O(k + sum_B g(B)).

In particular, a polynomial-size mimic exists whenever every block is bipartite, or has size at most four, or falls within the previous rank-two planar signature result (possibly after a local twist). If each block is of one of these kinds, g(B)=O(|B|^2) and the total size is O(k max_B |B|). In the special case of a cactus pair-toggle graph, each block is a bridge or a cycle; even cycles are bipartite. Odd or even cycles of length at least five are necessarily noncrossing and can be realized directly with O(|B|) edges, while triangles and 4-cycles have constant mimics. Thus cactus pair support gives O(k) total. The direct cycle statement is proved below. Block sizes sum to O(k), using the block-cut forest. This is a decomposition result on the pair-toggle support graph, NOT the original graph.

### Positive Pfaffian chart in one chosen base state

Twist every terminal in S0 by a zero pendant edge, giving normalized empty state feasible. For beta>0 use positive multiplicative edge weights exp(-beta c). Let Z_beta(X) denote its matching partition function for boundary coverage X. Normalize by Z_beta(empty)>0. The planar matchgate/Pfaffian identity gives the skew matrix A with, for i<j in the linearization of cyclic boundary order,

  A_ij = Z_beta({i,j})/Z_beta(empty),

and

  Z_beta(X)/Z_beta(empty) = Pf(A[X])

for every even subset X (odd sets are infeasible). This is the empty-state chart of the standard matchgate identities [Cai and Gorenstein, Matchgates Revisited, https://theoryofcomputing.org/articles/v010a007/]. The sign of a Pfaffian matching term on the ordered boundary equals (-1)^{number of chord crossings}. All the normalized coordinates are nonnegative. The support of A is precisely P and independent of beta.

### Crossing chords belong to one block

Draw the terminal points in strictly convex position in their cyclic order. If two disjoint support edges cross, label their four endpoints a,b,c,d in cyclic order, so the crossing edges are ac and bd. The four-point identity and nonnegativity give

  A_ab A_cd + A_ad A_bc - A_ac A_bd >= 0.

Since the third product is positive, at least one of the first two products is positive. Either alternative, combined with ac and bd, makes a simple 4-cycle in P using both crossing edges. All edges of a simple cycle belong to one biconnected block. Consequently no support edge belonging to one block crosses a support edge of a different block.

Distinct blocks share at most one terminal. If their vertex sets interleaved on the circle with four distinct vertices, connect the first pair inside one block and the second pair inside the other, avoiding their common articulation if present. This is possible because a nontrivial biconnected block remains connected after removing one vertex; for a bridge there are two distinct endpoints, so any pair disjoint from the articulation cannot be an issue. The two paths in the straight-chord drawings must cross, by the elementary disk separation property for arcs between alternating boundary points. The paths may each self-cross as geometric curves; erase geometric loops to obtain simple arcs without adding any new crossings. Because they share no vertices by choice, the crossing must be between support edges from distinct blocks, contradiction.

We need the slightly stronger geometric fact that the convex hulls of two distinct blocks have disjoint interiors, and may touch only at a common articulation. For points in strictly convex position, overlap of the convex hull interiors requires either a crossing of hull boundary sides with distinct endpoints, or one hull contained in the other. Containment is impossible if one hull has a vertex not in the other, as all circle points are extreme. Crossing hull sides yields alternating distinct vertices, already ruled out; if one hull is a segment, its interior cannot cross or lie inside the other's hull by the same argument. A shared boundary side would require two common vertices, impossible. Thus embed each local replacement inside its block polygon (for a bridge, a sufficiently thin disk around its segment). At a common articulation the distinct interior angular sectors can be arranged disjointly, and the copies of that terminal identified. Degree-one and isolated blocks present no obstruction.

### Exact product decomposition

For a boundary subset X, each Pfaffian monomial is a matching of P[X]. Every edge belongs to exactly one block. Assign each x in X to the block containing its matched edge. A valid assignment partitions X into subsets X_B contained in V(B), with articulation vertices assigned to exactly one block and non-articulation vertices to their unique block. If an isolated vertex is required, the whole value is infinity.

Group the terms of Pf(A[X]) by this assignment. Since crossings between different blocks are impossible, the sign of every term is exactly the product of its within-block signs, with inherited cyclic orders. Also the induced edges on V(B) are precisely the block's edges: any extra edge with two vertices in B would lie in the same block. Hence the grouped contribution is

  product_B Pf(A[X_B])
    = product_B [Z_beta(X_B)/Z_beta(empty)].

Every factor is nonnegative, including zero for impossible states. Thus the full normalized partition function is the SUM of these products, over all valid assignments. This is the crucial point: arbitrary cancellation inside one block is allowed, but no cancellation is needed across blocks. A global minimum-cost limit yields

  f(S0 symmetric-difference X) - f(S0) 
       = min_{assignment} sum_B f_B(X_B).

There are finitely many assignments; both identities use infinity when none is feasible. Now glue the exact block mimicking graphs along the common articulation terminals. Each selected boundary terminal is matched within precisely one block, and each mandatory internal node belongs to exactly one block. Accordingly the matching cost of the glued graph is the same minimum of sums. Adjust block offsets by adding disjoint mandatory weighted edges (one per block if needed); restore the initial twists at the external terminals. This proves Theorem 2.

If a block P[B] is a cycle of length >=5, any crossing pair of its edges would have to belong to a 4-cycle by the argument above, impossible in this graph. So all its edges are noncrossing. Its normalized support matrix A[B] therefore has no negative Pfaffian matching term. For each even S it follows directly that f_B(S) is the min over matchings of P[B][S] of sums of f_B({u,v}) edge costs. Realize it by the noncrossing cycle itself with these pair costs. (The cycle may be odd; contrary to a tempting stronger conjecture, such odd cycles are indeed possible with all terminals on the disk boundary. There is no need to exclude them.) Bridges likewise direct. Triangles have the obvious pair-edge representation; 4-cycle blocks can use the previous constant four-terminal theorem even when a pair crosses. Thus cactus pair support gives O(k) total mimic, including any rank range. Equivalently the general block-local theorem admits direct realizations of every block whose support chords are already noncrossing, regardless of bipartiteness or rank.

## Complexity/limitations

The pair support uses O(k^2) feasibility calls, even if the support ultimately decomposes into tiny blocks. Block decomposition is linear in k+|E(P)|. A bipartite block uses O(|B|^2) additional original matching oracle calls with outside terminals fixed; the four/rank-two blocks use their previously specified polynomial oracle counts (rank-two requires all pair costs). A noncrossing direct block uses only |E(B)| pair cost calls. Testing whether a normalized block admits only empty and pair states maximizes the number of matched remaining terminals subject to mandatory coverage (lexicographic weight), and is an ordinary weighted matching query. If none of these tests handles a block, the theorem makes no claim for that block's compression; the decomposition remains exact. There is no generic bound on the size or treewidth of P, and it can be a single dense nonbipartite block. All claims about planar bipartite mimics use the positive Le parameterization as in the companion theorem. The fixed-rank recognition and block factorization are separate elementary reductions: no positive spinor realization characterization is assumed.

References: Gallai--Edmonds decomposition (standard matching theory textbook, e.g. Lovasz and Plummer, Matching Theory); Cai and Gorenstein's planar matchgate identities cited above; Postnikov, Speyer--Williams and Talaska as listed in the companion bipartite proof. This note uses these established tools to obtain graph mimicking consequences and does not claim these underlying mathematical identities as new.
