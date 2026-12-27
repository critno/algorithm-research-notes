# Exact weighted disk-bipartite matching mimicking graphs via positive tropical geometry

## Theorem

Let G be an undirected bipartite graph embedded in a closed disk with k distinct labeled boundary terminals in their given cyclic order. Edges have arbitrary finite real costs. For each X subset T, require exactly the vertices (V minus T) union X to be covered by a matching and let f(X) be its minimum cost, infinity if impossible.

There is a bipartite planar graph H in the same disk, preserving the terminal cyclic order and original bipartition colors, with O(k^2) vertices AND edges, and a constant C such that

  f_G(X)=C+f_H(X) for every X.

A construction uses O(k^2) matching optimization/feasibility calls on the original graph and poly(k) further arithmetic/combinatorial work. In particular the cost computation is in the ordinary real-arithmetic model, independent of the magnitudes and spacing of the input costs. We use classical positive Grassmannian results as described below. This is an application/algorithmic formulation of the positive tropical parametrization, not a claim of inventing the underlying geometrical theorem.

References:
* A. Postnikov, Total positivity, Grassmannians, and networks, https://arxiv.org/abs/math/0609764 : Theorem 6.5 (Le-network subtraction-free parameterization), Sections 5 and 6 (directed paths and Le-network geometry).
* A. Postnikov, D. Speyer, L. Williams, Matching polytopes, toric geometry, and the non-negative part of the Grassmannian, https://arxiv.org/abs/0706.2501 : boundary measurement as almost-perfect-matching sums. See also Kasteleyn sign proof for planar bipartite matching partition functions.
* K. Talaska, dissertation https://math.berkeley.edu/~talaska/Talaska-dissertation.pdf : Theorems 5.3, 5.7, 5.8, Corollary 5.9; inverse Le-tableau coordinates as ratios/products of O(k^2) specified Plucker coordinates. The thesis uses face parameters; these and the usual horizontal-edge Le parameters represent the same positive network coordinates modulo gauge.
* S. Agarwala and S. Fryer, An algorithm to construct the Le diagram associated to a Grassmann necklace, https://arxiv.org/abs/1803.01726 : combinatorial conversion of cyclic lexicographically minimal bases to the diagram.
* J. Eppstein and V. Vazirani, matching-mimicking-network framework, https://arxiv.org/abs/1802.00084.
* T. Lam, positive Grassmannian and planar matching network literature; see also the theory of positive tropical Grassmannians. Our contribution here is the exact min-cost graph replacement and its dynamic composition interpretation. A polynomial-size replacement for unrestricted nonbipartite or nonplanar graphs is not proved.

## 1. Boundary states form a fixed-rank positroid under a twist

Let B,W be the black and white vertex sets of the original bipartite graph. For a matching covering all nonterminals and precisely X among terminals, define

  J=(X intersect B) union ((T intersect W) minus X).

The original state X is obtained back from J by complementing the white-terminal coordinates. Equality of the number of covered black and white vertices shows that |J| is a fixed integer r, independent of the matching. If no feasible state exists, use an isolated mandatory vertex and retain the terminals with matching colors. Otherwise r is between 0 and k.

The standard disk-boundary partition-function theorem applies if every terminal has degree one. To enforce this without changing states, replace each boundary terminal x by a length-two pendant path x-y-t_x, with x and y made internal, t_x the new boundary terminal of the same color as x, and both new edges cost zero. If t_x is covered, it matches y and x must match an old edge; if t_x is uncovered, y must match x. This preserves each matching cost and the cyclic boundary order. It also handles originally isolated terminals. Components with no boundary vertices contribute a common forced optimum or render all states impossible.

For a proof parameter beta>0 assign each original edge positive multiplicative weight z_e(beta)=exp(-beta c_e). The weight of a matching is the product of its edge weights. Let Z_J(beta) be the sum of these weights over matchings in the boundary state J. Then the projective vector (Z_J(beta)) indexed by r-element subsets is a point of the totally nonnegative Grassmannian Gr(r,k), by the Postnikov-Speyer-Williams boundary measurement theorem. All finite original costs yield strictly positive weights, so its nonzero coordinate support is exactly the feasible boundary-state family, independent of beta. The same positroid cell therefore contains these points for all beta.

The elementary zero-temperature limit is

  lim_{beta -> infinity} - beta^{-1} log Z_J(beta) = f_G(X(J))

for every feasible J: there are finitely many matching terms, at least one attains the minimum; their total is within a fixed multiplicative factor (# terms) of the largest term. Infeasible J has Z_J identically zero.

## 2. Compress the partition functions as directed linkages

The fixed positroid cell has a unique Le diagram. Its Le-network N is an acyclic planar directed graph of horizontal leftward and vertical downward arcs, with at most r(k-r) internal vertices and O(k^2) arcs. The source set I is the lexicographically first nonzero basis. Empty rows/columns may give isolated boundary source/sink vertices.

For every beta, Postnikov's Theorem 6.5 gives positive arc weights on this fixed graph N whose boundary measurement equals the original projective vector. Write t_e(beta) for these weights. For every J of size r, the acyclic directed network path formula yields

  Z_J(beta)/Z_I(beta)
    = sum_{L : I minus J -> J minus I} product_{e in L} t_e(beta),

where L ranges over families of pairwise vertex-disjoint directed paths linking the indicated sources and sinks (the used sources/sinks can be paired in the unique allowed noncrossing order). For J=I the empty family is the only one.

All required t_e can be chosen so each is a monomial ratio of Plucker coordinates (Talaska's Le-tableau inverse, followed by the standard conversion from face to arc weights). In more detail, the inverse determines each face parameter as a product of powers of specified ratios of nonzero Plucker coordinates. The face-to-edge conversion is just multiplication/division: log face weights are an incidence-linear function of log arc weights. The parameterization guarantees a consistent solution; fix a gauge and solve the O(k^2)-size linear system, with rational coefficients depending only on the topology, to choose edge log weights. Equivalently use the standard Le-network convention that vertical arcs have weight one and the horizontal entry arc at each nonzero box carries the tableau weight. Thus for every arc the limit

  w_e = lim_{beta -> infinity} - beta^{-1} log t_e(beta)

exists as a finite real linear combination of the exact f_G(X(J)) values for the selected nonzero coordinates. We compute it directly in real arithmetic (no exp, log, or numerical limit is actually evaluated).

Applying the same finite-sum limit to the directed linkage expression gives

  min_{L} sum_{e in L} w_e = f_G(X(J)) - f_G(X(I)).

If J is infeasible, there is no such linkage: positive weights preclude cancellation and its partition function is zero. This proves exact preservation of all boundary costs up to the common constant f_G(X(I)). No approximation or assumption of generic weights is required.

An alternative pure existence proof avoids inverse formulas: choose positive weights for each beta, set w_e(beta)=-log t_e(beta)/beta, and use the fact that the normalized min-linkage signature map on a fixed finite graph has closed image. It is piecewise linear with finitely many polyhedral regions (choose an optimum linkage per feasible state); the image of each closed polyhedron under a linear map is a closed polyhedron. The log-sum approximation differs from the ordinary min by at most log(number of possible linkages)/beta uniformly over all arc weights, so the limiting normalized original signature lies in this finite union. The explicit inverse is preferable for algorithmic construction.

## 3. Directed linkage to a planar bipartite matching gadget

Turn each internal vertex v of N into an adjacent pair of mandatory vertices v_in,v_out with internal edge cost zero. Replace each directed arc u->v by an undirected edge from u_out to v_in of cost w_(u,v). For a boundary source i in I, use a mandatory out-only vertex i_out and a degree-one optional terminal i connected to it at cost zero. Its outgoing directed arcs emanate from i_out. At a boundary sink j outside I, simply use its optional terminal j as the in endpoint of every entering arc.

A covered source terminal i consumes i_out through its zero-cost leaf edge; an uncovered source terminal forces i_out to start a directed route. A covered sink terminal ends a directed route and an uncovered sink has no incident chosen edge. At every internal pair, either use its own zero edge or both endpoints engage in external transition edges, making a route pass through it. No directed cycles are possible because N is acyclic. Routes are vertex-disjoint because a pair can carry at most one route. Thus covering exactly J among the gadget terminals and every mandatory vertex is in bijection with the linkages in Section 2, preserving their costs. Conversely each such linkage yields a matching by using its arcs and matching all unused internal pairs with their own zero edges and unused source out vertices with their (covered) source terminal.

The graph has O(k^2) vertices and edges. It is bipartite, coloring all out vertices black, all in vertices white, and the source terminals white. All temporary boundary terminals therefore have the same color (white).

Planarity is preserved by the split: at every Le-network internal vertex, all incoming arcs (from above/right) are consecutive around the embedding, and all outgoing arcs (down/left) are consecutive. The in/out replacement can be drawn as a tiny edge in a sufficiently small neighborhood, joining those two contiguous wedges without crossing. The added source-terminal leaf is similarly placed near the boundary in its own neighborhood. Hence the cyclic boundary order is unchanged.

Recover the original boundary coverage X by complementing coordinates of original white terminals via a new zero-cost leaf on each such gadget terminal, now making the old terminal internal. This toggles matching coverage exactly. After the twists, the new terminal colors are the complement of the original terminal colors; globally swap black and white names to obtain the original bipartition coloring. The graph remains planar and O(k^2) in size. Let C=f_G(X(I)); then the resulting signature is exactly f_G-C. If needed, add a disjoint forced edge of weight C to obtain absolute costs, but carrying C separately is simpler.

## 4. Polynomial oracle construction

The input graph need not be counted multiplicatively. Only matching optimization and matching feasibility calls are used.

1. Determine whether any feasible boundary state exists. To enforce the coverage of mandatory vertices, maximize the sum of weights of covered mandatory endpoints (each mandatory endpoint contributes one), endpoint-weighted ordinary maximum matching. Delete any prohibited boundary vertices. Feasibility is exactly whether every mandatory vertex can be covered. Optional other boundary vertices may or may not be covered. This yields a partial-state feasibility oracle.
2. For each of the k cyclic boundary orders, greedily choose the lexicographically first feasible basis J by querying whether the current partial choices can be extended with the current label included. Since every feasible basis has the same cardinality r, elementary lexicographic greedy works: at each first undetermined position, choose inclusion if feasible. For the original white labels, forcing inclusion in J forbids coverage, and forcing exclusion requires coverage. For black labels the rule is the opposite. Thus each query is one call of the preceding feasibility oracle, giving O(k^2) total calls. These k bases are precisely the Grassmann necklace of the nonzero Plucker support.
3. Compute the Le diagram using the explicit combinatorial algorithm of Agarwala-Fryer. Its input size is O(k^2), and the work is polynomial in k. Compute the selected nonzero Plucker indices in Talaska Theorem 5.7 or 5.8 from that diagram. They are at most two per nonzero box, hence O(k^2). The reference basis I is already known. All index and Moebius computations depend only on the finite diagram, with polynomial work.
4. For each selected basis J, compute f_G(X(J)) by one exact weighted matching instance on the graph induced by the mandatory vertices and X(J), demanding a perfect matching. The graph has a feasible solution by the selected-basis property. Take their differences relative to f_G(X(I)), substitute into the multiplicative inverse using multiplication -> addition and division -> subtraction, solve the face-to-arc gauge system, and construct Section 3's gadget.
5. The total exact arithmetic/combinatorial work outside the O(k^2) matching calls is polynomial in k. The original graph's vertex/edge data may be scanned for each call; the theorem does not claim a nearlinear construction independent of k. The chosen local optimization algorithms can be strongly polynomial for arbitrary real costs. No integer cost scaling or symbolic storage of exponentially many matchings is needed.

An exact query for any X can now be answered with an ordinary min-cost perfect matching on O(k^2) vertices/edges plus common constant. In particular the collection of all 2^k (possibly infinite) boundary values has a polynomial-size graph data structure with a polynomial(k)-time query.

## 5. Dynamic composition corollary with a supplied disk hierarchy

Suppose a planar bipartite graph has a fixed balanced binary decomposition into disk patches: the interiors of the two child disks are disjoint; their common vertices are designated boundary terminals; their union embeds in the parent disk with its specified boundary terminals and cyclic order. All patch boundary sizes are at most k. Every original edge belongs to one leaf; leaves have polynomial(k)-size graphs. This is a topological decomposition assumption, not a conclusion about every tree decomposition or every changing embedding.

At each patch store the O(k^2)-size matching mimic and additive constant. To combine children, identify common output terminals according to their original physical labels, restore the parent boundary/mandatory distinction, and union the two graphs inside their respective child disks. Their matching cost signatures compose exactly: a common vertex may be matched in at most one side, and if it becomes mandatory in the parent it must be matched in exactly one side. Independent costs add plus the two stored constants. The child's graph respects the original cyclic terminal order and color, so the glued graph is bipartite and planar within the parent disk. It has O(k^2) edges/vertices. Recompress it by Sections 1-4 with at most k output terminals, using polynomial(k) work since each matching oracle graph is itself small and can be solved strongly polynomially.

A change to one edge cost (or its presence/absence in the same fixed embedded leaf) recomputes only the O(log N) ancestors in a balanced binary patch hierarchy with N leaves. Thus exact dynamic full-graph matching values or the maintained patch boundary signature can be supported with poly(k) log N worst-case arithmetic work per update and O(poly(k) N) space; boundary-state query on an available summary costs poly(k). Root matching convention (e.g., perfect matching when there are no boundary terminals) must be fixed. Witness extraction can be done recursively by recovering compatible child states using the child-union matching, potentially output-sensitive in the graph size; no claim of constant-time full matching output.

The theorem does not handle arbitrary nonbipartite planar graphs. Their boundary signatures have even parity rather than fixed rank after a color twist. Pfaffian identities alone do not justify the nonnegative Grassmannian argument: signed/canceling matchgate realization is not the same as nonnegative partition-function realization, and replacing signed multiplicative weights by min-plus edge costs can lose essential cancellations. Boretsky-Calvo Cortes-El Maazouz https://arxiv.org/abs/2412.17233 explicitly note that the relevant Pfaffian sign pattern is not sufficient for Lusztig total positivity. Thus one cannot simply substitute that type-D parameterization without a new theorem.
