# Near-linear FPTAS for maximum-cardinality matching in three-dimensional bipartite threshold graphs

## 1. Result and geometric prerequisites

Input red and blue finite point sets in R^3, common radius r, strict or closed Euclidean threshold graph G, and error parameter 0<epsilon<1. In expected Õ(n poly(1/epsilon)) field operations and random bits, where n is total vertex count, output an actual matching of size at least (1−epsilon) times the maximum cardinality matching of G. Correctness is Las Vegas: the approximation guarantee holds for every returned result, and the expectation is only for runtime. The graph may have Theta(n^2) edges; we never materialize it. No bounded coordinate spread or numerical bit bound is assumed. We do not claim exact maximum cardinality or a deterministic geometric algorithm.

Our earlier one-sided common-threshold witness theorem and ordered/maximal-matching addendum supply the geometric basis. They in turn depend on Cheng–Mo–Ding arXiv:2612.39536v1 (3D BCP and crossed-chain marking), and the sparse-exception shifted-anchor reporter. The present packing argument is a standard Garg–Könemann-style multiplicative edge-length idea adapted to bulk maximal matchings; the contribution is the simultaneous geometric cheap-edge oracle and the proof that polylogarithmically many bulk rounds suffice. It is not a new general packing LP theorem. The final rounding uses standard explicit-graph Hopcroft–Karp phases, not an implicit geometric augmenting path oracle.

## 2. Maximal matching of geometric cheap-edge graph

At any packing step each vertex v has a positive length ell_v. Given alpha>0, call a pair eligible when it is a true threshold edge of G AND ell_x+ell_y<=alpha. Let G_alpha be this subgraph. We need an exact maximal matching of G_alpha in expected Õ(n) operations even when all eligible edges are dense.

For a red x its price condition is exactly that blue price ell_y<=alpha−ell_x. In an active call the vertex lengths are fixed. We extend the ordered witness oracle as follows. Assign an arbitrary global blue permutation and a red-specific allowed contiguous interval of permutation indices, as well as the red-specific upper price cutoff. Build a balanced tree on the blue permutation, and within every node build a balanced tree on the prices of blues in that node (ties can share a price block or be ordered by IDs; use the nonstrict value prefix). Decompose each red's interval into O(log n) canonical permutation nodes; within each such node decompose its allowed price prefix into O(log n) canonical price nodes. These Cartesian canonical groups are blue subsets with all red queries assigned that satisfy the two filters. Across the data structure, a blue vertex appears in O(log^2 n) canonical groups; each red query appears in O(log^2 n) groups. Group equal canonical node identifiers and run the earlier one-sided geometric threshold witness on each group product.

To obtain the FIRST eligible neighbor in the permutation rather than mere existence, for each such product invoke the earlier ordered witness routine, using its blue subgroup in the global permutation order. Its per-query answer is earliest inside this subgroup. Take the minimum of all returned permutation indices for that red; if all empty, it has no eligible neighbor in its requested interval. The canonical subsets partition the eligible-by-price-and-interval blue sites for this red, and the geometric test supplies exactly the radius condition. The total expected cost is Õ(n) by the membership accounting and previous ordered witness bound. Sorting and grouped construction also take Õ(n). This works with arbitrary price values because only comparisons and arithmetic ell_y<=alpha−ell_x are required. For cyclic starts use suffix then wraparound prefix, as before.

Now use the maximal matching procedure of the companion addendum on G_alpha: repeatedly random-permute remaining blue vertices, each red independently choose a uniform cyclic start and propose to the first eligible neighbor found by the new oracle, accept one proposal per receiving blue, and delete matched vertices within this maximal-matching subroutine. Return all accepted edges when no eligible proposals remain. The proof of correctness and O(log^2 n) expected rounds from that addendum applies unchanged: conditional uniform permutation makes every genuine eligible neighbor set a random subset of positions, so the cyclic gap bound, independent starts, proposal-load argument and expected removal of Omega(1/log n) fraction of remaining genuine eligible edges all apply to this fixed graph. The graph may be arbitrarily price-filtered but is fixed during each caller's maximal matching. Therefore an exact maximal matching of every cheap graph costs expected Õ(n), conditional on the lengths and alpha passed by the packing algorithm. The packing caller does NOT remove vertices permanently when this subroutine matches them; matched edges indicate simultaneous weight increments, and all vertices reappear next bulk round with updated lengths.

## 3. The bulk multiplicative packing algorithm

Let eta=epsilon/20, so 0<eta<1/20. Let L be the least integer with 2^L>=n+2. Define M=ceil(10 L/eta) and delta=2^{-M}. All can be computed by bounded loops and arithmetic (no transcendental logarithm or numerical search on coordinates needed). Initialize ell_v=delta for all vertices and integer edge counters z_e=0 (a sparse dictionary, only for selected edges). For an edge e=uv define price c_e=ell_u+ell_v.

Process successive thresholds

    alpha_j=2 delta (1+eta)^j, j=0,1,2,...

until the first phase with alpha_j>=1 has finished. At each phase, repeatedly compute the exact maximal matching of G_{alpha_j} from Section 2. If it is empty, all eligible edges are absent (by exact maximality), so end this phase. Otherwise for every selected edge uv in this matching:

    z_uv <- z_uv+1,
    ell_u <- (1+eta) ell_u,
    ell_v <- (1+eta) ell_v.

The chosen edges are vertex-disjoint, so these increments can equivalently be processed one at a time in arbitrary order within the round. Keep a global count K of all edge increments (with multiplicities) and the count at every vertex.

At phase completion every edge of original G has price >alpha_j, because the last maximal matching is empty precisely when there is no eligible edge. The lengths never decrease. Hence any selected edge at phase j>0 has current price <=alpha_j=(1+eta)alpha_{j−1} < (1+eta) times the current minimum edge price (since previous phase cleared all edges with price<=alpha_{j−1}). In the first phase alpha_0=2delta, all costs are initially >=2delta and selected edges have <=2delta, so the same inequality holds. It remains true while interpreting simultaneous edge increments sequentially: disjoint chosen edges' own prices are unchanged by earlier increments of that round, whereas the global minimum never decreases. At the end of the final phase every edge price is >1. If G has no edges, all selected sets were empty and K=0; output empty matching, obviously optimal. Otherwise the proof below applies with OPT>=1.

### 3.1 Bound rounds and selected support size

The final phase threshold is less than 1+eta unless it equals 1 (the previous phase is below 1). Any time a vertex is incremented, its length before increment is at most the selected edge's price <=1+eta. After increment its length is <=(1+eta)^2. If F_v is its total increment count during the entire algorithm, then ell_v=delta(1+eta)^{F_v}. Consequently

    F_v <= F_bound := ln((1+eta)^2/delta)/ln(1+eta)
                     = O(log(n+2)/eta^2).

This is a proof expression; the algorithm only maintains integer counters.

Fix one phase and suppose some eligible edge uv remains after t nonempty matching rounds of this phase. Because the prices are nondecreasing, it was eligible in every earlier round of the phase. A maximal matching of the current eligible graph contains an edge incident to u or v (if uv itself not selected, otherwise both are incident). Therefore at least one of u,v was incremented at every such round. Across the t rounds they receive at least t total increments. Each gets at most F_bound over the whole algorithm, so t<=2F_bound. If more than this many rounds have occurred, no edge can remain eligible and the next maximal matching returns empty. Thus each phase uses O(F_bound+1) exact maximal matching calls. The number of geometric thresholds up to 1 is

    O(ln(1/delta)/ln(1+eta))=O(log(n+2)/eta^2).

Altogether the expected geometric work, summing conditional per-call costs, is Õ(n eta^(-4)) (additional geometric polylogs in n are hidden; exact threshold and dictionary updates cost no more). The selected edge increments count K=(1/2)sum_v F_v <=n F_bound/2, so distinct recorded support has Õ(n/eta^2) edges; storing and updating it fits this time and space.

This bound holds for EVERY realized sequence of correct exact maximal matchings, not just a high-probability event. There is no dependence on the original number of true-close pairs.

### 3.2 Packing value

Let OPT be the cardinality of a maximum matching in G. Define D=sum_v ell_v. A fixed optimal matching uses disjoint endpoints, so if c_min is current smallest edge price,

    OPT * c_min <= sum_{e in M*} c_e <= D.

Whenever one selected edge uv is incremented, the increase of D is eta c_uv, hence at most eta(1+eta)c_min <= eta(1+eta) D/OPT by the approximate cheapest-edge property above. Thus after K sequentially interpreted increments,

    D_final <= n delta exp(eta(1+eta) K/OPT).

At termination all edge prices exceed one, so summing along M* gives D_final>=OPT. It follows that

    K >= OPT * ln(OPT/(n delta)) / (eta(1+eta)).

Let F_actual=max_v F_v, positive since OPT>=1 and the nonempty graph's initial eligible edges must be selected at least once. Then x_e=z_e/F_actual is a feasible fractional matching of the explicit support: at v its incident mass is F_v/F_actual<=1. Its value is K/F_actual. Using F_actual<=F_bound,

    K/F_actual >= OPT * [ln(OPT/(n delta))/ln((1+eta)^2/delta)]
                        * [ln(1+eta)/(eta(1+eta))].

For A=ln(1/delta) we have A>=10 ln(n+2)/eta and OPT>=1. The first bracket is at least (A−ln n)/(A+2ln(1+eta)) >=1−(ln n+2eta)/A >=1−eta/5. The second bracket is >=(1−eta/2)/(1+eta) >=1−3eta/2, by ln(1+eta)>=eta−eta^2/2. Their product is at least 1−2eta. Hence the recorded sparse support has a fractional matching of value >=(1−2eta)OPT.

### 3.3 Extract actual matching

The support graph remains bipartite; its matching polytope is integral. Consequently its maximum integral matching has cardinality at least that fractional value. We need not solve exact matching on the support. Run ordinary explicit-graph Hopcroft–Karp for ceil(1/eta) phases, or until no augmenting path exists.

Standard phase analysis: each phase finds a maximal collection of vertex-disjoint shortest augmenting paths and augments them, so the minimum augmenting path length strictly increases. Once p phases complete, either the current matching is maximum or every augmenting path contains at least p current matching edges. In the symmetric difference with a maximum matching, the number of augmenting path components is the cardinality gap, and these components are vertex-disjoint. Hence current matching cardinality >=p times the gap, which gives a p/(p+1) >=1−eta approximation on the explicit support. Each phase costs O(|support|+n), by ordinary adjacency-list BFS and blocking DFS. Thus this final rounding costs Õ(n eta^(-3)). No geometric dynamic augmenting-path oracle is asserted.

The actual returned matching of G has size >=(1−eta)(1−2eta)OPT >=(1−epsilon)OPT. Each selected support edge was tested against the exact common geometric radius, and all combinatorial maximal and explicit matching operations are exact; randomness only affects the expected cost of subroutines. This completes the theorem.

## 4. Why the method works and what it does not prove

The graph can have n^2 nearby red-blue pairs. Rather than enumerating them or implementing dynamic geometric Hopcroft–Karp, use many parallel cheap-edge maximal matchings. Every round increases endpoint prices. A surviving cheap edge must have an endpoint updated every round (maximality), so it cannot survive too many rounds at any cost scale; yet the total recorded edge multiset contains an almost optimal fractional matching by the standard multiplicative packing inequality. Once the sparse support is built, the final almost maximum matching is completely combinatorial.

The algorithm works for both strict and closed geometric thresholds, and depends polynomially on 1/epsilon but is not an exact solver. Setting epsilon below 1/n would remove the near-linear-in-n advantage. The proof above establishes an FPTAS for unweighted cardinality in the explicit specified geometric model; arbitrary edge weights require additional price-filter structure and are not part of this main claim.
