# Active laminar odd-cut directions and a real-cost perfect-matching optimality oracle

## Main theorem and scope

Let G be a connected loopless graph with a strictly positive fractional feasible perfect-matching vector x. All edges are therefore allowed (each is in some perfect matching). Root shores away from one vertex. Suppose the complete family L of all nontrivial odd cuts satisfying x(δ(S))=1 is laminar and is supplied in a compact rooted inclusion-tree representation. The total number of edge copies in the corresponding cut-split tree is V=O(m+sum_{S in L}|δ(S)|). The following are deterministic.

* O(V+n) combinatorial/arithmetic work, beyond construction of the atoms, determines which active odd cuts are tight in every perfect matching, gives an explicit extended affine equation system of that size for the full PM polytope, and constructs an infinitesimal relative-interior direction.
* Given arbitrary real edge costs, the same time suffices to test whether x is optimal, and to identify an exact feasible descent direction if not optimal. If optimal, determine all odd cuts tight throughout its optimum face, and recover that face's affine hull and an infinitesimal relative-interior direction.
* An explicit direction with polynomial bit length and polynomial magnitudes can be produced in V^{1+o(1)} ordinary word-RAM work using deterministic polynomial-capacity maxflow, or by elementary O(d²V) for the d-regular case below. Given a known positive slack bound on nonactive odd cuts, one can produce a numerical relative-interior point. In particular when x is rational with common denominator Q≤poly(V+n), the point has O(log(V+n)) bits per coordinate. If x is arbitrary reals with no known gap, direction d and formal infinitesimal x+εd are exact certificates; a numerical step size search is not included in the claimed time.
* A feasible x with zero entries can be restricted to its support; the conclusions concern PMs of that support subgraph. To conclude optimality in the full graph, its support must contain all feasible PMs (or all optimal PMs if optimality is already known). The oracle does not find new allowed edges outside the supplied support.

An important unconditional graph regime: G is d-regular and d-edge-connected for arbitrary odd d≥3, d not necessarily fixed. Take x=1/d. All active odd cuts are exactly global d-cuts, and their root-avoiding shores are laminar. Hence deterministic almost-linear affine hull recovery, constancy and optimality testing of this particular point, and explicit relative-interior fractional PM construction follow via deterministic almost-linear global mincut cactus construction. For fixed odd d, the bounded-numeric direction construction after cut enumeration can use simple adjacency searches rather than sophisticated maxflow. Cubic graphs with 2-cuts have a separate extension in CUBIC-PERFECT-MATCHING-AFFINE-HULL.md.

No unrestricted arbitrary-real weighted matching solver is claimed. The complete active-cut laminar hypothesis is essential; a maximal laminar subset of a crossing active family is insufficient (§8).

## 1. Odd-cut decomposition at a feasible positive point

Use Edmonds' PM polytope description. Nonnegative degree-one x with odd-cut sums at least one, as promised. The active nontrivial cuts are exactly L. The inclusion tree has an atom for each set minus its children, plus the outer atom; real vertices may be absent in an atom. Along every link, split by contracting the opposite shore to a virtual vertex and retain edge labels. Construct by copying an original edge along the path between its endpoint atoms. An atom's vertex set consists of its real vertices and one virtual vertex per incident tree link. Each contracted shore has odd cardinality, so each atom has even order and an odd cut in an atom lifts to an odd cut in G. The lifted x vector has every virtual degree sum one, is strictly positive, and satisfies all odd-cut inequalities, by lift. Thus each atom is matching-covered. Any nontrivial active odd cut in an atom would lift to an additional active cut laminar with all tree cuts (not represented as a tree link), contradiction to completeness. In particular its PM affine hull is degree-only, although we use below an even simpler direct tangent-cone argument.

Each atom H is connected. This follows also directly by lifting cuts: an atom cut with capacity zero yields an original cut with capacity zero, contradicting positive x and connectivity. H-v is connected for every vertex v: if disconnected, the odd order of H-v requires some odd component; a PM of H can cover exactly one odd component by matching v into it. Any even component would have its edges to v forbidden, contradicting positivity and connectivity. Thus exactly one component. If H is nonbipartite, H-v is nonbipartite: otherwise its bipartition L,R has odd total order, and the weighted degree count gives |L|-|R|=x(v,L)-x(v,R), with absolute value at most one. It must be ±1, and every positive edge from v goes to just one shore. Then H itself bipartite, contradiction. If H bipartite, the two shores have equal size by degree-one feasibility. These facts allow signless equation solving even with a parent virtual vertex deleted.

## 2. Exact feasible tangent cone

For each original edge introduce direction d_e. The feasible local directions at x are exactly

    sum_{e incident v} d_e = 0 for each original v;
    p_l := sum_{e in δ(S_l)} d_e >= 0 for each link l in L.

Indeed all edge coordinates and all other odd-cut inequalities are strictly slack; since finitely many constraints exist, every such d stays in the polytope for a sufficiently small positive scalar step. Conversely any feasible direction obeys these necessary conditions. A direction copied along the atom tree therefore has zero degree at real vertices and degree p_l at each virtual vertex for incident link l.

The possible p vectors are precisely the nonnegative vectors satisfying, at every bipartite atom, equality of total p at virtual vertices on its two shores. Necessity follows by summing degree equations with signs. Sufficiency: root the atom tree and solve the degree equations on its root; at each child the parent has prescribed its virtual vertex's port values summing to p_l. Delete that virtual vertex, subtract prescribed port-edge values from the remaining vertex demands, and solve the signless incidence system. By §1 the remaining graph is connected and nonbipartite when the full atom was nonbipartite, with no compatibility constraint; in the bipartite case compatibility follows from the full demand balance and the fixed parent sum. Solve on a spanning tree by leaf elimination, after choosing one same-parity chord to eliminate the signed-total imbalance if nonbipartite. The direction agrees on all copies.

The p cone is generated by unit incidence vectors of paths in the atom tree whose endpoints are nonbipartite atoms and whose internal atoms are bipartite, with incoming and outgoing links on opposite bipartition shores. Every such path satisfies the balance equations. Conversely start at any positive link and follow a positive opposite-shore link whenever entering a bipartite atom; balance guarantees existence and the tree guarantees a nonbipartite endpoint on both sides. Stop upon the first nonbipartite atom. Subtract the minimum p along the path, preserving balance and nonnegativity while removing at least one positive link. Repeat for a conceptual finite decomposition. No such per-path subtraction is needed by the algorithm.

## 3. Tight-cut recovery and affine hull

A link is nontight exactly when some such path contains it. Boolean side-reaching messages suffice: a message from atom i toward neighbor j is true for nonbipartite i, otherwise the OR of incoming messages from opposite-shore neighbors. Evaluate by postorder and preorder on the tree. Both messages true means the link lies on an admissible path. These paths produce a direction with positive p, hence prove that its cut is not universally tight. If either false, p_l=0 in every feasible direction and hence every PM (subtract x from its incidence vector). Store witness endpoints for each message via dynamic programming. Take one admissible path for each eligible link and count the total path incidences by endpoint tree-differences and linear-space LCA (O(n log n) or offline union find); the resulting p is positive exactly for eligible links. Extend as in §2. An infinitesimal step gives relative interior upon which all nonuniversal inequalities are strict.

The affine hull in original edge variables is given by the degree equations and exactly the truly tight cuts among L. For compact size use edge-copy variables, consistency of each original edge record along all its tree links, and local degree equations at the real vertices and the virtual vertices of cuts marked tight. At a non-tight link retain no condition on the virtual degree. Projection onto original edge records is a linear bijection from consistent copies, giving the claimed affine equation representation, without explicitly listing every cut's incidence row. Equivalently collapse nontight links to recover a usual tight-cut-only decomposition as in the cubic proof.

## 4. Arbitrary real weighted objective: linear elimination

Assign the original cost c_e to one chosen copy of each edge and cost zero to the others. Root the atom tree and process bottom-up. In a leaf-like atom i after all child residual cost contributions have been propagated, solve a signless *price* system

    c_ab = y_a+y_b

on all edge records except the group incident with the parent virtual vertex. For a root solve on all edges. Set parent's excluded vertex price to zero if present. Solve by expressing prices on a spanning tree as ±t+b, fixing t by a same-parity edge if any, and checking all remaining edge equations. This is linear arithmetic.

If this fails, a local direction of nonzero cost with zero degree at every vertex and zero on excluded parent edges exists: it is a vector in kernel of signless incidence not orthogonal to c. Construct it explicitly by taking a basis consisting of spanning-tree columns (plus one odd chord in nonbipartite case), assigning value one to a violating nonbasis edge, and solving on the basis for the opposite endpoint degrees. Its cost residual is nonzero because the basis determines the consistent prices (an arbitrary gauge in the bipartite case). Extend to all descendants by the signless solves of §2, with p=0. Extend zero above this atom. Child cost elimination exactly accounts for the extended contributions to original cost. Both signs of this global direction are feasible at x, so choose the negative sign. This certifies that x is not optimal.

If the system succeeds, for each parent-port record transfer its residual cost \(c_e-y_u-y_v\) to the corresponding parent copy, adding to its current cost. At every virtual vertex, record its price as contribution to the coefficient λ_l of its linked degree direction p_l. For any consistent direction d with original degree zero, the identity

    c·d = sum_l λ_l p_l

follows by replacing each local edge cost by its endpoint prices and passing the remaining parent-port costs upward. The price term uses zero at all real degrees. This proves that success is exactly c orthogonal to the p=0 direction kernel. (If c is orthogonal to that kernel, failure's explicit direction contradicts it.) λ may have either sign; do not infer nonnegativity per edge.

## 5. Weighted path test, optimum face and descent

For each directed side message from i toward j, define D(i→j) to be the minimum cost of an admissible half-path to a nonbipartite endpoint in i's side, excluding link ij itself. Its recurrence is zero for a nonbipartite i, otherwise the minimum over opposite-shore neighbors h of λ_ih+D(h→i), with infinity if none. The two reroot passes maintain minima per shore in linear time, exact real arithmetic. For each link ij, the least full admissible path containing it is

    q_l = D(i→j)+λ_l+D(j→i).

Every full admissible path contributes an attainable p ray, and every p is a nonnegative combination of such path vectors. Consequently x is optimal over all PMs of this graph precisely if elimination succeeds and every finite q_l is nonnegative. A negative q_l gives a minimizing admissible path via stored witnesses, use its incidence p and §2 signless extension, obtaining exact negative objective direction. If there are no admissible paths, the success criterion suffices. A nonbipartite internal hit is treated as endpoint; any longer path passing it could be split, so this endpoint convention loses no descent.

When x is optimal, a link can have p_l>0 on some optimal feasible direction iff q_l=0: decompose a zero-objective p into admissible paths, each nonnegative in cost, so every positive component is a zero path; conversely any stored zero path realizes a feasible zero-cost direction. Take one zero path per zero-q link and sum them via endpoint path counts. Extend p, yielding c·d=0 and simultaneously positive p on every unlocked active cut. An infinitesimal step reaches relative interior of the optimum face, so its affine hull is exactly the degree and remaining locked-cut equations (within the supplied support). The objective equality is implied by them: around this relative-interior point, a sufficiently small two-sided motion satisfying all its universally tight polytope inequalities is feasible, hence must have zero objective variation by optimality. All constraints originally strict at x stay strict at the selected point, by sufficiently small step.

Complexity of the weight elimination and weighted reroot is linear in edge-copy volume and vertices, excluding optional numerical construction. The algorithm tests a *given point* and optionally refines it, rather than asserting a bounded number of primal descent stages for an arbitrary optimization problem.

## 6. Bounded-bit directions by two maxflow calls per atom

The elementary signless extension could grow magnitudes over a deep tree. A controlled alternative retains half-integer perturbations and propagates the L1 norm of boundary values additively.

Choose p to be integer path incidence counts as in §3 or §5 (or incidence of one negative path); p≤O(n). In an atom with parent-port group E_v, first choose a particular solution assigning p_l/|E_v| uniformly on those ports, and solve other signless equations with the remaining demands. Its magnitude is O(sum of local p) by the spanning-tree/odd-chord solve. Let h be the difference of actual parent port values and these particular assignments; sum h=0. Let H=sum h_i^+=sum h_i^-.

If H>0, construct fractional degree-one vectors X^+, X^- of this atom with parent-port marginals h_i^+/H and h_i^-/H, respectively. They exist by mixing perfect matchings with prescribed ports (the atom is matching-covered). Compute each by one integral maxflow on a bipartite double cover, fixing the two directed orientations of every port edge to the prescribed common fraction, letting all remaining row/column demands be the remaining amount to one, and giving all other oriented edges capacity one. Scaling by a common denominator makes it ordinary integral capacities; after solving, average paired orientations. Both vectors have degree one, coordinates in [0,1], and the required port marginals. The homogeneous direction H(X^+−X^−) has boundary h. At every other virtual vertex its incident L1 norm is at most 2H=||h||_1, because each X^± has degree exactly one. Thus across any child group, the extension increases the parent's L1 boundary norm by only the L1 norm of particular values, at most O(deg_max times local p sum). This is the essential generalization of the three-port bounded extension.

After each local extension round every nonfixed edge perturbation to the nearest half-integer, preserving fixed parent values, and correct the resulting degree errors by a signless solve on the unfixed graph. The residual demands have half-integer coordinates and integer total sum: each full degree demand was integer, subtracting the fixed parent contributions subtracts the integer p_l, and subtracting rounded edge contributions subtracts twice half-integers. Hence the same-parity chord divide-by-two still yields a half-integer pivot, then all tree values are half-integer. Because the sum of absolute rounding errors is O(atom edge count), this correction adds at most O(atom edge count times deg_max) to a child boundary L1 norm. Consequently overall magnitudes are polynomial in V+n, not exponential depth. The parent h has denominator at most 2|E_v|, and h_i^+/H and h_i^-/H have a polynomial-size common denominator; intermediate and output arithmetic uses O(log(V+n)) bits. Thus deterministic almost-linear polynomial-capacity exact maxflow (van den Brand et al., arXiv:2309.16629, https://arxiv.org/abs/2309.16629) in the two calls per atom yields total V^{1+o(1)} work. For p=0 kernel witness in §4, its initial local basis direction can have half-integer coordinates of polynomial magnitudes, and the same homogeneous extension and rounding (p=0) applies; child elimination cost identity is unchanged by choice of extension.

In regular odd d case one can use instead d prescribed-port fractional witnesses as in the cubic proof. From uniform 1/d flow, forcing a specified edge by deleting its endpoints leaves total scaled deficit ≤2d, so O(d) augmentations per witness. Taking their weighted sum realizes homogeneous h with the same L1 bound, O(d²V) elementary work for all atoms. The two-flow method avoids this d² penalty when d grows.

For numerical step size suppose x has common denominator Q and let Δ0=1/Q. Every strictly slack odd cut has slack ≥Δ0 and each positive x_e≥Δ0. With d magnitude bound B0, choose \(\epsilon=\Delta_0/[4(m+1)(B_0+1)]\). Then \(|\epsilon d(\delta(S))|<\Delta_0/4\) for all cuts and positivity remains. The desired active cuts become positive exactly when p_l>0. If x is arbitrary real with unknown strict-gap bound, the infinitesimal x+εd is the exact model statement; choosing a numerical epsilon is separate.

## 7. Odd-regular edge-connected graphs

For odd d≥3 and d-edge-connected d-regular G, every odd cut has size ≥d, and uniform 1/d is feasible by Edmonds. All active cuts are exactly the global mincuts of size d; their shores have odd cardinality because d|S|−2|E(S)|=d. Two such cuts cannot cross: use submodularity on both shore choices, which forces all four regions to have cut size d and removes diagonals. The remaining four cyclic region-edge counts are equal in opposite pairs, making each crossing cut even, contradiction to odd d. Thus all root-avoiding cuts are laminar. A deterministic almost-linear cactus algorithm is given in **Cactus Representation of Minimum Cuts: Derandomize and Speed up**, arXiv:2401.10856, https://arxiv.org/abs/2401.10856 . Use its unweighted global mincut special case or a standard deterministic global mincut cactus bound; its odd-connectivity cactus represents the full mincut family by a tree. Add singleton shores if needed for identification but not as nontrivial split links. There are O(n) cuts and a tree representation of total O(n) nodes. Each cut has d edge records, so V=O(m+dn)=O(m); materializing a given tree by routing along parent paths costs total O(V). Thus above results are deterministic m^{1+o(1)} total, and explicit bounded-bit fractional x' construction uses Q=d≤O(m). The resulting active-cut pattern also classifies full cost constancy and optimality of uniform x in nearly linear time.

For an arbitrary positive feasible fractional x, if a compact **complete laminar** active odd-cut family is given, no mincut cactus or condition on capacities of even cuts is required. Complexity is in edge-copy volume, which can be large when active cuts are large and nested. Computing all active cuts or proving laminarity for a general input is outside this theorem.

## 8. Why a maximal laminar subset is not enough

A small exact counterexample was found by enumerating perfect matchings. Vertices 0..7, edge order (bit index starting at zero):
(0,7),(1,6),(2,3),(4,5),(3,7),(0,5),(1,2),(4,6),(1,4),(6,7),(5,6),(1,3),(0,4),(2,7),(5,7).
All PM edge bitmasks are
    15,1285,240,804,10400,20486,5200,15360.
Take x as the average of PM masks 15,240,804,15360,20486; each listed edge is positive.
Root shores away from vertex 7. The complete nontrivial active odd-cut shores, in vertex bitmask notation, are:
    14={1,2,3}: universally tight;
    115={0,1,4,5,6}: universally tight;
    49={0,4,5}: not universally tight.
The maximal laminar subset {14,49} splits into three nonbipartite atoms. Treating only those inequalities in the tangent cone wrongly permits both link directions to increase. In fact shores 14 and 115 cross with singleton intersection and a complement singleton for their union; their uncrossing identity gives p_14+p_115=0, hence neither can increase in any feasible direction. This illustrates why the complete laminar premise (or a future stronger treatment of crossing active constraints) matters.




## 9. Structural localization when active cuts cross (partial, not part of the oracle)

For general positive feasible x, obtain a Gomory–Hu tree with the x capacities, and delete all tree edges of value less than one. The resulting vertex classes are exactly the equivalence classes of pairs having pairwise mincut at least one. Every deleted cut has even cardinality because all odd cuts have capacity at least one. Each resulting class has even order: root the tree and write the class as one deleted-edge shore (or the entire vertex set) minus its disjoint child deleted-edge shores, all even.

Each active odd cut X splits exactly one such class. It must split at least one because a union of entire classes is even. If it split two, choose a cut S of capacity λ<1 separating the classes (one of the deleted GH cuts). All four regions of S and X are nonempty; each region is a shore splitting one of the two classes and hence has capacity at least one. Cut submodularity would give 2≤x(δ(X))+x(δ(S))=1+λ<2, impossible. Thus the partition induced on its unique split class is a minimum Steiner cut for that class. This proof does not require all global mincuts≥1.

For odd d-regular graphs with uniform 1/d feasible, even when not d-edge-connected, all active odd cuts have integer unweighted size d. Their restricted terminal partitions on any one GH threshold-d class are laminar: if two split the same class and their four joint regions all contain a vertex of that class, every region's cut size is at least d; submod/posimod force zero diagonals and region size d, giving an even crossing cut contradiction. Their different assignments of exterior even classes, however, can yield different true tightness.

Explicit example (unweighted 5-regular multigraph, uniform1/5 feasible by being a union of five PMs). Vertex labels 0..9, edge records:
(8,9),(2,4),(5,6),(0,1),(3,7),
(4,8),(0,5),(1,3),(2,6),(7,9),
(0,1),(6,9),(2,4),(3,7),(5,8),
(3,7),(4,5),(2,6),(0,1),(8,9),
(1,5),(3,6),(0,7),(8,9),(2,4).
The five rows are five perfect matchings. All GH threshold-5 classes (obtained equivalently by enumerating cuts of size <5) are {0,1},{2,4},{3,7},{5,6},{8,9}. With root 9, all nontrivial active odd shores have masks 35,84,171; masks 35={0,1,5} and 84={2,4,6} induce the same unordered split of class {5,6}, yet the former is nontight and the latter universally tight. Enumeration of PMs verifies the distinction. Thus it is not sound simply to keep one representative per restricted Steiner partition.

A useful exact uncrossing identity: let S be a GH deleted-edge shore of value λ<1, with GH edge representatives a outside and b inside. Suppose X is an active odd cut splitting class C outside S. If b∈X∩S, then X∩S separates b from a, hence has capacity≥λ, while X∪S still splits C, hence has capacity≥1. Submodularity forces equality and zero diagonal x-capacity; as x>0 the corresponding edge sets are empty. For any direction d,
    d(δ(X)) = d(δ(X∪S)) + d(δ(X∩S)) − d(δ(S)).
If b∉X, use the analogous posimodularity identity with X\S and S\X. So rounding S to the side of its GH representative preserves the active odd-cut value at x, but for tangent directions one must retain the difference between two λ mincuts. Choosing a GH tree lexicographically minimizing x then d would make every such correction nonnegative for that *particular d*, but does not give a fixed equation system for all directions. This is a plausible further crossing-cone avenue; it is not yet a solution.

