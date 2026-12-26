# Positive optimization of minimal transversals in beta-acyclic hypergraphs

Research manuscript, 26 December 2026.

## Abstract and theorem

Let H be a beta-acyclic hypergraph on n vertices with p hyperedges and incidence size L=sum_{e in H}|e|. Give its vertices arbitrary real weights. A maximum-weight inclusion-minimal transversal can be constructed in strongly polynomial time, for example O(n p^2 L + n^3 p + n^2 p log(p+2)) arithmetic/comparison operations after discarding irrelevant isolated vertices and handling empty hyperedges separately. The same holds for minimization over inclusion-minimal transversals, by negating weights. The bound does not require polynomially bounded integer weights.

This resolves the strongly chordal graph case of weighted Upper Clique Transversal (UCT) in deterministic polynomial arithmetic time, since the maximal-clique hypergraph of a strongly chordal graph is beta-acyclic and has p<=n, L<=n+m for a graph with m edges. A coarse graph bound from this direct proof is O(n^3(n+m)+n^4), at most O(n^5); the paired sweep in proof-dsu-sweep.md improves it to O((n+m)^2 alpha(n+m)). The unweighted case already follows from the known polynomial-time beta-acyclic transversal counting theorem and cloning/interpolation, using the known counter on incidence-twin blowups and polynomial interpolation. The new contribution here is a *positive* optimization recurrence, with only sums and maxima, and the canonical component lemma that allows it to avoid forbidden-vertex state explosion. Unlike the earlier counting recurrence, it contains no subtraction/cancellation and handles arbitrary real weights. It does not claim a faster counting algorithm.

## 1. Preliminaries and known canonical components

A transversal S of H intersects every hyperedge. It is inclusion-minimal if and only if every vertex v of S has a private original hyperedge g with g intersect S={v}. This definition applies to any fixed subfamily of the original hyperedges, even if eligible vertices are restricted to a subset: disallowed vertices are simply not selected.

A beta-elimination order x_1<...<x_n has the nesting property: for each vertex x_i, the tails e intersect [>=x_i] of all original hyperedges e containing x_i form a chain by inclusion. Every beta-acyclic hypergraph admits such an order, and one can find it in polynomial time by greedily deleting a nest point. We fix this order. Write [<=x], [<x], [>=x] as usual. Empty hyperedges are infeasible; an empty hypergraph has the unique minimal transversal empty. An original vertex in no hyperedge never belongs to a minimal transversal, so discard it. Similarly duplicate original hyperedges can be removed without changing the problem.

Use the colexicographic edge order of Capelli, Understanding the complexity of #SAT using knowledge compilation, LICS 2017, arXiv:1701.01461, Section III-A: e<_H f exactly when the GREATEST vertex of their symmetric difference belongs to f. Equivalently compare incidence bitstrings from the highest beta index down, with 0 before 1. Bergougnoux, Capelli and Kante (BCK), Counting minimal transversals of beta-acyclic hypergraphs, JCSS 101 (2019), arXiv:1808.05017, Section 3 uses the same canonical-component theorem, but the printed minimum-difference ordering is incompatible with the cited theorem; we explicitly use Capelli's original maximum-difference order, verified in his Lemma 4 and proof of Theorem 3. For x an original vertex and e an original hyperedge, let H^x_e contain exactly the original hyperedges f reachable from e by an alternating incidence walk using hyperedges <=_H e and shared connecting vertices <=x. Include e itself. The order bounds are inclusive, as explicitly formalized in Capelli's proof of Lemma 5.

The key known property used is BCK Lemma 9 (originally Capelli, LICS 2017, Theorem 3):

    V(H^x_e) intersect [>=x] is a subset of e.             (A)

Here V denotes the union of full original hyperedges in the component, not merely their restriction to a prefix. We use this established theorem as a black box. Note two elementary consequences. First, if a connected edge subfamily K is linked by shared vertices <=x, and e is its largest hyperedge, then K is contained in H^x_e; hence every vertex >=x occurring in K belongs to e by (A). Second, if f belongs to H^x_e and z<=x, then H^z_f is a subfamily of H^x_e: concatenate any walk from a smaller edge to f using vertices <=z and edges <=_H f with the walk from f to e. Every edge and connector satisfies the original bounds. These consequences do not use any further assumptions.

Define the state optimum

    Opt(x,e) = max { w(T):
                    T subset [<=x],
                    T inclusion-minimal transversal of H^x_e }.

A nonexistent feasible solution has value -infinity. Here and throughout, only selected vertices count toward the weight, and private witnesses refer to the full original hyperedges in the stated subfamily. Equivalently one can use their restrictions to the eligible prefix, since all selected vertices lie there.

There are at most np states. For a connected original H, take x=x_n and e its largest hyperedge, giving H^x_e=H. If H has several connected components, solve each separately with its maximal x/e or use the states for the maximal edge of each original component; their optimal minimal transversals combine disjointly. Empty hypergraph handled directly.

The remaining issue is to show how to recurse when choosing x and forcing one private hyperedge, without introducing arbitrary subsets into the state space.

## 2. New canonical decomposition lemma for a forced private edge

Fix a canonical edge subfamily J=H^x_e. Consider either one of the following two branches.

- x is not selected. Let J'=J and S=[<x].
- x selected and original hyperedge g in J containing x is designated private for x. Let J'=J minus all hyperedges containing x, and S=[<x] minus g.

The eligible set S excludes all later vertices and, in the second branch, every other vertex of the designated private edge. If any edge f in J' has f intersect S empty, no transversal in this branch exists. If J' is empty, the unique remaining transversal is empty.

Otherwise let C be any connected component of the incidence hypergraph J'[S], with its full-edge membership retained (i.e. connectivity only through vertices in S). Let K_C be the original edges of J' whose nonempty restrictions belong to C. Define

    z = max V(C) under the beta-elimination order,
    f = max K_C under <=_H.

Then z<x and the following equalities hold:

    K_C = H^z_f,
    for every h in K_C, h intersect S = h intersect [<=z].       (B)

In particular the remaining optimization in C is exactly the canonical state Opt(z,f).

### Proof of (B), part 1: forbidden vertices cannot occur below the component's highest allowed vertex

The first branch S=[<x] is immediate for the second equality of (B) from the definition of z, because no original edge of K_C has an eligible vertex >z. So assume the private-edge branch, with g containing x and no edge of J' containing x.

Call a vertex r forbidden if r<x and r belongs to g. For each edge h of J' containing a forbidden vertex r, apply the beta-elimination nesting property at r to h and g. The tail g intersect [>=r] contains x, whereas h intersect [>=r] does not. Hence the latter tail must be a subset of the former. It follows that every vertex of h lying between r and x (r inclusive, x exclusive) belongs to g, and all eligible vertices of h are strictly smaller than r.                                             (C)

Suppose for contradiction that some h_0 in K_C contains a forbidden r<=z. Let K be the connected component of h_0 in the original edge family K_C when connectivity is allowed only through eligible vertices in S that are strictly below r. K is nonempty (and is an edge subfamily). Let h_* be its largest hyperedge under <=_H. All its edges can be reached from h_* through connectors <r and edges <=_H h_*, so all belong to H^r_{h_*}. By (A), every vertex >=r in any edge of K belongs to h_*. In particular r belongs to h_* because h_0 does. Since h_* lies in J', (C) applies to it, and it has no eligible vertex >=r. Applying (A) again shows that no edge of K has any eligible vertex >=r: such a vertex would also have to belong to h_*.

Consequently K is already closed under incidence connectivity through *all* eligible vertices S within K_C. Indeed any shared eligible vertex connecting an edge in K to an edge outside K must be <r because the first edge has no eligible vertex >=r; but then by the defining connectivity rule the second edge would belong to K as well. Because K_C is connected via S, we deduce K=K_C. This contradicts that z is an eligible vertex of C with z>=r, since no member of K has an eligible vertex that large.

Thus no edge of K_C contains a forbidden vertex <=z. By maximality of z, no edge of K_C contains an eligible vertex >z. Since z<x, the only disallowed vertices <=z would have been forbidden vertices, of which we have just proved there are none. We obtain h intersect S=h intersect [<=z] for every original edge h in K_C, proving the second equality of (B).

### Proof of (B), part 2: exact canonical edge family

All edges h in K_C are connected to f through shared eligible vertices in C, and these vertices are <=z. Every edge of the walk is <=_H f by definition of f. Therefore each h belongs to H^z_f.

Conversely f belongs to J=H^x_e and z<x. By the elementary walk-concatenation consequence of (A), H^z_f is contained in J. In the branch without selecting x this means H^z_f subset J' immediately. In the private-edge branch f lacks x (it lies in J'), so (A), used at z with x>z, implies that no edge in H^z_f contains x. Thus again H^z_f is a subfamily of J'.

Take any walk in H^z_f from f to another edge h, using connectors <=z. It cannot leave K_C. The first edge f belongs to K_C. Whenever a current edge belongs to K_C, every vertex of that edge <=z is eligible by the second equality of (B) just proved. The next edge of the walk, which is in J', shares such an eligible connector. Its restriction lies in the very same component C, hence it is also in K_C. By induction along the walk, every edge of H^z_f belongs to K_C. This proves the first equality of (B).

All arguments use the original edges and the fixed original order. In particular we never replace the graph by one with recomputed maximal cliques, or re-evaluate the beta-elimination ordering after each branch. The lemma is proved.

## 3. Positive optimization recurrence

At state (x,e), let J=H^x_e. Use the decomposition lemma in each branch.

### Branch 1: exclude x

The allowed subset is [<x], and J'=J. If some edge has empty restriction, this branch has value -infinity. Otherwise let its components be C and associated canonical indices (z_C,f_C) from (B). The optimal value is

    E = sum_C Opt(z_C,f_C).

This is because the restrictions of edges belonging to different components have disjoint eligible vertex sets. A transversal of their union is minimal if and only if its restriction to each component is minimal: the private witness for a vertex must be an edge from its own component, as no edge of another component has that eligible vertex. Thus the optimal weights add, even when some are negative.

### Branch 2: select x with a specified private edge g

Enumerate every original g in J that contains x. Remove all hyperedges of J containing x to obtain J', and forbid every other eligible vertex of g, obtaining S=[<x] minus g. If any residual edge loses all eligible vertices, this branch is infeasible. Otherwise apply (B) and obtain value

    W_g = w(x) + sum_C Opt(z_C,f_C).

If J' is empty the sum is zero. This expression is exact. In every minimal original transversal T containing x, some original edge g containing x satisfies g intersect T={x}. Its other selected vertices avoid g and lie below x. Those vertices cover J', and every one of them has a private original hyperedge within J' because no edge containing x can be private for another selected vertex. Hence T minus {x} is an inclusion-minimal transversal of J' restricted to S. Conversely any such minimal residual transversal U combined with x covers every edge in J, and g witnesses x because U avoids g. Every selected vertex of U retains its private original edge in J', which lacks x. Thus U union {x} is a minimal transversal of J. The eligible restriction does not alter private-witness status since U lies in S. Decomposing into C gives exactly W_g.

Take

    Opt(x,e) = max(E, max_{g in J, x in g} W_g).

When there is no g containing x the select branch is absent. Every feasible minimal transversal either omits x or selects it with one of its original private edges, and each branch is sound. If multiple private edges represent the same solution this repeats a candidate but cannot affect a maximum. All subproblems have z_C<x, so the DP terminates in strictly increasing vertex-index order. At the smallest x, sufficient base cases are already covered by the empty-edge and empty-hypergraph rules: an exclusion is valid only if no edges need coverage; selecting x is valid if it covers all J and has an incident witness, otherwise some residual edge is empty. No special negative-weight assumption is needed.

Store the winning branch and its component list at each state. Reconstruction recursively chooses x exactly when its selected branch wins, and combines the child solutions. Component vertex domains are disjoint in the allowed set and strictly below x. Therefore their concatenated selections cannot repeat an original vertex, and all witnesses remain valid as shown above. The final set is an actual optimum minimal transversal, not merely an optimum value. Reconstructing by DFS of winning states has only O(n+p) nonempty branch calls if unary exclusion chains are contracted, but even a direct recursive reconstruction is polynomial: along each root-to-leaf chain the maximum eligible vertex strictly decreases, and at each fixed recursion depth the eligible component domains are disjoint; thus O(n^2) calls suffice.

## 4. Complexity

Assume nonempty edges and no isolated vertices after the trivial preprocessing, so n<=L and p<=L. Computing a beta-elimination order can be done by greedily trying all remaining vertices after each deletion. For each tested vertex, collect residual incident hyperedges, sort them by cardinality, and check inclusion for consecutive pairs (an inclusion chain iff this succeeds, including ties). Using length-n Boolean incidence arrays yields O(p n + p log(p+2)) per test, hence O(n^3 p+n^2 p log(p+2)) worst-case total. More efficient partition-refinement methods are known; they are unnecessary here. Compute the colex order by comparing incidence arrays from greatest vertex index down in O(np log(p+2)) time.

All np canonical edge families H^x_e may be found with incidence BFS restricted to eligible vertices <=x and original edge ranks <=_H e. Each requires O(n+p+L)=O(L) time and can be stored as an edge subset and shared incidence references, for O(npL) total time and polynomial space.

For fixed state (x,e), there are at most p candidate private edges, and one exclusion branch. Each branch marks residual eligible vertices, skips removed edge nodes, and traverses the bipartite incidence graph restricted to residual original edge nodes and eligible vertex nodes, detecting empty restrictions, finding connected components, and recording the maximum vertex and maximum edge of each. This can be done in O(n+p+L)=O(L) time by shared adjacency lists with timestamps or ordinary fresh arrays. Each component value is read from the previously computed canonical table entry. The total DP time is O(n p (p+1) L)=O(n p^2 L), for n,p>=1. A straightforward bound on space is O(n p L) (precomputed edge families plus all winning branch component lists and shared original incidences); smaller memory is possible. The arithmetic/comparison operation count is polynomial in combinatorial input size and independent of real weights. Intermediate values are sums of at most n chosen vertex weights, or -infinity, so ordinary rational inputs satisfy the usual strong-polynomial bit-length requirements as well.

For strongly chordal G, the maximal-clique hypergraph is beta-acyclic (Farber). Find maximal cliques in O(n+m_G) time using chordality; p<=n and L<=n+m_G. The stated complexity gives O(n^3(n+m_G)+n^4) = O(n^3(n+m_G)) arithmetic time, at most O(n^5); the extra n^2 p log(p+2) term is dominated. The maximum-weight minimal transversal is precisely maximum-weight Upper Clique Transversal. Nonnegative integer unit weights specialize to ordinary UCT.

## 5. Prior work and contribution boundaries

BCK (JCSS 2019) introduced the canonical components H^x_e and their blocked-transversal counting recurrence. That recurrence uses a difference of two subset families to guarantee the selected x has a private edge, and therefore cannot be converted by simply changing counting arithmetic to max-plus for general weights. Our recurrence instead enumerates x's actual private original hyperedge and explicitly forbids its other eligible vertices. The key new fact is (B): despite the apparently arbitrary forbidden vertex set, beta nesting ensures that each residual connected component has no forbidden vertex at or below its highest eligible vertex. Thus it is one of the original canonical states. This avoids subtraction, all extra blocked states, clone expansions and magnitude-dependent generating functions. It is a new optimization use of their existing structural reachability lemma, not a claim about inventing beta-elimination or polynomial counting.

The recent MFCS 2026 paper lists strongly chordal UCT as a direction for study (Section 5). This proof yields a deterministic strongly polynomial algorithm for arbitrary real-weight UCT on that class, and more generally arbitrary real-weight minimal transversal optimization on any beta-acyclic hypergraph. No claim about permutation graphs, all chordal graphs, or all directed path graphs is made.

References:
- B. Bergougnoux, F. Capelli, M. M. Kante, Counting minimal transversals of beta-acyclic hypergraphs, JCSS 101 (2019); primarily Section 3 and Lemma 9. https://arxiv.org/pdf/1808.05017
- F. Capelli, Understanding the complexity of #SAT using knowledge compilation, LICS 2017, Theorem 3 and Lemmas 4–5 (source of the canonical-component reachability theorem). https://arxiv.org/pdf/1701.01461
- M. Farber, Characterizations of strongly chordal graphs, Discrete Mathematics 43 (1983), DOI 10.1016/0012-365X(83)90154-1. https://www.sciencedirect.com/science/article/pii/0012365X83901541
- L. Jaffke, P. de Lima, A. Nikabadi, Upper Clique Transversal on Interval Graphs and Beyond, MFCS 2026, Section 5. https://drops.dagstuhl.de/storage/00lipics/lipics-vol386-mfcs2026/LIPIcs.MFCS.2026.99/LIPIcs.MFCS.2026.99.pdf
