# Few defining blossom inequalities bound the fractional odd-cycle defect

## Theorem (structural parameter, not needed by algorithm)

Let G be a loopless matching-covered graph on an even number of vertices. Write
\(Q(G)=\{x\ge 0:x(\delta(v))=1\ \forall v\}\)
for the fractional perfect matching polytope. Suppose its perfect matching polytope can be described by \(Q(G)\) plus k odd-cut inequalities \(x(\delta(S))\ge 1\) (not necessarily facets, not necessarily given to the algorithm). Then every extreme point of Q(G) contains at most \(2^{k+1}-2\) odd half-integral cycles. If such a complete description can be chosen laminar, the bound improves to \(2k\). The result is independent of the maximum ordinary odd-cycle packing in G.

In particular the double-cover fractional-warmstart method in FRACTIONAL-WARMSTART-AND-FILTER-OBSTRUCTION.md and ODD-CYCLE-PACKING-ALL-ROOT.md yields an exact arbitrary-real minimum-cost perfect matching in

    O(T_assign(m+n)+T_consSSSP(m+n)+(q+1)(m+n log n)),

where q is the number of odd cycles in the returned half-integral extreme optimum, hence at most min(n/3, 2^{k+1}−2), or min(n/3,2k) for a laminar defining family. The terms are as defined in those prior notes: T_assign is arbitrary-real bipartite assignment, T_consSSSP is conservative directed shortest paths to recover prices if the assignment solver does not return a dual. The augmentations are exact real weighted blossom searches. One may use the claimed Dec 24 Matoya almost-linear real assignment theorem as an explicit conditional black box. With that and the corresponding price recovery (or recent conservative signed SSSP), this is near-linear for laminar k=polylog N, and for general k=O(loglog N). No family discovery or input parameter is needed. More generally one can measure the *actual* q from the fractional assignment, which may be much smaller than the worst-case bound.

We assume G already matching-covered, or that the promised complete description applies to the graph passed to the solver. We do not silently claim a near-linear allowed-edge preprocessing for a graph with arbitrarily many forbidden edges.

## 1. Preliminary facts

The extreme points of Q consist of disjoint ordinary matched edges (value one) and vertex-disjoint odd cycles (value 1/2 on every cycle edge). This follows from the standard incidence-column independence characterization: a support component of an extreme vector with degrees one is a single matched edge or an odd cycle, with the latter uniquely half-valued. Even cycles have an alternating feasible perturbation and are not extreme. We count only these odd cycle components. If x is an odd/even cycle symmetrization of an assignment, alternating-round every even cycle to a tight perfect matching on its vertices; this preserves the objective because both alternating choices have the same minimum cost as their average. Thus the resulting fractional optimum is extreme.

For any odd vertex set S and a half-integral degree-one vector x,

    x(δ(S)) = |S| - 2x(E(S))

is a nonnegative integer. Consequently a violated odd-cut inequality has x(δ(S))=0. Every support component is entirely within one shore, and each odd shore must contain an odd number of odd half-cycles, at least one.

Call an odd cut S separating if both contractions (contract its opposite shore to one port vertex on either side) are matching-covered. Equivalently every original edge belongs to some perfect matching crossing S exactly once. The forward implication follows by choosing a PM on one side that contains the desired edge, then a PM on the other using the same crossing record. The reverse restricts these global witnesses.

In a matching-covered graph, every nonseparating odd inequality in a complete description by Q plus odd cuts is redundant. Indeed the tightly feasible face x(δ(S))=1 either is empty, or fails to contain a strictly positive point, by the separating equivalence and convex combinations of PMs. Choose a strictly positive point p in the full P (average enough PMs to cover all edges). For a nonseparating S, p must satisfy its inequality strictly. If deleting this inequality from the exact description admitted a vector y violating it, then the segment p--y would first meet its equality at an interior convex combination z. All other constraints and Q hold for z, hence z∈P, and z is strictly positive, contradicting nonseparation. Thus one can remove all nonseparating inequalities one by one, without changing P or increasing k. Any truly tight cut is separating automatically.

## 2. Projecting the defining description across a separating cut

Choose a separating odd cut S present among the description and split G into two matching-covered graphs H_S and H_T by contracting the opposite shore to one vertex. The local graphs have even vertex count, and correspondingly each global PM crossing S once restricts to a PM on both local graphs.

For any other original description cut X, if X is laminar with S, its inequality can be projected onto one side (replace a contracted odd shore by its corresponding vertex, or take complement). If X crosses S, then:
* if |X∩S| is odd, both X∩S and X∪S are odd, and cut submodularity gives
  \(x(\delta(X))+x(\delta(S))\ge x(\delta(X\cap S))+x(\delta(X\cup S))\);
* otherwise X\S and S\X are odd and cut posimodularity gives the corresponding lower bound on the sum of their two cut values.

In each case use the two new odd inequalities on the appropriate local sides, dropping trivial singleton cuts. When x(δ(S))=1, these two inequalities imply the original inequality for X. Every resulting local odd inequality is valid for PMs in its local graph simply by odd parity. Thus the projected families are sound local constraints.

They are also complete. Let f be any degree-one nonnegative fractional point on one local graph satisfying all its projected inequalities, and let p_e be its incident edge coordinates at its virtual port, summing to one. For each boundary record e, the opposite contraction has a PM containing e by separation. Mix those opposite PMs with coefficients p_e. Glue the two fractional vectors consistently across the boundary records. The result is a degree-one nonnegative fractional vector in the original graph crossing S exactly once. All original defining odd inequalities hold by projection/uncrossing, so the glued vector lies in the original PM polytope. In any PM decomposition of it every PM crosses S exactly once (an odd positive crossing count averaging one), and restricting such PMs gives a decomposition of f into local PMs. Hence projected inequalities define the entire local P.

For arbitrary k, each local description has at most k−1 inequalities (each original inequality projects at most one per side). For laminar original descriptions the remaining cuts distribute, their total counts k_S+k_T≤k−1, still laminar on their respective local rooted shores. This last fact follows either from the original tree representation after cutting one link and replacing each removed odd shore by a virtual singleton, or directly from nested/disjoint shores using cut complementation. Duplicates and nonseparating redundant inequalities may be removed locally as in §1.

## 3. Absorb exactly one fractional odd cycle upon adding a virtual vertex

Let H be an even-order graph having a PM, and v a vertex. Suppose H-v has a fractional degree-one cover consisting of ordinary matched edges and r vertex-disjoint odd half-cycles (r is odd). Then H has an extreme fractional perfect matching preserving all but at most one of those odd cycles.

Proof: round every odd cycle to an ordinary matching leaving one arbitrary vertex exposed, and leave v exposed. Let M be the resulting ordinary partial matching. Compare M with any PM P of H. In the symmetric difference M△P every free vertex of M, including v, is an endpoint of an augmenting alternating path (ordinary matched components outside half-cycles are covered by M). Follow the path starting at v until it first hits a vertex b in *any* of the odd cycle components. Such a hit exists because all exposed vertices other than v lie on those components. The path prefix has internal vertices entirely outside the cycles. It enters b by a nonmatching edge, since no M edge connects a cycle to the exterior. Rearrange the matching inside this one odd cycle to expose b (an odd cycle minus any vertex has an even path PM) and augment along the prefix. This covers v and every vertex of the chosen odd cycle. Put all other odd cycles back at value 1/2 and keep the ordinary matched edges outside them. Every vertex now has fractional degree one, and the support is disjoint matched edges and odd cycles, hence an extreme point. Exactly the selected odd cycle was eliminated. The argument does not require simultaneous disjoint augmenting paths or that contracting all odd cycles admits a perfect matching.

## 4. Induction

If k=0, Q=P and all its extreme points are integral, q=0. Otherwise take an extreme fractional x with q>0. Since x cannot be a PM convex combination (it is a nonintegral extreme of Q), at least one defining odd inequality is violated. By §1 remove all nonseparating redundant inequalities first, so a violated separating S exists. Its cut value is zero. Let q_S,q_T be the numbers of its odd cycles in the two shores.

The local projected descriptions have counts k_S,k_T at most k−1, with total ≤k−1 in the laminar case (§2). In H_S, its virtual vertex is exposed while the restriction of x covers all other vertices in disjoint half-cycles and matched edges. By §3 there exists an extreme point of Q(H_S) with at least q_S−1 odd cycles; analogous for T. Thus by induction,
\(q_S\le 1+B(k_S), q_T\le 1+B(k_T)\),
where B is the alleged bound. In the general case \(B(k)=2^{k+1}-2\), substitution gives \(q\le2+2B(k-1)=2^{k+1}-2\). In the laminar case \(B(k)=2k\), so \(q\le2+2(k_S+k_T)\le2k\).
This bounds **every** fractional extreme, not only one chosen optimum, and requires no discovery of the defining facets by the matching algorithm.

## 5. How to use the bound

Optimize the bipartite double cover of G with the arbitrary real edge costs. Symmetrize the two vertex dual arrays to obtain vertex prices y_u+y_v≤c_uv, tight on all edges used by the symmetrized optimum. Round even cycles to matched edges and each odd half-cycle to matched edges with one exposure. Exactly q vertices are exposed; all matched edges are tight, no positive blossom multiplier is needed for this initialization. The standard non-scaling weighted perfect matching algorithm then uses at most q/2 augmenting searches, each O(m+n log n), as in the prior warmstart proof. If q=0 the direct integral optimum is already recovered. The even graph has a perfect matching by hypothesis, so infeasibility does not intervene.

The runtime is not dependent on numerical bit range; the applicability of the subquadratic or near-linear black boxes is stated explicitly. This is a structural guarantee on the odd-cycle defect of the fractional warmstart, distinct from the previous graph odd-cycle packing parameter.

## 6. A related sensitivity theorem from a sparse odd dual

Suppose an optimal integral perfect matching M of H is given, together with any optimal min-cost dual in odd-cut form
\(y_u+y_v+\sum_B z_B \mathbf{1}[uv\in\delta(B)]\le c_{uv},\ z_B\ge0\).
Let k' be the number of strictly positive odd multipliers. Drop all z_B to zero, preserving the feasibility of degree prices y. Every matched edge that does not cross any positive B remains tight, and each positive B is crossed by exactly one matched edge by complementary slackness. Remove from M those at most k' distinct possibly non-tight edges. To compute all forced-edge optimal values incident to a fixed vertex v, also delete v and its matched edge if still present. The resulting odd graph H-v has a nearperfect matching (M minus v's original edge), and our current submatching contains only y-tight edges with at most 2k'+1 exposed vertices. Use the critical completion of ODD-CYCLE-PACKING-ALL-ROOT.md: add two auxiliary vertices a,b, zero-cost ab, and large-cost edges of a,b to every original vertex. Choose the large real constant to dominate all original costs and vertex prices, set new vertex prices zero, and add ab to the matching. The graph is critical, prices dominate all edges, and free vertices are still at most 2k'+1. The exact non-scaling structured matching algorithm with singleton initial blossoms runs at most k' (up to an immaterial +1 if the deleted edge was already among removed edges) weighted augmentations and a final full blossom search. It returns exact U(u)=minimum cost of H-{v,u} for every feasible u by the all-root readout and stripping ab. Therefore for any edge e=vu its forced inclusion optimum is c_e+U(u); a chosen witness can be expanded in linear time. Total O((k'+1)(m+n log n)), excluding already supplied primal/dual, no numerical scaling and no need to preserve or reconstruct the old blossom forest.

## 7. One-facet exact dual recovery (optional application)

If the full PM description is Q plus one separating odd cut S, the two side contractions are BvN (their PM polytopes equal Q), by §2. Optimize original Q; if its degree-dual tight-edge subgraph contains a PM then this is an optimum PM of the original graph. Otherwise F=minimum PM cost strictly exceeds C0=minimum fractional cost. Every optimum PM must cross S exactly once: if it had strict slack on the sole extra inequality, a small interpolation toward the cheaper fractional optimum remains feasible, contradiction. For each side's BvN graph, solve fractional optimum and recover an integral tight PM, then use §6 with k'=0 to get all nearperfect values after deleting the virtual vertex. Optimize the sum of side nearperfect values and cost of the one chosen crossing edge, giving F and a PM witness. (This is not necessary for the q≤2 warmstart algorithm but useful for sensitivity.)

A full optimal dual can be recovered at one exact scalar without parametric search. Let b(x)=x(δ(S)). Set z=F−C0>0. At any half-integral extreme of Q, b is integer, and the only infeasible value is b=0. The minimum-cost fractional extreme realizing C0 has b=0 since F>C0. Strong duality for the single added constraint gives some z*≥0 such that c(x)+z*(1−b(x))≥F for all x∈Q. Testing the bad extreme at C0 shows z*≥z. For any extreme with b≥1, reducing z* to z cannot lower this Lagrangian, so the same inequality holds. For any extreme with b=0, c(x)+z≥C0+z=F. Thus z already gives the optimal Lagrangian multiplier. Rerun fractional assignment at costs c_e−z1[e∈δ(S)] to obtain vertex prices with sum F−z; combined with z they certify the original optimal PM. No arbitrary-bit binary search.

Do not instead combine canonical both-side all-root duals and assume their combined top multiplier is nonnegative: a counterexample is two zero-cost triangles with all intertriangle edges very costly except one of cost −10. The cheapest PM uses that single cross edge, but local all-root degree duals zero would require a negative top multiplier to explain it; the scalar Lagrangian argument above is the correct route.

For multiple facets, recovering a compact optimal dual from just the known optimum F is the implicit feasibility problem in k nonnegative multipliers
\(\sum_B(1-x(\delta(B)))z_B\ge F-c^Tx\) for every extreme x of Q.
Coefficients have positive part at most 1 and negative integers. We do not claim a near-linear strongly polynomial LP oracle algorithm for this general system; the defect bound and weighted warmstart do not require solving it.

