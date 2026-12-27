# Optimal degree-price warm starts for arbitrary-real weighted matching

## Main theorem

Let G be a loopless undirected graph on n even vertices, with arbitrary real costs c, and suppose G has a perfect matching. A *degree-feasible price* is any real vector y satisfying

    y_u+y_v <= c(uv)  for every edge uv.

Its tight graph H_y contains exactly the edges satisfying equality. Let a be an optimal price for the fractional perfect matching LP (only degree and nonnegativity constraints), and define

    r* = n/2 − ν(H_a),

where ν denotes maximum ordinary matching cardinality. Then:

1. **Dominance.** For every degree-feasible y, ν(H_a) >= ν(H_y). In particular r* is independent of the choice of fractional optimal price a. It is exactly the minimum possible number of missing matching edges of a degree-feasible-price, singleton-blossom warm start.
2. **Fractional-cycle meaning.** The minimum number of odd half-integral cycles in any *optimal extreme fractional perfect matching* equals 2r*. This minimum-cycle characterization reduces to a classical unweighted theorem on the fixed equality graph; we include the short alternating-path proof and attribution below.
3. **Exact weighted algorithm.** Compute a fractional optimum and prices a via bipartite assignment, then compute a maximum cardinality matching in H_a. This is an actual a-tight matching with exactly 2r* exposed vertices. Feed it and prices a (initially all singleton blossoms, z=0) into the ordinary exact weighted blossom algorithm. This takes at most r* augmenting searches (plus one optional final critical search as below). Hence an exact minimum-cost perfect matching can be found in
   O(T_assign(m+n)+T_price(m+n)+T_card(m+n)+(r*+1)(m+n log n)),
   where all black-box inputs have O(m+n) size. The actual parameter r* is computed by the algorithm; no optimizing integral matching, odd dual, defining facet family, or odd cycle packing is given. If needed, first test existence of a PM by one additional cardinality call. The comparison/arithmetic search bound is independent of the numerical weight range.

Here T_assign is arbitrary-real min-cost perfect assignment, T_price is the time of conservative directed SSSP for recovering assignment dual prices if the solver doesn't return them, and T_card is ordinary maximum cardinality matching. With the claimed Matoya Dec 24 arbitrary-real almost-linear assignment theorem (https://hexagonmath.org/2612.06996v1) and a suitable almost-linear conservative-real directed SSSP, plus the claimed deterministic almost-linear cardinality result of Yilin Liu (Hexagon 2611.00652v1) or its stated available alternative, this is conditional almost-linear for r*=polylog(n+m), with the stated r* dependence more generally. Even using the classical deterministic O(m√n) cardinality algorithm, the displayed structural warm-start theorem and runtime hold; only the near-linear cardinality claim then disappears. No universal sublinear bound on r* is claimed, and this is not an unconditional near-linear general weighted solver.

Secondary parameter bounds: Let M be any minimum perfect matching with any optimal odd-cut dual (y,z). Then r* is at most the number of distinct matched edges crossing at least one odd cut of positive multiplier. In particular it is at most the number of positive odd multipliers, and at most the number of odd half-cycles/2 of any optimal fractional extreme. These are bounds, not inputs. A graph admitting a complete description using k laminar odd-cut inequalities has, in particular, r*≤k; more broadly any complete k-cut description has sparse optimal dual support ≤k, so this r* bound also holds without the laminar assumption, independent of the separate structural bound on *every* fractional extreme in FEW-DEFINING-BLOSSOMS-ODD-CYCLE-DEFECT.md.

## 1. Classical setup and precise new connection

The fractional perfect matching LP is degree-one, nonnegative; its dual maximizes sum_v a_v over degree-feasible prices. Bipartite double cover reduces its optimum to symmetric assignment: take two copies of every vertex, and for each undirected edge create its two orientations from left to right with equal cost. A fractional perfect matching is a symmetric unit assignment matrix; conversely symmetrizing any perfect assignment gives a fractional perfect matching of half the assignment cost. Symmetrize optimal assignment vertex duals as \(a_v=(a^L_v+a^R_v)/2\). These are degree-feasible and optimal for the fractional LP. All edges of every fractional optimum are a-tight by complementary slackness. Its half-integral extremes consist of disjoint matched edges and odd cycles; from a permutation assignment symmetrization, round even cycles alternately to obtain such an extreme without changing cost (all edges are tight, degree-one preserved).

If an assignment oracle returns only a perfect assignment M_A, recover price duals by a standard residual difference-constraint construction. For each column j let r(j) be its assigned row. For every record (i,j) use directed arc r(j)→i with cost c_ij−c_r(j)j. Add zero arcs from a super-source to all rows. Any negative cycle would improve the assignment by a cyclic reallocation (choose a simple negative cycle of row indices); therefore the graph is conservative. Let a^L be shortest distances from the source, and \(a^R_j=c_{r(j)j}-a^L_{r(j)}\). Triangle inequalities give dual feasibility, and the assigned arcs are tight. The symmetrized prices provide a as above.

Prior art: Egon Balas, *Integer and Fractional Matchings*, North-Holland Math. Studies 59:1–13 (1981), https://doi.org/10.1016/S0304-0208(08)73453-4, proves unweighted minimum odd-cycle count and alternating-path reductions. Koh and Sanità, *Stabilizing Weighted Graphs*, ICALP 2018, https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.ICALP.2018.83, studies minimum odd-cycle count of optimal weighted fractional matchings (general upper degree bounds, exposed zero-price vertices) and its polynomial algorithm. For fractional *perfect* matchings the identity of part 2 follows directly by applying Balas' unweighted result to any fractional optimal equality graph, so we do not claim the alternating-cycle reduction as new. The distinctive assertion here is part 1's comparison with **arbitrary feasible vertex prices**, and the resulting optimal computable warm-start parameter and bound by sparse integral odd dual support under arbitrary real weighted augmentation. Our literature search did not locate this specific linkage; this does not prove novelty. The new structural proof uses only signs of price differences.

## 2. Dominance proof for any feasible price y

Fix any matching N contained in H_y for an arbitrary degree-feasible price y (not necessarily dual-optimal, and N not necessarily maximum or part of an optimal PM). Let its number of exposed vertices be R=n−2|N|.

Fix one optimal extreme fractional perfect matching x and one fractional optimal price a. Set p_v=y_v−a_v, and partition vertices into Plus (p>0), Minus (p<0), Zero (p=0). Write their sizes as P,L,Z. On every support edge of x, equality for a and feasibility for y give

    p_u+p_v <= 0.                                    (1)

On every edge of N, equality for y and feasibility for a give

    p_u+p_v >= 0.                                    (2)

First build a matching K on Plus union Minus using only support edges of x, covering all but at most L−P nonzero vertices:

* An ordinary matched x-edge with two nonzero endpoints cannot join two Plus vertices by (1). Keep it, and its number of Minus minus Plus vertices is nonnegative. If exactly one endpoint is nonzero, (1) forces that endpoint to be Minus. Leave it free, charging the one missing vertex to that edge's one-unit sign surplus. Zero-zero matched x-edges are not part of K.
* On an odd half-cycle with no Zero vertices, Plus vertices are pairwise nonadjacent by (1). Its odd order implies strictly more Minus than Plus. Use alternate edges covering all but one vertex; its sign surplus pays for the one exposed vertex.
* On an odd half-cycle with at least one Zero vertex, its maximal consecutive nonzero runs are paths, possibly singletons. Both ends of every such run are Minus because they have Zero neighbors and (1) holds. Plus vertices are nonadjacent within the run, so each run contains at least one more Minus than Plus. Match consecutive pairs along each run leaving at most one vertex free. Each run's sign surplus pays for that exposure. A wholly Zero odd cycle contributes no nonzero vertices and needs no operation here.

All support components and runs are disjoint. Summing gives L>=P and the asserted missing-vertex bound. Every chosen edge lies in H_a, because all support edges do. This argument includes all-zero p and repeated/parallel edge records; odd half-cycles are the disjoint components of one extreme x, not an arbitrary cycle family.

Next use only the Zero-Zero edges of N to form K0. Let l0,p0,z0 be the numbers of exposed Minus, Plus, Zero vertices of N, so R=l0+p0+z0. By (2), every matched Minus vertex in N must be paired with Plus. These L−l0 pairs consume that many Plus vertices. At most

    P−p0−(L−l0) = l0−p0−(L−P)

matched Plus vertices remain for any other pair; hence this expression bounds the number of Zero vertices paired with Plus. (Zero cannot pair with Minus by (2). Plus-Plus pairs use two of the remaining vertices and only improve the bound.) Therefore the number of uncovered Zero vertices after keeping Zero-Zero edges is at most

    z0 + l0 − p0 − (L−P) = R − 2p0 − (L−P)
                            <= R − (L−P).

Every retained Zero-Zero edge of N is also a-tight, because its p sum is zero and it was originally y-tight. The two matchings K and K0 occupy disjoint sign classes, so their union is an H_a matching exposing at most

    (L−P) + [R−(L−P)] = R

vertices. Thus ν(H_a) >= |N|, proving dominance for every feasible y and its matching N. Applying it with y another optimal fractional dual (and reversing their roles) gives exact invariance of r*.

A useful alternative interpretation: among all degree-feasible prices there is no better singleton-only matching warm start than the one obtained by optimizing the fractional objective first and maximizing cardinality in its equality graph. This is an algorithm-specific lower bound on the required number of subsequent single augmentations for that initialization class, not a lower bound on arbitrary weighted matching algorithms.

## 3. Minimum number of optimal fractional half-cycles

Fix H_a (which admits a fractional perfect matching), and let d=n−2ν(H_a)=2r*. Any optimal extreme fractional perfect matching has support in H_a. Round each odd half-cycle to alternating edges leaving one vertex free, and retain its ordinary matched edges. If it has q cycles this yields an H_a matching exposing exactly q vertices, so q>=d.

Conversely start from any optimal extreme x, round in this way to N_x. If q>d, N_x is not maximum in H_a, so an ordinary simple augmenting path P in H_a exists. All exposed vertices of N_x are one chosen vertex per distinct odd half-cycle. Thus P starts and ends in two distinct original odd half-cycles. Along P consider its sequence of contacts with the union of the original odd cycle vertex sets. At some consecutive contacts the contacted cycles differ (if a contact interval revisits the same cycle, ignore that interval). Choose two adjacent contacts of different cycles, using the last vertex in the first contact and the first vertex in the second. The segment between them has interior disjoint from every original odd cycle. Its first and last edges are unmatched because N_x has no matched edge crossing from an odd cycle to its outside. The inherited alternation therefore permits rerounding each of just the two contacted cycles to expose its endpoint of the segment, keeping all ordinary matched edges outside unchanged. Augment along the segment. Restore all other odd cycles to half values. The two contacted cycles become ordinary matched components after the augmentation, and all others are unchanged. Thus the result is another fractional perfect extreme with exactly q−2 half-cycles, all its edges still in H_a, hence still cost-optimal. Repeat conceptually until q=d.

No assumption that a simultaneous contraction of all odd cycles preserves a perfect matching is needed; in fact such a contraction may fail. No exponential enumeration or path-by-path execution is needed for the algorithm, which simply computes a maximum matching in H_a. This proves the value identity for all optimal prices a and supplies the explicit adjacent-cycle path check.

## 4. Bounds using an integral optimal dual (not an input)

Let M be an optimum perfect matching, and let (y,z) be any optimal dual in odd-cut form

    y_u+y_v + sum_{B: uv in δ(B)} z_B <= c_uv,      z_B>=0.

For every matched edge equality holds, and every positive z_B has exactly one matched crossing edge by complementary slackness. Dropping all cut terms gives degree-feasible prices y. Let E_bad be the set of distinct matched edges crossing at least one cut with strictly positive z. Removing E_bad from M leaves a y-tight matching, because every other matched edge had zero cut contribution. Dominance gives

    r* <= |E_bad| <= #positive odd multipliers.

This holds for every optimal dual/primal pair, whether or not its odd family is laminar. Several nested positive cuts may contribute the same one matching edge, so the first bound can be significantly stronger. In a graph whose PM polytope equals Q plus k odd inequalities, strong LP duality gives one optimum dual using at most k positive odd multipliers, for every real c, hence r*<=k even without laminarity. This is about an optimally chosen sparse dual, not a given count of all active cuts. It also does not bound the number of cycles of *every* fractional extreme optimum; ties may make an arbitrary returned fractional point cycle-rich. The maximum-matching warm start handles this.

Example showing worst-case large r*: take an even number of disjoint triangles with zero internal costs, connected by positive-cost edges so a global PM exists (e.g., connect triangles pairwise via one positive edge, and optional positive interpair edges). The fractional optimum can use every zero triangle as a half-cycle, with no positive edge. Since each component needs one exposed vertex in any matching of the zero-only support, r* is linear. Dominance implies a different degree-only price vector cannot eliminate that obstruction. This does not rule out a faster general algorithm using actual blossoms or different global machinery.

## 5. Weighted continuation details

Start with a maximum matching N in H_a, prices a, z=0 and singleton blossom forest. The conditions of the exact non-scaling primal-dual blossom search are edge domination and equality on matched and blossom edges, both satisfied. No assumption that N is minimum weight among all matchings of its *current* cardinality is required when the goal is perfect matching. The search proceeds from all free root blossoms, maintains domination/tightness, performs a valid augmentation if a PM exists, and at a perfect matching complementary slackness certifies global optimum. In the critical variant the input is explicitly any structured matching satisfying these domination and tightness conditions; free vertex prices need not agree, since the search grows and adjusts rather than stopping at zero free-vertex price (as in unrestricted maximum weight matching).

For an entirely direct application of the critical formulation, add a dummy vertex s joined to every original vertex, at a large cost H chosen to dominate the initial prices. The odd graph is critical: deleting s gives the promised PM of G, and deleting any original vertex leaves one free mate from such a PM which can match s. Give s price zero, choose H≥max_v a_v (and positive), and initialize the same a-tight matching N plus exposed s, z=0. The exact critical matching algorithm of Gabow–Tarjan, *Faster Scaling Algorithms for General Graph Matching Problems*, §1.1,
https://web.eecs.umich.edu/~pettie/matching/Gabow-Tarjan-scaling-general-graph-matching.pdf,
takes a supplied structured matching and uses one search per augmentation until a nearperfect matching followed by the final nonaugmenting search absorbing all vertices into a root blossom. With 2r*+1 initial free vertices this is r* augmentations plus one final search. Request an optimum exposing s from the resulting common blossom tree; its PM on originals has the original optimum cost regardless of artificial edge H (the removed s leaves no artificial edges). Gabow, *Data Structures for Weighted Matching and Extensions to b-matching and f-factors*, https://arxiv.org/abs/1611.07541, gives O(m+n log n) exact real search implementation, including grow/shrink/expand/dual updates. Thus the runtime in the theorem holds with no bit scaling. The final search and dummy graph are unnecessary if one directly runs the ordinary perfect-matching version.

For a related sparse-dual sensitivity application, once an optimal M and optimal odd-cut dual (y,z) are available, to obtain all forced inclusion values for edges incident to a fixed original vertex v, drop the positive z and unmatch E_bad, delete v and its matched edge if present, leaving an odd graph H-v with at most 2|E_bad|+1 exposed vertices and an all-y-tight partial matching. Add the two expensive auxiliary vertices and their zero mutual edge as in ODD-CYCLE-PACKING-ALL-ROOT.md; choose their large costs to dominate old prices as well as original costs. This graph is critical because H-v has at least one nearperfect matching. Start from singleton blossoms and price y extended by zeros on auxiliaries. Run at most |E_bad| augmentations and the final critical search; read all-root nearperfect costs and strip the artificial mutual edge (large-cost threshold detects infeasible exposures). A forced inclusion e=vu costs c_e+U(u). Complexity O((|E_bad|+1)(m+n log n)) given the dual, independent of old blossom-tree construction. A chosen optimal forced-edge witness can be recovered in O(n).

