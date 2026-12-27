# Exact weighted perfect matching from the support of a critical laminar dual

## Theorem (support only, no numerical multipliers)

Let G be an undirected loopless graph, n even, with arbitrary real edge costs. Suppose supplied is a laminar family L of nontrivial odd sets (size at least three) which is the positive odd-set support of an optimal positively-critical structured matching dual. No dual prices or multipliers are given. Then an optimal perfect matching, the complete dual, and the local all-root near-perfect matching profiles for this laminar tree can be computed in

  O((m+n) log n) + Sum_B [T_assign(m_B+n_B) + T_card(m_B+n_B)
                         + T_consSSSP(m_B+n_B)].

The sum runs over the laminar quotients, with Sum m_B=m and Sum n_B=O(n); black-box inputs have constant-factor size. The three black boxes are exact arbitrary-real minimum bipartite assignment, unweighted general maximum matching, and signed directed conservative SSSP. The additional non-black-box work includes one O(m_B+n_B log n_B) weighted Edmonds search on each odd quotient. Thus assuming the Dec-2026 Matoya assignment claim and the appropriate near-linear cardinality and conservative SSSP bounds, this is a conditional near-linear algorithm. Without those claims the displayed reduction remains valid. No dependence on odd-cycle packing, the number of positive multipliers, or laminar depth.

There is also a verifier for an arbitrary guessed L: it either rejects, or outputs an optimal original perfect matching and an explicit feasible optimal dual with positive support contained in L. Every L satisfying the promised structured-critical condition is accepted. Requiring strict positivity of recovered multipliers is unnecessary for verification; zero multipliers may be removed.

This result concerns support discovery versus numerical dual recovery; it does not discover the support or give an unconditional near-linear general weighted matching algorithm. It is stronger than the previous prescribed-family quotient DP with odd-cycle-packing calls: critical support supplies a guarantee of *degree-only fractional integrality* on each local quotient.

## Dual convention and the criticality promise

Use internal-odd-set form for minimum perfect matching:

  y_u+y_v - Sum_{B in L: u,v in B} z_B <= c_uv,    z_B>=0.

The objective is Sum_v y_v - Sum_B floor(|B|/2) z_B. This is the usual odd-cut dual after a vertex-price change. A positively-critical structured optimum has an integral optimal matching, and for every B in L and every u in B there is a near-perfect matching of B-u using tight original edges and saturating every proper descendant positive odd-set inequality. This is the exact promise used here. Standard optimum structured blossom trees have this property (cf. Gabow--Tarjan, Faster Scaling Algorithms for General Graph Matching Problems, Sec 1.1). We make no claim that an arbitrary optimum dual with merely laminar support necessarily has critical support.

Construct the tree rooted at V, with the sets in L as nonroot internal nodes and each vertex a singleton leaf. The children of each B partition B. An odd nontrivial B has an odd number q_B>=3 of odd children. The even root has even many. Every edge belongs to exactly one quotient: the lowest common ancestor B of its endpoints, joining the two respective children. Retain parallel records with original endpoints. Tree/LCA preprocessing and child identification cost O((m+n)log n) or better. The number of tree nodes is O(n).

For each odd B define U_B(u) as the optimum cost of a matching on B-u with every proper descendant odd set saturated whenever it can be: a descendant A internally contains floor(|A|/2) matching edges. This covers the case u in A too. The DP enforces these constraints even if a guessed support is wrong. Singleton U_u(u)=0.

## Bottom-up decomposition

For edge e=uv of quotient B with u in child C, v in child D, give it modified cost

  c'_e = c_e + U_C(u) + U_D(v).

In any matching obeying the one-entry locks, an odd child has exactly one port: either the endpoint of a selected quotient edge, or the distinguished exposed vertex's child at odd B. Thus a quotient near-perfect matching exposing child C, with independently optimal child matchings at ports, projects/lifts exactly to feasible parent witnesses. At even root use a perfect matching. If V_B(C) is the optimum near-perfect cost of quotient B exposing C, then

   U_B(u) = V_B(C) + U_C(u),  u in C.

The quotient cost charges each matched child exactly once; the extra U_C(u) supplies the exposed child. Consequently this DP is exact for the constrained family, with no criticality assumption yet. The challenge is computing the local all-root functions without a general weighted matching oracle.

## Critical support makes every local quotient purely degree-dual

Suppose a promised original optimal dual exists. Define g_B=Sum_{A in L: A contains B} z_A for odd internal B; g_V=0. For each odd B,

   K_B = Sum_{v in B} y_v
         - Sum_{A proper descendant of B} floor(|A|/2) z_A
         - floor(|B|/2) g_B.

For singleton u let K_u=y_u. Every B-u matching in the constrained family has cost >=K_B-y_u: sum the original feasible inequalities on selected edges. Each proper descendant contributes its saturated fixed edge count; all ancestors containing B contribute the fixed number floor(|B|/2) of internal B edges. Criticality supplies a tight witness, so U_B(u)=K_B-y_u.

Now for an edge at level B, its dual odd-set contribution is exactly g_B because the endpoints are in distinct children. Hence

  c'_uv >= K_C+K_D-g_B = alpha_C+alpha_D,
  alpha_C=K_C-g_B/2.

This is a degree-only feasible dual on quotient B. A critical tight matching exposing any original u in any child C projects to a tight near-perfect quotient matching exposing C. Every child witness is optimal as established above. Thus for every C,

  V_B(C)=A_B-alpha_C,  A_B=Sum_D alpha_D.

At even root g_V=0, the original integral optimal perfect matching gives a tight quotient perfect matching for degree-only prices alpha_C. No odd-set inequality is needed on this quotient either.

## Local computation using assignment and one final search

For a quotient H with odd q, create an even graph J by adding dummy d adjacent at zero cost to every vertex. Under the promise, take price alpha_d=-max_i alpha_i. It is feasible degree-only, and a tight near-perfect matching exposing an argmax i plus edge di gives an integral tight perfect matching. Therefore degree-only fractional optimization of J is integral in VALUE (other fractional optima may exist). For the even root J=H and the same value-integrality conclusion holds.

Solve J's bipartite double-cover minimum assignment: for each original edge ij, add both orientations between left and right copies with cost c'_ij. Symmetrizing assignment optima represents the degree-one fractional matching polytope; its optimum is half the assignment value. Obtain dual row/column prices a,b, symmetrize to x_i=(a_i+b_i)/2. If assignment returns only a permutation P, recover prices using conservative SSSP: if row r(j) is assigned column j, add arc r(j)->i of cost c_ij-c_r(j),j for every assignment edge. A negative cycle would improve the permutation; shortest distances from a zero super-source give a_i, and b_j=c_r(j),j-a_r(j). For each tight primal fractional optimum, all used edges are x-tight by complementary slackness.

Find an unweighted maximum matching of the x-tight undirected graph of J. A perfect matching exists under the promise, for every optimal x, by value integrality and complementary slackness. Reject if none. At even root this is a local optimal PM. For odd H delete d and its one matched edge; now H has one free vertex and every remaining matched edge is tight under feasible degree prices.

A single final weighted nonaugmenting critical search (Gabow--Tarjan Section 1.1; Gabow's O(m+n log n) search) gives all-root values and a structured witness tree. No augmentations needed. To make the verifier robust on a guessed noncritical quotient, add a,b with ab cost0, join each to all q original vertices by cost H0, and extend the initial matching by ab and prices x_a=x_b=0. Choose H0>max_i x_i and H0>4(q+3) max(1,max_e |c'_e|) to preserve feasibility and distinguish original infeasibility. Since H already has a near-perfect, completion is critical (delete an original vertex, use ab if no new exposed vertex, otherwise match the two exposed originals to a,b; delete a or b, match the other to the old free). Exactly one final search gives all root values. Reject if any original root optimum needs expensive dummy incident edges, as determined by price bound H0; otherwise all witnesses use ab and can be stripped. This is a constant-factor input increase. A failed assignment is also rejection.

The final search produces a top structured blossom tree: for any root i, choose alternating cycle edges at each internal blossom avoiding the missing child, and recur on ports. Every such root witness attains the dual bound, and all q values are read as shared constant minus the final vertex price. In particular equality and ties need no perturbation. See ODD-CYCLE-PACKING-ALL-ROOT.md for the detailed preconditions and primary references. Each quotient can store O(m_B+n_B) records and a compact witness for any one requested root.

## Avoid quadratic profile expansion

Store only V_B(C) for each parent-child pair. Postorder compute via Euler leaf intervals, with a Fenwick tree supporting subtree range-add and endpoint point-sum. Before B is processed, all strict children have completed, and the point value at original u in child C equals U_C(u). This holds by the DP recurrence and the fact that no containing ancestor has yet been processed. Each quotient incident original edge reads two point values. After finishing odd B, add V_B(C) over every child subtree C. The point values now represent U_B. Exactly O(n) range additions and O(m) point reads, O((m+n)log n) time and O(m+n) space. A root-dependent profile can be evaluated from the stored tree path offsets, e.g. with static prefix sums; no size-|B| profile replicated at each B.

Expand a final optimum top-down: root quotient PM gives designated endpoints (ports) for children. At each odd B, the requested exposed port lies in child C; retrieve its local near-perfect witness via its stored structured search tree, then pass endpoints to all other children and transmit the requested port to C. Each quotient witness expanded once. The total output is an integral PM of original edges satisfying every supplied lock, in linear total quotient volume apart from tree lookups.

## Verifying the guess and recovering actual global prices

The preceding procedure may reject early; suppose it succeeds and computes all finite local profiles and root PM. Under the promise U_B(u)=K_B-y_u, but we have not needed K or y numerically. For an odd quotient with q>=3, if pure degree-critical prices exist, they are uniquely determined by the all-root values:

  A_B = Sum_C V_B(C)/(q-1),
  alpha^B_C = A_B - V_B(C).

Check every modified edge c'_CD >= alpha^B_C+alpha^B_D. Reject if violation. Since actual all-root witnesses attain V_B(C), this check certifies degree-critical feasibility and tight witnesses. Also for every nontrivial child C of B, the relation to its own sum A_C forces a global internal-cut multiplier

  z_C = 2(alpha^B_C - A_C).

Indeed K_B=A_B+g_B/2 by U_B=C offset algebra; similarly K_C=A_C+g_C/2 and alpha^B_C=K_C-g_B/2. Thus z_C=g_C-g_B. Reject if any forced z_C<0. Note this check for the moment applies only to children of odd B, since alpha at the even root is not uniquely determined.

At even root choose prices alpha^V for its already recovered optimal quotient PM, requiring all edge domination and equality on selected PM edges. Additionally impose alpha^V_C>=A_C for every nontrivial child C. There must exist such prices if the original promised support is correct, from the above identities. Arbitrary returned assignment prices need not obey these lower bounds, so solve instead as follows.

For each selected root matching pair ij, substitute alpha_i=t_i, alpha_j=c'_ij-t_i, choosing fresh variable per pair. All remaining edge inequalities and child lower bounds become constraints of the form s_i t_i+s_j t_j<=b with signs ±1, or unary s_i t_i<=b (simplify constants and repeated variables). These form the standard octagonal difference-constraints system: create nodes (i,+),(i,-); for a binary constraint add arcs (j,-s_j)->(i,s_i) and (i,-s_i)->(j,s_j), both length b, and for unary add arc (i,-s_i)->(i,s_i) of length 2b. Feasible t induces distances/potentials at the two signed copies, so graph is conservative. Conversely any feasible potentials p yield t_i=(p(i,+)-p(i,-))/2 by averaging paired constraints; unary follows directly. Test for negative cycles and compute shortest potentials from a zero super-source; reject infeasible. If conservative SSSP is only promise-solving, use its algorithm with a feasibility check of returned potentials and the corresponding negative-cycle-detection guarantee; for the promised-input theorem one can simply assume the system feasible. This call has O(m_V+n_V) size. Set z_C from the resulting alpha^V_C, hence z_C>=0.

Set g_V=0 and traverse downward: g_C=g_B+z_C at nontrivial child, y_u=alpha^B_u+g_B/2 at singleton child u. This recovers original vertex prices and laminar multipliers. To verify them directly, for every original edge uv at level B, using the recursively established identity U_C(u)=K_C-y_u with K_C=A_C+g_C/2 (and K_u=y_u), one has

  c'_uv >= alpha^B_C+alpha^B_D=K_C+K_D-g_B
  iff c_uv >= y_u+y_v-g_B.

The identity follows by induction through stored offset recurrence: V_B(C)=A_B-alpha^B_C and alpha^B_C=K_C-g_B/2. Thus original edge domination holds everywhere. All actual chosen quotient edges are tight (root by equality constraints; odd quotients by optimality of their all-root witnesses under feasible prices). Therefore each original selected edge is tight. The lifted PM saturates all supplied odd-set counts. Complementary slackness proves primal and dual optimality globally.

This gives an independent exact certificate for successful guesses. Infeasible constraints or rejection do not imply the graph has no optimal dual, merely that the tested critical support may be wrong.

## Sources / scope

- Gabow and Tarjan, Faster Scaling Algorithms for General Graph Matching Problems, Section 1.1, https://web.eecs.umich.edu/~pettie/matching/Gabow-Tarjan-scaling-general-graph-matching.pdf (structured matching, critical final search).
- Gabow, Data Structures for Weighted Matching and Extensions to b-matching and f-factors, https://arxiv.org/abs/1611.07541 (efficient search).
- Matoya, exact real-weight assignment preprint, https://hexagonmath.org/pdf/2612.06996v1 (conditional fast assignment interface).
- Standard half-integral degree matching/double-cover assignment identity and paired difference constraints. The new combination here is reducing numerical weighted general matching optimization to *only discovering a valid critical laminar support* plus local degree-price computations. It is not a claim that generic optimal support discovery is solved.


## Odd critical root and robust exactification from a coarse profile

The same theorem applies directly to an odd critical graph G with all-root objective U(v): root V is now odd as are all its children. Gauge the root multiplier to zero, since its matched edge count is fixed and shifting every y by half the removed root multiplier changes no bound. Every quotient, including V, uses the odd procedure, so there is no octagon call at the root. All quotient prices alpha^B are uniquely determined from their all-root values, and each nontrivial child multiplier is checked by z_C=2(alpha^B_C-A_C)>=0. For successful reconstruction each original v has a near-perfect witness and the bound U(v)=Sum_{u!=v} y_u-Sum_A floor(|A|/2) z_A, so the full all-root critical optimality is certified.

In particular let Uhat be an approximate all-root profile with uniform additive error epsilon. Gabow--Sankowski's canonical hierarchy is the equal-batch Kruskal tree on c_uv+U(u)+U(v), with its nontrivial nonroot positive odd clusters; see KRUSKAL-CANONICAL-BLOSSOM-HIERARCHY.md and APPROXIMATE-PROFILE-SAFE-BLOSSOM-FILTER.md. The approximate Kruskal clusters with parent-height gap >4epsilon are guaranteed genuine positive clusters. If every positive canonical multiplier is >8epsilon, all genuine clusters are discovered and no false cluster is included. The support-only solver then gives the exact arbitrary-real all-root optimum, with the same conditional near-linear extra work. There is no need to distinguish small positive *edge slacks*: the support promise alone suffices. If the unknown multiplier-gap promise fails, the verifier is still sound when it accepts, and can be tried as a certified early termination without knowing this gap. Failure gives no bound on the number or magnitude of further scales required.

Fractional half-cycles alone do not provide a safe support guess: take four disjoint zero-cost triangles, with one central triangle joined to each of the three leaves by a positive-cost bridge on a different central vertex. Any integral perfect matching must use all three bridges (each leaf odd), so the central half-integral optimal cycle has three outgoing matched edges and cannot be forced to one entry. The fractional degree optimum has every triangle as a half-cycle. This is a direct obstruction to shrinking all optimal fractional odd cycles, even without ties on the bridge costs. More generally, a guessed laminar superfamily containing a true support need not be safe to force in its entirety; the verifier is for a candidate exact critical support, not an arbitrary overapproximation.

## Simplification: odd quotient needs no weighted search, no dummy

This supersedes the local computation section above. In fact the exact reduction and verifier invoke only the three named black boxes (assignment, unweighted matching/GE, conservative SSSP); no weighted Edmonds search at all, even on odd quotients.

Let H be an odd quotient of q>=3 with promised pure-degree critical prices alpha. For every vertex i there is an alpha-tight near-perfect matching M_i exposing i. Define fractional vector x = (1/(q-1)) Sum_i 1_{M_i}. Each vertex occurs in q-1 matchings, hence degree exactly one; x>=0. All its support edges are alpha-tight, so the degree-only fractional optimum on H equals Sum alpha. Notice this is on H itself, not a graph with an artificial dummy. Any other optimal degree-only vertex price p is tight on every edge of all M_i: their union is the support of this optimal fractional vector x, and complementary slackness applies to every primal/dual optimum pair. Therefore the p-tight graph of H is factor-critical.

Algorithm: solve the bipartite double-cover assignment of H and obtain p by symmetrizing prices as before. If assignment infeasible, reject. Compute a maximum-cardinality matching of the p-tight graph; reject unless size (q-1)/2. Then run one unweighted failed search to characterize every exposable vertex as in LAMINAR-DUAL-PRIMAL-RECOVERY.md. Reject unless all q vertices exposable. (Alternatively compute one Gallai--Edmonds decomposition.) If successful, each requested exposed root i has a p-tight near-perfect witness, so the exact rootwise value is V_B(i)=Sum p-p_i, without invoking any weighted matching routine. The unique alpha determined previously is just p; no extra arithmetic reconstruction needed, though the formulas and global sign checks remain valid.

For witness extraction one may save the unweighted alternating search recipes, or call maximum-cardinality matching once more on the tight induced graph after deleting the requested root; the latter still has total near-linear quotient volume. All odd quotient calls are now ordinary assignment + cardinality matching + one GE search, just like the even quotient aside from its final octagon constraints. The claimed support is verified constructively: after passing every local test, z sign constraints and root octagon, dual domination and global optimality follow exactly as above. This argument also removes the need for high-cost auxiliary critical completion when the family guess is false.

