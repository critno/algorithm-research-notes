# Weighted bidirected integral flow parameterized by unbalanced-cycle packing

## Theorem

For a loopless bidirected graph, each edge uv has two independent signs σ_u,e, σ_v,e in {+1,-1}. Choose integer x_e with 0<=x_e<=U_e, meeting every signed balance Σ_{e incident v}σ_v,e x_e=b_v, minimizing arbitrary real c^T x. A cycle is called unbalanced here if it contains an odd number of same-sign edges (equivalently product of −σ_u,e σ_v,e is −1). Let κ be maximum number of vertex-disjoint unbalanced cycles. Then exact optimization reduces to O(m+n)-size compact-capacity weighted f-factor with odd-cycle packing precisely κ, and consequently by ODD-EULER-WARMSTART-WEIGHTED-FACTORS.md has running time

  O(T_real-cost-transport(m+n)+T_conservative-potential(m+n)+(κ+1)(m+n log n))

plus feasibility check and output encoding where needed. Conditional near-linear for κ=polylog and polynomially bounded integral capacities/balances under the corresponding real-cost bounded-integral flow claims. Arbitrary binary magnitudes retain oracle-dependent bound, not a new magnitude-free real-flow theorem. Lower bounds on x can be shifted into balances/cost constants.

This parameter contains ordinary directed flow (no unbalanced cycles), ordinary unsigned degree factors (all edges same sign), and signed graphs whose deleting a small vertex set makes them switchable to directed.

## Exact transformation

For original v set factor degree demand b'_v=b_v+Σ_{incident e with σ_v,e=-1}U_e. Reject impossible negative or over-capacity demand (other infeasibility handled by factor solver). Every original edge represented as follows, preserving capacity class without many copies.

- Both signs +: direct ordinary factor edge carrying x_e, cost c_e.
- Both signs -: direct factor edge carrying U_e−x_e, cost −c_e; add objective constant U_e c_e.
- Opposite signs, + at u, − at v: replace edge by length-two undirected path u-w_e-v with private w_e of demand U_e, both edge capacities U_e. Put cost c_e on u-w_e, cost0 on w_e-v. Degree equality at w_e forces second multiplicity U_e−first, so recover x_e=first. If opposite orientation, interchange ends.

Then each original vertex's unsigned incident multiplicity equals Σσ x + Σ_{negative}U, exactly its b'. Every feasible bidirected solution therefore lifts to one exact factor, every factor projects back uniquely, and objective differs only by stated constants. Graph and number of edge classes O(m+n). Degree/cap magnitudes polynomial if original integer data polynomial.

Every simple cycle in expanded factor graph projects to a simple original cycle (suppress private degree-two nodes); each same-sign edge contributes path length1, opposite-sign length2. Thus factor cycle odd iff original signed cycle unbalanced. Vertex-disjoint cycles lift/project preserving vertex disjointness. Therefore packing parameters coincide (parallel two-edge cycles also harmless: expanded parity correctly reflects sign pattern). Weighted adaptive Euler-factor initialization and Gabow search bound apply exactly.

If κ=0, signs can be switched vertexwise to convert every edge to opposite signs: choose spin s_v=±1 along spanning forest satisfying s_u s_v=−σ_uσ_v, consistent around all cycles by balance. Multiply each signed balance by s_v. Result is ordinary directed integral flow, so the parameter recovers that tractable case without requiring original undirected graph bipartite.

## Local-gadget parity obstruction (separate simple observation)

One cannot generically reduce the odd-cycle-packing parameter of ordinary matching by replacing each original vertex independently with a disjoint gadget that permits exactly one incident external selected port and has a perfect matching on leftover gadget vertices for *every* port choice. Each gadget must have odd total order, because one port removed leaves perfect matching. All ports lie in a single odd connected component: if deletion allowed in two different components, deleting a port from one leaves the other's odd component unmatched, impossible. This odd component may itself be nonbipartite; if it is bipartite, all ports must be in the same bipartition side (deleting either of different sides cannot leave balanced sides in both cases). Hence any internal path between ports in bipartite gadget is even.

For each original odd cycle: if any gadget it visits has a nonbipartite odd port component, take an odd cycle entirely inside that gadget. Otherwise join the two cycle ports within each bipartite port component by a simple even path, then append original external cycle edges; this gives an odd simple cycle in the expanded graph. Original disjoint cycles use disjoint gadgets, so their lifted cycles are vertex-disjoint. Thus κ_new>=κ_old for these local matching-port-preserving gadget transformations. Does not preclude shared global gadgets, arbitrary f-factor transformations with different semantics, or genuinely different algorithmic approaches.
