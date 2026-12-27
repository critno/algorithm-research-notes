# Computable collective ascent for the fixed vertex-price laminar objective

Given an arbitrary vertex-price vector y in a critical odd graph with real edge costs, construct the minimum-penalty feasible laminar odd internal dual z by FIXED-VERTEX-PRICE-LAMINAR-COMPLETION.md. Delete zero-price internal nodes except root, keep singleton leaves. In O((m+n)log(m+n)+Σ_B T_card(m_B,n_B)) work one can either certify that F(y) is globally optimal, or compute a *nonzero explicit line direction and feasible positive step length* that increases F and does not decrease any individual root lower bound of the current certificate. Here sum quotient m_B<=m and sum n_B=O(n). A recent claimed near-linear unweighted cardinality matching oracle (Yilin Liu 2611.00652v1) would make this direction computation near-linear in its stated model. The direction is not a coordinate update; it may shift all vertices of many subtrees. This result is not a bound on number of ascent iterations.

The proof actually applies to an arbitrary feasible laminar certificate (y,z), irrespective of whether z minimizes penalty for y. In that case it ascends the presented certificate's objective; if z is minimum-penalty then it also strictly ascends F.

## Tight quotient test

Use internal convention sigma_e=c_e-y_u-y_v+Σ_{B containing both endpoints} z_B>=0. Build every quotient of the positive laminar tree and root: its vertices are children, edges are sigma=0 original edges whose LCA is the current node. All children odd; every quotient of a nonleaf has odd order because the graph and each blossom odd. A quotient is factor-critical iff deleting any child leaves a perfect matching. If all quotients factor-critical, recursively match alternate child blocks using their near-perfect root matchings, showing for every original v a near-perfect with all edges tight and every positive B saturated internally. Therefore its value is L_v=sum_{u!=v}y_u−Σ k_B z_B, k_B=(|B|-1)/2, and all-root optimum certified. Test via one maximum-cardinality matching and complete failed blossom search (all exposable vertices), see LAMINAR-DUAL-PRIMAL-RECOVERY.md. If maximum size <floor(q/2), standard multi-source Edmonds search from all free vertices returns GE decomposition, as below.

Otherwise choose any bad (non-factor-critical) quotient B, preferably deepest so descendants already factor-critical.

## Gallai--Edmonds partition and direction

For Q=quotient(B), define D=vertices exposable in some maximum-cardinality matching, A=N(D)\D, C=rest. The Gallai--Edmonds theorem says components D_1,...,D_p of Q[D] are factor-critical (odd cardinality), Q[C] has perfect matching, and every maximum matching matches each A vertex to a different D component and matches each component internally except one possible exposed vertex. Thus f=p-|A| equals deficiency of Q; since |Q| odd, f>=1. All this refers to ordinary *unweighted quotient vertex counts*, not original child sizes; lifting near-perfect under children is separately guaranteed by odd child parity. D-C has no edges, nor edges between distinct D components. Efficient failed multi-source blossom search from a maximum matching obtains D as all reached outer vertices (standard GE search).

For each i let W_i be union of original child sets represented by D_i. Since count of odd children in D_i odd, W_i odd. W_i proper in B: if D_i covers Q, then Q itself factor-critical, contradiction. W_i may coincide with a child or singleton; this is permitted (singleton multiplier affects no internal edge and has no penalty).

Direction, with step δ>0:
1. For all original vertices of D children increase y by δ, for A children decrease y by δ, C unchanged.
2. Increase z(W_i) by 2δ for each i (add W_i if not already present).
3. For each nonsingleton A child X decrease z(X) by 2δ (positive by choice of tree). Singleton child no adjustment needed.
4. If B is not root, additionally decrease y of every vertex in B by δ and decrease z(B) by 2δ. This latter multiplier is positive. If B=root no such adjustment.

The new sets W_i are unions of disjoint child subsets, so laminar with all old sets. No other prices change. Choose δ sufficiently small positive to keep decreased multipliers nonnegative; if a multiplier becomes zero it can be removed after step.

## Domination proof

First check only steps 1--3 for edges whose endpoints both in B. Within a union W_i of D component children, each endpoint's y goes up δ and enclosing z(W_i) goes up 2δ, no net change in dual edge value. Within an A child, both y fall δ and child z decreases 2δ, also no change (nonsingleton; singleton has no internal edge). Within C unchanged. For edges of different children:
- D-A: y changes cancel; these edges not internal to W_i or A child, so unchanged.
- D-D distinct components: y increases 2δ, but no such tight edge by GE.
- D-C: y increases δ, but no such tight edge by GE.
- A-A distinct, A-C: y nonincreasing, no issue.
- C-C: unchanged.
This exhausts cases, including edges between D children of same component in W_i.

If B not root, step 4 cancels on each edge internal B (both endpoints y decrease δ and enclosing z_B decreases 2δ). For edges with exactly one end in B, net y change 0 for D endpoint, -2δ for A, -δ for C; z changes are all inside B, contribute nothing to such edges. Thus these edges cannot violate domination. Edges outside B unchanged. If B is root, no outside edges. In particular no initially tight edge's dual load increases. Every positive-load increase occurs only on strictly slack edges. Compute its rate (at most 2), choose δ as minimum of slack/rate for these edges and z/2 for decreasing multipliers. This is positive when nonempty; if none, all δ feasible, contradict finite optimum as below strict ascent, so nonempty in critical finite graph. The maximal feasible step along this ray is explicitly found in one edge scan.

## All-root lower-bound increase

Let K=sum y−Σ_B k_B z_B be shared base, so L_v=K−y_v. Steps 1--3 change K by δ f: for each D component W_i, sum_y rises |W_i|δ, new penalty rises (|W_i|−1)δ, net +δ. For each A child X, sum_y falls |X|δ, penalty falls (|X|−1)δ (zero for singleton), net -δ. C no effect. If B not root, step 4 additionally decreases sum_y by |B|δ and penalty by (|B|−1)δ, net -δ.

Let s(v) be +1,-1,0 according D,A,C membership of v's child. If B=root, ΔL_v=δ(f−s(v)). If B nonroot and v∈B, y additionally decreases δ, hence exactly the same ΔL_v=δ(f−s(v)). If B nonroot and v outside B, y unchanged, ΔL_v=δ(f−1). Since f>=1, no root's lower bound decreases. Strict gain for some root: if f>=3, all roots improve; if f=1 and A or C nonempty, any original root in these child sets improves. If f=1 and A,C empty, p=1, Q consists of one factor-critical D component, contradict bad Q. Thus bad quotient always gives strict sum objective gain. The explicit updated certificate is feasible laminar; if original certificate minimizes penalty at its initial y, the new F(y') is at least its strictly improved certificate objective, proving genuine ascent of nonconcave F.

## Complexity and what remains

All tree quotient graphs have total edge size m and vertex size O(n). Edge slack exact via LCA and cumulative multipliers. GE and factor-critical tests use near-linear overhead per cardinality matching call; then evaluate rates and price upper bounds, apply changes to O(n) leaves/nodes and rebuild minimum-penalty family if desired. This is O((m+n)log(m+n)+Σ T_card). No weighted matching oracle is called.

One direction can open slack edges and dissolve zero blossoms. Repeated steps need not monotonically add tight edges or constraints, so this does not prove a near-linear or strongly polynomial global optimizer. It supplies an inexpensive violated-face certificate and maximal ray ascent, analogous to but not identical with a batched Edmonds adjustment. In particular it does not require maintenance of a structured weighted matching from the given y; arbitrary positive laminar tree is allowed. A strong iteration bound or accelerated potential/filter using these directions is the remaining challenge.
