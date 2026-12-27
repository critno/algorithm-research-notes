# Strongly polynomial exact critical matching from additive all-root approximations

## Result

Suppose an oracle, on a critical odd graph with real edge costs in [0,2R], returns all near-perfect deletion values with absolute error <=R/(100n^2) (equivalently a sufficiently accurate 1+1/poly(n) relative approximation, since all these optimal costs <=nR). Then exact arbitrary-real minimum critical matching reduces to O(m+n) such oracle calls, on graphs of size <=O(m+n), plus O((m+n)^2 log(m+n)) graph/arithmetic work. No dependence on ratio of input cost magnitudes or smallest nonzero gap. This is an arithmetic/real-comparison strongly polynomial reduction provided the oracle's chosen inverse-polynomial accuracy itself admits a strongly polynomial implementation. It is not a near-linear exact optimizer; the needed additive all-root approximation primitive is not established as a near-linear black box.

Even general perfect matching reduces to critical matching by adding one universal vertex (zero edges), if a perfect matching exists: after deleting any original v, match the extra vertex to its previous partner; deleting the extra vertex gives original perfect matching. Use a preliminary unweighted existence test if needed.

## Robust normalization certificate from approximate U

Use canonical hierarchy theorem and approximate-profile filter as in KRUSKAL-CANONICAL-BLOSSOM-HIERARCHY.md and APPROXIMATE-PROFILE-SAFE-BLOSSOM-FILTER.md. True critical values U, b_e=c_e+U(u)+U(v), true height h_uv=bottleneck connectivity, canonical slack s_e=b_e−h_uv>=0. True vertex prices y_v=h(root)/2−U(v), and nonroot internal z_B=h(parent(B))−h(B)>0. A leaf's first component height is h(parent(v))=min_{e touching v} b_e, because first merge occurs exactly when the least incident edge enters the threshold graph.

Given uniform error epsilon for Uhat, every b_hat and bottleneck height differs <=2epsilon. Delete edges with estimated slack>4epsilon (none in any root optimum). Remaining true slack <=8epsilon. For approximate nonroot nontrivial cluster B, if gap_hat=p_hat−q_hat>4epsilon, then B is true positive odd cluster: inner spanning connectivity at q_hat+2epsilon, no outside edge below p_hat−2epsilon. Set z0_B=gap_hat−4epsilon, a nonnegative exact computable number <=true z_B. Every true z_B>8epsilon is discovered, and for discovered B, true z_B−z0_B<=8epsilon. These facts use parent height as minimum incident crossing b-edge; this remains within 2epsilon on a fixed discovered B. Thus every omitted multiplier portion d_B=z_B−z0_B, with z0=0 for undiscovered B, is <=8epsilon.

Drop each d_B and simultaneously decrease y by d_B/2 at every member of B. For an edge internal to B, dual load unchanged (two endpoint decreases compensate multiplier deletion); crossing B, dual load decreases by d_B/2; disjoint unchanged. New y' and z0 feasible. For a fixed free root v, certified lower bound L_v loses precisely d_B/2 if v outside B and 0 if v inside, because shared sum_y decreases |B|d_B/2, penalty sum decreases (|B|−1)d_B/2, and exclusion of v compensates d_B/2 iff v∈B. Since O(n) positive B, each root loses O(n epsilon).

Furthermore by telescoping true ancestor prices, the unknown adjusted vertex prices have formula

  y'_v = 1/2 min_{e incident v} b_e − U(v) + 1/2 Σ_{discovered B containing v} z0_B.

Indeed sum all true ancestor z=h(root)−h(parent(v)). Therefore define directly computable

  ytilde_v = 1/2 min_{e incident v} b_hat_e − Uhat(v)
              + 1/2 Σ_{discovered B containing v} z0_B − 2epsilon.

The first two approximated terms differ from truth by at most epsilon+epsilon=2epsilon; subtracting 2epsilon guarantees y'−4epsilon <= ytilde <= y'. Hence (ytilde,z0) exactly feasible, and each root loses at most additional 4(n−1)epsilon. For retained e, its new slack equals original slack plus half the sum of deleted portions across the edge plus endpoint rounding discrepancies. At most O(n) deleted portions each <=8epsilon, original slack<=8epsilon, endpoint discrepancy<=8epsilon; hence new slack O(n epsilon). This reduces residual numerical range with safe saturation constraints, all of which preserve every optimal missing-root solution. It does not by itself give a progress bound for repeated shrinking epsilon.

## Scale-free progress rule

A critical graph of odd n>=3 is connected and nonbipartite: if disconnected, deleting vertices in different components contradicts necessary even component parities; if bipartite, deleting one vertex from each of the two nonempty sides imposes two incompatible side-size equalities.

Choose arbitrary spanning tree T rooted at r and a nontree edge f joining vertices of equal tree-depth parity (exists by nonbipartite). Compute additive vertex prices a so that residual c'_uv=c_uv−a_u−a_v vanishes exactly on T plus f. Explicitly a_v=(-1)^{depth(v)}x+d_v, d_r=0,d_child=c_parentedge−d_parent, and same-parity f determines x by a single division by ±2. Compute R=max_e |c'_e|. If R=0, all costs vertex-additive, so U(v)=sum_{u!=v}a_u, and any feasible near-perfect at v optimal. n=1 is trivial.

Otherwise call approximate all-root oracle on c'+R in [0,2R]; subtract the fixed shift ((n−1)/2)R from all approximate values. Request epsilon=R/(100n^2). Compute robust filter on the residual graph with c' and Uhat(c').

At least one edge deleted OR at least one safe proper odd cluster discovered. To prove, assume neither. Then true canonical multipliers all <=8epsilon (otherwise discovered), and all edge true slacks <=8epsilon (otherwise deleted, with strict cutoff and constants; an edge with true slack>8epsilon certainly detected). In canonical dual c'_e=y_u+y_v−Σ_{B containing e}z_B+s_e, so |c'_e−y_u−y_v|<=8n epsilon (at most n positive nodes). Call this bound η.

For any approximate additive q with |c'_uv−q_u−q_v|<=η on all edges, tree residuals zero imply q_v=(-1)^{depth(v)}q_r+e_v with |e_v|<=depth(v)η. Same-parity non-tree f of zero residual then gives |2q_r|<=η+2(n−1)η<2nη, hence |q_v|<=2nη. For any edge |c'_uv|<=(4n+1)η<=5nη. Therefore R<=5n·8n epsilon=40n^2 epsilon<R, contradiction. This progress proof uses no absolute costs, rationality, or gap ratio.

## Recursive exact solver

At each call normalize by a as above; record shift so final values add sum_u a_u−a_v. Work thereafter with residual costs c':
- If some edges safely deleted, remove all such edges. Criticality and all U preserved (every original optimum for each missing root survives). One can immediately recurse or also exploit the discovered B in same iteration.
- If proper positive odd B discovered, split the problem into G[B] and quotient G/B. Both critical in their relevant costs. Indeed for any original missing v, every optimal v-matching saturates B with k_B edges internally. For missing v∈B this yields feasible near-perfect in B-v and a perfect matching of outside G−B; if v outside B it yields one edge crossing into B and a quotient near-perfect missing v. In particular G[B] critical and G/B mandatory parity correct. Recursively compute exact U_B on G[B]. Quotient edge from B to outside via original endpoint u∈B receives cost c'_uv+U_B(u). Other edges retain c'. Now recursively solve this odd quotient H, obtaining U_H. Saturation permits exact value identity:
  * original root v outside B: U_G(v)=U_H(v)
  * original root v inside B: U_G(v)=U_B(v)+U_H(B).
  This follows in both directions by projection/expansion using the one port edge (when root outside) or missing v internal. It is valid after deleting certified useless edges. Restore a shift at each recursive return.
Parallel arcs may be kept or reduced to the cheapest effective cost per endpoint pair, preserving its physical witness. Reconstruct any chosen root by recursion using stored quotient port witnesses. In the R=0 leaf choose an unweighted near-perfect matching at the required root, or store all-root GE/blossom recipe.

Each nontrivial call deletes at least one original edge forever or splits an odd graph into two proper odd graphs. Edge records across split are partitioned, not copied. Size potential n−1 is additive across split: (|B|−1)+(n−|B|+1−1)=n−1. Since each split child size>=3, O(n) split calls. Each edge deletion reduces total remaining edges by one, hence at most m deletion calls. Including leaves O(m+n) calls, each of size at most O(m+n). Nonoracle work each O((m+n)log(m+n)) for normalization, Kruskal, LCA, scanning and quotient construction; total O((m+n)^2 log(m+n)). Peak storage can be further reduced by releasing completed stages, not needed for theorem.

This algorithm is an exact reduction and may be useful if a suitably fast high-accuracy all-root approximation becomes available. The current proof does not ensure many deletions per oracle call, nor an almost-linear total volume; large gap scales may each yield only one locked edge/blossom.
