# Maximal matching and ordered common-threshold witnesses in R^3

The companion one-sided threshold witness theorem returns, in expected Õ(n) Las Vegas time, one genuine opposite-color neighbor for every queried vertex that has one, regardless of the number of genuine edges, all at a common fixed radius. Here are two consequences: ordered/interval-restricted witnesses, and a true maximal matching (not maximum cardinality) of the geometric bipartite threshold graph in the same near-linear expected bound. They use no geometric assumptions beyond that theorem, which rests on Cheng–Mo–Ding arXiv:2612.39536v1 and the companion crossed-chain extension.

## 1. Ordered witnesses, arbitrary per-query blue index interval

Give the blue vertices any global linear order, and for each red x optionally supply an allowed contiguous blue-index interval J_x. Return the FIRST allowed blue neighbor of x in that order, or none. The radius is common to all red queries.

Without interval restrictions, build a balanced binary tree over blue order. At an internal node with assigned red cohort, run one-sided threshold witnesses on this cohort against the blue left child. Reds with at least one left-child neighbor go left; all others go right (if none in the current node, leaf verification yields none, or do an initial all-blue existence pass). Invariant every surviving red's earliest eligible neighbor is in its assigned subtree. At each layer red cohorts are disjoint, and blue left-child sets are disjoint, so total input membership O(n). After O(log n) depths each red obtains its first neighbor or a correct negative answer. Node calls take conditional expected nearlinear time and are exact, hence total expected Õ(n).

For arbitrary J_x, partition that interval into O(log n) disjoint canonical nodes. Group red queries by canonical node, call one-sided existence on each product, and for each red choose the leftmost canonical node with a witness (or output none). This total membership is Õ(n), since each red appears O(log n) times and each blue node is used once with total O(n log n) membership. Starting from those assigned nodes, perform earliest-neighbor descent. One can process in increasing depth, merging assigned red lists when they reach the same node; every red traverses at most one node of each depth after its initial assignment. Total cost remains Õ(n). For cyclic order with a per-red start index, first search allowed suffix from its start through the end, and only if no genuine neighbor search the wraparound prefix. This returns the deterministic first cyclic neighbor for any red and start, in expected Õ(n) joint time.

## 2. Near-linear maximal matching of the common-threshold graph

Let R,B now be unmatched active vertices of the original graph, with n original total vertices. Throughout use exact common-threshold geometric witnesses, strict or closed as chosen. In a round:

1. Randomly uniformly permute the active blue vertices. Each active red independently picks a uniformly random start index in this global cyclic order.
2. Use Section 1 to find each red's first cyclic blue neighbor, if any. The red proposes to that blue.
3. Each blue receiving at least one proposal accepts any one (e.g. smallest red ID). Those accepted edges form a matching. Add them to the accumulated matching, and remove their endpoints from the active sets.
4. If no edge was proposed, terminate.

Correctness for maximality is exact: proposals are always genuine edges, no two accepted edges share a vertex, and no-proposal means no edge exists between any two unmatched vertices by the exact ordered witness routine. This is not a maximum-cardinality algorithm. The randomness only affects speed. Per-round expected geometric cost Õ(n), conditional on any fixed active sets, permutation and start indices, even if the graph is dense.

### 2.1 Conditional proposal spread

Fix the active bipartite graph at the start of the round, with q_B nonempty blue vertices. Let d_x>0 be a red degree. Given the common blue permutation, x chooses a particular neighbor y with probability p_xy equal to its preceding cyclic gap length divided by q_B (the gap consists of all starts whose first neighbor is y). Given the permutation these choices are independent over red vertices, because their starts are independent and the returned first neighbor is uniquely determined by the order, regardless of internal geometric random bits.

With probability at least 1-n^{-A} over the permutation, simultaneously for every red x with d_x>0 and every neighbor y,

    p_xy <= C log(n+2)/d_x.

Proof: positions of the d_x neighbors occupy a uniformly random d_x-subset of the q_B cyclic positions. If interval length l=ceil(C' q_B log(n+2)/d_x) is below q_B, probability any particular l-position cyclic interval contains no neighbor is at most (1−l/q_B)^{d_x}<=exp(−l d_x/q_B). Union bound over at most q_B start positions and n reds. Every consecutive cyclic gap is then <=l+1. If l>=q_B the displayed probability bound is trivial by taking a sufficiently large constant C. Integer round-up is harmless since d_x<=q_B. Fresh permutation each round gives this bound conditional on the current active graph. Restrict tiny n directly if desired.

### 2.2 Expected edge progress

Fix one permutation satisfying the spread bound, and write L=log(n+2). For each blue y define its load s_y=sum_{x adjacent y} p_xy. Call y high-load if s_y>=1/2. By conditional independence, it receives some proposal, and hence is matched, with probability

    1−prod_x (1−p_xy) >= 1−exp(−s_y) >=1−exp(−1/2).

For a low-load y, condition on one red x proposing to y. The probability no other red proposes there is at least 1−sum_{x'!=x} p_{x'y} >=1/2. Under this event x's proposal is necessarily accepted. Consequently every red x whose proposal probability mass on low-load neighbors is at least 1/2 is matched with probability at least 1/4. Every other red has probability mass >1/2 on high-load neighbors; since each p_xy<=CL/d_x, it has at least d_x/(2CL) high-load neighbors.

Let K be the active edge count. Divide red vertices into those with >=1/2 low-load proposal mass and the others. If the first class owns at least K/2 edges, expected removal of these edges is at least K/8 by matching their red endpoints with probability >=1/4. Otherwise the other class owns >=K/2 edges, and at least K/(4CL) distinct such edges have high-load blue endpoints. Their expected removal is at least (1−exp(−1/2))K/(4CL). These edge-count lower bounds do not double-charge: within either selected class each edge is counted by its own endpoint of that class once. Thus expected remaining edges conditional on a good permutation are <=(1−c/L)K for some absolute c>0. On a bad permutation edge count still never grows. Averaging over fresh permutation yields the same inequality with a smaller c, for all sufficiently large n. This is valid for every active graph independent of preceding random choices.

K_initial<=n². Iterating conditional expectations gives E K_j<=n² exp(−cj/L) after j rounds (treat graph as empty once algorithm stops). Since K_j is a nonnegative integer, Pr(K_j>0)<=E K_j. Taking j0=O(L²) makes the tail exponentially decaying over further O(L) rounds; summing tail probabilities shows expected number of nonempty rounds O(L²). One final empty round certifies maximality. Conditional geometric work per round Õ(n), so expected total Õ(n), with almost-sure termination. No high-probability correctness assumption, no output-dependent timeout, no dependence on true edge count, and no assumption of independent uniform neighbors (only independent cyclic starts and the high-probability upper spread bound).

## 3. Limitations and follow-up

This is a maximal matching, hence cardinality at least half of an optimal matching, but not exact maximum matching. Exact shortest augmenting-path blocking flows still require controlling dynamic availability across layers; a one-round static matching routine does not by itself provide a Hopcroft–Karp blocking flow. A fixed global random ordering alone, without independent cyclic starts, would fail on a complete bipartite graph (all red vertices propose to the same first blue). The independent starts plus gap analysis are the reason this argument works.
