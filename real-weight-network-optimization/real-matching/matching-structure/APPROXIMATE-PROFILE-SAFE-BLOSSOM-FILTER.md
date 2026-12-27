# Discovering safe weighted blossom constraints from approximate all-root values

Let G be critical on odd n>=3, arbitrary real costs, U(v)=min cost perfect matching of G-v. Suppose supplied values Vhat satisfy |Vhat(v)-U(v)|<=epsilon for every v. The error here is a uniform *additive* guarantee, not relative to potentially negative costs.

Define b_e=c_e+U(u)+U(v) and b_hat_e=c_e+Vhat(u)+Vhat(v); every edge differs by at most 2epsilon. Let H(u,v) be minimum bottleneck (min over all undirected u-v paths of max edge b), and Hhat similarly. Then |Hhat-H|<=2epsilon: every individual walk maximum differs by at most 2epsilon, so taking minima preserves discrepancy, in both directions. For true values, the canonical Kruskal hierarchy theorem (KRUSKAL-CANONICAL-BLOSSOM-HIERARCHY.md) identifies H(u,v)=height(LCA(u,v)) and internal canonical dual slack exactly sigma_e=b_e-H(u,v)>=0.

## Safe edge filtering

Compute sig_hat_e=b_hat_e-Hhat(u,v). If sig_hat_e>4epsilon, then sigma_e>0. Every minimum v-matching for every root v uses only edges with sigma=0, by the feasible structured dual certificate (sum slacks plus nonnegative blossom saturation terms exactly zero), so this edge can be removed. All retained edges have sigma<=8epsilon. Computing Hhat via Kruskal tree/LCA and scanning m edges takes O((m+n)log(m+n)) comparisons, exact arithmetic.

## Safe blossom discovery

Let B be a nontrivial nonroot cluster of the approximate Kruskal tree, whose internal height is q and parent height p, with p-q>4epsilon. B has a spanning tree of b_hat<=q, and every edge leaving B has b_hat>=p. Therefore B is connected by true b<=q+2epsilon edges and has no true outgoing edge with b<p-2epsilon. As the strict interval (q+2epsilon,p-2epsilon) is nonempty, B appears as an exact true threshold component. The true hierarchy implies it is odd, and its true positive multiplier is at least p-q-4epsilon.

Conversely a true B with true multiplier z_B>4epsilon appears in the approximate tree: interchange true and approximate b, same proof. Its approximate height differs by at most 2epsilon by minimizing bottleneck among all pairs in B, and its parent-height (minimum edge leaving B) differs by at most 2epsilon. Thus true z_B>8epsilon guarantees measured gap>4epsilon and discovery. Undiscovered positive true multipliers <=8epsilon. Strict inequalities matter at equal thresholds. Approximate dendrogram must batch equal weights.

For every discovered B, and every actual globally optimal near-perfect matching missing v, the number of edges inside B is exactly (|B|-1)/2. If v in B, all other B vertices are matched internally and zero edges cross B. If v outside B, exactly one B vertex is matched externally, and exactly one edge crosses B. This holds because z_B>0 and the primal-dual optimality identity for that v forces saturation. It does not require knowing true z values. Thus all these B can be permanently imposed as local constraints, preserving the entire all-root profile and all optimal solutions. Any safe removed edge is never required by an optimum. A min-cost solver on these constrained quotients is exact, via LAMINAR-QUOTIENT-MATCHING.md.

## Limitation and refinement interface

The result needs an all-root additive approximation, not merely one approximate perfect matching. It is possible to discover a large family with only coarse accuracy; a recursively contracting solver could exploit this. The unresolved small-price chain can have depth Theta(n), so the sum of their individual <=8epsilon charges need not be O(epsilon) per edge. One should not claim a near-linear exact strongly polynomial solver merely by iterating epsilon geometrically: arbitrary real weights can have arbitrarily small gaps. Discovery can be used safely at any scale; a genuine strongly polynomial refinement needs a progress potential independent of gap magnitude.
