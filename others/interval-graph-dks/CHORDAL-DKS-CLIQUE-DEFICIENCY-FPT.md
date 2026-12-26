# Chordal Densest k-Subgraph: single-exponential exact FPT above a clique-partition edge upper bound

December 26, 2026. Complete independent theorem, removes leafage dependence from the DkS application of CHORDAL-LEAFAGE-PREFIX-FRONTIER-FPT.md. No unrestricted polynomial-time claim.

Let G be an arbitrary chordal graph and fix ANY partition of its vertices into disjoint nonempty cliques L_1,...,L_h. Such a partition is part of the input or computed by a simple greedy maximal-clique partition (singleton partition is also allowed). Let n_i=|L_i|, H be the cross graph obtained by deleting all edges within each layer clique, and X=|E(H)|. Given k, define

I* = max {sum_i binom(c_i,2): 0<=c_i<=n_i integers, sum_i c_i=k},
U=X+I*,
C=OPT(k),
D=U-C.

I* is computed by polynomial knapsack DP. U is an upper bound on every feasible induced edge count. In particular D>=0.

**Theorem.** Densest k-Subgraph on arbitrary chordal graphs can be solved exactly, with actual k-subset witness, in deterministic time 2^{O(D)} poly(n), unknown D, no leafage or width hypothesis. It also handles arbitrary forced-in and forbidden vertices, with D relative to constrained optimum but the same U. Weighted extension: arbitrary positive cross-edge weights at least eta>0, common nonnegative clique-edge weight a_i in each L_i, arbitrary unary selected/omitted rewards and pins, with normalized gap B*=ceil((U_w-C_w)/eta) as in the unified frontier theorem. Exact time 2^{O(B*)} poly(n) arithmetic operations.

The result uses a structural forest property of chordal clique partitions, followed by deterministic random-separation family and tree DP. It does not solve unrestricted interval or chordal DkS in polynomial time: D can be Theta(n^2), even on interval split graphs. It is not asserted to dominate all earlier cap-deficiency bounds or known chordal k-FPT algorithms.

Prior references: unweighted chordal DkS k-FPT is known (Bougeret et al., https://www.lirmm.fr/~bougeret/publis/ToCS-revised1-16-04-15.pdf, earlier companion notes), and chordal DkS NP-hard. The deterministic (n,p)-universal family used here is the standard splitter/universal-set construction of Naor, Schulman and Srinivasan, FOCS 1995, author PDF https://users.cms.caltech.edu/~schulman/Papers/splitters.pdf: a family of two-colorings realizing every prescribed coloring on any p vertices, size and construction time 2^{O(p)} poly(n), from the usual 2^p p^{O(log p)} log n size. Targeted searches did not identify the specific chordal clique-partition deficiency parameter; not exhaustive novelty claim.

## 1. Structural forest lemma

Given any partition of chordal G into disjoint cliques L_i, let H be its cross graph (edges whose endpoints belong to distinct L_i). Let C_1,...,C_s be the connected components of H, including isolated vertices. Form the bipartite incidence graph B with one node for each L_i and one node for each C_j; add edge precisely when their vertex intersection is nonempty. B is simple (one incidence edge even for multiple vertices in an intersection).

**Lemma.** B is a forest.

Proof. Suppose B has a cycle and take a shortest simple one, alternating distinct layer nodes A_1,...,A_r and distinct component nodes K_1,...,K_r, where K_j meets A_j and A_{j+1} (cyclic), r>=2.

First let r>=3. For every K_j choose in the original induced graph G[K_j] a shortest path between the sets K_j cap A_j and K_j cap A_{j+1}. Such a path exists because H[K_j] is connected. It is induced, and has no internal vertex in either endpoint layer (otherwise truncate). No internal vertex lies in any other cycle layer: its component incidence to that layer would be a chord of the shortest B cycle. Also two distinct cycle components cannot intersect a common off-cycle layer L*: the two-edge B path through L* would combine with a shorter of their two arcs on the cycle (length <=r) to yield a simple cycle of length <=r+2<2r, contradiction. Two cycle components cannot share any additional cycle layer beyond their specified common endpoint layer if adjacent on cycle, by absence of chords. Thus two paths in distinct cycle components have vertices in a common layer only at their designated adjacent endpoint connector, if any.

Every edge between distinct H components in G must lie within one clique layer, since otherwise it is an edge of H joining those components. Consequently our induced paths (which are vertex-disjoint across K_j) have no edges between them except the edges joining successive endpoints in their common A_j clique. Concatenating the paths with these connector clique edges gives an induced cycle of length at least 2r>=6 in G, violating chordality.

For r=2, fix the two H components K_1,K_2 that share at least two layers. Choose among all pairs of distinct shared layers A,A' one minimizing the sum, over j=1,2, of the shortest path length in G[K_j] from K_j cap A to K_j cap A'. Take those two induced shortest paths. No internal vertex is in either endpoint layer. If the paths shared some off-pair layer L*, use A,L* as a new common pair: the two path prefixes ending at a vertex of L* are both strictly shorter, contradicting chosen minimum sum. Hence the two paths have no cross edge except the two clique endpoint connectors, by the same distinct-H-component argument. Together they form an induced cycle of length at least 4. Contradiction.

Thus B has no cycle. This lemma also applies to any induced subgraph of G with the clique partition restricted (discard empty layer parts). Focused checks over 30,000 random subtree representations and random clique partitions of their chordal graphs found no counterexample, but the argument above is the proof.

## 2. Small omitted cross-active set and random separation

For any selected k-subset S, let T=V minus S be omitted vertices. Its deficiency relative to U is exactly
U-E_G(S) = Y(T) + I* - sum_i binom(|S cap L_i|,2),
where Y(T) is the number of cross edges of H incident to at least one omitted endpoint. The second term is nonnegative by I*, so Y(T)<=D at an optimum.

Separate Z={v:d_H(v)=0}, the cross-isolated vertices, and W=V minus Z. For any optimum of deficiency<=B, let T_W=T cap W. Every vertex of T_W is incident to a missing cross edge; each such edge covers at most two omitted active vertices. Hence |T_W|<=2B. Moreover N_H(T_W) minus T_W contains at most B vertices, since every distinct such external neighbor has at least one distinct missing edge to T_W. All these neighbors lie in W. Thus at most 3B vertices must be separated.

At trial budget B, construct a deterministic (|W|,min(3B,|W|))-universal family of green/red colorings. For any true optimum with D<=B, the family contains a coloring making every T_W vertex green and every cross neighbor outside T_W red. Other colors arbitrary. In that coloring T_W is a union of whole connected components of H induced by green vertices: if a green component intersects T_W but ever exits it along a path, its first outgoing edge leads to a nonred external neighbor, contradiction.

For ANY fixed green/red coloring, consider the restricted search: red vertices in W are always selected, and each entire green cross component is either omitted or selected. Cross-isolated vertices Z remain individually free. Every such choice produces an actual original subset, with exact scoring; it need not satisfy the separating property for some hidden optimum. The universal family ensures at least one coloring's restricted choices include an optimum whenever D<=B.

Pins: a mandatory selected green vertex forces its component selected; a mandatory omitted active vertex must be green and forces its component omitted. A conflicting component or red mandatory-omitted active vertex makes that coloring infeasible. Pins within Z handled individually. Cardinality feasibility can be checked initially.

For a green cross component K, omitting all its vertices loses
w(K)=sum_{v in K} deg_H(v) - E_H(K)
cross edges (internal edges counted twice in degree sum, subtract once). Distinct green components have no H edge between them, so the loss for any union of omitted components is exactly the sum of their w(K). Red vertices and nonomitted green components all selected. Vertices Z contribute no cross loss.

## 3. Polynomial exact optimization for one separated coloring

Let Q be the set of green active vertices. The induced graph G[Q] is chordal. Restrict the original clique layers to Q; its cross graph is exactly H[Q]. By section 1, the incidence graph between original nonempty green layer intersections and green cross components is a forest. Add any original layers with no green vertex as isolated layer nodes. This forest captures all interactions of component binary omissions with layer counts.

For each component node K choose a binary value y_K: 1 omit, 0 keep, subject to pins. It contributes cost y_K*w(K) and global omitted cardinality y_K*|K|. At every adjacent layer i it contributes local omitted count y_K*|K cap L_i|.

For each layer i, let t_i be the total omissions contributed by adjacent components, and choose z_i individually omitted vertices from Z cap L_i consistent with pins (in unweighted model all allowed choices with same count have same effect). The remaining number selected in clique i is
c_i=n_i-t_i-z_i,
since all red active vertices kept. The layer contributes cost -binom(c_i,2), and adds z_i to global omitted count. Thus total DP cost, plus constant I*, is exactly original deficiency.

Use standard dynamic programming on the incidence forest, rooting every tree arbitrarily:
- At a component node, fix its binary omission choice, pay its own component cost and count once. This fixes its count contribution to every incident layer. Combine the child layer tables by knapsack over global omitted cardinality.
- At a layer node, condition on its parent component's binary choice if present. Merge child component tables over two counters: global omitted cardinality already in their subtrees, and number of omitted vertices they contribute to THIS layer. Each child component choice has a known local contribution |K cap L_i| or 0. At the end include the parent's local count contribution (but not its global resource, already charged at parent), choose z_i and add local binomial cost and count z_i. Root layers have no parent contribution.
- Combine different trees, including isolated layer nodes, by knapsack over global omitted cardinality. Require total n-k.

All counters 0..n, so arbitrary branching degree and tree shape cause only polynomial time. At every table record actual witness choices. The forest hypothesis guarantees no factor cycles; every component has its one choice used consistently in all child and parent layer factors. All original vertices' omission counts paid once, no edge-loss double count, and per-layer binomial contribution exact.

## 4. Adaptive exact bound

For B=0,1,..., enumerate every universal coloring and solve its restricted forest DP, taking the minimum actual deficiency among feasible witnesses (possibly none). If minimum value<=B, stop and output the actual subset. Such a value itself certifies D<=B, and the separation argument then guarantees at least one tested coloring represents a true optimum. Every tested subset is feasible for the original, so minimum value is exactly D. At B=D the true optimum represented and qualifies, hence termination. Each iteration takes 2^{O(B)} poly(n), sum through D remains 2^{O(D)} poly.

The deterministic universal family is important to the adaptive certificate: a single random coloring might miss the true optimum even when B>=D. We require full family covering all prescriptions of at most 3B vertices. Families for n<p use p capped at n. No randomized unverifiable stopping claim.

## 5. Weighted and unary changes

Suppose each cross-edge weight at least eta>0; each clique L_i has uniform nonnegative internal edge weight a_i; arbitrary additive selected/omitted rewards and pins allowed. Let X=sum cross weights; I*=maximum sum a_i binom(c_i,2) for total k; U_w=X+I*+sum_v max(Rselected(v),Romitted(v)). Deficiency separates into cross missing weight, nonnegative internal loss relative I*, nonnegative unary regrets. If deficiency<=B eta, the number of individually missing cross edges <=B; therefore the same |T_W| and boundary-neighbor bounds and universal separation apply. Use weighted degrees and internal cross component sum for w(K). Each binary component choice contributes all its vertices' unary regrets for that choice; red active kept vertices add constant regret. Each layer local term -a_i binom(c_i,2); for a fixed count z_i of omitted Z vertices choose cheapest unary-regret difference under pins by sorting, so the DP local count value remains exact polynomial. Include constant I* and constants appropriately. Adaptive stop when weighted deficiency<=B eta, terminate by ceil((U_w-OPT_w)/eta), same time parameter. If no cross edges, solve independent layer counts/weights via ordinary DP without eta. Rational computations have polynomial input-bit growth.

This is not a heterogeneous-weight clique DkS oracle and no arbitrary zero-weight cross-edge threshold claim.

## 6. Why the parameter matters and what remains

Disjoint cliques have X=0 and I* attainable, so D=0 for all k. Large interlayer edge count itself is not a barrier if nearly all interlayer endpoints can be selected and within-layer allocation is near maximally dense. But D can be quadratic on split interval graphs (see example in unified frontier main file), so no unrestricted time breakthrough. D is specific to the chosen clique partition; no global optimization of that partition's upper bound is assumed.

The corresponding MaxCut zero-deficiency case also benefits from the forest lemma: if H bipartite, every connected cross component must use one of its two proper bipartite orientations. Each orientation contributes a fixed red count to every incident layer. The same forest DP can choose orientations to balance all clique layers, thus test and construct a cut attaining X+sum floor(n_i^2/4) in polynomial time. For positive deficiency, uncut-edge endpoint set may have arbitrarily large external H-neighborhood of CUT edges, so the above universal separation argument does NOT extend. General chordal MaxCut D-only FPT remains unclaimed; the bounded-leafage variant already proved is valid.

