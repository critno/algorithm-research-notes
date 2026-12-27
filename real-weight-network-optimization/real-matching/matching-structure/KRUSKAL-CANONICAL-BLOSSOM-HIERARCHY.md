# Attribution note (Dec 27)

The exact optimal all-root profile edge weights c+U(u)+U(v) and nested blossom reconstruction by threshold contraction are known from Gabow and Sankowski, Algebraic Algorithms for b-Matching, Shortest Undirected Paths, and f-Factors, arXiv:1304.6740, Section 5.1 before Lemma 21 and Sections 5.2–5.3 (expanded journal version Algorithms for Weighted Matching Generalizations II, SJC 2021). See also Karthik Gajulapalli, Minimum-Cost Matching in Catalytic Logspace, Hexagon 2612.08217v1, Dec 26 2026, Theorem 4.2 and Corollary 11.3, explicitly using the same lengths and MST membership. This note is a self-contained rederivation of known exact-profile structure, not a new theorem claim. The independent extensions in this research folder are robust approximation-gap safe filtering, fixed-price laminar completion, collective GE ascent, parity-counted MST certificate for arbitrary upper profiles, and scale-free exact-from-additive-oracle reduction. The latest cited catalytic algorithm has polynomial time, not a claimed near-linear weighted optimizer.
# Canonical Kruskal hierarchy of optimal all-root matching values

This is a structural and certificate theorem, independent of the running time of any weighted matching algorithm.

## Theorem

Let G be a connected critical graph (odd n, deleting any vertex admits a perfect matching) with arbitrary real edge costs. Set U(v)=minimum cost of a perfect matching on G-v. For every edge uv let b(uv)=c(uv)+U(u)+U(v).

Run Kruskal connected-component merging on b, processing each equal value as a single batch. Each nontrivial component that appears is odd. The hierarchy H of all these components plus singleton leaves is precisely an optimal structured blossom tree after contracting its nonroot internal nodes with zero multiplier. Thus H gives a canonical laminar family determined by U alone, even if the particular structured solution was not canonical. Its height h(B)=the first threshold where B appears (internal nodes); heights increase strictly on adjacent internal nodes.

With root R=V (n>=3), set K=h(R)/2, y(v)=K-U(v), root multiplier z(R)=0, nonroot internal z(B)=h(parent(B))-h(B). Then these prices are feasible for minimum-critical matching in the internal-odd-set sign convention, and certify every U(v). For singleton n=1 the unique profile is 0 and there are no edges or multipliers.

## Proof

Take the optimum structured blossom tree guaranteed by Edmonds/Gabow–Tarjan minimum critical matching (Section 1.1 in Faster Scaling Algorithms for General Graph Matching Problems). Denote its prices y*, z*, where z* of every nonroot internal node is nonnegative (the root can be gauge-dependent). Its blossom edges are tight. For every v,

  U(v)=K*−y*(v),
  K*=sum_x y*(x)−sum_B floor(|B|/2) z*(B).

For each internal node B of that tree set h*(B)=2K*−sum_{A containing B} z*(A). Nonroot prices nonnegative => h* nondecreasing toward root. For any uv with LCA B, domination gives b(uv)>=h*(B). For every blossom cycle edge connecting children of B, tightness gives b=h*(B).

The connected components of edges b<=q, for any threshold q, are therefore exactly maximal internal nodes with h*<=q and remaining singleton leaves. Indeed no edge can join distinct such nodes: its LCA has height>q. Within each such node its cycle edges link children, recursively each child connected at threshold q, proving connectivity. This remains true simultaneously at equal q; processing tied edges separately could create even intermediate partial components, so batches are essential. Thus every Kruskal node odd, and H is precisely the tree obtained by collapsing equal-height parent-child internal nodes (equivalently zero multipliers), never collapsing singleton leaves solely by height. In general a zero-multiplier intermediate blossom need not appear as a component in H.

For u,v, the cumulative internal multipliers along H's ancestor path from LCA to root telescope: sum z=h(R)−h(LCA). New y_u+y_v−sum z=h(LCA)−U(u)−U(v)<=c(uv). These new weights yield a feasible dual. They are a gauge transform of the original certificate after zero multipliers removed: changing root multiplier by −z*(R) and every vertex price by −z*(R)/2 leaves each edge dual contribution unchanged, since every edge has two endpoints and is internal to root. Indeed K=h(R)/2=K*−z*(R)/2, exactly the claimed transform. Root multiplier 0 is legal and preserves dual objective for every fixed root because every near-perfect has (n−1)/2 edges.

All earlier optimal matchings still tight and saturate every retained nonroot odd set. Thus new dual certifies U.

## Self-contained exact profile verifier

For *proposed*, finite values U(v), even if not known true, construct H using Kruskal in O(m log m) comparisons, reject if disconnected or any nontrivial component even. Singleton case check U=0. Set prices as above and verify all edges (the inequality follows directly from Kruskal minimum bottleneck threshold). Verify the scalar identity

  sum_v U(v) = ((n−1)/2) h(R) − sum_{nonroot internal B} floor(|B|/2) z(B).

The identity is equivalent to K=sum y−sum floor(...)z. Then every U(v)=K−y(v) is a certified lower bound by summing dominated edges over a v-matching.

At each internal B build the quotient of its children, using exclusively edges with b_e=h(B) whose LCA=B (exactly the dual-tight edges). Test this quotient for factor-criticality, via one max-cardinality matching and one complete unsuccessful unweighted blossom search checking all vertices exposable (see LAMINAR-DUAL-PRIMAL-RECOVERY.md). Require all nodes, including root, pass. Reconstruction for any v by recursively choosing a quotient matching missing its child: every chosen edge tight, every retained B saturated internally. The all-root lower bound then attained, proving true U. Conversely if U true, deleting zero-price layers from original blossom tree does not destroy quotient factor-criticality. For any specified child in a collapsed hierarchy node, choose an original leaf in that child; original blossom tree restriction yields a near-perfect matching saturating all positive-price descendant sets, which projects to the desired quotient matching. Hence every true profile passes.

Total quotient edges <=m, vertices O(n), so verification is O(m log m + sum T_card), plus O((m+n)log n) standard tree processing. A claimed near-linear cardinality matching black box gives near-linear verification. In fact store one selected near-perfect per quotient plus its failed-search labels to reconstruct root paths, or repeat unweighted after deleting desired child; no weighted calls. The result does not solve computing U itself, and should not be confused with an unconditional near-linear weighted matching algorithm.

## Scope

The theorem applies to critical graphs, including the artificial two-vertex completion in ODD-CYCLE-PACKING-ALL-ROOT.md. It identifies positive dual cuts in internal-odd-set representation; the standard odd-cut representation follows via the usual vertex-price adjustment. It does not say all possible dual families coincide, only that an optimum structured family with strictly positive nonroot multipliers is fixed by all-root values.

