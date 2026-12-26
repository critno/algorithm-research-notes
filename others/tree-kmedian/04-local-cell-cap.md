# Stronger all-k tree k-median profile via local cell-count caps in balanced clusters

This is a separate refinement of 03-anchor-macro-monge.md and 02-radius-and-finite-state.md. Do not overwrite those baseline proofs.

## Theorem
Fixed positive integer upper bound L on all edge lengths, fixed positive real demand spread bound ρ (w_v>0). Tree k-median exact all-cardinality profile:
- If all demands are also positive integers bounded by a constant W: deterministic n^{13/7+o(1)} time for all optimum values at once, including single k; centers may be recovered for any chosen k.
- For arbitrary positive real demands of bounded spread: deterministic n^{2−η/(2+η)+o(1)} with η=.00015 (≈1.999925), Las Vegas expected same formula with η=.001 (≈1.99950025). Uses deterministic/Las Vegas real MinConv from 2026 matrix product as in main note, not bounded integer convolution.
- Retain deterministic O~(nk) macro algorithm for individual k, choose better if small. For general real edge lengths or unbounded spread these bounds not claimed. Complement DP O(n(n−k+1)^2) remains unrestricted (strict positive real edges and arbitrary nonnegative real demands). All-k scalar output only, not explicitly every k-set simultaneously (could require Ω(n²) output).

## 1. Why local count cap works
From exchange bound in main note, any global optimal k-median whose maximum nearest radius R lies in guessed dyadic [r,2r], r≥1, has connected Voronoi cells (nearest ties by fixed center ID) each of size at least R/(4L√ρ). Let constant C≥4L√ρ and m=max(1, floor(r/C)). Thus each such cell has ≥m original vertices, and m=Θ(r) for fixed L,ρ and r≥1 (with constant factors for the bounded small-r cases). This lower bound applies to EVERY facility, not just a small or large one.

Use the finite-state distance-label CSP of radius note §D, domain O(H+1), H=2r. Expand each original vertex v into a rooted binary copy tree for witness OR and equality of labels, degree≤3. **One modification:** add a dedicated leaf o_v to gadget root, connected by an equality-of-distance-label edge (no extra witness bits, no original distance). Charge original vertex's unary cost w_vD_v and facility count 1_{D_v=0} EXCLUSIVELY on this owner edge. Every other edge charges zero vertex cost/count. Gadget root originally has at most2 binary children; if it is a leaf port with an original edge, degree≤1 before owner edge; after attachment degree≤3. Owner leaf need only same distance label. Thus graph remains tree O(n) edges and O(H) states. Local OR constraints and positive original-edge witness correctness unchanged. Each valid state assignment corresponds to original facility set and all costs/counts exact.

Given any preserved optimal solution, partition expanded tree vertices into expanded cells: each original Voronoi cell includes all gadget copies and owner leaves for each original vertex in cell. Include all edges between such vertices (original edges whose ends in same cell and gadget internal edges). These expanded cells are connected and vertex-disjoint. In particular each expanded cell contains at least m distinct owner edges (one for each original vertex).

For any connected edge cluster X with s edges and at most two boundary vertices in expanded graph (vertex incident to an edge in X and outside X), consider a center whose owner edge lies in X. Its expanded cell intersects X. If it is not wholly contained in X as a vertex+edge connected subtree, follow a path in expanded cell from that owner edge to an outside vertex or outside edge; some vertex belongs to both X and an outside edge, i.e. a boundary of X. Distinct cells disjoint, so at most two such exception centers in X. Every remaining counted center has its ENTIRE expanded cell within X (if cell touches outside edge incident to its vertices but edge belongs another cell, it still may be counted among at most2 exceptions, harmless). Its m+ owner edges are then all among s cluster edges; these sets are disjoint between counted centers. Hence true count of owned facilities in cluster is at most
 floor(s/m)+2.
This argument also holds for clusters that split original gadgets, including if a center counted via dedicated owner edge even though other copies outside. That's why owner edge is necessary: it is fully inside precisely one expanded cell and has one-to-one correspondence with original vertex/counted center. No hidden extra center due copy nodes.

## 2. Use cap in balanced cluster DP
Same top-tree/rake-compress decomposition as main/radius notes: edge clusters, each ≤2 boundary vertices, pair merges disjoint child edge sets sharing at most one vertex, height O(log n); at each hierarchy level sum sizes s=O(n). Each cluster state fixes boundary copy labels and flags, DP over at-most q owned facilities. Instead of full count range up to s or global K, cap q at min(K, floor(s/m)+2, number of owned original vertices). If actual q>cap, the assignment would violate optimality-derived restriction, so exclude from internal DP; correct-radius-guess global optimum survives all local caps simultaneously by §1. For at-most query beyond child cap, pad tail by last entry (monotone, and actual count still ≤cap), but parent states only evaluated up to parent cap. Each merge splits budget q=q1+q2 (both at most); if padded child budgets exceed actual cap truncate them, retaining feasible child choices. Thus root cap enforces actual count of its represented solutions, and at-most semantics ensure no failure due surplus budget. Can compute all root values k through K_r by tail padding (if true optimum belongs to this guess its actual count ≤root cap). For wrong guesses, solution uses ≤k actual centers and can be padded to k in unrestricted problem; hence no output underestimates true exact optimum. Min across guesses correct. Centers k=n and k=1 handled directly.

Each merge enumerates O((H+1)^3) assignments to union of child boundary states (at most3 distinct vertices) and minplus-convolves two monotone at-most resource arrays. Their length N≤O(s/m+1) for parent size s (padded to equal length), cost entries finite in [0,O(s W H)] for integer demands. Infeasible prefix +∞ replaced with sentinel >max possible merged finite cost, preserves monotone order; restore impossible values. Nonnegative costs avoid sentinel cancellations. For arbitrary real generic convolution similarly use finite sentinel.

### Bounded integer case
Jin–Park–Saha–Xu ICALP2026 Theorem3 deterministic monotone convolution N^{1+o(1)} sqrt(M) for M bounded polynomial in N. If M>N² use naive N²≤N sqrt(M); this keeps the theorem's range exponent ≤2. Here N≤O(s/m+1), M=O(s W H+1). Constant W. Sum per level over s≥1:
Σ N sqrt(s) ≤ O(Σ s^{3/2}/m + Σ sqrt(s)) ≤ O(n^{3/2}/m+n),
using Σ s=O(n). Multiply O(H³√H) and log depth to get
 n^{3/2+o(1)} r^{5/2} + n^{1+o(1)} r^{7/2}.
We could further improve smaller-cluster terms by direct convolution, but second term doesn't bind at chosen threshold. Domain factor H³ and H=Θ(r), m=Θ(r). Leaf preparation O(n H²). We keep table pointers or traceback by enumerating compatible shared state and count splits O(H s) per visited merge; single witness dominated.

### Arbitrary positive real bounded-spread case
Use real MinConv L^{2−η}, derived via √L blocking from real minplus product. AVW Thm35 O(m^{2.998}) Las Vegas ->η=.001; Chan–Itakura–Ma–Yu arXiv:2610.42012v2 Cor4.9 Real APSP O(m^{2.9997}) deterministic, implies real minplus product via acyclic 3-layer graph of O(m) vertices ->η=.00015. Explicit reductions and model in main note §5.2. No bounded value requirement; real comparisons/products for local costs allowed. Sum per level
Σ N^{2−η}≤O(n^{2−η}/m^{2−η}+n)
since (1+s/m)^{2−η}≤2 max(1,(s/m)^{2−η}), Σ s=O(n), #clusters=O(n). Multiply H³ and logarithmic levels:
 O~(n^{2−η} r^{1+η} + n r³).

## 3. Combine with macro for all-q profile
Exchange radius bound implies any k with true R∈[r,2r] satisfies k≤K_r=O(n/r) (fixed L,ρ). Each dyadic r either:
- macro component algorithm of main note, exact all counts ≤K_r, time O~(n K_r)=O~(n²/r), or
- capped-radius balanced DP just described (may discard globally optimal for wrong guesses, never underestimates). Both retain every original optimum whose radius is in guessed range. Choose cheaper one for each r, not need know k or actual radius. Across O(log n) guesses take pointwise min exact values. Both branches output all requested at-most/exact count costs; as explained above padding at-most solutions preserves lower bound and optimum at correct guess.

Bounded integer: choose balanced DP whenever r≤n^{1/7}, macro otherwise. Balanced first term ≤n^{3/2+5/(14)+o}=n^{13/7+o}; second ≤n^{1+3.5/7+o}=n^{1.5+o}; macro ≤n^{2−1/7+o}=n^{13/7+o}. Full profile deterministic.

Arbitrary real bounded spread: choose balanced for r≤n^{η/(2+η)}, macro for larger r. First term ≤n^{2−η+(1+η)η/(2+η)+o}=n^{2−η/(2+η)+o}; n r³ term smaller for stated tiny η; macro same exponent. Horizon O(log n) dyadic guesses absorbed. For η=.001 (Las Vegas) exponent approx1.99950025; η=.00015 deterministic approx1.9999250056. The o(1) factors still preserve fixed positive saving asymptotically; cannot claim this is a practical implementation.

## 4. Status
No claim about priority yet. Main new structural tools are exchange lower bound on EVERY optimal cell size, small-cell separator with at most two anchors per residual component, its case-sensitive Monge gap kernel using additive offsets and dominance, and above local owner-edge count cap. Neither fixed-k spine decomposition nor known line Monge theorem automatically supplies these arbitrary-k results on branching trees. Avoid confusing "continuous p-median" (sometimes continuous demand distribution along edges) with our clients at vertices and centers allowed along edges, equivalent vertex optimum. No additional constraints on graph degree. General unrestricted real length/zero weight remains open in this work.
