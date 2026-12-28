# Deterministic sublinear global min-cut in high-connectivity simple graphs

**Theorem.** Fix an integer lower threshold L≥2. In a fully dynamic unweighted undirected simple graph on n fixed vertices, promised λ(G)≥L at all answers, exact global edge connectivity can be maintained deterministically in amortized
`
n^{o(1)} ( n^{4/3}/L^{2/3} + n/L )
`
update time and O(1) value-query time (initialization n^{2+o(1)}). In particular L≥n^{1/2+η} implies update n^{1−2η/3+o(1)}, and L=Θ(n) gives n^{2/3+o(1)}. This is an adaptive-adversary valid deterministic theorem, not a full-range result. The amortized bound includes computing a fresh exact answer after each update; no output of an explicit O(n)-vertex cut is promised.

The first construction uses only established deterministic static/dynamic results and does not need the separate Monge matrix result.

## Ingredients and precise citations

1. Li–Vaughn, *Deterministic Spectral Sparsification in Almost-Linear Time for Dense Graphs*, arXiv:2608.13910v1, Theorem 19: a constant-accuracy spectral sparsifier of an unweighted p-vertex graph with O(p polylog p) edges costs p^{2+o(1)}. Their support is in the original graph. Spectral approximation implies simultaneous cut approximation by indicator vectors. https://arxiv.org/html/2608.13910v1
2. Sun, *Near-Minimum Cuts and Minimum Cuts in Weighted Graphs*, arXiv:2612.41440v1, Theorems 1.1 and 1.5: for a fixed rational 1≤g<5/4, the meet partition of the nontrivial cuts with weight at most gλ(H) can be computed deterministically in linear time on integer/fixed-point input. https://arxiv.org/html/2612.41440v1
3. Apers–Gawrychowski–Lee, *Finding the KT Partition of a Weighted Graph in Near-Linear Time*, arXiv:2111.01378, Lemma 24 (attributed to Rubinstein–Schramm–Weinberg Lemma 2.6 and Apers–Lee Lemma 2): in a simple graph G of min-degree δ, contract the meet of all cuts whose sides both have ≥2 vertices and whose size is at most λ(G)+aδ, for 0≤a<1. At most 68n/(1−a)^2 physical edges survive. https://arxiv.org/html/2111.01378
4. Kenneth-Mordoch–Krauthgamer, *Fully Dynamic Edge Connectivity in Õ(n^{12/13}) Time*, arXiv:2607.10689v1, Definition 5.1, Remark 5.3: deterministic dynamic cutset (DCS) with n^{o(1)} per operation, on a graph with a user-specified spanning or nonspanning forest F; the query returns any edge exiting the F-component of a given vertex, or certifies none. Parallel records may be encoded as distinct edges in the multigraph interface. Their Theorem 2.1 and Lemmas 2.2–2.5 provide deterministic dynamic mincut for Θ(λ(Q)) updates after Õ(|E(Q)|) initialization, with polylog update and Õ(|V(Q)|) query. Weighted parallel edges may be aggregated. https://arxiv.org/html/2607.10689v1

## 1. A block proxy

Partition vertices into fixed blocks of size at most b, for any 1≤b≤n. Split every edge into its unique unordered endpoint-block pair, including within-block pairs. Independently sparsify each of these bipartite or intra-block graphs with accuracy 0.0005. Empty graphs have empty proxies; isolated vertices can be restored implicitly.

Let H denote the union of local proxies. For every cut X, its G and H weights are sums of corresponding local cut weights, so H approximates all cuts simultaneously. Only one local proxy changes after one update. Recompute it from its maintained list of at most b² physical edges, in b^{2+o(1)} time, and replace its old records. Across all O((n/b)^2) blocks, H has Õ(n²/b) edges, or fewer if its support is sparse. Initial construction costs n^{2+o(1)}. No DCS is used to update H.

If the static sparsification implementation returns numerical weights, round every positive edge weight down to a common fixed-point grid of step h≤10^−4/n² (use a power of two for h), dropping zero rounded edges. A local weight is ≤(1+.0005)n by the singleton cut bound; it takes O(log n) comparisons with dyadic integers to round in exact arithmetic. Total error at any cut is at most n²h (since supports of different block pairs are disjoint), and the original unweighted nonzero cut value is at least one. Zero cuts remain zero. Thus the rounded H has polynomially bounded integer weights after common scaling and satisfies
`
(1−e)|∂G(X)| ≤ w_H(∂X) ≤ (1+e)|∂G(X)|,   e=.001.
`
This extra work is absorbed by rebuilding a block. The statement uses the ordinary numerical/word-operation model of the cited spectral routine; if run in an exact-real arithmetic implementation, rounding cost is as just given. H is connected whenever G is.

## 2. Static partition for an epoch

At the start of an epoch let G0 be the physical graph, λ0 its exact positive mincut (known from the last answer), and δ0 its minimum degree. Compute on H0 the meet P of all nontrivial cuts of H0 of value ≤1.02 λ(H0), using ingredient 2.

For every t≤c λ0 physical edits, where c≤.001 is also small enough for ingredient 4, let X be any nontrivial minimum cut of Gt. Each cut and the optimum change by at most one per update. Therefore
`
|∂G0(X)| ≤ λ(Gt)+t ≤ λ0+2t ≤ (1+2c)λ0.
`
Consequently w_H0(∂X) ≤ (1+e)(1+2c)λ0 ≤ 1.02(1−e)λ0 ≤1.02 λ(H0). By definition of a meet, X is a union of P-classes. Every nontrivial future mincut survives this same partition, independently of which future edits occur.

Conversely each cut used to define P has original G0 value at most 1.02(1+e)/(1−e) λ0 <1.03 λ0≤λ0+.03δ0. Its cut family is therefore a subset of ingredient 3's family for a=.03. P is coarser than that family's meet. Contracting P cannot leave more inter-class physical edges than contracting the finer meet. Hence the physical quotient Q0 has O(n) edge records, not just O(n) approximate records.

If P has r≥2 classes, every one of them is a nonempty proper subset of G0 and has at least λ0 exiting physical edges. Summing over classes gives r λ0≤2|E(Q0)|, so r=O(n/λ0). If r=1 we take the quotient mincut as +∞. The perfect preservation is for **nontrivial** cuts of original vertices; singleton cuts are handled separately by an ordinary maintained minimum-degree heap.

## 3. Extract only the few actual quotient edges

Maintain a deterministic DCS of the original physical graph plus, temporarily, labeled virtual edges. To install a partition P, put one virtual star on the vertices of each class, including the case when the original class-induced graph is disconnected. These n−r virtual edges are added to the DCS graph and to its user forest. They need not be actual original edges. Use distinct physical/virtual identities, so a virtual edge parallel to a physical edge is harmless. The virtual forest's components are exactly the desired classes, and virtual edges are internal to those classes.

For each class, take any representative and repeatedly query its DCS component for a leaving edge. Each returned edge is physical, is recorded with its true endpoint classes, and is temporarily deleted from the DCS graph. Stop at the first empty answer. No physical edge belongs to the user forest for this operation, so temporary deletions cannot affect the class partition. Every original crossing edge is enumerated: if not, the query for either endpoint class could not have returned empty. No edge is recorded twice. Restore all temporary deletions and remove the auxiliary virtual edges, first from the forest then from the DCS graph.

Exactly O(n+|E(Q0)|+r)=O(n) DCS operations and O(n) work are needed. The auxiliary modification is entirely internal; original graph updates are paused during this amortized rebuild, so its physical state at entry and exit is identical. Future physical updates cost n^{o(1)} in the DCS as usual. Thus **we never scan all original edges to recover Q0**. The output quotient is exact and can be formed by merging parallel edges with integer multiplicities.

## 4. Exact answers throughout the epoch

Keep the partition fixed and reflect each physical insertion/deletion as the corresponding quotient edit (ignore edges with both ends in one class). This gives Q_t=G_t/P exactly for all t. For r≥2, Q0 is connected and λ(Q0)≥λ0. Use ingredient 4 on Q0, valid for cλ0 edits since this is no more than its permitted cλ(Q0) edits. Original λ0≥L guarantees connectivity during each epoch. At every step compute
`
λ(Gt)=min( δ(Gt), λ(Qt) ).
`
Proof: singleton optimal cuts are detected by δ(Gt); every nontrivial optimal cut survives as shown in Section 2; every quotient cut is a genuine original cut, hence cannot be below λ(Gt). For r=1 no nontrivial optimal cut can exist before the epoch ends, and δ(Gt) alone is correct.

## 5. Time and model

Choose fixed b=ceil((n²/L)^{1/3}), clamped to n. An epoch has floor(cλ0) updates whenever this is at least one. If λ0 is below the fixed threshold 2/c, maintain the proxy and rebuild the partition and quotient immediately after every edit; the snapshot partition preserves all current nontrivial minimum cuts, regardless of the old λ0. In this case λ0=O(1), the rebuilding cost Õ(n²/b)+n^{1+o(1)} is already the claimed per-update term up to a constant. No whole original graph is scanned in this fallback. Compute λ0 at initialization with the cited static mincut routine, or use the exact last query. For a first arbitrary graph, O(n^{2+o(1)}) also suffices to initialize the proxy and DCS by insertion; if the online sequence starts empty, the promised high-regime starts after a separate low-regime procedure.

At each epoch start, computing P costs Õ(n²/b), extracting Q0 costs n^{1+o(1)}, initializing its exact dynamic oracle costs Õ(n), with O(n/λ0) class labels. Amortizing gives n^{o(1)}(n²/(bL)+n/L). Each real update costs b^{2+o(1)} to maintain H and n^{o(1)} for DCS, plus polylog for quotient and degree structures. Even performing the exact query after every update costs only Õ(n/λ0), and its stored result is returned in O(1). Total update bound is
`
n^{o(1)} (b²+n²/(bL)+n/L)=n^{o(1)} (n^{4/3}/L^{2/3}+n/L).
`
All amortization uses exact finished epochs; a partial first/last epoch costs at most an additional n^{2+o(1)} initialization allowance. No background rebuild or worst-case update guarantee is claimed. A deterministic algorithm is valid even if the next edit depends on previous answers.

## 6. Context and limitation

July 2026 uses randomized star contraction, which is faster for high λ: Õ(n/δ) updates and queries. Its full-range randomized bound balances this with deterministic Õ(√n λ^{5.5}) small-λ maintenance. Our deterministic block approximation requires λ≫√n to beat linear, so it **does not** improve the July full-range randomized exponent. The December 24 low-λ randomized theorem (arXiv:2612.37916 Theorem 1.1) gives n^{O(√ε)} amortized updates for λ≤n^ε against adaptive adversaries, but hidden constants do not imply any improvement at λ=n^{1/13}. We need an explicit improved medium-range routine or a significantly cheaper deterministic proxy.

The use of DCS to extract physical quotient edges is an exact certificate step related to dynamic residual-cut extraction, not a repeated whole-graph maxflow. The key new combination is a deterministic sparsified proxy whose near-min KT meet has O(n) physical crossing edges for a Θ(λ)-length epoch, plus recovering only those edges. Earlier AGL22 uses static randomized sparsification and static linear scanning. Neither its static method alone, nor the block proxy alone, has this dynamic bound.
