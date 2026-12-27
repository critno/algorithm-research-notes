# Dynamic runs from a Lyndon next-smaller tree: O(log² M) updates, linear space

This gives a sharper and simpler application of the unified reverse-context order structure, removing even the dynamic path-IPM index of unified-dynamic-trie-pillar-runs.md. It makes the connection to Lyndon arrays operational rather than just a static string-order observation.

## Theorem

A rooted integer-alphabet trie undergoes arbitrary insertion/deletion of a labelled leaf, with distinct labels on outgoing edges from every vertex. Let M be its current vertex count and h its height. Maintain all maximal periodic paths (runs) in the standard Sugahara et al. model: path is ancestor-to-descendant, word length>=twice its least period, and no extension toward the root or along any child direction preserves that period.

There is a deterministic O(log²(M+2)) amortized update algorithm using O(M) words with O(1) query of the exact total number of runs, and polylogarithmic reporting of all created/deleted triples (indeed at most O(log h) changed triples per update). The same shared context tree supports the implicit AC/SAM and aggregation operations from unified-context-order-ac-sam-lyndon.md. No 4D range tree, no internal pattern matching oracle, and no explicit scan over candidate periods are needed.

For a static or dynamic maintained trie, the algorithm also answers the list of all prefix runs of any reversed root-context word, equivalently suffix runs of a forward root-to-node word, in O(log²(M+2)) amortized time; if an arbitrary substring ending at that node is requested, simply clip the found maximal prefix runs to the reversed substring's length and reject those shorter than twice their period.

Known baseline: Sugahara, Nakashima, Inenaga, Bannai, Takeda, “Efficiently computing runs on a trie,” https://arxiv.org/abs/1901.10633 (TCS2021), O(n log log n) static algorithm, Theorem 5 fewer than n runs, Lemma 2 / Corollary 4 give Lyndon-root characterization (Bannai et al., The Runs Theorem, SIAM J. Comput. 2017). Their static algorithm computes nearest smaller ancestors, then performs path-tree LCE extension. We do not claim the Lyndon-root characterization or nearest-smaller ancestor interpretation as new. New lemma below reduces all suffix/prefix-run candidates to O(log h) **dyadic edge-crossing queries on one Lyndon next-smaller chain**, avoiding scanning all Lyndon roots and avoiding IPM. Together with online reverse context order this yields the dynamic result. Focused search located the above static trie-runs result and related dynamic trie palindromes, not a directly matching online run-maintenance theorem.

## 1. Shared context order and two nearest-smaller trees

For forward trie node v, write R_v for the reversed root-to-v path word and d(v) for its forward depth; R_root=epsilon. The shared context-order index stores all R_v in a balanced order sequence with adjacent LCP range minimum. A leaf insertion for edge c at parent x adds exactly cR_x. Its neighboring contexts are found in the per-first-character c group ordered by their tails; LCP(cR_x,cR_u)=1+LCP(R_x,R_u). Consequently dynamic context insert/delete costs O(log² M) amortized, and exact LCP of existing complete contexts costs O(log M). This construction uses O(M) words. For the opposite alphabet order, comparisons use the same normal-order ranks and LCP: if one context prefixes another, shorter is smaller in BOTH orders; otherwise reverse the sign of their normal lexicographic comparison. Hence both comparisons cost O(log M), and no second suffix structure is needed.

For each order ell in {0,1} (ordinary and opposite alphabet order), define
  lambda_ell(v) = nearest strict forward ancestor u of v with R_u <_ell R_v.
The root exists as a candidate since the empty context is lexicographically smaller than every nonempty word in both orders. The suffixes of R_v are exactly the reversed contexts of successive forward ancestors of v. Thus lambda is exactly the next-smaller-suffix successor at the initial position of R_v. Classic Lyndon-array characterization:
  p_ell(v) = d(v)-d(lambda_ell(v))
is the length of the longest Lyndon prefix of R_v for order ell.

Maintain lambda for every current node. In the forward trie, a new leaf v adds one new context and no old context strings change. Therefore no existing lambda changes. Using a link-cut tree of the forward trie, keep path aggregates of minimum context identity in each order. Expose the parent(v)-to-root path and search for its closest node having context <_ell R_v, by aggregate-min-guided selection from the v side. The root guarantees one exists. Comparisons use existing context-order rank and LCP, costing O(log M) each. Link-cut updates/searches are amortized O(log M) structural work (splay the found node after the selection), giving O(log² M) overall. Store the context IDs, not the numerical ranks, in aggregates; relative order of old contexts never changes during other leaf edits. Thus all retained min aggregates remain correct.

Maintain two additional link-cut trees, with edges v -> lambda_ell(v), length d(v)-d(lambda_ell(v)). These are trees rooted at forward root. Their weighted paths are strictly upward along original ancestors. Inserting/deleting a forward leaf inserts/deletes a leaf in both lambda trees: any node with lambda parent v would be an original forward descendant of v. No other lambda edges change. These structures use O(M) words and weighted ancestor selection costs O(log M) amortized (positive edge lengths, cached path sums).
The forward trie link-cut tree also supplies ordinary level-ancestor by unit edge weights for R_v's suffix endpoints and conversion back to run endpoint vertex IDs.

## 2. A new dyadic crossing lemma

Let S be a nonempty word of length h, and fix one lexicographic order. Its next-smaller-suffix parent function N(i) for i in [1,h] returns smallest j>i with S[j..h]<S[i..h], allowing sentinel h+1 (empty suffix). The chain starting at position 1,
  1=i_0<i_1<...<h+1, i_{t+1}=N(i_t),
visits exactly the successive RECORD minima in the prefix of the suffix-rank sequence: by definition the next smaller is the first later suffix beating the current minimum. Its edges partition coordinates [1,h] into half-open intervals [i,N(i)). Each edge length N(i)-i is that occurrence's longest Lyndon prefix length.

**Lemma (dyadic chain crossing).** Every maximal repetition beginning at position 1 of S, with least period p and length r>=2p, has a period-p edge [i,i+p) on one of the two orders' chains, with i<=p<i+p. In particular, for L a power of two with L<=p<2L, this edge contains coordinate L or 2L. Therefore all prefix-run periods are among the lengths of only O(log h) edges obtained by querying both chains at dyadic coordinates.

Proof. Choose the order ell used by the Runs Theorem: the first mismatching character after the run is smaller than the character one period earlier, or use an endmarker smaller than any letter if r=h. By the classical L-root characterization (Sugahara et al. Lemma 2; Bannai et al.), every Lyndon root of this run under ell is a longest Lyndon prefix at its starting position. The first p possible starting positions 1..p contain every cyclic rotation of the primitive root exactly once. There is a unique lexicographically least rotation, the Lyndon root, starting at some i<=p. Every suffix starting at one of these first p positions has a full p-character rotation inside the run, since r>=2p. All rotations are distinct, so their first p characters determine pairwise suffix order. Thus i is the unique minimum suffix rank among positions 1..p in order ell. It is a record minimum and is visited by the N-chain from position 1. Since its longest Lyndon prefix has length p, N(i)=i+p. Its edge [i,i+p) contains coordinate p. Now L<=p<2L. If i<=L, then i<=L<=p<i+p, so the edge contains L. If i>L, then i+p>2L since p>=L, while i<=p<2L, so the edge contains 2L. Both queried coordinates exist for a true run because h>=2p>=2L. QED.

This lemma is the key improvement over the previous local IPM-based dynamic-trie method: exact runs can be found from the same order/next-smaller primitives that explain Lyndon factorization, without periodic-pattern-search machinery.

## 3. Exact candidate verification uses only LCP

For a query R_y of length h=d(y), its next-smaller chains in the two orders are exactly the stored lambda paths from y to root. Each node v on such a path corresponds to position i=d(y)-d(v)+1, and its outgoing lambda edge has length p=d(v)-d(lambda(v)). Query the weighted path to find the edge containing each dyadic coordinate q (distance q-1 from y). Examine both orders, all q=1,2,4,...<=h (queries at L and 2L belong to this same set). There are O(log h) candidates (i,p). Retain the starting coordinate i of the candidate edge, not only p.

To verify (i,p):
* If p>h/2, reject.
* Let u be the forward ancestor of y at distance p. Compute e=LCP(R_y,R_u). The longest p-periodic prefix of R_y has length r=p+e, since equality of positions t and t+p holds exactly for the matched initial run of comparisons. Reject if r<2p.
* Require i+p-1<=r so the known Lyndon word of length p at position i is fully contained in the periodic prefix. If not, reject this candidate.
* Then least period is exactly p. Otherwise a smaller period q<p together with p is subject to Fine–Wilf in the prefix of length r>=2p. Their gcd g divides p and is smaller than p, and is a period of the entire prefix. Every contained length-p block is a nontrivial power of its length-g prefix, contradicting that the known length-p block at i is a Lyndon word (a Lyndon word is primitive).
* The prefix is left-maximal automatically (starts at the word beginning), and cannot extend right with p by the maximal LCP e. Thus [1,r] is a genuine run with least period p.

The dyadic lemma guarantees that for every true prefix run there is at least one candidate from its actual Lyndon root i<=p; since r>=2p, its block i..i+p-1 is indeed contained. Thus no true run is lost by the verification. Dedupe by p (for a fixed p and prefix start, the maximal run length is unique), using a tiny dictionary or sorting the O(log h) verified candidates.

Runtime: each of O(log h) dyadic edge queries uses weighted selection in one lambda tree, one level-ancestor of the forward trie, and one context LCP; all O(log M) amortized. Thus O(log h log M)=O(log² M) amortized time total. Scratch O(log h). There is no general IPM, no run AP primitive, and no quadratic candidate enumeration.

For arbitrary truncated prefix S'=prefix(R_y,L), every prefix run in S' with period p>=1 extends to a maximal p-periodic prefix of R_y; if its length in S' is >=2p and least p, least period cannot decrease on extension (any smaller period would remain a smaller period when restricted). Conversely truncating a prefix run of R_y to min(r,L) preserves least p provided that length is >=2p: otherwise Fine–Wilf with p and smaller q would make the first full period block imprimitive, contradicting least p of the original full run. So obtain exact prefix runs of S' simply by clipping and discarding. Reversing gives suffix runs of a current downward path fragment ending at y.

## 4. Dynamic maximal runs on the trie

When a new leaf y is inserted under x, enumerate all prefix runs [1,r,p] of R_y using Sections 1–3. They correspond exactly to maximal trie runs ending at y: reverse them, obtaining endpoints (u,y) with u the forward ancestor at distance r; maximality toward the root was ensured in R_y, and there is no further child beyond y. Store the triple (u,y,p).

Every old run that loses maximality under this insertion ended at x and is extended by the edge x->y. For each new run with r-1>=2p, remove the corresponding old triple (u,x,p). Truncation retains least period p by the primitive-block argument above and retains upper/rootward maximality. The label of new edge x->y is its unique possible periodic continuation, and no old child has that label, so the truncated path was an old maximal trie run. If r-1<2p, there is no prior repeating truncation. Conversely any destroyed run must be extended to y and is obtained this way. Other run triples unchanged.

Deletion of a leaf y with parent x is the exact inverse. Enumerate y's suffix runs before deleting its contexts and lambda edges; remove them, and if r-1>=2p add their truncated triples (u,x,p), now unextendable by the removed child label. The trie property makes extension deterministic even with branching elsewhere.

The verified list has O(log h) distinct periods by the dyadic lemma itself, so there are O(log h) changed triples. Store all current runs in an ordered dictionary by endpoint IDs and p; update exact global count, optional multiset of run lengths/exponents, and report the changed triples. The number of actual trie runs <M by Sugahara et al. Theorem5, giving linear space. Initialize from root by leaf-by-leaf insertion if desired. All updates (context order, both nearest-smaller trees, edge candidate checks, run insertions/deletions) take O(log² M) deterministic amortized time and O(M) words. No O(M polylog) positional range index needed.

## 5. Human-view connection

The reverse context order already provides SAM states (equal endpoint supports) and AC failure/output (marked prefix ancestors). Instead of building another complicated string structure for runs, look at the first smaller reversed suffix on each original trie path. This is a second parent tree over the SAME contexts. The edge length equals a Lyndon prefix length. One run period corresponds to an edge of the record-minimum chain containing its own numeric period coordinate. Because every such edge covers a dyadic endpoint near that coordinate, ask only logarithmically many weighted-ancestor queries; a single equality/LCP verifies each. This is an exact new bridge between the ordered context backend, Lyndon next-smaller structure, and primitive repetitions. It is stronger and simpler than merely explaining that existing runs theorems use suffix arrays.

Scope: arbitrary labelled-leaf edits of a forward trie, including append/delete-last of a single string. A central edit to a longer string/trie changes many contexts and lambda edges, so the same update bound does not follow. For a general static string, one can initialize forward/reverse context indices and use the same dyadic chain lemma for per-fragment prefix/suffix run queries; no faster-than-static-linear whole-string runs claim.
