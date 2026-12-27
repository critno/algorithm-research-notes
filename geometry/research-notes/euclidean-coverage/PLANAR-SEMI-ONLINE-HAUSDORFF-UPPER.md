# Semi-online planar exact Hausdorff distance in \(N^{3/4+\epsilon}\) time

## Theorem

For any fixed \(\epsilon>0\), let \(P,Q\) be two dynamic multisets of planar sites with arbitrary real coordinates, with total size at most \(N\). In the semi-online model in which each insertion specifies its future deletion position among the operations (or an infinite lifetime), both the directed and symmetric exact Hausdorff distances can be maintained with:

* \(O(N^{1+\eta})\) expected initial preprocessing for an arbitrarily small fixed \(\eta>0\);
* \(O(N\log N)\) space;
* \(O(N^{3/4+\epsilon})\) expected amortized time per operation, if each update is followed by an exact distance query; alternatively constant overhead for reading a cached answer;
* Las Vegas correctness for arbitrary coordinates, including distance ties.

The bound is in the real-RAM model of the underlying semialgebraic partition tree; compute squared distances exactly, and output a pair realizing the value if needed. No numerical binary search, bounded spread, or real-weight approximation is required. Standard operation-count blocks also give an expected amortized update/query tradeoff \(O(N^{1+\eta}/b)\) rebuilding cost per operation, and \(\tilde O(b\sqrt N+b^2)\) expected cost for a separate exact query, for \(1\le b\le\sqrt N\). This is not a fully online arbitrary-deletion theorem, nor an improvement over the best known semi-online exponent.

The phase strategy is classical, appearing explicitly in Timothy Chan, *Semi-Online Maintenance of Geometric Optima and Measures*, SODA 2002 / SIAM J. Comput., Lemma 2.1, https://tmc.web.engr.illinois.edu/dyn.pdf. Its Corollary 3.2 gives the original general planar semi-online \(\tilde O(N^{5/6})\) exact Hausdorff bound. **The exponent 3/4 is already known**: Chan, *Dynamic Geometric Data Structures via Shallow Cuttings*, arXiv:1903.08387, Section 3, last paragraph before Section 4, explicitly notes that using Sharir–Zaban's convex-position simplex range search improves the semi-online exponent to 3/4 and the fully dynamic exponent from Theorem 3.1's 8/9 to 5/6 (https://arxiv.org/pdf/1903.08387). Therefore the theorem here is an alternative, direct planar block-query derivation of the known semi-online exponent, not a new asymptotic bound. Its distinctive implementation is arbitrary-radius disk coverage marking on one partition tree and exact uniform sampling of unmarked sites, avoiding the lifted convex-position query. Chan–Skrepetos's 2017 polylog approximate word-RAM result is a different problem.

## 1. Static primitive: range marking with a uniform zero-depth witness

Given \(M\) static planar points, possibly with multiplicity, use Matoušek–Patáková, *Multilevel Polynomial Partitions and Simplified Range Searching*, https://arxiv.org/abs/1406.3058, Theorems 1.2/1.3 and Section 6. Their single global partition tree decomposes point subsets into disjoint child classes and explicit exceptional points. For arbitrary closed disk membership, preprocessing is \(O(M^{1+\eta})\) expected, the tree uses \(O(M)\) space, and the full range-count traversal costs \(O(\sqrt M\log^C(M+2))\) worst-case; \(\eta>0\) is any sufficiently small fixed constant.

The augmentation is direct. For each node store a lazy coverage tag, the minimum descendant depth (excluding proper ancestor tags), and the number of sites attaining that minimum. A fully enclosed cell receives a signed unit tag; a crossed cell is recursively processed; an exceptional point is processed individually. At a visited partial node, update minima and counts after inspecting its children, as the ordinary range traversal already pays for all child tests. No tag pushes are necessary. For a deterministic traversal, the same disk receives exactly the same disjoint decomposition when inserted and deleted; tags simply count active marks assigned to that node, and so are nonnegative. The root gives the count at depth zero in constant time (zero if its minimum is positive).

To sample a uniform zero-depth point, maintain a balanced binary aggregate tree over the ordinary children (and exceptional-point leaves) of every internal node. Each auxiliary node combines min/count pairs with the operation
\[
 (m_1,c_1)\oplus(m_2,c_2)
 =(\min(m_1,m_2),\,\mathbf{1}_{m_1\le m_2}c_1+
 \mathbf{1}_{m_2\le m_1}c_2).
\]
The number of auxiliary nodes is linear in the number of ordinary child incidences and exceptional points, so total added space is linear. On a partial range traversal, rebuilding this child aggregate tree after scanning all children costs time linear in the number of children, already paid by the traversal. A complete node mark just changes its local tag and minimum; its child aggregate tree is unchanged. The static partition-tree depth is \(O(\log M)\) since every recursive child decreases in size by at least a fixed constant factor after the fixed base threshold.

Pick an integer uniformly among the root's count-at-min when its minimum is zero. Descend through a child aggregate tree by the numbers of minimizing sites represented in its left and right subtrees. At a chosen ordinary child repeat. This finds a uniform zero-depth site in \(O(\log^2(M+2))\) time: each child selection follows a balanced auxiliary tree, and the number of ordinary tree levels is logarithmic. For a node with positive inherited tag no zero-depth witness is needed; at each step choose a child whose minimum attains the parent's minimum minus parent tag. Multiplicity at a coordinate can be sampled as a weight or as distinct occurrence identities.

All arithmetic counters are at most the number of temporary inserted disks and the number of points. Sampling integer ranks uses the usual uniform random bits and rejection sampling, with at most logarithmic expected extra cost per rank choice. These bounds hold for arbitrary disk radii, since the underlying membership predicate is \((x-a)^2+(y-b)^2\le\lambda\), a fixed degree-two inequality in planar coordinates for every nonnegative real \(\lambda\).

After any sequence of temporary insertions, we can delete exactly those disks and restore the tree to its initial zero-mark state. No rebuild or scan of an untouched subtree is required.

## 2. Static block query: large fixed sets plus few exceptional sites

Let \(P_0,Q_0\) be fixed stable sets for the current block, and \(P_1,Q_1\) their current auxiliary sets, with \(|P_1|,|Q_1|\le 2b\). We seek the directed squared value
\[
 H^2 = \max_{p\in P_0\cup P_1}\min_{q\in Q_0\cup Q_1}\|p-q\|^2.
\]
If \(P_0\cup P_1\) is empty, use the natural directed convention \(H=0\); if the target is empty and the source not, \(H=+\infty\). For a nonempty target all site scores considered below are finite.

Build the ordinary static planar nearest-neighbor Voronoi diagram of \(Q_0\), in \(O(N\log N)\) time and linear space (if \(Q_0\) is empty, all queries return \(+\infty\)). Compute for every \(p\in P_0\) its base cap
\[
 w_p = \min_{q\in Q_0}\|p-q\|^2.
\]
The score after adding \(Q_1\) is exactly
\[
 g(p)=\min\bigl(w_p,\min_{q\in Q_1}\|p-q\|^2\bigr).
\]

Sort the points of \(P_0\) by cap (with a fixed tie order, \(+\infty\) allowed). Build a binary segment/range tree over this order. For every canonical subtree \(S\), preprocess its planar point subset into the disk-marking/zero-depth-sampling tree of Section 1. A point belongs to \(O(\log N)\) range-tree subsets, so space is \(O(N\log N)\). The total expected setup time is \(O(N^{1+\eta})\): at depth \(\ell\), the sum of \((1+\eta)\)-powers of class sizes is \(O(N^{1+\eta}2^{-\eta\ell})\), whose geometric series converges for fixed \(\eta>0\).

### 2.1. Count and sample sites above a threshold

Fix a real squared threshold \(\lambda\ge0\). By definition,
\[
 g(p)>\lambda \iff w_p>\lambda
 \quad\text{and}\quad
 \forall q\in Q_1:\ \|p-q\|^2>\lambda.
\]
The cap order gives \(O(\log(N+2))\) disjoint canonical source groups whose union is exactly \(\{p\in P_0:w_p>\lambda\}\). Equal caps are excluded for strict comparison. For each such group, temporarily insert the closed disks with centers in \(Q_1\) and squared radius \(\lambda\) into its marking tree. Its zero-depth sites are precisely the sites in that group whose true score is \(>\lambda\).

Add the zero-depth counts across groups. If the sum is positive, choose one group with probability proportional to its zero-depth count and sample one of its zero-depth vertices via Section 1. The resulting point is uniform over **all** stable source sites with \(g(p)>\lambda\). Delete every temporary disk from each used marking tree before another query. This restores the state exactly.

For \(\lambda<0\), no disk is needed: every finite squared score is nonnegative, so all source sites qualify. Similarly if \(Q_1=\varnothing\), cap order alone answers the query. No square roots are needed to describe the disk inequality at \(\lambda\ge0\).

By disjointness of the groups and concavity of square root,
\[
 \sum_S \sqrt{|S|}\le \sqrt{N\cdot O(\log(N+2))}.
\]
Thus the count and uniform witness operation costs \(\tilde O((1+b)\sqrt N)\), including restoration and sampling. The static tree's complexity applies to each attempted temporary insertion and deletion, with no probabilistic geometric false negatives.

### 2.2. Exact maximum by a finite random-pivot process

We need not enumerate candidate pair distances. Start with \(\lambda=-1\) and repeat:

1. Count and sample uniformly from the stable sites with \(g(p)>\lambda\).
2. If there are none, stop: if \(P_0\) was nonempty, the current \(\lambda\) is exactly \(\max_{p\in P_0} g(p)\). The first iteration cannot be empty in that case.
3. Otherwise, for the sampled site \(p\), read \(w_p\) and scan the at most \(2b\) current points in \(Q_1\) to compute its exact \(g(p)\). Set \(\lambda=g(p)\). Remember \(p\) and a nearest target site if a certificate is desired.

The threshold strictly increases. If there are \(k\) sites above the old threshold, rank them by score with any tie-breaking. A uniform rank is sampled, and at most the sites of strictly larger score remain. Conditional expected remaining count is at most \((k-1)/2\), also with ties. Thus the unconditional expected count after \(t\) rounds is at most \(N2^{-t}\). The probability the process remains nonempty is at most this number, proving \(O(\log(N+2))\) expected total rounds. Every successful round chooses an actual site score and the final empty test is exact, so this is Las Vegas, including real coordinates of arbitrary magnitude.

The initial sentinel \(-1\) is not a candidate and is never returned for a nonempty source. The query returns zero if the maximum happens to be zero, and it uses the empty-target convention before the loop. The sample may have many equal-distance neighbors; any realizing nearest target is valid.

Hence the total expected time for the exact maximum over \(P_0\) is \(\tilde O(b\sqrt N)\).

### 2.3. Include exceptional red sites

For every current \(p\in P_1\), compute its nearest distance to \(Q_0\) using the fixed Voronoi diagram and scan \(Q_1\) for its nearest distance there. This costs \(O(b\log(N+2)+b^2)\). Combining the largest of these scores with the result over \(P_0\) gives the exact directed Hausdorff value. For \(b\le\sqrt N\), \(b^2\le b\sqrt N\), and so the total block-query time remains \(\tilde O(b\sqrt N)\).

For the symmetric value, construct the cap/tree preprocessing in the opposite direction as well (one more fixed nearest-neighbor structure and one more family of marking trees). Compute both directed values and take the larger. This is only a constant-factor cost and keeps the same asymptotic bounds.

## 3. Semi-online phases

Fix the phase length \(b\). At the start of a phase, take from each current color the points guaranteed to remain active throughout the next \(b\) operations. These form its corresponding \(P_0\) or \(Q_0\). The remaining present points will be deleted within that phase; there are at most \(b\) in total, because at most \(b\) individual update operations occur. Place these in the corresponding auxiliary list and put every newly inserted point in its auxiliary list until the next rebuild. Each auxiliary list has at most \(2b\) points at all times. Deletions during the phase affect only auxiliary lists, never the preprocessed stable sets.

This is where the known deletion operation position is essential. Just declaring all current points stable in the fully online model is invalid: deletion of one old site may raise the base cap of arbitrarily many source sites. If the exact future deletion index is expressed as a time rather than an operation position, use Chan's equivalent scheme of putting the \(b\) sites with earliest scheduled deletion into the auxiliary lists for the phase.

If there can be a variable number of queries between updates, count only updates when defining a phase and use deletion positions in that update sequence; or count all operations, which only strengthens the upper bound on the number of dirty sites. Point identities distinguish multiplicity or reinsertions.

Rebuilding cap data and both directed marking-tree families takes \(O(N^{1+\eta})\) expected. Over a sequence of operations after initial setup, the average rebuilding cost is \(O(N^{1+\eta}/b)\), plus \(O(\log N)\) or constant list maintenance; exact query after each update takes expected \(\tilde O(b\sqrt N+b^2)\). Space is \(O(N\log N)\), with old phase structures freed before or after allocating the new structure (a constant number of phases retained). With a known size upper bound \(N\), choose \(b=\lceil N^{1/4}\rceil\), so
\[
 \frac{N^{1+\eta}}{b}+\tilde O(b\sqrt N+b^2)
 =O(N^{3/4+\eta}+\tilde O(N^{3/4})).
\]
Choosing \(\eta<\epsilon\) absorbs all fixed logarithmic factors into \(O(N^{3/4+\epsilon})\). The usual doubling and halving may maintain an upper bound if not supplied; rebuild when current total cardinality leaves a fixed constant-factor window, using its \( \Omega(N) \) update spacing to amortize the extra rebuild. The number of random choices is finite in expectation on each fixed input, and a new independent pivot sequence may be used for every distance query.

We state expected amortized bounds rather than a new worst-case deamortization of the randomized partition construction. A cached exact distance can be returned at constant cost when an update already includes recomputation. Under fixed size and block parameters, the separate update/rebuild and query expressions above are explicit.

## 4. Limits and related lower bounds

An earlier independent reduction in PLANAR-EXACT-HAUSDORFF-LOWER.md shows an \(\Omega(N^{1/2-o(1)})\) simultaneous update/query conditional lower bound (ordinary OMv) even with one color fixed, polynomially bounded integer coordinates, and semi-online lifetimes. The new upper bound leaves a \(1/2\) versus \(3/4\) exponent gap. The planar fixed-radius discrete coverage count problem already has a distinct square-root upper/lower pair. It is simpler because its radius does not have to change at each exact-distance query.

The randomized method uses exact uniform selection of a surviving source point, **not** approximation of distances. The standard static semialgebraic tree is the geometric foundation, while the older phase strategy and the exact random rank trick are standard algorithmic ideas. This note's alternative construction concerns the bundled \(b\sqrt N\) block-query guarantee for exact Euclidean Hausdorff distance. It does not establish a fully dynamic bound with unknown blue deletion times, and no priority claim beyond the focused literature check is made.
