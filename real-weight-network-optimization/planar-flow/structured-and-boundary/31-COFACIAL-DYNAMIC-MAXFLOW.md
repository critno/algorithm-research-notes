# Dynamic exact real-capacity max-flow values for cofacial boundary updates

## Results

Let a fixed directed plane host of size \(N\) have one designated face \(F\). Each primal arc has a finite arbitrary nonnegative real capacity. An operation either changes an individual capacity of an embedded primal arc incident to \(F\), or enables/disables a primal vertex incident to \(F\) (deleting/restoring all of its incident arcs). All other capacities are immutable. Zero capacity can be used as an arc deletion; reinstating any finite capacity restores it.

**Theorem A.** For fixed distinct source and sink \(s,t\) incident to \(F\), the exact maximum flow **value** admits a deterministic online data structure with \(\widetilde O(N)\) preprocessing and space, polylogarithmic amortized update time, and \(O(1)\) query time. A safe explicit update bound is \(O(\log^5(N+2))\) amortized; using the tighter form of Chan's SOSA 2020 reduction gives \(O(\log^4(N+2))\) amortized given the envelope implementation below. Time does not depend on numerical capacity magnitudes or integrality.

**Theorem B (tradeoff for arbitrary cofacial query pairs).** Let \(K\) be the number of cofacial vertex and nonbridge boundary-arc tokens, \(K=O(N)\). For any \(1\le B\le K\), deterministic preprocessing/space \(\widetilde O(N+K^2/B)\), amortized update time \(\widetilde O(1+K/B)\), and worst-case query time \(\widetilde O(B+1)\) are achievable. In particular \(B=\lceil\sqrt K\rceil\) balances both event costs at \(\widetilde O(\sqrt K)\), with \(\widetilde O(N+K^{3/2})\) preprocessing and space, which are near-linear when \(K=O(N^{2/3})\).

These are exact scalar-value results, not data structures for explicitly maintaining/outputting the entire primal flow. They are restricted to a fixed face: a chord having endpoints on \(F\) but neither incidence on \(F\) may not have its capacity independently changed, though it is disabled/restored by an allowed endpoint vertex toggle.

The proof upgrades the cofacial online directed reachability construction, 29-COFACIAL-ONLINE-REACHABILITY.md, from Boolean interval matrices to weighted Monge closest-pair structures. For the fixed-pair theorem, the central additional building block is the general reduction from dynamic nearest neighbor to dynamic bichromatic closest pair (Eppstein, DCG 1995; Chan, SOSA 2020, *Dynamic Generalized Closest Pair: Revisiting Eppstein's Technique*, https://tmc.web.engr.illinois.edu/dyn_cp.pdf). The latter explicitly supports arbitrary comparison-ordered distance functions, not just metrics. Standard directed planar cut duality and nonnegative MSSP are also used. Initial targeted literature search did not locate this precise restricted exact dynamic directed maxflow model/result explicitly; general dynamic planar algorithms and approximation results have substantially different update scopes. No exhaustive novelty claim is made.

## 1. Weighted dual token reduction

The embedding conventions, block-cut tree, token locations, repeated-boundary-occurrence treatment, and simple auxiliary token cycle are those in 29, Sections 1–2. Briefly, remove the designated face's outer dual node, put a single vertex token \(p_v\) in the dual face for each cofacial primal vertex \(v\), and put a boundary-arc token \(p_e\) by subdividing the outside-incident dual edge for each nonbridge primal boundary arc \(e\). Each token \(p\) has a set \(I(p)\) of incident inner dual faces (all inner faces incident to \(v\), or the single other face of \(e\)). All tokens have a fixed cyclic order according to selected former outer-dual incidences. Even an arbitrary-degree cofacial vertex is represented by one token.

For each original geometric arc \(e\), with primal left and right faces \(L_e,R_e\), use two *directed* dual darts: \(L_e\to R_e\) of length zero and \(R_e\to L_e\) of length \(c(e)\). This is the directed cut-length encoding. It may be implemented using parallel opposite darts in the geometric dual embedding. All arcs between inner faces have fixed lengths in the initial graph, because every independent capacity update is on a primal arc incident to \(F\). Call this static inner-dual digraph \(D\).

For distinct tokens \(p,q\), define the static distance
\[
 D_{pq}=\min_{f\in I(p),\,g\in I(q)} \operatorname{dist}_D(f,g).
\]
The minimum may be \(+\infty\), with zero-length f=g allowed. This distance is for a path between tokens using no internal token.

For a query \(s,t\), add a directed artificial primal arc \(a=t\to s\) inside \(F\), using their chosen corner occurrences. Its left and right faces are \(L,R\); the token circle is partitioned into the clockwise face-walk interval \(I\) from \(s\) to \(t\) (with designated face on the left) and its complement, with the endpoint tokens assigned arbitrarily since physical active endpoints are not deletion tokens. These sides correspond to \(L\) and \(R\) respectively.

### Dual minimum-cut equality

The min \(s\)-\(t\) directed cut capacity equals the shortest dual return-path length from \(R\) to \(L\) avoiding \(a^*\), with the above directed costs. This is the standard cofacial planar mincut duality (the direction convention here ensures that a zero-cost return is the obstruction to \(s\leadsto t\) from 29).

For completeness, take any primal cut \(S\) containing \(s\) but not \(t\). Orient the boundary dual edges consistently around \(S\), so the artificial entering arc \(a\) contributes its left-to-right dual dart, and every cut-crossing primal arc leaving \(S\) contributes its capacity, whereas every one entering \(S\) contributes zero. The oriented boundary is an Eulerian dual subgraph and decomposes into directed circuits. A circuit containing \(a^*\), minus that dart, supplies a return walk of cost at most the total outgoing cut capacity. Conversely, append \(a^*\) to a simple directed return path. The resulting embedded directed dual cycle is the geometric boundary of a primal cut separating \(s,t\); its length counts the capacity of exactly the outward primal crossings in the chosen orientation. Thus both optima coincide. A dual loop of \(a^*\) corresponds to zero capacity/no undirected primal connection.

### Articulations, bridges and repeated corners

Maintain inactive-vertex marks on the block-cut tree as in 29. If one of these marks separates \(s,t\) (or is a query endpoint), return zero immediately. As proved in 29 Lemma 1, any inactive cofacial vertex with occurrences on both split outside faces would separately disconnect \(s,t\) in the fully active undirected host, and therefore is caught by this gate. Otherwise every inactive cofacial vertex has all incidences of the old designated face on one split side, so its one token is correctly assigned by the selected occurrence. Active vertex tokens are unused, irrespective of repeated appearances.

A primal bridge that separates \(s,t\) gives a direct dual connection between \(R\) and \(L\). Its contribution to the minimum is its current capacity if it is traversable in the primal \(s\)-to-\(t\) direction, or zero if its orientation is wrong. A nonseparating bridge remains a dual loop on one side and is irrelevant. Take the minimum \(C_{\mathrm{bridge}}\) of these separating-bridge bounds, \(+\infty\) if none. The block-cut tree can maintain this minimum along ordered query paths using a heavy-light path query with separate upward/downward capacities; nonbridge block incidence edges have value \(+\infty\). For a bridge \(u\to v\), on tree path \(u\to B\to v\) encode its capacity on the permitted direction (e.g. both incidences), and zero in the reverse direction. Arc capacity updates change a constant number of tree entries. For fixed \(s,t\), precompute the separating bridges and maintain their relevant capacities in one multiset, and the number of inactive separating articulation vertices in one counter, giving constant-time readout.

### Source/target token prices

For every token let \(A_p,B_p\) be its current departure/arrival cost, possibly \(+\infty\).

- For a nonbridge boundary arc \(e\), \(A_{p_e}=0,B_{p_e}=c(e)\) if its primal left face is the designated face; otherwise \(A_{p_e}=c(e),B_{p_e}=0\). These are precisely the costs of traveling from the outside dual face into the inner face and back. When \(e\) is deleted/zeroed both costs are zero.
- For a vertex token, if the primal vertex is disabled, \(A_{p_v}=B_{p_v}=0\); otherwise both are \(+\infty\). Its incidence star is the zero-length contraction of all the incident dual faces into its chosen outside side.

Fix a query and handle its inactive-separator gate. Then
\[
 \operatorname{maxflow}(s,t)=
 \min\left\{C_{\mathrm{bridge}},
 \min_{p\in\overline I,\,q\in I}(A_p+D_{pq}+B_q)\right\}.
 \tag{1}
\]
Here \(I\) and \(\overline I\) are the left and right token sides.

To prove the second term exact among return paths not using a direct bridge, use the contraction argument of 29, now tracking path lengths. An inactive cofacial vertex may be processed by deleting all primal incident arcs, which contracts the corresponding dual edges; this merges all its incident faces into the outside component associated with that vertex's side. A deleted boundary edge similarly merges its other face into the side. Every affected inner face lies in one of the two outside contraction components; there are no other contraction components. If the components overlap, some inner face is common to both declared deletion incidence unions, and the corresponding two tokens give a zero second term via \(D_{pq}=0\). A separating inactive articulation was already handled.

Otherwise take a shortest simple dual return path \(R\to L\). It either is a direct bridge dart, or leaves \(R\) via a weighted surviving boundary dart or an inner-face representative already merged into \(R\). It enters \(L\) analogously. The initial step supplies exactly the departure cost of an arc token, or the zero departure of a deletion token; the last step supplies the analogous arrival cost. Between these endpoints there is a path of uncontracted original inner faces/arcs, since all dual contractions were into \(R\) or \(L\), and the simple return path avoids those sides internally. This yields a token route in the second term of (1) of cost no larger than the return path.

Conversely, any static inner-dual path between the incident faces of two eligible side tokens maps to a walk in the actual dual quotient, with weight no larger than its original cost: all internal retained arcs have unchanged lengths or become contracted loops, and there is no independent update of an inner-dual capacity. A departure/arrival token provides its respective surviving boundary dart or identifies the face with that split outside side. If a boundary edge was implicitly removed by one of its endpoints being inactive, but its own separately stored capacity remains positive, using that token still gives a sound upper bound, since its dart is contracted (length zero) and the deletion vertex token already supplies the zero-cost alternative needed for completeness. Thus the actual shortest return is no more than the token-route expression. Equality in (1) follows. It is harmless to store a boundary arc with zero capacity rather than contract it, as both dual directions then have zero length.

Finally invoke max-flow/min-cut for finite nonnegative real capacities. Only values are maintained.

## 2. Static weighted Monge matrices, with a finite lexicographic penalty

Use the static token graph of 29, but retain both directions and the above fixed nonnegative real capacities in the inner dual. Give each token incidence arc leaving a token a common first-coordinate penalty of one; inner-to-token arcs have no penalty. Let all inner-dual arcs have their fixed lengths as the second coordinate. An auxiliary directed boundary cycle and any extra reverse/connectivity darts get first-coordinate penalty three and second coordinate zero. This forces finite distances between every pair of distinct tokens and keeps them on a single simple face.

The following scalar implementation avoids relying on an unusual MSSP model for lexicographic lengths. Let \(W\) be the sum of all fixed positive inner-dual lengths, and set \(Z=2W+1\). Encode a token-departure dart with length \(Z\), auxiliary/dummy dart with \(3Z\), and inner dart with its actual length. Every shortest path can be chosen simple, with second-coordinate cost at most \(W\). Its scalar distance therefore has unique representation
\[
 d(p,q)=Z\,h_{pq}+\ell_{pq},\qquad h_{pq}\in\mathbb Z_{\ge1},\quad 0\le\ell_{pq}\le W .
\]
The integer \(h_{pq}=O(N)\) can be obtained by binary searching the multiples of \(Z\); no arbitrary-real floor operation is assumed. Between distinct tokens, \(h_{pq}=1\) exactly when \(D_{pq}<+\infty\), and then \(\ell_{pq}=D_{pq}\). Indeed exactly one token-departure penalty forbids other tokens internally, and no dummy dart can be used.

For two disjoint contiguous ranges of the token order, reverse one coordinate order to obtain a standard Monge matrix of scalar augmented distances. This is the ordinary alternating-path intersection argument from 29. The matrix of lexicographic pairs
\[
 M_{pq}=(h_{pq},\ell_{pq})
\]
is also Monge over the ordered pair group: each side of a four-entry Monge comparison adds at most \(2W\) in the second coordinate; since \(Z>2W\), the sign of the scalar comparison agrees with lexicographic sign. A dynamic finite row/column price is added only to the second coordinate. Monge inequalities remain valid because all additive row and column terms cancel in a four-entry comparison.

For a given cross pair, minimize
\[
 M_{pq}+(0,A_p+B_q)
\]
lexicographically, excluding rows/columns whose price is infinite. If the first coordinate of the resulting minimum is one, the second is exactly the required token-route minimum for that cross pair. If it is greater than one, or if no pair exists, the required answer is \(+\infty\). Because this validity test uses the lexicographic first coordinate, the fixed static penalty \(Z\) cannot be overwhelmed by later arbitrarily large real boundary capacities. All arithmetic is addition, comparison, or multiplication by an \(O(N)\)-sized integer in the binary search, not magnitude-dependent scaling.

A single static planar MSSP data structure supplies on-demand scalar distance entries in \(O(\log(N+2))\) time, and decoding the pair takes at most that much additional time. All the matrix data structures share this oracle.

## 3. Fully dynamic weighted nearest neighbor in a Monge matrix

Fix any oriented cross matrix \(M\) with \(r\) possible row coordinates and \(c\) possible column coordinates, each in an immutable ordered universe. At most one finite-weight point per coordinate is active on either side. We first maintain a variable subset of weighted columns, answering for a supplied row index \(i\) the nearest column
\[
 \min_{j\text{ present}}\{M_{ij}+(0,B_j)\}.
\]
The symmetric structure maintains weighted rows and answers column queries.

Use a leaf-oriented balanced binary search tree of present columns, keyed by their original indices. Leaves store the current column price. Every internal node represents two disjoint ordered column subsets (all left-child indices precede all right-child indices); it stores a single breakpoint in the full row-index universe telling which child has the smaller weighted value. This is sufficient to evaluate its minimum at a specified row by following one child at every level until a leaf, then evaluating one matrix entry.

Why is there just one breakpoint? Write \(f_L(i)\) and \(f_R(i)\) for the respective child minima. The standard Monge inequality (after reversing a coordinate once when building this instance) means that for any \(j<k\) and \(i<i'\),
\[
 M_{ij}-M_{ik}\ \le\ M_{i'j}-M_{i'k}
\]
in lexicographic ordered-group comparison. Add fixed column weights. Choosing the minimizing left column at \(i'\) and the minimizing right column at \(i\) proves
\[
 f_L(i)-f_R(i)\le f_L(i')-f_R(i').
\]
Therefore there is a single threshold where the winner switches from left to right. One may consistently favor the earlier column at ties. The breakpoint is found by binary search on the full static row coordinate interval, using evaluations of the two child envelopes.

A nearest query costs \(O(\log N)\): tree descent plus one matrix evaluation. A breakpoint merge costs \(O(\log^2 N)\), by \(O(\log N)\) evaluations each costing \(O(\log N)\). An insertion/deletion/price replacement changes or rotates \(O(\log N)\) balanced tree nodes, whose breakpoints are recomputed bottom-up. This gives \(O(\log^3 N)\) worst-case update time. A structure with \(m\) actual present points has \(O(m)\) dynamic space and can be built from scratch in \(O(m\log^2 N)\) time by sorting and bottom-up construction. The fixed \(N\) is just the domain/entry-oracle bound; the structure does not allocate a full universe-sized array for a small subset. This fact is necessary when using a general nearest-neighbor-to-closest-pair reduction that constructs many small subset structures.

We can also answer a nearest query restricted to an arbitrary contiguous column interval: find its \(O(\log N)\) canonical balanced-tree subtrees and take their individual envelope minima. This costs \(O(\log^2 N)\). The same holds for a row interval with the symmetric structure.

## 4. Fixed cofacial pair via dynamic generalized closest pair

For fixed \(s,t\), both token sides in (1) are fixed. They are disjoint consecutive cyclic intervals, so the static augmented distances between them are represented by one rectangular Monge matrix (appropriate coordinate reversal). Retain weighted points exactly for the finite-price departure tokens on the right and arrival tokens on the left. Define their pair distance to be the lexicographically ordered value \(M_{pq}+(0,A_p+B_q)\). If the closest-pair reduction desires distinct distances, append a last lexicographic coordinate encoding the pair indices, for instance \(i+Ki'\) with \(K\) larger than either coordinate universe. This tie is a sum of row/column terms and does not change the Monge property or any reported minimum value.

The two dynamic nearest-neighbor structures in Section 3 meet the hypotheses of the generic Eppstein/Chan dynamic bichromatic closest pair reduction. The distance need not be a metric; the reductions use only pair comparisons and nearest-neighbor calls. Chan's SOSA 2020 abstract setting and Section 1 explicitly allow arbitrary functions on two dynamic sets. His stated bounds for nearest query time \(Q_0(n)\), construction \(P_0(n)\), deletion \(D_0(n)\), space \(S_0(n)\), are

- \(O(Q_0\log n+(P_0/n)\log n)\) amortized insertion;
- \(O(Q_0\log^2n+(P_0/n)\log^2n+D_0\log n)\) amortized deletion;
- \(O(S_0(n))\) space and \(O(nQ_0(n)+P_0(n))\) initial construction.

Substituting Section 3's \(Q_0=O(\log N)\), \(P_0(m)=O(m\log^2N)\), \(D_0=O(\log^3N)\) yields \(O(\log^4N)\) amortized time, with near-linear initialization and space. The earlier Eppstein reduction's logarithmic-squared overhead gives the weaker but still valid \(O(\log^5N)\) estimate. All nearest structures are sparse in the actual subset size and share the same immutable MSSP entry oracle, so their construction does not replicate the large planar graph.

Changing one primal boundary capacity replaces a constant number of weighted points. Toggling a primal boundary vertex inserts/deletes its one corresponding weighted point on the appropriate fixed side, or changes the fixed-pair inactive-separator counter if it is an articulation separating \(s,t\). An arc bridge capacity modifies only the fixed-pair bridge multiset. A fixed query terminal's activity also updates the immediate-zero flag. No high-degree incident arcs are scanned.

Read the maintained closest pair if its penalty coordinate is one; otherwise its contribution is \(+\infty\). Compare to the bridge multiset minimum and the inactive-separator flag as in (1). The scalar output is constant time. This proves Theorem A.

## 5. Arbitrary cofacial query pairs: near-linear tradeoff

Let \(K\) be total token count. Partition the immutable cyclic order (in any linearization) into \(P=\lceil K/B\rceil\) contiguous blocks each of at most \(B\) tokens. For any ordered pair of distinct blocks, its fixed augmented distance matrix is Monge after the appropriate coordinate reversal. Maintain one dynamic weighted bichromatic closest pair structure from Section 4 across the departure points of its source block and the arrival points of its target block. The two color point instances and static matrix oracle are shared conceptually; each closest-pair structure's own state takes \(\widetilde O(B)\) space. The complete collection thus needs \(\widetilde O(K^2/B+K)\) space and compilation time. All structures use the one immutable MSSP.

Store their current pair minima in a standard 2D range-minimum segment tree over the \(P\times P\) block-index matrix (diagonal entries set to infinity); it can update one matrix entry in \(O(\log^2(P+2))\) time and answer a contiguous block-index rectangle minimum in that time. Each token's price modification affects at most \(2P\) oriented block-pair structures, so it changes at most that many maintained minima, with \(\widetilde O(P+1)\) amortized work.

Additionally build the ordinary dyadic tree over single tokens used in 29. For every oriented cross matrix between its two children, maintain the two *one-sided* dynamic weighted nearest structures of Section 3 (not a separate bichromatic closest pair). Each token occurs at \(O(\log K)\) dyadic levels, so their total size/construction is \(\widetilde O(K)\) and each token update adds only polylogarithmic work.

Given a single source token \(p\) and an arbitrary cyclic target range \(J\) disjoint from it, its desired cheapest target lies in the opposite-child interval of exactly one ancestor of \(p\). For each of its logarithmically many ancestors, intersect that sibling interval with \(J\), yielding at most two ordinary contiguous subranges. Use the one-sided range nearest query of Section 3 and add \(p\)'s departure price. Minimize over the ancestors. This gives a polylogarithmic single-token-to-range query. The reverse range-to-single-token query is symmetric. Validity still uses the first-coordinate penalty.

Now process an arbitrary cofacial \(s,t\) query: check endpoint/vertex gates, get its bridge path minimum, and form sides \(I,\overline I\). Each side is a union of complete blocks and possibly parts of at most two boundary blocks, since there are only two cyclic cut positions. A pair whose two tokens both lie in complete blocks is covered by a range minimum in the 2D block matrix, using at most four ordinary block-index rectangles. Such blocks on opposite sides must be distinct. Any remaining pair has at least one endpoint in a partial boundary block. Enumerate the \(O(B)\) tokens of those at most two blocks: for an eligible source token on the right query the cheapest target in \(I\); for an eligible target token on the left query the cheapest source in \(\overline I\). This covers all remaining pairs, including ones whose two endpoints are in the same partial block. Each individual query uses the dyadic one-sided structure and costs polylogarithmic time. Compare all candidates lexicographically, discard the outcome if its first coordinate exceeds one, and compare to the bridge minimum.

Thus preprocessing/space is \(\widetilde O(N+K^2/B)\), updates \(\widetilde O(1+K/B)\) amortized, and queries \(\widetilde O(B+1)\) worst-case. This proves Theorem B.

## 6. What remains open in this route

The fixed-pair theorem needs a single unrestricted global Monge closest-pair minimum; the generic nearest-neighbor reduction is enough. It does **not** immediately supply arbitrary subrectangle minima under simultaneous row and column offset updates. Maintaining closest pairs for every dyadic row-range/column-range Cartesian product would need quadratic state and would cause too many updates per modified coordinate. The block tradeoff above avoids inventing an unsupported fully dynamic weighted submatrix-minimum interface.

A near-linear-space, polylogarithmic arbitrary rectangular query/update data structure for a static-entry Monge matrix with arbitrary dynamic separable real row/column offsets would substantially strengthen Theorem B to the polylogarithmic cofacial arbitrary-pair bound of 29. We do not claim that general weighted matrix result here.

The capacity value is exact for all real nonnegative capacities and every supported update, with no dependence on integer bit widths or relative magnitudes. Rational input uses ordinary input-size-dependent arithmetic, while the real-operation count is strongly polynomial. Producing an explicit maximum primal flow may cost linear or more time in its output size, and is not promised by a value oracle.
