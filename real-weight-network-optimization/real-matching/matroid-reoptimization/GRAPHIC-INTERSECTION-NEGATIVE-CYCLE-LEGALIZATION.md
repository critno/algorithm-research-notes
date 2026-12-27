# Fast exact verification and one improving exchange for weighted graphic matroid intersection

## Theorems and scope

1. **A general negative-cycle legalization lemma.** For two matroids on the same ground set, a common basis B, arbitrary real element profits, and any simple negative alternating cycle of length 2k in the usual weighted exchange graph at B, there is a procedure producing a legal strictly improving simultaneous exchange supported entirely on that cycle's vertices. It uses O(k) row eliminations/proper chord shortcuts and queries of the form "find any alternative exchange neighbor among an active subset." It uses only ordinary matroid exchange support, not matrix entries or a minimum mean cycle oracle.

2. **Graphic implementation.** For two explicitly represented graphic matroids, given the common basis B and such a negative cycle, the procedure takes O((m+n)+k log^2(n+2)) time with straightforward fixed-tree path structures, where m is the ground-set size and n is the total number of nonisolated input graph vertices. After preprocessing the two basis forests' DFS orders/LCA, it can use virtual trees and cost O(k log^2(k+2)+k log(n+2)) additional operations. The same applies to fixed-cardinality common independent sets by truncation, and unrestricted-cardinality weighted common independent sets by adding zero-profit dummy edges.

3. **Optimality verification/improvement.** For two graphic matroids supplied with a feasible common basis (or common independent set under the appropriate objective), the following Las Vegas real-weight algorithm runs in N^{1+o(1)} time, with high probability, N=m+n: either certifies global optimality and returns a Frank weight split, or returns a strictly better feasible common basis/set. This uses the July 2026 real negative-weight SSSP/negative-cycle detection result of Hair, Li, Li and Zhang, *Bellman-Ford in Almost-Linear Time* (https://arxiv.org/abs/2607.19346), on a static sparse compression of the exchange graph. An explicit negative-cycle witness can be recovered using only decision calls and one negative-cycle-free shortest-path call; no assumption on expansion length of the HLLZ shortcut witnesses is needed.

These are **one** improvement or verification results. No bound on the total number of arbitrary cycle-canceling iterations for arbitrary real profits is claimed. In particular this is not a general near-linear optimization algorithm. Weight splitting and the negative-exchange-cycle criterion are classical matroid intersection theory (Frank 1981, *A weighted matroid intersection algorithm*, Journal of Algorithms 2(4), 328--336); the point here is the local legalization of an arbitrary negative cycle and its sparse graphic implementation.

## 1. Exchange graph and sign convention

Let E be the ground set, B a common basis of M1,M2. We maximize total real profit w. For f in B and e outside B:

* put f -> e if B-f+e is a basis of M1, of length w(f)-w(e);
* put e -> f if B-f+e is a basis of M2, of length zero.

The cycle may alternate with different selected pairings on the two sides. A directed alternating cycle C has length

    W(C) = sum_{f in C cap B} w(f) - sum_{e in C outside B} w(e).

This is minus the gain if its vertex-set exchange is legal. An arbitrary negative cycle need not be legal. We will shorten it until it is legal, preserving W<0.

For each side the alternating cycle gives a perfect matching between the k selected in-basis vertices F and k outside vertices P. In M1 the cycle edge f->e pairs row f with column e. In M2 the cycle edge e->f pairs row e with column f (transpose of the usual basis-exchange matrix). These pairings can change when making a shortcut.

Give each cycle vertex the scalar contribution

    gamma(f)=w(f) for f in B, gamma(e)=-w(e) otherwise.

Thus W(C)=sum gamma over cycle vertices, independent of which cycle arcs are used.

## 2. The minimum-prefix chord lemma

Choose a linearization of C starting with any in-basis vertex. It is

    f1, e1, f2, e2, ..., fk, ek

with f_i->e_i on side M1 and e_i->f_{i+1} on side M2 (indices cyclic). Let P(v) be the sum of gamma from the first vertex through v inclusive. Define A_i=P(f_i) for M1 rows; define A_i=P(e_i) for M2 rows. The order of the pairs in each side is the order of the corresponding row vertices in this linearization.

Take a non-diagonal M1 chord f_i->e_j. Replace the original clockwise segment from f_i through e_j by this chord, keeping the complementary clockwise segment from e_j back to f_i. This is a shorter valid directed alternating simple cycle, because the chord is legal in the *fixed* exchange graph and its endpoints have opposite parity. Its weight is exactly

    A_i - A_j + W * [j >= i].                         (1)

Indeed its retained vertices start at e_j, whose previous vertex is f_j, and end at f_i. If this interval wraps around the linearization, add W. The diagonal case j=i would give the old cycle W and is excluded.

For M2 a chord e_i->f_{j+1} targets the column paired with row e_j. The retained interval begins at f_{j+1}, immediately after e_j, and ends at e_i. The same formula (1), now with A_i=P(e_i), holds. For j=k and target f_1 the displayed wrap convention still works: P(e_k)=W, and adding W exactly converts the prefix reference at the linearization's cut. Thus there is no exception at wraparound.

Fix an arbitrary nonempty collection of row-column pairs on one side, and choose its row i with minimum A_i, breaking ties by EARLIEST row in the linearization. For any other column j in that same collection:

* if j<i, A_j>A_i (earliest tie break), so (1) is negative;
* if j>i, A_j>=A_i and W<0, so (1) is again negative.

Hence **every** non-diagonal legal exchange from this selected row to another column in the collection is a negative proper shortcut. We need not minimize chord weight, test an improving mean, or know a matroid dependency circuit.

All quantities are real sums and comparisons. Ties of profits or prefix sums are resolved by the prescribed earliest-row rule, not numerical perturbation.

## 3. Two elimination states

For each side independently, maintain the subset of its live row-column pairs not yet eliminated; initially all pairs are live and uneliminated. Elimination is a logical flag only: it does NOT delete the corresponding vertices from the alternating cycle.

While a side has an uneliminated pair:
1. Choose the uneliminated row minimizing the corresponding A_i, with earliest tie rule.
2. Search for any legal exchange arc from it to the column of another UNELIMINATED pair on that side. Exclude precisely its currently paired diagonal column.
3. If there is no such arc, mark this pair eliminated on this side. Record its time in the side's elimination order.
4. Otherwise shortcut the cycle with the found chord. Section 2 proves the kept cycle remains strictly negative. Delete all removed cycle vertices and the associated flags. Update the two current pairings as below.

The two sides may be processed in any interleaving; in particular finish eliminations of side 1 until a shortcut or all its rows are eliminated, then side 2. Stop when no uneliminated pairs remain on either side. There is always a nonempty cycle: a proper chord removes at least one pair but retains the two chord endpoints and the opposite-side closing path.

**Persistence of elimination.** On a shortcut using an M1 chord f_i->e_j, the old endpoints' two M1 pairs are uneliminated by step 2. They become one uneliminated pair (f_i,e_j), while e_i and f_j are removed. Every other removed M1 pair loses both vertices. Every surviving eliminated M1 pair is unchanged. In M2, because the shortcut starts at an M2 column and ends at an M2 row, it deletes only complete M2 pairs; their surviving pairings are unchanged. The symmetric statement holds for a side-2 shortcut. Thus an eliminated pair either disappears in its entirety or survives with its pairing unchanged. Every surviving uneliminated column was already uneliminated before the shortcut, even if its paired row changes. A row eliminated earlier had no exchange arc to any other then-uneliminated column, and therefore still has none to any surviving uneliminated column. The fixed exchange support graph is never recomputed/pivoted during this legalization procedure.

Each elimination decreases total uneliminated pair count by one. Each shortcut also decreases this count on its own side (two uneliminated pairs become one); it may delete more pairs from either side. No operation increases the count. Starting from 2k, there are O(k) operations in total.

At termination, order each side's surviving pairs by their original elimination times. The row of a surviving pair has no legal exchange arc to the column of a pair eliminated later: that latter column survived continuously and was uneliminated when the former row was eliminated. The diagonal arc remains legal. Thus the exchange support matrix in this order is triangular with nonzero diagonal, in the appropriate transpose convention on side 2.

## 4. Why this triangular condition gives a true simultaneous exchange

The following elementary statement holds for ANY matroid, without representability. Let B be a basis, F={f1,...,fk} subset B, P={e1,...,ek} disjoint from B. Suppose B-fi+ei is a basis for every i and B-fi+ej is not a basis whenever j>i. Then B-F+P is a basis.

Proof by induction. The set cl(B-f1) is a rank-(r-1) hyperplane H. Since f1 has no exchange arc to any ej with j>1, each such ej belongs to H. The paired e1 lies outside H. In the restriction to H, B-f1 is a basis; for the remaining rows and columns, a one-element exchange is a basis of this restriction exactly when the corresponding original exchange with f1 retained is a basis. Thus the stated absence of higher-index arcs and the diagonal exchanges remain true. By induction B-F+{e2,...,ek} spans the rank-(r-1) hyperplane H, and adding e1 outside H completes a basis. The empty case is immediate.

For side 1 apply this statement directly to the elimination order. Side 2 has the transpose row/column convention (row outside e, column inside f). The triangular matrix becomes the opposite triangle after transpose, so reverse the elimination order and apply the same statement. Both matroids accept the final common exchange. Its gain is -W(C_final)>0 by construction. No use is made of a possibly invalid original negative cycle.

## 5. Data structures for two graphic matroids

In a graphic matroid basis forest B, an outside edge e has a unique fundamental path (between its endpoints in the basis tree). Exchanging e for a basis edge f is legal exactly when f lies on that path. This criterion handles parallel edges; a loop has empty path and no support.

Maintain the alternating cycle in an implicit balanced sequence tree (AVL/splay or a randomized treap). Each vertex stores gamma and two flags, one for the uneliminated rows in side 1 (basis vertices) and one for side 2 (outside vertices). A subtree stores:

* its total gamma sum;
* the minimum gamma-prefix sum ending at a flagged vertex, separately for both flags, with leftmost tie and the achieving vertex;
* its sequence size.

These summaries combine in constant time: a prefix ending in the right child gets the sum of everything to its left. Point flag changes, splitting and concatenating sequences, extracting the minimum, and locating neighbors cost O(log(k+2)) amortized (deterministic balanced sequence tree is sufficient). A shortcut deletes one cyclic interval of internal vertices by splitting/concatenating; if the linearization begins inside the removed segment or with an outside vertex, rotate to a surviving basis vertex by one more split/concat. Enumerate deleted vertices to clear their support records. Each vertex is physically removed at most once. Prefix sums do not require range updates, even after repeated large shortcuts or wraparound.

The exchange support is static throughout, on the ORIGINAL basis forests, not the temporary vertex-set exchanges.

* **M1 row f:** need an uneliminated outside column e whose fundamental path in G1 contains f, except its current paired e. Preprocess the basis forest with heavy-light decomposition and a segment tree over tree-edge positions on each heavy chain. Each outside edge's path is a disjoint union of O(log^2(n+2)) canonical interval blocks; insert that edge ID into a doubly linked list of each such block. Maintain lists only for outside columns of uneliminated M1 pairs. On permanent deactivation of a column (elimination or deletion), unlink its stored handles in O(log^2(n+2)) time. Point-stab f by visiting O(log(n+2)) ancestor blocks in its chain's segment tree. Any covering path has exactly one of its canonical blocks containing f. Inspect the first one or two IDs in each list; if the first equals the forbidden diagonal, the second, if present, is a legal alternative. If none of the lists contains a different ID, no alternative exists. The old and new paired column IDs are obtained from the sequence neighbors when the query runs; there is no need to reinsert a still active column just because it changes mate.

* **M2 row e:** need an uneliminated basis column f on its fundamental path in G2, except its current paired f. Maintain tree-edge active flags in a heavy-light segment tree storing the first two distinct active IDs (or a count and two selection queries). A path query returns any active ID on P(e) other than the excluded one, in O(log^2(n+2)). Deactivation is a point update. Here a paired basis column stays active exactly while its M2 pair is uneliminated.

Each shortcut on its own side keeps the two uneliminated endpoint roles as one new pair, with their existing active flags. Its deleted vertices leave both sides' structures. On the other side all removed pairs are complete. Each row/column activation flag can change from true to false at most once; no reactivation is needed. Every row query is paid by an elimination or shortcut, and there are O(k) of these. The support structures use only the k outside vertices of the supplied cycle and, if desired, only the k basis vertices in that cycle. Thus preprocessing the original forests costs O(m+n) and the rest O(k log^2(n+2)) time and O(k log^2(n+2)+m+n) space (with the straightforward HLD canonical-block lists). A virtual-tree refinement removes the ambient logarithms from the small-cycle work: in each original basis tree take the endpoints of all cycle outside edges and both endpoints of every marked cycle basis edge; construct the O(k)-vertex virtual tree by Euler order/LCA. Every marked original tree edge survives as its own virtual-tree edge (both consecutive endpoints were retained), and membership of marked edges on relevant fundamental paths is preserved. Compress other segments and run the same support structures on the resulting O(k)-size forest. Construction uses O(k log(k+2)+k log(n+2)) time after usual DFS/LCA preprocessing.

The abstract procedure uses O(k) support-neighbor queries and monotone active-set deletions for any matroid whose fixed exchange supports admit those operations. The triangular proof is combinatorial, so representability is not needed even in fixed-cardinality truncations.

## 6. Truncations and dummy padding

If the supplied common independent set has size r below the matroid ranks, replace both matroids by their rank-r truncations. It is now a common basis. In a graphic truncation an outside edge joining two DIFFERENT components of the current forest can exchange with ANY current basis edge. Otherwise it uses the same fundamental-path criterion. Therefore universal-support columns/rows can be handled by adding a full-basis-block list or a global active-ID set to the query structures, still excluding the current paired vertex. For the virtual tree one may handle all universal edges separately. The triangular condition remains valid because it was proved for arbitrary matroids.

For an unrestricted maximum-weight common independent set, choose an upper bound R on maximum possible size, e.g. min(rank(G1),rank(G2)). Add R common dummy labels of weight zero. In each graphic representation the dummy labels are R disjoint independent new edges on private endpoints. Truncate both augmented matroids to rank R. Pad the supplied independent set with any needed dummy labels to form a common basis; all feasible original independent sets correspond to padded bases with equal original profit. Verification and improvement of a padded basis give verification or strictly greater original profit after dropping dummy labels. For maximum cardinality followed by maximum weight, optionally add a common positive cardinality bonus to real elements larger than twice R times the maximum original absolute profit, and leave dummy profits zero. A strictly improved padded objective then improves the lexicographic goal (or reaches a better weight at unchanged size). Costs remain arbitrary explicit real quantities and no pseudo-polynomial iteration count is implied.

## 7. Compact signed exchange graph and optimality certificate

For the supplied common basis B (or its padded/truncated version), the exchange graph can have Theta(mr) arcs. Compress each fundamental-path support by static path blocks, separately for the two sides. A simple HLD/segment-tree representation of each basis forest gives O(n) block vertices and O(m log^2(n+2)) connecting arcs. More advanced static semigroup-tree path blocks, e.g. Alon--Schieber, can reduce the logarithmic factors but are unnecessary for the almost-linear claim.

M1 direction: from original basis vertex f, enter its tree-edge leaf block with weight w(f); move up the segment-tree block DAG with zero weights; from any canonical block of the fundamental path of e, enter original outside vertex e with weight -w(e). Thus a path of this form exists exactly for legal exchange arcs f->e and has weight w(f)-w(e). For a universal e, add arcs from all heavy-chain roots (or one full-forest block reached from every basis f) to e. The block DAG itself has no cycle.

M2 direction: from original outside vertex e, enter the canonical blocks of its fundamental path in the SECOND forest, descend their segment-tree DAG with zero weights, then leave each relevant leaf into its original basis vertex f. All these arcs have weight zero, and exactly encode legal e->f support. Universal paths use the full-forest block in this direction too. The two block DAGs are disjoint except for the original exchange vertices.

Every original exchange arc has a corresponding compressed path of exactly the same length. Conversely every directed walk traveling between consecutive original vertices through the auxiliary blocks uses one such legal arc and the same length. There is no auxiliary-only directed cycle. Thus negative cycles exist in the compressed graph iff in the original exchange graph.

Add a zero-cost super-source to all vertices and apply the cited HLLZ real-weight negative-cycle/SSSP algorithm (Theorem 1.1, Las Vegas high-probability almost-linear bound; its betweenness-reduction Lemma 4.2 explicitly includes negative-cycle reporting). If the graph has no negative cycle, let d denote its distances restricted to original vertices. The triangle inequalities for compressed paths give

    w(f)+d(f) >= w(e)+d(e)  on every M1 exchange f->e,
    -d(f) >= -d(e)          on every M2 exchange e->f.

Take w1=w+d, w2=-d. Their sum is the given profit, and the standard matroid greedy exchange characterization shows B is a maximum-weight basis under w1 in M1 and under w2 in M2. Hence for any competing common basis I, w(I)=w1(I)+w2(I)<=w1(B)+w2(B)=w(B). This is a simple checkable certificate independent of Frank's existence direction. To verify it without HLLZ, two maximum spanning forest computations (or directly path min/maximum inequalities on the fixed forest) suffice. For truncated cases, maximum rank-r basis computation uses ordinary maximum-profit greedy forest until r elements; the sum certificate still applies. Conversely Frank's weight-splitting theorem for an optimal common basis implies no negative exchange cycle, or directly the legalization lemma would contradict optimality if a negative cycle existed.

**Explicit negative-cycle witness without shortcut unfolding.** Even if the HLLZ implementation only reports existence of a negative cycle rather than materializing its original path, it suffices. In any arbitrary fixed ordering of the compressed graph's edges, negative-cycle existence is a monotone predicate on prefixes. Binary search for the first prefix containing one, using the global negative-cycle decision oracle (add a zero-cost super-source each time). Let the last added edge be (u,v) of weight c. The immediately preceding prefix contains no negative cycle, and the new graph does. Thus some v->u path in the preceding prefix has length less than -c. Run exact negative-weight SSSP from v in the preceding prefix. Recover one simple shortest v->u path by traversing its tight edges (distance equality); unreachable vertices are ignored, and a directed path in the tight-edge subgraph can be found with DFS even in the presence of zero ties. Together with (u,v) this gives an explicit simple negative cycle in the compressed graph. No recursive shortcut witness expansion is needed. Project every auxiliary-block segment to its legal original exchange arc; since the compressed cycle is simple and the original block DAGs are acyclic, the projected cycle is a simple original alternating cycle (or, conservatively, remove nonnegative subcycles of a projected closed walk to extract a negative simple cycle). Apply Sections 2--6 to return an actual improved solution.

The compression has size N polylog N. There are O(log N) decision calls and at most one additional no-negative-cycle SSSP call; this stays N^{1+o(1)} time with high probability, using the theorem's arbitrarily small inverse-polynomial failure probability for the TIME bound. All returned certificates/decisions are Las Vegas correct. Standard clock/restart or deterministic fallback can be used if an expected-time cap is desired; there is no Monte Carlo correctness assertion. The graphic legalization and witness verification add O(N polylog N) deterministic work. The only external recent algorithmic ingredient is the stated HLLZ theorem, which is a July 2026 preprint; the legalization itself is deterministic and combinatorial.

## 8. What is and is not obtained

The result gives an almost-linear exact improvement oracle for arbitrary real weighted graphic matroid intersection, even without a supplied feasible split. This is stronger than merely finding a potentially infeasible negative exchange cycle. The old need for a global minimum-mean negative exchange cycle is unnecessary for finding *one* valid strict improvement.

However the cycle produced by prefix-minimum shortcuts need not have a good objective gain or mean compared with the best possible improving exchange. No strongly polynomial or subquadratic overall bound on iterating this oracle follows automatically. Integer scaling methods for weighted graphic matroid intersection already exist (Gabow and Xu, FOCS 1989, *Efficient algorithms for independent assignment on graphic and linear matroids*; see also Huang, Kakimura and Kamiyama, Mathematical Programming 2019). This result is not presented as an improvement to their full integer optimization bound. The remaining research objective is a magnitude-independent progress/phase analysis, or efficient batched simultaneous cycle legalizations preserving enough primal--dual structure.

## Addendum: precise classical attribution and mean-preserving variant

The existence of a shorter negative subcycle of a non-legal negative alternating circuit is classical. See Schrijver, *Combinatorial Optimization*, Chapter 41, Lemma 41.5alpha and Theorem 41.5 (Krogdahl 1976, Fujishige 1977a), https://page.math.tu-berlin.de/~felsner/Lehre/SemMatS/Literatur/Schrijver-41%3AMatIntersection.pdf. The new contribution claimed here is the direct minimum-prefix ANY-alternative-chord rule, permanent two-sided elimination, O(k) support operations and sparse graphic almost-linear implementation, not the existence statement or ordinary optimality criterion.

The legalization also preserves a supplied upper bound lambda on the mean cost of a negative cycle (mean per original exchange-graph vertex/arc). Assume lambda<0 and W(C)/|C|<=lambda. Replace every vertex contribution gamma by gamma-lambda in the prefix summary. The resulting total W' is nonpositive. Formula (1) still holds for the shifted contributions. For the earliest minimum-prefix uneliminated row, every usable non-diagonal chord is nonpositive after the shift, even if W'=0 (then a later equal-prefix chord may have exactly zero shifted weight). Allow such a chord: it deletes at least one pair and keeps shifted total nonpositive, so termination and elimination invariants are unchanged. The final valid cycle has original mean <=lambda<0. Thus one may legalize any approximate minimum-mean cycle without worsening its guaranteed upper mean bound. This does not bound the number of iterations of a mean-based optimization algorithm.

A quantitative observation for future work: if at the start of a phase a weight split gives all exchanges slack >=-epsilon (per arc), the gap from the current common basis to the sum of the two individual maximum-basis values is <=2r epsilon by basis-exchange bijections. Any subsequent legal cycle of mean <=-epsilon/2 gains at least its pair count times epsilon. Thus such improvements before the true most-negative mean drops below epsilon/2 have total exchanged-pair volume O(r), regardless of which future potentials are used. This alone is NOT a subquadratic total-time bound: obtaining every cycle separately still costs O(m) or more, and no magnitude-independent number of global scales is proved here.