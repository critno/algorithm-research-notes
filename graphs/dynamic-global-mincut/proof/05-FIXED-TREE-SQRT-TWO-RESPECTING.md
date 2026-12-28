# Square-root fully dynamic minimum two-respecting cut in a fixed auxiliary tree

## Scope and main theorem

Let \(T\) be a fixed tree on \(n\) original vertices. The physical graph \(G\) is undirected and dynamic, with nonnegative real edge weights, and need not contain the auxiliary tree edges. Parallel physical records are allowed. Let \(M\ge1\) be a bound on the number of current nonloop physical records. Edge insertion, deletion and weight changes preserve nonnegative weights. Arithmetic and comparisons of weights are exact and unit cost.

For each tree edge \(x\), let \(v_x\) be its fundamental cut's physical incidence vector. Define
\[
d_x=\sum_{a:x\in P_T(a)}w_a,\quad
p_{xy}=\sum_{a:x,y\in P_T(a)}w_a,\quad
W(x,y)=d_x+d_y-2p_{xy}.
\]
For \(x\ne y\), \(W(x,y)\) is the actual cut weight of the XOR of their two fundamental shores. Thus the smallest cut crossing at most two distinct auxiliary edges is the minimum over \(d_x\) and \(W(x,y)\). These cuts are proper even when an auxiliary edge is absent from \(G\).

We also allow **artificial unary prices** \(a_x\), initially zero, with range addition along an arbitrary tree path. In that case use
\[
D_x=d_x+a_x,\quad W_a(x,y)=D_x+D_y-2p_{xy}.
\]
Artificial prices are not physical edge weights or cuts; they are algebraic offsets for transient queries.

**Theorem.** With \(\widetilde O(n+M)\) deterministic construction time and current space, there is a data structure supporting:

* physical edge insertion/deletion/weight change in \(\widetilde O(\sqrt{n+M})\) worst-case time;
* addition of an arbitrary real unary price on a tree path in the same worst-case time;
* reporting the minimum \(W_a(x,y)\) over all distinct tree edges in \(O(1)\), with a minimizing pair, and in the physical case reporting the minimum at-most-two-respecting cut value;
* restricted rectangular minimization of \(W_a(x,y)\) in \(\widetilde O(\sqrt{n+M})\) worst-case time, where \(x\) belongs to a specified tree path/subpath and \(y\) belongs to a disjoint set represented as a union of \(O(\log n)\) intervals in fixed heavy-first preorder. In particular the second set can be the edges of a component after one/two tree-edge cuts, minus an arbitrary path.

Here \(\widetilde O\) hides fixed powers of \(\log(n+M+2)\). There are no changes to the auxiliary tree \(T\) in this theorem. The parameter \(M\) may simply be supplied as a known bound for a finite operating regime. All balancing below is worst-case within that regime, not amortized dynamic classification. The fixed-tree theorem does not alone improve the general fully dynamic mincut exponent.

## 1. Input representation and heavy chains

Use a standard heavy-light decomposition of fixed rooted \(T\) into maximal edge-disjoint heavy chains, treating a light edge as the first edge of the chain it enters (or as its own chain; either convention gives \(O(\log n)\) path intersections). Choose heavy-first preorder on tree edges, so each chain is a contiguous interval, and each rooted subtree is contiguous up to a possible boundary edge. A path intersects only \(O(\log n)\) chains in contiguous intervals. The chain path order and preorder labels remain fixed.

For each physical record \(a=(u,v,w_a)\), decompose \(P_T(u,v)\) into its chain membership intervals. Maintain its path load contributions to \(d_x\) by 1D range add, and its intersection records for every unordered pair of distinct chains \(C,D\) met by the path. The pair record consists of \(a\)'s two membership intervals and its weight. Write \(k_{CD}\) for the number of current records for this chain pair, and
\[
w_C=\sum_{D\ne C}k_{CD},\qquad
C_{\rm tot}=\sum_C w_C=2\sum_{C<D}k_{CD}
=O(M\log^2(n+2)).
\]
Thus one physical record change modifies at most \(O(\log^2 n)\) pair records and the \(w_C\)'s of only \(O(\log n)\) chains. A positive-to-positive physical weight change does not change \(k_{CD}\). Zero weight records can either be kept as records within the promised bound or be removed at zero; both variants work.

Maintain the unary array \(D_x\) in a fixed chain-ordered segment tree with range add, point access, interval minimum and minimizing edge. Maintain \(d_x\) separately or extract it from the physical cut oracle to obtain the single-edge cut value. For global minima of two distinct \(D\)'s maintain each segment's lowest two distinct-index weights. This supports the separable candidate \(D_x+D_y\) for all distinct-edge pairs.

Maintain a dynamic 2D weighted range counting index on the ordered physical endpoints (both orientations). It uses \(\widetilde O(n+M)\) space and polylogarithmic point edits and rectangle sums (e.g. fixed-coordinate segment tree with dynamic balanced search trees inside). Every subtree shore and XOR of two shores has \(O(1)\) preorder intervals. Consequently \(d_x\), \(W(x,y)\), and \(p_{xy}=(d_x+d_y-W(x,y))/2\) have polylogarithmic entry access even after physical edits. With artificial prices, evaluate \(W_a\) directly from the unary array and physical \(p\). The overlap \(p\) never depends on \(a_x\).

## 2. Distinct-chain pair geometry and compressed profiles

For two edge-disjoint chains \(C,D\), their unique connector meets each at one endpoint or an interior vertex. Split each at this attachment if it is interior; there are at most four products of subchains. On any such product, a physical path meeting both sides induces prefix membership in the order from the connector on each of the two subchains (or a constant). In particular, ordering both dimensions away from the connector, each pair-record contribution
\[
-2w_a\,\mathbf 1[x\in P_T(a)]\,\mathbf 1[y\in P_T(a)]
\]
has nonpositive adjacent mixed difference. Therefore the matrix \(W_a\) on this product is Monge; unary prices do not matter. Ancestor-related/disjoint chains are covered by this same connector argument. In the ancestor case the connector may be a zero-edge path joining at a vertex, and splitting does not require the chains to be vertex-disjoint. A physical path crossing only one subchain contributes only unary terms.

The overlap on each axis changes only at the at most \(2k_{CD}\) endpoints of its pair-record membership intervals, plus \(O(1)\) connector boundaries. Partition the chains by these breakpoints. Within each pair of intervals the entire overlap \(p_{xy}\) is constant. For any requested contiguous ranges \(I\subseteq C,J\subseteq D\), clip these interval partitions to the ranges. Each nonempty clipped interval has a minimum \(D\)-value and a minimizing edge, obtained with one chain segment-tree query. Using a fixed representative coordinate per interval for \(p\)-entry access, the matrix of interval minima is Monge in the chosen subchain orders. Its dimensions sum to \(O(k_{CD}+1)\). SMAWK therefore finds each row interval's column minimum, or the global rectangle minimum, in \(\widetilde O(k_{CD}+1)\) time, with witnesses. This is also valid for any union of \(O(\log n)\) contiguous column ranges by making those subqueries separately.

In particular, for an **oriented pair** row chain \(C\), column chain \(D\), the function
\[
h_{C,D}(x)=\min_{y\in D}(D_y-2p_{xy})
\]
is constant on \(O(k_{CD}+1)\) intervals in the row chain, with a corresponding actual minimizing column edge stored for each interval. It depends on column unary prices and interaction records, not on row prices \(D_x\). Build the entire profile in \(\widetilde O(k_{CD}+1)\) by the preceding SMAWK computation (combine the constant number of connector products). Only nonempty interacting pairs (\(k_{CD}>0\)) receive profiles or dedicated matrices.

Changing a column unary interval or pair records may invalidate many profile intervals, but the entire profile can be rebuilt in this stated time. A row unary change requires no profile rebuild.

## 3. A sparse dedicated Monge cache

For pairs handled by dedicated Monge structures, building a matrix over the full two chain lengths is unnecessary and would spoil near-linear construction. This section gives the sparse active-coordinate implementation required below.

Use the fixed-index online Monge rectangle-min lemma with active row/column flags and Monge-preserving rectangle addition, from the previously established two-sided Monge algorithm. Recall its structure briefly.

For dyadic row-tree node \(u\) and its two active children \(u_L,u_R\), the comparison between the child minima as a function of the column coordinate changes at one boundary \(p_u\), by Monge. This boundary is defined over **all original column coordinates**, not just currently active columns; column unary prices cancel in the comparison. Define the symmetric column boundary \(q_v\) over all original row coordinates. Empty/single-active-child nodes have trivial boundaries. A product of canonical row/column nodes can descend through the uniformly winning child on either side whenever the other coordinate interval does not straddle its boundary. Only when both boundaries straddle their counterpart intervals is a cached minimizing coordinate pair needed. For each row node, at most one column node per height straddles a fixed column boundary, and symmetrically. These crossing cache entries are initialized bottom-up and updated from smaller products. One-axis evaluation descends to a winning active leaf.

An activation/deactivation or unary price change at one row coordinate affects row boundaries only on its ancestor path; column boundaries are independent of row price/activity. A rectangle add whose intermediate result remains Monge affects boundaries only at dyadic nodes partially intersecting its corresponding axis range. There are \(O(\log n)\) such nodes per axis. Enumerate old and new crossing-cache partners for these nodes by walking the counterpart boundary-leaf ancestor paths. Recompute new/affected cached witnesses in increasing total height; unchanged unaffected ones remain valid (a uniform shift needs only the current value at the old witness). The previously proved one-axis and two-axis descent proofs yield polylogarithmic operations. Stale cache entries can be removed or keyed by current validity; no full matrix is materialized.

This mechanism also has a **sparse active leaves** implementation: use implicit fixed dyadic node IDs over the original coordinate universes, allocating only ancestors of an active leaf, with node occupancy counts. A tree with \(s\) active coordinates therefore has \(O(s\log n)\) allocated nodes. Absent coordinates/subtrees are empty; all boundary computations and one-axis descents still use the original coordinate order. Cache partners need only allocated active nodes; an absent partner is never queried as nonempty. At most \(O(\log n)\) partners per node and only polylogarithmic work per relevant boundary update give \(\widetilde O(s_r+s_c)\) space and construction time for \(s_r,s_c\) active leaves. Explicit dictionaries keyed by dyadic node IDs and crossing pairs can be used instead of dense direct addressing. The key independence of \(q_v\) from row active flags (and of \(p_u\) from column flags) is why a new active coordinate does not require reprocessing all nodes on the opposite side.

For a dedicated chain pair, maintain the overlap breakpoint partitions of Section 2, including connector splits. Activate only the first coordinate of each constant-overlap interval. Its unary price is the minimum \(D_x\) over that interval (the representative coordinate itself need not be the minimizer). Store/evaluate the actual minimum and witness via the global unary segment tree. The base overlap evaluated at representatives equals the overlap at every edge of their intervals. Thus exact rectangle minima on the compressed matrix give actual edge witnesses.

A pair-record insertion introduces at most two new breakpoints in each axis; refine the old partitions at these breakpoints **before** applying the new overlap rectangle, activating/deactivating only constantly many representatives and correcting their prices. On deletion, remove the overlap term while the old partition is still present, then merge intervals at vanished breakpoints. Multiple records sharing a breakpoint are reference-counted. At all times the active size is \(O(k_{CD}+1)\); a pair of near-threshold size can be initialized from scratch in \(\widetilde O(k_{CD}+1)\) time.

An interval unary addition on one chain affects full partition intervals uniformly (one contiguous representative range add); at most two boundary intervals are partially covered, and their new min prices are obtained by the underlying chain unary RMQ. These are point corrections. Arbitrary rectangle queries are supported too: the first/last compression intervals may be clipped to the specified range, so temporarily replace their representative prices by minima over the actual clipped ranges, query the corresponding representative rectangle, and restore. A constant number of such boundary corrections suffices per axis; the witness comes from the clipped RMQ. A range contained within one interval is treated as one such correction.

**Atomic notification detail.** The shared physical cut oracle and unary array can be changed globally before notifying all cached matrices. A given matrix update must nevertheless use the correct entry oracle after each constituent Monge-preserving edit, not merely the indiscriminate final values. For that matrix, subtract the not-yet-notified rectangle/unary contributions in a temporary local overlay on its entry access. Remove them from the overlay one at a time as the matrix interface is notified. In a physical record update, first change the unary terms and then the overlap term; insertion adds an actual nonnegative-weight Monge pair term, deletion removes it from the existing sum of such terms. Intermediate matrices remain Monge. Partition refinement is done on the old overlap as described above, which the same overlay provides. For clipped-interval unary minima, an old price can be obtained from the final underlying unary tree by querying the overlap with the update interval and its complement separately, undoing the constant on the former before taking the minimum; there are only constantly many such pieces for an atomic update. This also allows the constant number of boundary price differences to be computed before notification without storing all representative prices explicitly. The same method applies when a physical record affects both chains: process its row and column unary changes, then its pair overlap contribution, and only then notify completion. All arithmetic overlays have constantly many range terms per matrix and operation. Changes of artificial unary prices are ordinary row/column offset edits. This proves the dedicated cache's polylogarithmic updates, queries and \(\widetilde O(k_{CD}+1)\) size/initialization.

The Monge cache never needs the interaction record list itself to evaluate an entry, since Section 1 provides a global physical \(p\)-oracle. The list is retained separately to maintain compressed breakpoint partitions.

## 4. Interval-cover minima sharing one row's unary prices

For any one row chain \(C\), suppose several column-min profiles supply weighted intervals in \(C\)'s order. Each interval has a constant value \(h\) and its column-edge witness. We need their global minimum after adding the row \(D_x\), as well as row-subinterval queries.

Use an implicit dyadic segment tree on \(C\). Store an interval's constant and witness in a balanced min multiset at each of its \(O(\log n)\) canonical nodes. Allocate these nodes and their ancestors only. For node \(u\) store a winning pair amongst (i) the minimum value in its interval heap plus the minimum \(D_x\) in the whole node interval, and (ii) the winning pairs of allocated children. The minimum in (i) and its edge come from the shared unary segment tree. A cached pair can be evaluated using its stored constant plus the current \(D_x\) at its row witness. If a row price range add fully covers a node, all its candidate pair costs shift uniformly; its winner is unchanged. If it partially intersects, recompute along the \(O(\log n)\) boundary-ancestor paths. If disjoint, nothing changes. Thus no per-profile price broadcast occurs.

Interval insertions/deletions affect \(O(\log n)\) heaps and their ancestor paths and cost polylogarithmic time. For a query on a row subinterval \(I\), descend the two boundary paths and evaluate full canonical subtrees. Carry the minimum interval-heap constant (and witness) from ancestors that cover each queried canonical subtree; compare its contribution using the shared \(D\)-range minimum with the stored subtree winner. This finds the exact minimum over original intervals intersecting \(I\), not only those whose chosen canonical nodes are below \(I\). Empty heaps/nodes mean no contribution. It costs polylogarithmic time. Construction and storage are \(\widetilde O(1+\text{number of inserted intervals})\). Group-specific trees share the global unary range min index, so allocating a new group requires no scan of an entire row chain.

## 5. Weighted heavy/light interaction classification

Let \(C_{\max}=O((n+M)\log^2(n+2))\) be a chosen deterministic bound on \(C_{\rm tot}+n\), and choose a threshold \(B=\lceil\sqrt{C_{\max}}\rceil\) (round to at least 2). Call chain \(D\) **low** if \(w_D\le B\), otherwise **high**. There are at most \(C_{\rm tot}/B\) high chains.

For each nonempty chain pair:

* If both endpoints are high, keep a dedicated compressed Monge cache (Section 3). It supports all needed rectangles and its minimum.
* Otherwise, for **each low endpoint \(D\)** keep the oriented profile \(h_{C,D}\) with the other endpoint \(C\) as row. If both endpoints are low, keep both orientations. This duplication is intentional and costs only a factor two. Never keep a high chain as the column of a profile.

Because a profile has \(O(k_{CD}+1)=O(k_{CD})\) intervals, the total profile record mass and all dedicated cache sizes over the graph are \(\widetilde O(n+M)\). Each low column's total profile mass is \(O(w_D)\le O(B)\).

### 5.1 Globally weighted column-label blocks

To support the restricted second-dimension queries, order all low column chains of positive \(w_D\) by fixed chain-head preorder label. Partition this order into consecutive blocks, each of weight
\[
\sum_{\text{columns }D\text{ in block}} w_D \in[B,4B],
\]
except possibly the lone-block case. Empty-weight labels need no profiles and no stored block atoms. There are \(O(1+C_{\rm tot}/B)\) blocks. Any chain atom has weight at most \(B\).

For each row chain \(C\) and each nonempty intersection of its oriented column profiles with a block, maintain exactly one Section 4 interval-cover structure containing all the weighted intervals from those profiles. Store pointers from each profile to its group and the canonical interval heap entries so removal is direct. The number of nonempty row groups is at most the number of oriented pairs. In any given column-label block, the total number of intervals across **all row groups** is \(O(B)\) (the whole block's weighted degree), not \(B\) per column.

Maintain the block partition by a sorted dictionary of consecutive label ranges and a weighted block total. When a column label's weight changes by at most \(B\), repair only its block. If it exceeds \(4B\), its total is at most \(5B\); choose the first boundary taking weight at least \(B\) (at most \(2B\)), and if necessary choose a slightly different prefix boundary so both pieces are within \([B,4B]\). For a total \(>4B\) the first such prefix already works: prefix \(\le2B\), rest \(\ge2B\) and \(<4B\). If a block drops below \(B\), merge with an adjacent valid block (\(\le4B\)); if the total exceeds \(4B\) split by the same rule, else keep the merge. If no neighbor exists keep the lone-block case. Empty label lists are allowed. The only altered union is \(O(B)\) weight. Recreate its row groups by traversing only its stored profiles; all old groups there can be retired (using direct profile links and one heap per group), and rebuilding is \(\widetilde O(B)\) **worst-case** per repair. No amortization is needed, even if a block immediately violates again. The dynamic table of nonempty row groups and their global minima is updated from those profile records, not by scanning all row chains.

Ordinary physical edge changes alter \(w_D\) on \(O(\log n)\) chains by \(O(\log n)\) each (for small thresholds merely use the same bound with extra polylogarithmic slack; \(B\ge\Omega(\log n)\) under our choice for nonconstant \(n\)). A high/low status transition inserts or removes one column atom of weight \(O(B)\). Because both orientations of low-low pairs are retained, changing the status of \(D\) **only adds/removes profiles whose column is \(D\)**. The existing profiles of every other low column remain in their original label blocks; there is no mass migration at unrelated blocks.

### 5.2 Cost of chain price changes

If a unary range in chain \(C\) changes:

1. Update its global unary segment tree.
2. Treat \(C\) as row, updating all its existing interval-cover blocks. Their count is \(O(1+C_{\rm tot}/B)\); each group update is polylogarithmic.
3. If \(C\) is low, rebuild every profile with column \(C\) in total \(\widetilde O(w_C+1)\le\widetilde O(B)\) time (Section 2), removing and reinserting affected interval contributions into the appropriate row groups.
4. If \(C\) is high, notify each incident dedicated matrix. It has at most \(C_{\rm tot}/B\) high-chain neighbors, each processed in polylogarithmic time.

Update the global minimum heap for all affected row groups/dedicated pairs. The total is \(\widetilde O(B+C_{\rm tot}/B)\). A path addition affects \(O(\log n)\) chains, so it has the same soft bound. In an operation affecting two axes of one cached product, use the atomic overlay principle of Section 3, or process the chain additions one at a time. Profiles are rebuilt from the current column state and their row's current unary tree; no intermediate state is queried externally.

### 5.3 Physical edge updates and status transitions

A physical edge edit makes \(O(\log n)\) unary interval edits (Section 5.2), and modifies \(O(\log^2 n)\) chain pair records. In each affected oriented light pair the column's weighted degree is \(\le B\), so its entire profile size is \(O(B)\) and may be rebuilt. Each affected dedicated pair needs only polylogarithmic compressed partition/overlap maintenance. Remove pairs at zero record count and create at first positive record; pairs with no intersection are never stored. All individual record edits and block-label weight repairs are within \(\widetilde O(B+C_{\rm tot}/B)\) in total.

There is also classification maintenance. The old and new \(w_C\) differ only by \(O(\log n)\) for a touched chain. If it crosses \(B\), its incident interaction records have total \(O(B+\log n)=\widetilde O(B)\).
* On low-to-high, remove all profiles having \(C\) as column and remove its low-label atom, with the local block repair above. For every now-high neighbor that was previously maintained with \(C\) as its only low column, create the dedicated compressed matrix from current records. All already existing orientations having another low column remain unchanged.
* On high-to-low, remove the formerly dedicated matrices incident with \(C\), and build all its new column profiles. Other low-column orientations remain unchanged. Insert its label atom and repair locally.
Each transition therefore costs \(\widetilde O(B)\) (total records, not number of pairs times maximum pair size). If both endpoints change status in one physical edit, perform the final classification consistently; only the union of their incident record lists is rebuilt, and there are \(O(\log n)\) such lists. Equivalently process chain transitions serially, rebuilding a pair at most a constant number of times per transition. All temporarily obsolete structures remain unqueried until the atomic operation completes. One may process physical interaction edits under old classifications, giving any soon-to-be-low or high column an \(O(\log n)\) temporary threshold slack, then repair final statuses; this cannot increase the stated soft bound. Blocks can be repaired after each touched label, using at most the same slack.

Consequently the entire distinct-chain subsystem has deterministic worst-case update cost \(\widetilde O(B+C_{\rm tot}/B)=\widetilde O(\sqrt{n+M})\). These guarantees do not assume benign status recourse or amortization across graph edits.

## 6. Within-chain pairs: dyadic cross products

For each original chain \(C\), partition its fixed order with a binary segment tree. Every pair of distinct edges on that chain has a unique lowest split node \(u\) such that one is in \(u_L\), the other in \(u_R\). At each internal node keep an online Monge rectangular structure on \(u_L\times u_R\). Its orientation reverses one axis: for a path membership interval along \(C\), when both halves contain members, membership on \(u_L\) is a suffix and on \(u_R\) is a prefix. Thus the term \(-2w_a \mathbf 1_{I_a}(x)\mathbf 1_{I_a}(y)\) is Monge after one axis reversal. If one half misses the membership interval the term is zero. As always unary terms do not affect Monge. The original fixed-order matrix interface suffices here; no compressed active leaves are necessary. Summing both axis sizes over all internal nodes of a chain gives \(O(|C|\log(|C|+2))\), and over all chains \(O(n\log n)\). Use the global entry oracle for each matrix. Initialization and space are \(\widetilde O(n+M)\), not quadratic.

Maintain each node's cross-product winner, and its subtree winner over all descendant cross products. Their actual values can be read from the global entry oracle, allowing uniform shifts without rewriting all winners.

A physical edge edit on chain \(C\) contributes the disagreement of one membership interval. At a node completely inside or completely outside the interval, all pairs among that node's edges gain zero disagreement; no rectangle notification is needed there or below. Only \(O(\log n)\) partially intersected nodes along the two boundary paths are affected. At each such node use the row/column unary interval additions and the pair rectangle term, notifying constituents in a Monge-preserving order (Section 3 overlay). The node's winner and the aggregate winner on its ancestor path are updated using current values. Thus physical edits cost only polylogarithmic time per intersected chain in this subsystem.

An artificial unary interval addition shifts all pair costs within any wholly covered node uniformly by \(2\delta\), so no cached witness there changes. At the \(O(\log n)\) partially covered nodes, notify the corresponding row/column additions. Recompute the aggregate winners along those boundary paths, reading the current value at old witnesses in wholly covered or disjoint children. Again work is polylogarithmic, including updating the chain's global heap entry.

For restricted within-chain queries with disjoint contiguous ranges \(I,J\), their pairs split into \(O(\log n)\) dyadic cross products. Indeed assume \(I<J\); at any binary split with both ranges in the same side recurse there, with one in each side answer one cross rectangle, and with an interval straddling the split answer the cross portion and recurse only on the child containing both remaining portions. Both disjoint ranges cannot straddle the same split. So only one recursion branch continues per height (after handling an \(O(1)\)-many rectangle contribution there). Query every such rectangle in its node cache with the appropriate orientation. A union of polylogarithmically many second ranges follows by multiple queries.

## 7. Reporting and restricted queries

Every nonempty interacting distinct-chain pair is covered by a dedicated high-high structure or at least one oriented low-column profile. All same-chain pairs are covered by Section 6. If two distinct chains do not interact then \(p_{xy}=0\) for every edge pair between them. We can include a **separable candidate**: the two distinct edges with smallest \(D\)'s (even if they do interact). For every pair \(W_a(x,y)\le D_x+D_y\) because physical overlaps are nonnegative, so a separable candidate cannot underestimate the global true minimum. If an optimal omitted pair is noninteracting, its separable value equals its true cost; hence including the minimum separable candidate preserves the exact answer. When this candidate wins, its actual pair cost can be evaluated (it must equal the exact minimum). For restricted disjoint \(x\)- and \(y\)-sets do the same with \(\min D_x+\min D_y\) independently; disjointness ensures distinct edges.

A global heap of Section 4 group minima, dedicated-pair minima, within-chain minima, and the separable candidate yields a minimizing pair and value in \(O(1)\) after each update. In the physical case also maintain the minimum single-edge cut \(d_x\) by a separate range-min tree and compare it. If there are no distinct edge pairs, the two-edge minimum is \(+\infty\). For \(n\ge2\) a one-edge candidate exists.

For a restricted query, break the first tree path into \(O(\log n)\) contiguous chain intervals \(I\). The second set's preorder intervals yield \(O(\log n)\) ranges of **whole chain labels**, plus \(O(\log n)\) partially included chains, because each chain occupies a single contiguous preorder interval. Their actual restricted edge intervals are readily obtained. For a first chain \(C\):

1. For its oriented row profiles, query the group interval-cover minima on \(I\) for full column-label blocks contained in each allowed whole-label range. There are \(O(1+C_{\rm tot}/B)\) blocks total, so iterating them per allowed interval is affordable. At at most two partial blocks per label interval, scan their stored column labels (or profile records); the sum of incident profile masses across the **whole block, all rows** is \(O(B)\). For each relevant pair with row \(C\) invoke the static clipped rectangle method of Section 2. Total processing of a boundary block is \(\widetilde O(B)\). No full-size \(B^2\) array of light pair entries is needed.
2. If the first chain is low, it may also appear as a **column** of oriented profiles whose row is a high chain, and those pairs are not in its row groups. Iterate all \(C\)'s incident pair records; their total size is \(w_C\le B\), and evaluate each relevant pair by the same static clipped rectangle method, with axes swapped. Pairs already covered in both orientations may be queried twice, harmless. If the first chain is high, it is never a column, so this case is unnecessary.
3. Query all its dedicated high-high neighbors satisfying the column restrictions. There are \(O(C_{\rm tot}/B)\) high chains, and each dedicated pair supports arbitrary rectangles in polylogarithmic time.
4. For the \(O(\log n)\) partial column chains, query the actual clipped intervals directly. A nonempty light pair has \(k_{CD}\le B\), so Section 2 is adequate for these polylogarithmically many special pairs. A high-high pair uses its dedicated cache. If the second chain equals the first, use Section 6. Ignore absent pairs here (covered by separable candidate).

Take the minimum of these answers and the separable candidate. The soft bound is \(B+C_{\rm tot}/B\) per query, even though an unfiltered row chain might interact with linearly many other chains. This is the global aggregation of many distinct path×chain products.

## 8. Whole-structure accounting and exact prior comparison

The per-record membership decomposition, 2D cut oracle, unary trees, same-chain dyadic products, compressed dedicated matrices, double-oriented light profiles, and group-cover structures together occupy \(\widetilde O(n+M)\) space. Initializing weighted blocks by a greedy scan takes linear time in stored positive labels; exact rectangle/profile construction and cache initialization cost soft-linear in total interaction records plus original chain sizes, also \(\widetilde O(n+M)\). There is no materialization of all \(n^2\) pairs. Each block transition or temporary clipped query uses only its stated transient buffers, reclaimed after the operation; no historical persistence is required. Using sparse deterministic balanced dictionaries avoids expected hashing assumptions. Set \(B=\Theta(\sqrt{C_{\max}})\). All update and restricted query costs are worst-case \(\widetilde O(\sqrt{n+M})\), and global value/witness query is \(O(1)\), as asserted.

Primary comparison: Kenneth-Mordoch--Krauthgamer, *Fully Dynamic Edge Connectivity in \(\widetilde O(n^{12/13})\) Time*, arXiv:2607.10689v1, Lemma 2.4, gives near-linear preparation, polylogarithmic physical updates and a polylogarithmic query for the weight of a **specified** two-respecting cut (fixed tree). Lemma 2.5 then finds the actual minimum over all such cuts in \(\widetilde O(n)\) using that oracle. See https://arxiv.org/html/2607.10689v1, Sections 2 and 4. This note improves the tradeoff for that minimization when \(M=o(n^2)\) by paying \(\widetilde O(\sqrt{n+M})\) after each update and retaining the global answer, with near-linear space and preprocessing. In particular, for sparse fixed-tree graphs the update exponent is \(1/2\), not 1. A specified cut query remains easier, and one should not confuse the two results.

De Vos--Christiansen, *Tree-Packing Revisited*, Algorithmica 2026 (https://link.springer.com/article/10.1007/s00453-026-01394-4, §1.2), explicitly distinguishes static two-respecting cuts from maintaining their minimum in a dynamic forest. Their general dynamic-tree problem is more powerful than this result and remains unresolved here. The static exact two-respecting problem has near-linear algorithms (Karger and subsequent improvements). No claim of the first fixed-tree dynamic tradeoff is made without a broader literature check; targeted searches did not reveal the same square-root fixed-tree aggregation.

Lemmas 2.2 and 2.4 of the July paper provide a static packing of polylogarithmically many fixed trees that collectively two-respect every minimum cut for the subsequent \(c\lambda\) updates. The present theorem can replace the per-tree minimization step in that short-lived oracle (same near-linear construction, \(\widetilde O(\sqrt{M+n})\) update, global minimum query at most polylogarithmic). This is a genuine drop from the linear minimization step on a sparse graph, but phase construction must be charged separately.

In our previously completed deterministic worst-case \(n^{12/13}\) general-graph algorithm, a middle-scale NI certificate has \(M=O(nL)\) and the robust partition parameter obeys \(\phi L\gtrsim\operatorname{polylog}n\). Its frozen quotient has \(Q=O(\phi M)\) physical crossing records and \(O(Q/L)\) vertices. The old oracle's \(\widetilde O(Q/L)\) query was paid alongside the same \(\widetilde O(Q/L)\) per-update budget to enumerate and initialize the next frozen quotient during an \(O(L)\)-update lifetime. The new fixed-tree oracle can use whichever is faster (old or new) for queries; it does not eliminate \(Q/L=\phi n\) preparation budget. At the low/middle boundary \(L=n^{1/13}\), the conductance constraint gives \(\phi\gtrsim1/L\), so \(Q/L\gtrsim n/L=n^{12/13}\) in the worst-case bound. Thus this replacement alone does **not** prove a lower polynomial exponent for fully dynamic general mincut. The necessary next advance is longer valid guide/partition lifetime, or genuinely faster incremental guide topology/snapshot construction. The fixed-tree theorem is useful independent progress toward that interface.

## 9. A global low-pivot query application and limitations

Keep the notation of the existing graphic-basis pivot analysis: swap e for x whose old tree path is P; along one arm f, let L be the opposite side of e, S_f the increasing middle component between e and f, R^out_f the far component. On the prefix with at most \(2K\) e-only records, put \(f_0\) its last edge, \(R=R^{out}_{f_0}\), \(S=S_{f_0}\),
\[
C=E_G(L,R),\qquad u=E_G(L,S),\quad |u|\le2K.
\]
Then all C records cross e and every f in the prefix, and \(g\notin P\) lies entirely inside one of L,S,R. Here records are unweighted physical edges and multiplicities count, as in the threshold argument. We seek a new cross-pair cost \(D_e(f,g)=|v_e\oplus v_f\oplus v_g|\).

**Opposite side L.** Any physical path crossing both f and g must cross e, so \(p_{fg}=|C\cap v_g|+p^u_{fg}\), \(p_{eg}=|C\cap v_g|+u_g\), \(p_{ef}=|C|+u_f\), where \(u_f=|u\cap v_f|\), \(u_g=|u\cap v_g|\), \(p^u_{fg}=|u\cap v_f\cap v_g|\). Expanding the XOR,
\[
D_e(f,g)=d_f+d_g-|C|+|u|-2u_f-2u_g+2p^u_{fg}.
\]
In particular the enormous common-core endpoint fee cancels exactly. Partition f at the \(O(K+1)\) membership breakpoints of u. Sweep these intervals: for a fixed membership pattern \(b_f(a)=\mathbf 1[a\in v_f]\), maintain the temporary column cost
\[
d_g-2\sum_{a\in u:\,b_f(a)=0}\mathbf 1[g\in P_T(a)]
\]
in an ordinary HLD path-range-add/min tree. This uses \(O(K+1)\) path updates overall; each u record changes membership at most twice. For every f interval, independently minimize \(d_f-2u_f\) from the unmodified row load RMQ and the temporary column cost on *all* allowed edges in \(L\setminus P\). These allowed edges are a union of \(O(\log n)\) fixed heavy-first preorder ranges. Restore the path prices afterward. Thus the entire opposite side is handled in \(\widetilde O(K+1)\), without enumerating any off-path chains. The list u is obtained from the physical range-report oracle in \(\widetilde O(K+1)\) as established in the previous low-R decomposition.

**Middle side S.** Here \(C\cap v_g=\varnothing\). The expansion is
\[
D_e(f,g)=W(f,g)-|C|+|u|-2u_f-2u_g+4p^u_{fg}.
\]
For each constant u-membership interval of f, introduce an artificial unary price on every tree edge x,
\[
a_x=\sum_{a\in u}(-2+4 b_f(a))\mathbf 1[x\in P_T(a)] .
\]
As f sweeps, this changes by \(O(K+1)\) tree-path range additions overall. On that row interval, \(a_f=2u_f\), a constant. Therefore
\[
D_e(f,g)=W_a(f,g)-|C|+|u|-4u_f.
\]
Apply the fixed-tree restricted query of this note to the f interval and the whole allowed set \(S\setminus P\). There are \(O(K+1)\) such intervals, and both price changes and queries cost \(\widetilde O(\sqrt{n+M})\). Then restore all artificial prices. The global answer on this middle side takes \(\widetilde O((K+1)\sqrt{n+M})\), eliminating the previously unresolved enumeration of all middle off-path chains. No common-core pins or per-chain h_C fee expansion are needed.

**Far side R.** Suppose the goal is only to find a cross pair strictly improving the best new one-respecting cut, as in using two-respecting cuts for a minimum. A target then satisfies \(D_e(f,g)<c(S_f)\) and \(<d_g\), so the shared overlap between \(S_f\)'s cut vector and \(v_g\) is \(>c(S_f)/2\). Since \(g\) belongs inside R outside P, with away-shore \(A_g\subseteq R\), this overlap equals \(E_G(S_f,A_g)\), and \(s_f=|E_G(S_f,R)|\le c(S_f)\) is monotone increasing. Group f by dyadic \(s_f\) ranges (zero mass cannot qualify). In each nonempty range \(r\le s_f<2r\) choose its last f*. Every successful g carries \(>r/2\) records from \(S_f\) to its away-shore, among the \(<2r\) records from \(S_{f^*}\) to R. All those records cross \(f_0\); the R endpoint weight measure rooted from \(f_0\) implies such g lie in O(1) root-to-quantile chains per dyadic range (the same heavy endpoint argument as the previous high-R lemma). Thus here too there are \(O(\log M)\) aggregate candidate chains, with polylogarithmic count/quantile discovery. This only reduces the number of products; it does not by itself give an on-demand sublinear three-path slice cost in the dynamic case. The earlier fixed-three-path persistent Monge preparation may still be expensive for arbitrarily selected products. If searching for threshold K irrespective of one-respecting improvement, do not use this mutual-interest pruning.

The original high e-only mass branch already has \(O(\log M)\) candidate products by the nested e-only quantile argument; the proof above does not replace that branch's slice oracle. Nor does it rebuild the entire fixed-tree HLD/caches for free after applying a pivot. Thus the full changing-tree dynamic two-respecting and general mincut problems remain distinct from Theorem 1. The new global aggregation is useful for low middle mass and the fixed guide interface, with precise limitations rather than an asserted general exponent.


### Atomic scheduling clarification for a whole physical record edit

Section 5.3 does not require literally running complete artificial-unary suboperations while the physical-overlap oracle and breakpoint lists disagree. Collect affected chains, pair lists, and dedicated caches; refine the dedicated old partitions for new breakpoints, update the shared physical/unary indexes and the pair record lists, and make all light-profile rebuilds use final physical overlaps and final breakpoint partitions. Row group price notifications and light-profile replacements can be interleaved (only final state queried); an old interval constant is a defined weight until replaced. Dedicated and same-chain matrix notifications are made against the local old-to-new constituent overlay of Section 3, with the logical old/new partition prices computed from the shared final unary RMQ by subtracting the known interval additions. Status transitions build from final current records. Thus no rebuilt profile relies on a final global overlap value but a missing new breakpoint. All actions fit the same counts on affected chains, pair records, blocks, and low-column masses; this is simply an atomic update order, not an extra traversal.
