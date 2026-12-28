# High-load graphic pivot: exact threshold search without enumerating the crossing support

December 2026. This is a standalone continuation of the fixed auxiliary tree square-root pair-minimum structure (05-FIXED-TREE-SQRT-TWO-RESPECTING.md) and the earlier high/low e-only decomposition. Unlike those local product interfaces, it closes all cross-pair **single hypothetical pivot** searches, including a pivot whose fundamental cut has arbitrarily many physical records. It does not maintain the entire oracle after actually changing its auxiliary tree.

## 1. The precise primitive

Let \(T\) be a fixed auxiliary spanning tree, \(G\) a dynamic undirected unweighted physical multigraph on its vertices. A parallel edge is a distinct unit physical record. Let \(M\) bound the count of current records, and let \(C_{\max}=O((n+M)\log^2(n+2))\) bound the total heavy-chain interaction, same-chain dyadic core records, and original tree sizes. Artificial auxiliary edges need not occur in the physical graph. The tree-cut incidence vector \(v_f\), its load \(d_f\), overlap \(p_{fg}\), and old pair \(W(f,g)\) are as in 05.

A hypothetical pivot removes a tree edge \(e\) and inserts an edge \(x\), where the old \(T\)-path \(P\) of \(x\) contains \(e\). The requested query is: find the exact least at-most-two-respecting cut in the new tree \(T'=T-e+x\) if that value is at most a specified nonnegative integer \(K\), and otherwise report greater than \(K\). Return an identifying single edge or pair of new tree edges when successful. The data structure itself stays indexed by \(T\). This is an exact threshold-capped value query, not an implicit claim of updating an arbitrary tree in the same time.

**Theorem.** There is a deterministic data structure with \(\widetilde O(n+M)\) initialization, conservatively \(\widetilde O(C_{\max}^{5/3})\) current space, \(\widetilde O(C_{\max}^{2/3})\) worst-case physical edge updates, and exact hypothetical pivot queries in
\[
\widetilde O\left(C_{\max}^{2/3}+(K+1)\sqrt{C_{\max}}\right)
\]
worst-case time. The dependence on \(K\) counts unit records, not simply an arbitrary-real cut weight. One may take the minimum of this query bound and a direct static recomputation of the new-tree two-respecting minimum in soft-linear graph size if \(K\) is very large.

The new ingredient is cancellation of large common pair support on the opposite side of the removed edge. All the \(\widetilde O(K)\) fee breakpoints below are discovered from 2D counts, not by listing the large \(v_e\) set.

## 2. Graphic pivot and all non-cross candidates

For each retained \(f\in P-\{e\}\) the new incidence vector is \(v_f\oplus v_e\); for retained \(g\notin P\) it is \(v_g\). The new edge \(x\) has vector \(v_e\). This is true coordinate-by-coordinate because toggling the tree path of a physical record upon the exchange is exactly adding the pivot path if and only if that record crossed e.

Pairs of two changed retained edges, and pairs of two unchanged retained edges, both preserve old pair values. The remaining new cross pair has
\[
D_e(f,g)=|v_e\oplus v_f\oplus v_g|,\qquad f\in P-\{e\},\ g\notin P.
\]

Use 05's fixed-tree structures to compute the least cost \(U\) amongst all non-cross cuts, including all one-respecting cuts in \(T'\), in soft-square-root time:
* single changed retained edge \(f\) has value \(W(e,f)\), a restricted query (singleton row e, other edges of P);
* a single unchanged edge has \(d_g\), and the new x has \(d_e\);
* a pair of x with changed f has \(d_f\); a pair of x with unchanged g has \(W(e,g)\);
* minima of old pairs within each of \(P-\{e\}\) and its unchanged complement can be found by temporary artificial unary prices in 05. To isolate pairs outside P, add a huge positive price to all P edges. To isolate pairs inside P except e, add a huge negative price on P and a compensating larger positive price at e, then correct the uniform two-edge shift. If the desired group has fewer than two edges, skip it. Take the huge price greater than twice the whole physical record count, so no excluded edge can be in a minimizing pair while two allowed edges exist. Restore prices after every query.

All such queries are path×preorder-interval queries or ordinary load RMQ, and the price edits are only a constant number of tree-path additions. In particular this covers cut values before or after the auxiliary pivot, not only cross-pair minima.

It now suffices to find a cross pair of cost at most \(K'=\min(K,U-1)\); cut values are integers. If \(U=0\), or \(K'<0\), no strict improvement exists. If a cross pair succeeds, take its least cost and compare with U. If none succeeds, return U if U≤K and otherwise greater than K. Thus the cross tests may safely use **strict improvement over the smallest new one-respecting cut**; this is needed for the low-R far-side pruning below. For brevity the rest writes K for \(K'\ge0\).

## 3. Endpoint group notation, count oracles, and candidate chains

Treat the two arms of P away from e separately. On one arm the edge f moves outward. Removing e,f divides T into a fixed opposite end component L, an increasing middle component \(S_f\), and a decreasing far component \(R_f^{out}\). Put
\[
S=\operatorname{supp}(v_e),\qquad
R_f=S\setminus\operatorname{supp}(v_f)=E_G(L,S_f).
\]
Here the calligraphic distinction between record sets R and vertex components \(R^{out}\) matters. In the high/low split use \(|R_f|>2K\) or \(\le2K\). These record sets are nested increasing along the arm.

A physical path meeting P enters and leaves it at most once. Its off-path pieces (if any) are root-to-endpoint paths inside attached subtrees. Hence if a fixed set of records all cross some edge of P, and a candidate g on one side of that edge carries at least a fixed positive fraction of their mass, such candidate edges lie on constantly many root-to-leaf heavy chains rooted at that side's endpoint. Disjoint descendants have disjoint endpoint mass, and a rooted tree of edges each over fraction c of mass has at most \(1/c\) leaves.

This gives a constructive count oracle, as in the preceding high/low proof. A component from one/two tree-edge removals is a union of O(1) fixed subtree preorder intervals. Rectangle counting in both endpoint orientations yields \(E_G(A,B)\) for disjoint such sets; a dynamic 2D range-report version can list all records in a rectangle in polylog overhead per output record. For endpoint mass \(E_G(A\cap I,B)\), use binary search over preorder interval cutoffs I to select O(1) quantile vertices. Root orientation away from the specified edge gives a subtree or a complement of one subtree, hence at most two preorder intervals. Spacing quantiles below half the desired fraction ensures every heavy side region contains a quantile. Root-to-quantile paths are the required chains; remove their intersection with P and split by HLD and attachment when needed. These steps use only polylogarithmic count/projection overhead per reported chain/range. Rounding integral mass and small nonempty sets is harmless (enumerate all endpoint copies if mass is bounded by a constant).

For \(|R_f|>2K\), partition f into dyadic cardinality classes \(r\le|R_f|<2r\), choose their last edge \(f^*\). Every \(D_e(f,g)\le K\) requires \(|R_f\cap v_g|\ge |R_f|-K>r/2\). Thus candidate g on either side of e carries over a quarter of the \(R_{f^*}\) record mass, all of which crosses e. There are O(1) heavy chains per class, so the opposite-side high branch yields only \(O(\log(M+2))\) path×chain products. After HLD splitting there remain polylogarithmically many products.

This chain count is only a candidate reduction. The next section supplies the previously missing fast per-product search despite arbitrarily high load.

## 4. Opposite-side high mass: cancel all shared support

Consider any product of f edges on the arm's side of e and g edges on its opposite side L. Split the requested F,G ranges into fixed heavy-chain subranges and, if needed, same-chain dyadic cross products as in 05. For a product of disjoint chain subranges, split at connector attachments so each subchain is ordered outward from the connector. For one chain's left/right dyadic product the inner split defines the connector. If e lies inside one of the **full** subchains, truncate that subchain on the side beyond e away from the other; e cannot lie in both axes of a disjoint product. These full fixed-side or truncated subchains contain the actual requested f,g ranges, and e separates the entire two subchains. Let \(c_0,d_0\) be their two closest edges to the connector, after truncation. Truncation changes at most one of these boundary coordinates relative to the fixed product.

A physical path that meets both subchains must traverse the connector, e, and their nearest edges \(c_0,d_0\). Its membership in each subchain is a prefix in the orientation outward from the connector. This is independent of whether the original heavy chains were ancestor-related, incomparable, or abutted at one vertex. In the same original chain case, the two dyadic halves are disjoint ordered edge intervals and this assertion is the ordinary prefix/suffix fact.

Define
\[
\rho_f=p_{f,d_0},\quad \rho_g=p_{c_0,g},
\qquad
\alpha_f=p_{e,f}-\rho_f,\quad
\alpha_g=p_{e,g}-\rho_g.
\]
The \(\rho_f,\rho_g\) count the shared records (meeting both of the effective subchains) that use the indicated edge; they are subsets of e-support. The difference \(\alpha_f\) counts e-records that use f and meet no edge of the opposite effective subchain. These records can never use any queried g. The full mass of e-records meeting the f subchain but missing the g subchain is exactly \(\alpha_{c_0}\), and analogously \(\alpha_{d_0}\) on the g side. These are true record-set differences, nonnegative, not approximations.

For a record of the first exclusive family, its contribution to \(v_e\oplus v_f\oplus v_g\) is \(1-\mathbf 1[v_f\text{ uses it}]\). Therefore
\[
D_e(f,g)\le K
\quad\Longrightarrow\quad
\alpha_f\ge \alpha_{c_0}-K,\qquad
\alpha_g\ge \alpha_{d_0}-K .
\]
Each \(\alpha\) is nonincreasing in the outward subchain order, since every e-crossing exclusive record uses a prefix of that side. These necessary restrictions are simple prefixes, intersected with the requested ranges. On the surviving ranges each \(\alpha\) has **at most K+1 distinct integral levels**, even when the shared support has arbitrarily many records. Each level range and its value is found by binary search in the count oracle (p from polarization); no enumeration of shared or exclusive records is needed.

Now \(p_{efg}=p_{fg}\) because e is between f and g. XOR expansion gives the exact cancellation
\[
\begin{split}
D_e(f,g)
&=d_e+d_f+d_g-2p_{ef}-2p_{eg}+2p_{fg}\\
&=d_e+\underbrace{d_f+d_g-2p_{f,d_0}-2p_{c_0,g}+2p_{fg}}_{M^*_{c_0,d_0}(f,g)}
      -2\alpha_f-2\alpha_g .
\end{split}
\]
The exclusive fees occur once each, and shared support is included only in the underbraced matrix. In particular frequently alternating huge values of \(p_{ef}\) and \(p_{eg}\) need not be applied as separate unary fee tables. The base matrix has **positive overlap** \(+2p_{fg}\); in outward/outward prefix orders its mixed differences are nonnegative, so reverse exactly one axis to make it Monge. All other displayed terms are unary. Each physical record's overlap summand is Monge in this orientation, so its insertion or removal preserves Monge. Although individual physical contributions to the underbraced value can be negative, Monge requires no entry nonnegativity.

The restricted \(\alpha\)-prefixes retain every qualifying pair; minimizing the exact expression there and accepting only value at most K gives an exact threshold search, not just a relaxed one.

If neither subchain contains e, c0 and d0 are fixed boundary coordinates. If e was inside one subchain, precisely one boundary coordinate is a variable reference. We now implement this one-reference matrix with fast updates/queries.

## 5. One-reference pair cache

For a fixed ordered product C×D with connector-relative sides, let d0 be the fixed closest column edge. Maintain, for any reference \(r\) in C,
\[
\widehat M_r(f,g)
=d_f+d_g-2p(f,d_0)+2p(f,g)
  -2\left(p(r,g)-p(r,g_0)\right),
\]
where \(g_0\) is any fixed column coordinate. A query for \(c_0=r\) subtracts the scalar \(2p(r,g_0)\), giving \(M^*_{r,d_0}\). This scalar comes directly from the fixed-tree count oracle. The mirrored construction interchanges axes and permits varying d0 instead. Keep both versions when needed. If reference e truncates no side, request a fixed boundary r.

Normalize the reference-dependent column offsets as above. Sweeping reference r in its fixed original chain order, the difference between successive normalized offset rows is a sum of suffix column additions at their mixed-core changes. For pair-record membership intervals \(I(a),J(a)\), the mixed-core change of \(p(r,g)\) factors as a product of adjacent changes of their indicators. Thus each record contributes O(1) event keys. Let \(\delta\) be the number of nonzero aggregate events; \(\delta=O(k_{CD})\). Sort by reference-gap, column coordinate, and fixed tie order. The anchor at a boundary stores the matrix plus all events preceding that separator; even a boundary inside a reference gap is legal, since all events are unary additions. To obtain actual r replay all events through exactly the gaps preceding r.

Fix a universal event-block capacity
\[
A=\lceil C_{\max}^{1/3}\rceil\quad(\text{at least }2).
\]
Store ordered events in blocks of size \([A,4A]\), except the lone or empty case. A live persistent matrix anchor is stored per block boundary. Initialize by one sweep, saving roots at block boundaries. A query clones the last applicable anchor and replays at most \(4A\) events. Add the K-level exclusive row and column offsets on the restricted feasible intervals, run the requested Monge rectangle query, and discard the temporary copy. Each K-level interval adjustment is a unary range add; temporary clipping/partition refinement described below costs polylogarithmic time per boundary. The query time is \(\widetilde O(A+K+1)\).

### 5.1 Sparse active representative axes

For disjoint original heavy chains, use 05's compressed pair interaction partitions: all pair-record membership endpoints, plus fixed connector split boundaries. Activate only one fixed-coordinate representative per constant-overlap interval, with actual \(d\)-minimum over its interval as the unary price. Every \(\rho\) or reference-dependent column offset function is constant within these intervals, because it is a sum of shared record memberships. The ordinary row term \(-2p(f,d_0)\) is likewise constant. Monge order is the original order of representatives; choosing interval minima for the \(d\) prices is valid. The sparse-active-leaf Monge crossing cache of 05 stores only active representatives' dyadic ancestors and the relevant crossing witnesses, using soft-linear space in the representative count for one anchor.

When needed for a query, refine at exclusive-\(\alpha\) breakpoint positions and requested range endpoints on the cloned anchor only. A new representative within an old interval starts with the same base overlap/row normalized/reference offset values as that old interval; use the global physical load RMQ to obtain the new actual \(d\)-minimum. Then apply the exclusive range offsets. A refinement changes only constantly many active representatives, as in 05. All representatives are fixed coordinates (e.g. interval's first edge); the winning actual edge is returned by the clipped RMQ. There is no need to expand a long interval into all its edges.

For same-chain dyadic products, the total original axis sizes are already \(\widetilde O(n)\); use their full fixed-coordinate axes. Each physical membership interval partially intersects only O(log n) dyadic nodes. A product fully covered by a physical record has no reference core event from that record, and the **unnormalized** \(M^*\) contribution is zero. Its normalized \(\widehat M_r\) contribution is merely a uniform scalar canceled at query. Thus the same event sweep is valid and near-linear to initialize over all within-chain products.

### 5.2 Updates of an anchor family

One physical record insertion/deletion changes O(1) constituent terms in this reference family:
* the two physical unary load intervals;
* the row term \(-2p(f,d_0)\), one record membership interval if the record uses d0;
* the positive overlap rectangle \(+2p(f,g)\);
* the initial normalized reference column offset at the first reference coordinate (an interval plus a constant);
* O(1) mixed event keys/coefficients for the reference sweep (and the implicitly accessed scalar).

For all existing anchors, apply the base and initial-offset changes, and for each changed event add the corresponding suffix-column coefficient difference to anchors whose fixed boundary is after the event key. This keeps their prefixes exact. Each update uses the atomic notification overlays of 05: base and unary edits are applied in a Monge-preserving order, with shared entry oracle corrected for not-yet-notified terms. If a new pair-record overlap breakpoint is needed, first refine the active partitions on every anchor using its old reference-offset prefix values, then apply the new overlap and event terms. On deletion keep old breakpoints until the removed overlap/event terms have been applied, then merge at vanished breakpoints. Each anchor always has reference-offset changes only at current pair-record breakpoints (a partial prefix within a reference gap is still a sum of such changes). Artificial unary fees used for the low-middle query do not affect these structures: they are temporary separate 05 prices and are restored before referencing the physical \(d\)'s.

Changing O(1) event keys may violate a block's occupancy. Repair by splitting an overflow into two valid sizes, or merging/rebalancing an underflow with an adjacent block. The affected union has O(A) events. Its leftmost anchor stays, and a new right anchor is made by path-copying that left anchor and replaying only the O(A) intervening events; retire irrelevant roots. No amortization is needed. Weight changes of a still-nonzero event do not affect occupancy. This gives worst \(\widetilde O(1+k_{CD}/A+A)\) per pair-family update. For same-chain dyadic products use their own event count in place of \(k_{CD}\). A record covering or missing the entire dyadic node need not notify the anchor families there: all reference-normalized entries shift uniformly or not at all, and entry values remain accessible from the actual oracle.

### 5.3 Global cache allocation and time

The full fixed-tree structure of 05 is maintained independently at threshold soft-\(\sqrt{C_{\max}}\). For the reference structure use a coarser weighted-degree threshold
\[
B'=\lceil C_{\max}^{2/3}\rceil.
\]
Call a chain reference-high if its interaction mass \(w_C>B'\). Create the two symmetric reference-direction cache families only for nonempty pairs of reference-high chains (constant many connector products each). Every chain has at most \(O(C_{\max}/B')\) reference-high neighbors, and the sum of its incident \(k_{CD}\) is \(O(C_{\max})\). Thus after a unary price interval change on a chain, updating all reference-high-pair anchors costs
\[
\widetilde O\left(C_{\max}/A + (C_{\max}/B')\,A\right)
=\widetilde O(C_{\max}^{2/3})
\]
including worst-case local block repair. Physical edits touch O(log n) chains and O(log² n) interaction records. When a chain changes reference-high status, its total incident record count is \(O(B'+\log n)\). Creating/deleting the corresponding reference families costs soft-linear in those records, because initial sparse representative setup and a single reference sweep take \(\widetilde O(k_{CD}+1)\) each. The O(log n) possible touched status transitions fit this bound worst-case. Empty interactions have no pair cache and need none.

For light pairs (at least one chain not reference-high, hence \(k_{CD}\le B'\)), simply construct the overlap-intersection breakpoint grid clipped by the O(K) exclusive fee breakpoints and requested ranges. The resulting compressed row/column sizes sum to \(O(k_{CD}+K+1)\); minimizing a Monge product by SMAWK costs \(\widetilde O(k_{CD}+K+1)\). The true pair entry and reference boundary stat are accessed on demand. Both zero-interaction pairs and partial products are covered. Same-chain products use their independently maintained dyadic reference families; O(log n) partially touched nodes after a physical membership interval edit, with total event count bounded by \(C_{\max}\), still gives soft \(C_{\max}^{2/3}\) worst update as above.

Total near-linear initialization follows by the pair record bound and the O(n log n) same-chain dyadic axis sizes. Their mixed core events are O(1) per partial-node physical interval contribution, sum soft-linear. Initial reference sweeps with path copying allocate only soft-linear historical nodes overall. For the **current-space** theorem we conservatively count each live anchor's entire reachable cache even if its storage eventually diverges from other roots. A compressed inter-chain family uses
\[
\widetilde O\big((1+k_{CD}/A)(1+k_{CD})\big)
\]
space. A within-chain product with fixed axis size \(s_u\) and event count \(k_u\) uses \(\widetilde O(s_u(1+k_u/A))\). Total \(\sum k_{CD},\sum k_u,\sum s_u=O(C_{\max})\), so the bound is \(\widetilde O(C_{\max}+C_{\max}^2/A)=\widetilde O(C_{\max}^{5/3})\). This is deliberately not claimed to be near-linear current space. A fresh query's temporary version requires only its polylogarithmic per-event path copies and fees, discarded afterward. If K exceeds the number of meaningful distinct levels, there are at most the physical record/coordinate counts; use static fallback if needed.

One can enforce the current-space count without synchronously freeing a huge retired anchor. Use reference counts on constant-degree persistent objects, enqueue obsolete roots, and reclaim in small increments. Process at least as many reclaimable dead nodes per update as newly allocated nodes, unless the queue is empty. Every unreachable DAG component has a first zero-reference node once obsolete root references are removed, so empty queue implies all nodes remaining are reachable. If reclamation consumes the allocation budget, allocated size cannot increase; otherwise the remaining size equals the bounded reachable size. This gives the stated space bound plus transient allocation, with no extra worst-case traversal beyond allocation work. Balanced dictionaries, tree nodes and crossing-cache records can be implemented with constant-degree child links. Retiring a whole pair family on status change fits the same incremental policy.

Combining Sections 4--5: the entire high-R opposite-side branch has only polylogarithmically many products, each requiring \(\widetilde O(B'+K+1)=\widetilde O(C_{\max}^{2/3}+K+1)\) worst-case time (the reference-high cache is faster than this bound). In particular no large common support is explicitly scanned.

## 6. High R on the same side: a single relevant attachment jump

A candidate g on the f side of e cannot be attached beyond f when \(|R_f|>2K\): no R_f record has an endpoint beyond f, so none crosses that g, forcing more than K mismatches. Thus its off-P branch attaches to a vertex j in the middle component \(S_f\) between e and f.

Let \(J_j\) denote the mass of e-crossing physical records whose endpoint on the f side projects onto precisely j on P. These attachment masses are the jumps of the nested totals \(|R_f|\). If g attaches at j, every e-record traversing g has its endpoint in that attached off-P subtree, so \(p_{eg}\le J_j\). It also belongs to \(R_f\), since its path crosses e but not f. No physical record can traverse all e,f,g in this Y topology. In particular for the S-coordinates the mismatch count is \(|R_f|-p_{eg}\). To have \(D_e\le K\) therefore requires
\[
|R_f|-J_j\le K,\quad |R_f|>2K,\quad
p_{eg}\ge |R_f|-K.
\]
So the cumulative attachment mass strictly before j is at most K, and \(J_j>K\). There is at most one j with these two properties along the arm: after any such jump the preceding mass for all later jumps exceeds K. It must be the jump of the first \(|R_f|>K\), found by binary search (start at the virtual position f=e with empty middle set). If the actual first jump fails the necessary conditions, no such candidate exists.

Restrict f to edges beyond that attachment with \(2K<|R_f|\le J_j+K\). Its total variation there is at most K, because \(|R_f|\ge J_j\). Let \(R_{\min}\) be the first qualifying f's mass. Restrict g to attached branches at j with \(p_{eg}\ge R_{\min}-K>J_j/2\). Thus O(1) rooted heavy chains cover all such g, and their eligible p values range from \(R_{\min}-K\) to \(J_j\le R_{\min}\), width at most K. Discover these chains and bounds by Section 3's endpoint-count rule. Both \(p_{ef}=d_e-|R_f|\) and \(p_{eg}\) have at most K+1 levels on the remaining ranges.

Now use the Y identity
\[
D_e(f,g)=W(f,g)+d_e-2p_{ef}-2p_{eg}.
\]
The two fees are O(K+1) constant intervals. Split by fixed chain connectors as needed. For light pair products use clipped SMAWK on the O(k+K+1) breakpoint-compressed matrix; for high pairs use 05's dedicated Monge cache, applying the small fees on a temporary copy or a reversible temporary local overlay and restoring. In 05 the heavy threshold is lower than B', so every reference-high pair also has the dedicated ordinary W structure. The same-chain products use their dyadic caches. This costs \(\widetilde O(B'+K+1)\) over all same-side high candidates, and does not enumerate the large jump records.

## 7. Low R: all sides

Let \(F_0\) be the prefix with \(|R_f|\le2K\), and \(f_0\) its last edge. Put \(R=R_{f_0}^{out}\), \(S_0=S_{f_0}\), and
\[
C_0=E_G(L,R),\qquad u=E_G(L,S_0),\quad |u|\le2K .
\]
All C_0 records use e and every f in this prefix. (Here C_0 is a record set, not an interaction-complexity parameter.) Every off-P g lies inside one of L,S_0,R. Report the list u in soft \(K+1\) time from the endpoint data structure. Put \(u_f=|u\cap v_f|\), \(u_g=|u\cap v_g|\), \(p^u_{fg}=|u\cap v_f\cap v_g|\).

**Opposite L.** Every record traversing both f and g crosses e, hence \(p_{fg}=|C_0\cap v_g|+p^u_{fg}\). The huge common-core overlap cancels in the XOR:
\[
D_e(f,g)
=d_f+d_g-|C_0|+|u|-2u_f-2u_g+2p^u_{fg}.
\]
Partition f by the O(K) membership breakpoints of u. For each constant row membership pattern \(b_f(a)\), maintain \(d_g-2\sum_{a\in u:\,b_f(a)=0}\mathbf 1[g\in P_T(a)]\) on *all* g in L minus P via a temporary ordinary HLD load tree. Over the f sweep each u record changes membership at most twice, giving O(K) path additions. Minimize the row \(d_f-2u_f\) in the unmodified load tree and the temporary column minimum on the whole allowed preorder interval set, independently. Restore afterward. This handles the entire side in \(\widetilde O(K+1)\).

**Middle \(S_0\).** No C_0 record uses g. XOR yields
\[
D_e(f,g)=W(f,g)-|C_0|+|u|-2u_f-2u_g+4p^u_{fg}.
\]
For each constant f pattern apply a shared artificial price to every tree edge y,
\[
a_y=\sum_{a\in u}(-2+4 b_f(a))\mathbf 1[y\in P_T(a)].
\]
This gives \(a_f=2u_f\), so
\[
D_e(f,g)=W_a(f,g)-|C_0|+|u|-4u_f .
\]
There is no double-counting of the row fee: the subtracted \(4u_f\) both cancels the added \(+2u_f\) and implements the required \(-2u_f\). Use 05's global pair query on the f interval and all allowable edges in \(S_0\setminus P\), with the temporary unary price. As f sweeps there are O(K) tree-path additions and O(K+1) restricted queries, followed by restoration, in \(\widetilde O((K+1)\sqrt{C_{\max}})\) time. This avoids enumerating the many middle off-P chains.

**Far R.** Here f lies between e and g, so \(p_{efg}=p_{eg}\) and
\[
D_e(f,g)=W(f,g)+d_e-2p_{ef}+2p_{eg}.
\]
Every e-record using g is in C_0, and is already in v_f, so its XOR contribution is 1. Thus \(D_e\le K\) requires \(p_{eg}\le K\). Also \(p_{ef}=|C_0|+u_f\) has variation at most 2K across the prefix. On candidate chains we will have at most K+1 fee levels for \(p_{eg}\).

It remains to avoid enumerating all R branches. Let \(A_g\) be the away-from-P subtree of g, contained in R. The new single cut of f is \(c(S_f)\), and that of g is \(d_g\). Since the two shores are disjoint, the target pair equals \(c(S_f)+d_g-2E_G(S_f,A_g)\). We only seek strict improvement over all new single cuts (Section 2). Hence \(E_G(S_f,A_g)>c(S_f)/2\). In particular it exceeds \(s_f/2\), where \(s_f=|E_G(S_f,R)|\le c(S_f)\) is monotone increasing. Zero s_f cannot qualify. Group f by dyadic \(r\le s_f<2r\) values and choose the last f* of each group. A successful g carries >r/2 of the <2r crossing records from \(S_{f^*}\) to R. All traverse f0, so the count/quantile heavy-chain argument of Section 3 gives O(1) rooted chains per dyadic class. Restrict these chains to \(p_{eg}\le K\) by binary search (monotone along a chain rooted away from P).

Apply the two O(K+1)-level unary price functions in the displayed W formula to each of the resulting polylogarithmically many f×chain products, using the same light clipped SMAWK or high ordinary 05 Monge cache as in Section 6. This costs \(\widetilde O(B'+K+1)\) total. No per-chain expansion of C_0 is needed.

This completes all branches. Take their least qualifying result; together with Section 2 it proves the theorem's exact threshold-capped answer and complexity.

## 8. What can be reused across multiple actual exchanges?

The theorem above is useful even for a high-load removed edge. It does **not** imply that maintaining the data after actually applying that exchange is cheap. Here is a rigorous multi-exchange reuse lemma in the special case of small union support.

Fix base tree T; let T' result from h actual swaps. Let S_* be the union of the current-at-the-time physical support sets of every removed basis edge in those swaps, together with every physical record inserted or changed since the base state (deleted records may be discarded). As a record-set size bound one may count all historical collected records, even those later deleted. For any current physical record outside S_*, its incidence bit was zero on each removed pivot edge when that pivot happened, and it was present in the base state. Induction using the graphic XOR identity shows:
* every retained base edge has the same incidence bit outside S_* as it has under the base T;
* every current new tree edge has zero bit outside S_*.
This holds without requiring the actual modified tree to contain the old physical graph. In particular if each removed edge had load at most K and there were q physical edits, then \(|S_*|\le hK+O(q)\) (for unit record insert/delete); arbitrary high-load swaps remove this bound.

Temporarily remove the current records in S_* from the fixed-tree physical graph index, obtaining H; base retained-edge pair scores in H are exactly the unchanged part of current T' scores. In T', take the Steiner subtree of all current endpoints of S_* plus the endpoints of new tree edges. Mark its terminals and branching vertices. It has O(|S_*|+h+1) maximal segments between marked vertices (if no terminals at all, the skeleton is empty). The S_* incidence mask is constant along each segment because no record endpoint lies internally there. Every new tree edge has both endpoints marked, so split it out as an individual segment; all remaining segment paths consist solely of retained base edges, hence are also paths in T. Off-skeleton retained edges have mask zero.

The skeleton is constructible using the usual virtual tree on marked vertices (sort by current Euler order, insert consecutive LCAs, form the ancestor tree); with a dynamic current-tree order/LCA interface this costs soft-linear in the number of marks. Each virtual segment's whole S_* mask is obtained by XOR-ing record ID bits at its two terminal endpoints and computing the subtree bitwise XOR in the virtual tree. This is an exact mask, not a collision-prone fingerprint; \(|S_*|\)-bit words or packed bitsets give O((|S_*|+h)^2) conservative time/space for all masks. Any pair of current segments has a fixed S_* Hamming contribution.

For two distinct retained segment groups, query their fixed-base H pair minimum by 05 and add their mask distance. Within a segment the common mask cancels; obtain the pair minimum restricted to that path by a huge temporary unary price excluding all other edges. Treat the off-skeleton zero-mask group separately: for its internal minimum exclude all skeleton paths and removed old edges by such unary injections; for a segment×zero-group query the complement is a union of \(O((|S_*|+h+1)\log n)\) base preorder intervals (path pieces and removed old edges), so 05's restricted query with that many intervals costs the same linear factor times its soft-square-root rate. New-tree-edge vectors are zero in H, so their pair scores with retained edges reduce to the latter's \(d^H\)-minimum plus mask distance, and new-new scores have only mask distance. Single cuts similarly reduce to unary minima and mask size. Empty/one-edge groups are skipped as appropriate. Then restore S_* records and temporary prices.

With \(r=O(|S_*|+h+1)\), this gives an actual multi-swap correction algorithm in \(\widetilde O(r^2\sqrt{C_{\max}})\) per exact answer (including temporary S_* deletions and restores), not just a counting lemma. The exact current minimum could be stored while continuing to use the old T oracle up to a periodic rebuild. It does not solve the unrestricted high-load case: a single removed auxiliary edge can carry \(\Theta(M)\) records, giving r too large even though the one-pivot method above would have handled its restricted cross search without listing those records.

## 9. Global mincut consequence and exact remaining limitation

The fixed-tree short-lived cover from Kenneth-Mordoch--Krauthgamer, arXiv:2607.10689v1, Lemma 2.2, uses polylogarithmically many trees of one snapshot for \(O(\lambda)\) updates. Applying 05 instead of their linear 2-respecting minimization helps sparse query cost, but not the main preparation cost of rebuilding the exact physical quotient and fresh tree packings. In the previous deterministic worst-case general mincut theorem (03), middle scale L uses an NI graph of \(M=O(nL)\) physical records, frozen quotient size \(O(\phi M)\), and lifetime \(O(L)\). Its preprocessing budget \(O^\sim(\phi M/L)=O^\sim(\phi n)\) is independent of how fast the value query is. Near the low/middle crossover \(L=n^{1/13}\), the required conductance \(\phi\gtrsim\mathrm{polylog}(n)/L\) keeps this worst-case budget at the \(n^{12/13}\) scale. A hypothetical-pivot oracle that does not update T cannot by itself remove this reconstruction.

If all actual guide swaps had removed-edge load ≤K and only h swaps/physical edits occurred between rebuilds, the preceding batch bound with O(M/h) distributed rebuild cost would give a concrete tradeoff; for general greedy/sampled guide swaps, no such **physical support load** bound is proved. The queried graph may be sparse but the support of an individual guide-tree edge may still be huge. The high-mass cancellations in Sections 4 and 6 are specific to a single pivot and a qualifying two-respecting cut; they do not imply that all bits flipped by the pivot can be represented by an O(K)-record correction for use in the next arbitrary pivot.

Thus the exact remaining global obstacle is **multi-pivot correction with arbitrary high physical support**, or a truly incremental quotient/guide construction whose recourse does not require such a correction. The present theorem removes the high-load single-exchange search obstacle, with a rigorous worst-case exponent for that primitive, but no unrestricted general dynamic mincut improvement over \(12/13\) is asserted.


## 10. Small independent identity checks

A separate randomized exact-bitset check on 3,000 small trees (6--15 original vertices) and random simple physical graphs verified the graphic pivot incidence identity for 29,114 retained/new edge cases, the low-R side formulas for 25,591 pairs, the opposite-side shared/exclusive cancellation and necessary alpha-prefix bounds for 11,338 products/pairs, and the same-side unique large attachment condition for 39 successful high-R cases. It also checked the low-far-side fee bound on qualifying pairs among 5,083 such pairs. All checks passed. These tests validate the algebra/structure, not a large implementation or independent timing of the dynamic Monge cache.
