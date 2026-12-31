# Fully dynamic exact 4-cycle counting in ~O\(m^0.603\) worst-case time
**Research checkpoint, 2026-12-31.** Self-contained dynamic algorithm; mathematical proof and small-graph validation, no Lean claim. The fast multiplication step uses known square/rectangular matrix multiplication upper bounds. All updates and choices are deterministic.

## 1. Statement and prior work

For any fixed \(\alpha\) strictly satisfying the inequalities below, an initially empty undirected simple graph on labeled vertices supports edge insertions/deletions and returns the exact number of (not necessarily induced) simple 4-cycles after each physical update in \(\widetilde O((m+1)^\alpha)\) worst-case word-RAM time, with (m) the CURRENT edge count (old and new counts differ by one). No future edge/time cap is supplied. Data structures are polynomial space; the construction uses \(\widetilde O((m+1)^{1+\alpha})\) live record slots, or the same bound in terms of historical maximum m for total reserved/touched address space.

Assadi–Shah (2025), [An Improved Fully Dynamic Algorithm for Counting 4-Cycles in General Graphs using Fast Matrix Multiplication](https://arxiv.org/abs/2504.10748), give an \(O(m^{0.65686})\) worst-case bound with a conditional \(m^{1/2-o(1)}\) OMv lower bound. The use of phases, batching middle-layer updates, and degree-based wedge tables is due to this line of work. The improvements here are **per-edge light-port tags with one-edge promotion**, **immutable signed recent-event prefix/tail tags** (instead of moving an entire vertex between classes), **only query-relevant old products**, **large-low dense-chunk multiplication**, and two independently scheduled snapshot rebuilds. In particular there is no claim to improve the general OMv barrier.

We show the sufficient conditions (all parameters relative to an edge scale (M)):
* \(3/5<\alpha<2/3\);
* \((\omega-1)(1-\alpha)<\alpha\);
* the rectangular product shape \(M^{a}	imes M^h\) by \(M^h	imes M^h\), \(h=1-\alpha, a=1-\alpha/2\), has exponent strictly less than \(2\alpha\).

Even square-only block multiplication gives \(\alpha>\max\{3/5,\omega/(\omega+3/2)\}\), i.e. \(\alpha>0.612537161\) using the conservative 2025 bound \(\omega<2.371339\). Table 1 of [Alman, Duan, Vassilevska Williams, Xu, Xu, Zhou, More Asymmetry Yields Faster Matrix Multiplication](https://arxiv.org/html/2404.16349v2) gives \(\omega(1,1.5,1)\le2.794633\) and \(\omega(1,2,1)\le3.250035\). By permuting tensor dimensions and taking Kronecker products (convex interpolation of exponents),
\[
\omega(1,k,1)\le 1.428427+0.910804k\quad (1.5\le k\le2).
\]
Thus for \(a/h\in[1.5,2]\) the third sufficient inequality is
\[
1.428427(1-\alpha)+0.910804(1-\alpha/2)<2\alpha.
\]
It is satisfied for \(\alpha>0.60230020425719\ldots\) in a neighborhood of that value. In particular **\(\alpha=0.603\)** has a strict margin: \(h=0.397\), \(a=0.6985\), exponent \(1.203282113<1.206=2\alpha\). No asserted new matrix multiplication result is needed.

We prove exact integer counting. All quantities inside an epoch are bounded by a fixed polynomial in M because a frozen graph has O(M) edges and a recent log O(M) signed events. Fast matrix products can be computed modulo a sufficiently large prime power with O(log M) bits: fix a constant-size bilinear multiplication algorithm over ℚ with exponent approaching the selected upper bound, choose one fixed prime not dividing its coefficient denominators, and reduce its fixed rational identities modulo powers of that prime. Tensor-recursive algorithms preserve those identities. A modulus larger than twice a polynomial bound on integer entries/sums permits exact signed recovery. Its bit length and deterministic basic ring operations add only polylog factors. This avoids finding a large new prime per epoch; strict inequalities absorb fixed exponent slack in the matrix multiplication. Vertex identifiers occupy O(log n) bits; absent dictionary keys represent zero.

## 2. Reduction to a three-path oracle

Let A, B, C be matrices of directed bipartite adjacencies on consecutive, disjoint layers U,X,Y,V. An oracle supports single-edge edits in A,B,C and answers an arbitrary pair (u,v) with exact entry (ABC)[u,v]. Maintain the fourth adjacency D between V and U separately. When an edge of D changes, add/subtract this entry. Four rotated copies of the oracle handle edits in any of the four layers. All copies may receive a no-op clock tick for edits not in their own A,B,C, so schedules count global arrivals and use the same total edge scale.

For an ordinary undirected graph G, make four layer copies and insert both orientations of each physical edge in each consecutive layer relation (including the closing relation). A physical edge edit gives eight layered single-edge edits. The total layered 4-cycle count after all eight is the number of oriented length-four closed walks in G, trace\(Adj^4\). In a simple loopless graph a non-simple closed walk of length four must repeat one or both opposite vertices. The doubly repeated case contributes 2m (one directed walk per edge orientation). Each singly repeated case contributes sum_v deg(v)(deg(v)-1), once for each choice of opposite coincidence. Hence
\[
C_4(G)=\frac{\operatorname{tr}(Adj^4)-2m-4\sum_v\binom{\deg v}{2}}{8}.
\]
The degree sum updates in O(1). Thus it suffices to solve the layered three-path oracle. Artificial intermediate graph states between the eight edge edits are valid simple layered graphs; no user output is required until the eighth.

## 3. Parameters, sparse dictionaries and scheduling convention

For an edge scale M let \(T=\lceil M^\alpha\rceil\), \(H=\Theta(M/T)\), and \(K=\Theta(T^3/M)\). Choose integer even phase lengths in Section 9. Constants and rounding may be absorbed. We have \(H\le O(T)\), \(K=o(M)\), (K H/T=O(T)), (M H=O(KT)) (strictly lower exponent for alpha>3/5), and \(T^2\le O(MT)\).

All dictionaries/lists/sets admit deterministic balanced-tree operations in logarithmic time. In particular, the frozen snapshot dictionaries permit O(log n)-time occupancy of any tagged edge; absent entries are zero. We maintain a dictionary of aggregate weights in each tag piece, and adjacency indices allowing row/column scans; for recent events one may retain the lists of individual signed events to obtain a bound on a scan even when weights cancel. All cost bounds below suppress polylog factors. No data structure scans the entire vertex universe n during initialization: it enumerates actual edges, nonzero degree lists, and bounded ID sets.

A matrix multiplication or enumeration job can be paused at the elementary instruction level and resumed with its program state; any proven total work bound W gives a deterministic schedule executing at most a fixed W/L operations per real arrival for L arrivals. Exponent slack and constants permit a prescribed deadline. This is worst-case pacing, not amortization.

## 4. A global light-port service, without vertex-label migration

At a vertex x of X, call the incident endpoints of the A and B relations its **ports**. Maintain the invariant that exactly min(degree(x), T_g) live ports are light, all others heavy. At y of Y do the same using B and C. The parameter \(T_g=\Theta(T)\) will come from an independently scheduled large phase (Section 9). A live A/C edge has one such tag; a B edge has tags at both ends. A vertex with a nonempty heavy list is in D_X or D_Y. There are O\(M/T_g\)=O(H) such vertices per layer.

Insertion: if light list not full, mark the newly inserted port light; otherwise mark it heavy. Deletion: remove the tagged port; if it was light and heavy ports remain, choose one heavy port by a deterministic ordered dictionary operation and promote only that one to light. This makes O(1) edge-tag changes per update, including both ends of B. No bulk reclassification occurs.

Write old tags L,H. Maintain four wedge tables
\[
W^X_b(u,y)=\sum_x A^L(u,x) B^{L,b}(x,y),\qquad
W^Y_a(x,v)=\sum_y B^{a,L}(x,y)C^L(y,v),
\quad a,b\in\{L,H\}.
\]
A changed light A edge updates the first pair of tables by scanning B's light ports at its connector \(<=T_g\). B edge insertion/deletion updates W^X if its X tag is L by scanning light A ports, and W^Y if its Y tag is L by scanning light C ports. A C edge is symmetric. A promotion of an already live edge is deletion of its old tagged entry followed by insertion of its new tagged entry. If a B edge promotes at Y, its X tag may still be L; the W^X contribution simply moves between the two b tables, still scanning <=T_g light A ports. Handle two promotions in sequence, using current tags. The algebraic invariants hold after each primitive update; temporary light list sizes never exceed their caps. No query is served midway through a physical edit. Thus a global service edit costs O\(T_g\) worst-case.

Use path-copying balanced dictionaries for the graph tags, vertex lists, dense sets, and all four tables. Freezing all roots gives an exact immutable graph/port/wedge snapshot, in O(1) root assignments. Each version has O(M T_g) potential nonzero wedge entries: sum over connectors of product of its two light list sizes is <=T_g times total live ports. Over O(M) edits it allocates ~O(M T_g) total new tree nodes. There is no full table rebuild in a small phase. This solves the potential MT initialization bottleneck.

## 5. Small-phase instance: frozen matrices and permanent recent tags

The instance begins from an exact frozen graph+light-port+wedge snapshot. Denote old adjacency matrices A0,B0,C0. New edits are logged as **signed events**, not moved between classes. Each update to a matrix is a unit +1/-1 event on one entry. Keep all events of the current instance, including repeated additions/deletions; their sum A1/B1/C1 is the exact difference from the frozen matrix. There are at most O(K) arrivals, as scheduled below.

Tag new events permanently:
* At x keep a monotone event counter for arrivals incident from A1 or B1. The first T at this connector receive normal tag N, later events receive tail tag R. At y do the same for B1 or C1.
* At an outer endpoint u, count A1 events; first T have outer low (L) tag, later events outer high (H) tail tag. Similarly C1 at v.
* Keep the sets R_X,R_Y of vertices that received any interior tail tag and H^1_U,H^1_V that received any outer high tail tag. Each has size O(K/T). An ID is added only when its first tail event arrives; no old event is retagged. Each normal list is bounded by T individual events, not merely distinct support.

The old outer endpoint is simply high if its frozen A0/C0 degree is >T, low otherwise. There are O(H) old high endpoints. The old outer classification is fixed for the instance and can be checked on the queried endpoint; the globally stored frozen wedge table does not need to split its rows. For tables involving recent A/C pieces, their new outer tags *do* distinguish different pieces of a row/column.

Each piece of A0/A1 has an outer and one interior tag; B pieces have two interior tags; C pieces have one interior and an outer tag. There are a constant number of matrices. The signed aggregate of all pieces is the current A/B/C. A deletion of an old tagged edge might be a normal or tail event, and need not have the old edge's tag: cancellation works AFTER summing pieces by distributivity. Store weights as signed integers. Query pieces with zero support contribute zero.

For an individual triple of matrix pieces, classify its X connector by the two incident tags:
* R-type if at least one tag is R: its index belongs to R_X.
* D-type if no R and at least one old tag H: its index belongs to the FROZEN D_X.
* L-type otherwise: both tags are old light L or recent normal N.
Do the same at Y. The first two types restrict the connector to small explicit sets. In a wedge through an L-type connector, each participating input list has size at most O(T) (old light bound T_g, recent normal bound T). Notice that an old globally heavy vertex can still generate paths through two of its light ports. The classification is on **the edges of the term**, not the vertex as a whole. No movement or recomputation when a recent counter crosses T.

## 6. Small-phase instance: exact maintained tables and initialization

The frozen roots give all old-old L-type wedge tables from Section 4. If an old A0 row or C0 column is restricted to its high/low class, its entry is simply the corresponding unrestricted old table entry when the queried row/column is of that class, otherwise zero. This is a read-only view, not a copied table.

Maintain:
1. **L-type wedges.** For each compatible pair of matrix pieces whose incident tags at the middle connector are L/N, including arbitrary opposite-port tag on B, keep the pair product. If both are old, use frozen roots. All other pair products start at zero. A change in one factor changes one row/column: scan the other factor's <=O(T) actual light/normal ports and add signed contributions. Opposite B-port labels and new outer tags are part of each piece; there are only constantly many tables. An aggregate may cancel to zero, which does not invalidate the event-scan bound. This supplies all products A B through L-type X and B C through L-type Y.

2. **Old HH full triple.** For all high frozen U and V endpoints compute \(A_0^H B_0 C_0^H\), ignoring interior tags. First make \(A_0^H B_0\) by scanning every frozen B edge and all O(H) high U IDs, testing A adjacency. Next loop over every C edge to a high V and all high U, accumulating from the first product. Each stage O(MH), no FMM, even if there are M interior vertices. This is queried directly for the all-old HH case.

3. **DD tables with frozen B0.** For each old A0 piece and B0 piece compute their pair product restricted to x in frozen D_X, y in frozen D_Y (and their piece tags). Enumerate actual A0 edges at x in D_X and all O(H) y in D_Y with B0 adjacency lookup. Total O(MH). For each recent A1 piece whose interior tag is normal N and each B0 piece, maintain the same restricted pair product from zero. Updating A1 scans the frozen D_Y list; B0 is fixed. Cost O(H). If recent A1 has R tag, no DD/no-R query uses it. No DD table with recent B1 is necessary: if some outer matrix is also recent and no R tag, their common connector's two tags are N, so that connector is L-type. The sole remaining \(A_0B_1C_0\) product is handled separately in Section 8.

4. **Mixed LL/HH triples.** For each tagged (A_i B_j C_k), with \(i=1\) or \(k=1\), both outer pieces high, and both connectors L-type (all interior tags L/N), explicitly maintain full entry table. All these tables start at zero. A1 event updates its row by iterating the opposite high set \(old H or recent tail H^1\), using the maintained B C L-type wedge at that event's connector. C1 is symmetric. B1 event updates an outer product: loop over high U,V sets for these particular pieces, retrieve A and C weights and add their signed product. At least one high set is recent and has O(K/T) IDs, the other O(H+K/T)=O(H), so total O(KH/T)=O(T). For a newly added high-tail row or column, all its previous events in that particular tail piece were zero; entries initially zero exactly, with no past-row insertion work. Its first event is handled using the current opposite wedge and thus includes all earlier events in the other factors. This is why no large degree-class transition is needed.

The only nonempty static tables beyond borrowed frozen roots are item 2 and the old item 3. Scan frozen adjacency/degree/dense-ID lists in O(M) and compute those tables in O(MH). All dynamic-piece maps start empty: constant number of empty roots; no preallocated dense zero rows. Warmup (Section 8) has fixed A0,C0 and initially empty B1, so it too starts with empty aggregate roots plus the same O(M) degree-list scan. Total instance setup O(MH), within its first-half scheduled budget.

## 7. Small-phase query and exact partition of all eight terms

Expand \((A_0+A_1)(B_0+B_1)(C_0+C_1)\).
* For term 000, if both frozen endpoints high, use the old full HH triple directly, without expanding its tags.
* For term 010, use the fixed-A0,C0 dynamic B1 oracle (Section 8), without expanding its tags.
* For the remaining terms and for 000 when not HH, sum over a constant number of tag triples and query as follows. In a piece where the queried old outer endpoint is not of its specified class the term is zero.

For connectors R/D/L as in Section 5:
- If both are non-L and at least one R, enumerate the corresponding actual R_X/R_Y or frozen D_X/D_Y sets, multiply the three appropriate tagged entries for each pair, and sum. O\((K/T)H+(K/T)^2\)=O(T). No global current degree assumption is used for R.
- If exactly one non-L, enumerate that set (size O(H)) and use the L-type wedge through the other connector, multiplied by the tagged edge to the queried endpoint. For example with X non-L and Y L, sum A(u,x) times the B C wedge at (x,v). The opposite tag on B is exactly part of the table key.
- If both D, B must be B0 (otherwise one recent outer matrix yields N,N or R at a connector, not D; the only 010 possibility already handled). Retrieve the A_i B0 DD wedge in item 3 and iterate y in frozen D_Y, multiplying by the tagged C(y,v). O(H). If i=1, its x tag is N, since the case excludes R. Restricting both connectors to D sets includes precisely the possible supports of this tag term.
- If both L and at least one outer piece low: iterate that piece's nonzero adjacency (<=T old neighbors or <=T recent signed prefix events) and use the opposite L-type wedge. Signed weights/prior cancellations are handled by addition/multiplication.
- If both L and both high: all-old HH and only-new-B were already handled, otherwise at least one outer matrix is recent. Use the mixed triple table in item 4.

Every term and tag choice falls in exactly one case (some choices have empty supports). Each costs O(T); all tables receive exactly the single-entry product derivative for each update to a recent matrix. The sum is the requested exact entry. This handles all eight expansions independently of update order, including repeated and canceling edges.

## 8. Fixed outer matrices A0,C0; only B delta changes (warmup)

This is the needed special oracle for 010. It also gives a useful stand-alone fixed-outer problem. Static A,C have O(M) edges. B is a signed event stream. Maintain its full signed aggregate dictionary (for direct queries); store its last two chunks of at most T events. Older chunks are already incorporated into cumulative tables.

Classify A rows and C columns by frozen degree:
* high (degree >T);
* medium (H <= degree <=T);
* low (degree <H).
There are O(H) high endpoints and O(M/H)=O(T) high+medium endpoints. For *large-low* endpoints, low degree >sqrt(T), there are O(M/sqrt(T)) rows or columns.
Use the same H=Theta(M/T) with integer rounding.

Each completed chunk of T events is analyzed independently after it freezes. Call a B left/right connector sparse within that chunk if its **number of events** <=t=Theta\(T^2/M\)=Theta(T/H), dense otherwise. At most O(T/t)=O(H) dense vertices on either side. Partition the chunk into three disjoint groups by these local labels: left sparse; left dense and right sparse; both dense. They are tags local to a sealed chunk and never migrate. Even repeated opposite edits count toward the degree bound; signed sums cancel linearly.

For the chunk, compute and then accumulate:
* \(A^{H\cup M}B_{chunk}\) and \(B_{chunk}C^{H\cup M}\). Iterate the at most O(T) such endpoint IDs per each of T events, O\(T^2\); test membership in frozen A/C.
* \(A^H B_{chunk} C^H\). The first product restricted to high U has H rows and at most T nonzero middle columns. Multiply H x T by T x H; block into ceil(T/H) square H products. Total \(O(T H^{\omega-1+\eta})\le O(T^2)\). Form input matrices by querying frozen C on the relevant T middle and H high IDs, <=TH.
* For low endpoints, store \(A^L B_{left\ sparse}\) and \(B_{left\ dense,right\ sparse} C^L\). In the first loop over **actual A edges** from low rows (O(M)), then over up to t signed chunk events at their incident left connector. Symmetric right group from actual C edges. Total \(O(Mt)=O(T^2)\). Accumulate only produced entries in sparse dictionaries. This bound does not multiply number of vertices by maximum row degree. No restriction on the number of tiny vertices.
* For the both-dense group, store \(A^{large\ low} B_{DD}\) and \(B_{DD} C^{large\ low}\), **not** all low rows. The set of larger low rows has size <=O(M/sqrt(T)); both dense connector sets <=O(H). Exact matrix shape \((M/\sqrt T)\times H\) by \(H\times H\), symmetrical for C. Construct all actual needed dense input cells and output entries within the multiplication budget. Square-only blocking cost \(O((M/\sqrt T)H^{\omega-1+\eta})\). Rectangular cost by Section 1 is \(O(M^{1.428427h+0.910804a+\eta})=O(T^2)\) for alpha=.603 and small fixed eta. Output size \((M/\sqrt T)H\) is no larger. Add results to cumulative dictionaries with polylog overhead.

The total completed-chunk build+add work is ~O\(T^2\). Use a persistent cumulative root plus a private root into which to add the newly computed chunk; only switch to the private aggregate after the entire chunk finishes. After a chunk closes, spread the computation over the next T B events, each with O(T) work, even if other operations interleave. At a boundary first finish previous job, commit its aggregate, then schedule the just-closed chunk. Thus any query has at most one full pending and one current partial chunk to scan directly. No query sees a partially committed chunk or scans an unbounded list of older chunks. The number of B events within a graph phase may be zero; in that case no work deadline is missed, and the pending chunk simply remains one of the two explicitly scanned chunks.

Query:
* If both endpoints low and degree product <=T, directly enumerate their neighbor pairs using the FULL signed B aggregate, not its processed prefix; return immediately.
* Otherwise brute force the <=2T pending/current events and add the result for processed chunks:
  - HH: stored high/high triple entry.
  - One endpoint high/medium, other not high: enumerate neighbors of the not-high endpoint \(<=T\), look up the appropriate stored high/medium wedge. Symmetric if needed.
  - Both low with degree product >T: use sparse-left wedge by iterating C neighbors and sparse-right wedge by iterating A neighbors. For DD, at least one endpoint's degree >sqrt(T); look up its larger-low DD wedge and iterate the other endpoint's neighbors \(<H<=T\). The three chunk-local groups are disjoint and sum precisely, even if different chunks use different connector labels.

Every B edit and query costs ~O(T) worst-case, using cumulative signed aggregate maps. This warmup proof is independent of any dynamic vertex classification or cap transitions.

## 9. Actual worst-case startup, two clocks and snapshot/catch-up

We use two nested but independent rolling rebuild schedules. The global light-port service has large phases of order M actual arrivals and freezes its roots for small-phase instances. The small-phase controller has phases of order K=M^{3alpha-1}. For both use M=max\(M_min,m+1\) based on actual total current edge count just before phase start, where M_min is a sufficiently large fixed constant depending only on alpha. This ensures all phase lengths even, positive and, picking constant factors, small K << large P and P <=M/8. Both are o(M) or fixed fraction M respectively. Very small m is absorbed by a constant factor. At every update total m changes by at most one (layered rotations use global arrivals, including no-ops); neighboring phase scales are therefore within constant factors of current m+1. In particular frozen global light cap T_g is within constant factors of small-phase T. The bound is in terms of CURRENT m, not an asserted future cap.

**Large/global phase.** At start, retain active light-port service (built from previous phase snapshot, already replayed to now). Freeze its exact current graph root. Compute new parameter T_g from actual M. Start a new independent service with empty roots and insert every edge of the frozen graph, using the exact update procedure of Section 4, with new threshold. This costs ~O(M T). In the first half of an even phase length P=Theta(M), schedule O(T) work per arrival to finish the private construction. While computing, append all actual updates to a FIFO (including enough no-ops for the clock). For the rest of the phase, append each arrival and replay the two oldest pending updates in order into the new private service. First-half backlog is P/2; second half supplies P/2 new arrivals, and exactly P edits replayed, so private service catches up exactly by the boundary. Each replay costs O(T) worst-case. Switch the entire active pointer to the new valid light-port structure. Old frozen graph/port/wedge roots retained by smaller phases are immutable, so they do not change. New private service was constructed independently, with no shared mutable tag arrays or wedge tables; its tags need not equal the old service's tags, only represent the same actual graph. No work depends on tag equality at switch.

**Small/graph phase.** At its start, retain an active three-path instance anchored at the previous small-phase start, with an exact signed event log through now. Freeze the *current active global service's* graph/port/wedge roots, all representing the exact current graph. Old and new light labels may differ between epochs, harmlessly. Choose new T,H,K from actual M. Build a separate private small instance for this snapshot by Section 6 in O(MH) = O(KT) (strict exponent slack 4alpha-1 >2-alpha). Finish this in the first K/2 arrivals, pausing at primitive operations. Queue each real edit as it arrives. During second half replay two oldest events per arrival, each a full real instance edit, including all signed-event tag counters, wedge/triple updates and B warmup scheduling. By exact backlog arithmetic, private context is caught up after K arrivals. Replace entire active object with private object. No graph data, tagged table, query state or outer classifier is forced equal to the old object at switch; both represent the same actual current graph by their proven algebra. The new active instance has K recent events relative to its own frozen snapshot; through the next small phase it receives K_next more, with scales comparable. This proves the O(K) recent-event bound used throughout Sections 5–7. No input-dependent success, adaptive predictions, or future known edits needed.

If the two clocks switch or start together, process the actual edit fully, first use any valid active global root then freeze a consistent boundary snapshot. Every global macro service remains exact at every real prefix; frozen roots always exact for their own time even if tags later change. Both schedules have constant number of concurrently maintained active/private states; construction/replay work plus active updates plus actual query cost sum to ~O(T) PER arrival. Initially all graphs and dictionaries empty, all static products empty. Initialization of both clocks needs no large preprocessing scan of n. Every graph edit is processed exactly once in the public state; private replay occurs only in its independent copy.

## 10. Space and implementation details

All keys/values fit a constant number of words (counts bounded polynomially in M). For fixed scales throughout a live instance, global light-port tables have <=O(MT) entries; persistent updates allocate ~O(T) nodes per edit, hence ~O(MT) nodes over the O(M)-arrival macro construction and service lifetime. The immutable snapshots borrow roots, not copied wedge tables. The next global service owns new independent dictionary nodes. At most one retired global arena can still be referenced by small-phase snapshots: an old small-phase snapshot is retired within O(K)=o(M) arrivals, less than the next large phase. Choose M_min/constants to make this uniform. Large-scale private construction may also borrow the previous root while building, which is retired only after construction finishes. At most a constant number of comparable-size global arenas live.

For small instance, old private tables O(MH), sparse wedge and mixed triple updates create at most O(KT) new entries/nodes (times polylog), warmup per chunk temporary/cumulative storage O\(T^2\), and there are O(K/T) completed chunks. Total ~O\(MH+KT+T^2\)<=~O(MT), excluding borrowed frozen wedges. A constant number of live small arenas. Use epoch-scoped allocation pools (address namespace/pointer bounds known from scale), writing nodes only when allocated; no full-memory clearing. At retire invalidate its whole arena; no live external borrower. Reuse arena capacity lazily. The claim is live records/slots, not an assertion that stale RAM words at formerly larger addresses are physically zeroed in constant time. Historical high-water reservation/touched-space at scale M_max is ~O\(M_max^{1+alpha}\); all addresses are polynomial in n in simple graphs and fit O(log n)-bit words. This does not rely on amortized recursive reference-count cascades.

## 11. Verification scope

The accompanying test_ports.py implements the actual global one-edge promotion/retag rules and update derivatives of all sparse wedge, frozen-dense wedge and high/high triple tables. It queries the exact eight-way tagged decomposition, including negative events, same-edge repeats, a delayed private phase replay, and the fixed-outer chunk case. Direct small integer products stand in for scheduled FMM; the test is an algorithmic correctness sanity check, not a measurement or substitute for the worst-case proof. Full theorem relies on the stated persistent dictionary and matrix multiplication algorithms, not on data-specific performance. A new result is claimed only relative to the cited published established upper bounds.
