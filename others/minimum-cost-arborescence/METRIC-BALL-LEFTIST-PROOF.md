# Minimum real-weight arborescences via zero-cover metric balls and lazy leftist heaps

**Private research proof, 26 December 2026.** This is a new alternative to the sorted-run phase-graph construction in REAL-ARBORESCENCE-PROOF.md. It uses the same exact prefix search interface, but a different implicit graph and a simpler heap-maintenance argument. It is an independent proof route, not a claim that the older result has changed. The strongest local prefix bound is justified separately in PACKED-PREFIX-APPENDIX.md.

## The result at a glance

Given a directed graph with arbitrary real arc costs, the proof below computes an exact rooted minimum spanning arborescence or detects infeasibility. With a prefix engine costing \(O(h f(N))\) on a frozen graph of at most \(N\) named vertices and constant outdegree, the total cost is

\[
O(n+m+(n+m) f(n+m)+(n+m)\log\log(k+4)),
\]

where \(k+1\) is the number of zero-cover terminals after normalizing incoming costs, and \(N=O(n+m)\) following degree reduction. As usual, coalesce parallel arcs first so \(\log N=O(\log(n+2))\). The proof works with exact real comparisons, additions and subtractions; pair representations eliminate subtraction if the model permits only comparisons and additions.

For the real prefix engines of the earlier proof, the final term is smaller than the prefix-search cost. In particular,
\[
O\!\left(n+m\sqrt{\log(n+2)\log\log(n+4)}\right)
\]
follows from the localized ICALP 2026 engine. Using the separately proved Hu–Song lazy packed engine gives the stronger candidate
\[
O\!\left(n+m\sqrt{\log(n+2)}(\log\log(n+4))^{1/4}\right).
\]
There is no integer magnitude assumption. The same graph construction applies to integer weights, but the \(\log\log(k+4)\) heap term may then dominate the triple-log integer search itself; this proof does not establish linear integer arborescences.

**Intuition.** Subtracting the least incoming cost makes lots of zero edges. Every original vertex can then be reached for free from a representative terminal. Instead of maintaining the full arborescence directly, we solve an equivalent metric problem on those terminal representatives. The metric graph is never built. A search grows a ball of terminal groups using a *single physical reversed graph*, which represents the paths between terminals. When a ball is contracted, all physical vertices already permanently settled remain exact, even though the different child groups are shifted by different amounts. Therefore original edge candidates are generated only once. All outstanding candidates of a group live in one binarily branching heap, and group contractions require only uniform offset shifts and bulk melding. This replaces the earlier hierarchy of sorted incoming blocks.

## 1. Normalize and eliminate nonterminal metric vertices

Discard loops and arcs entering the designated root \(r\). Keep a minimum-cost copy of each ordered parallel pair, retaining original IDs. Test reachability from \(r\). If not all vertices are reachable, no spanning arborescence exists. Otherwise subtract the minimum incoming cost \(b_v\) from every arc entering every nonroot \(v\); any arborescence cost changes by \(-\sum_{v\ne r} b_v\), and the new costs \(c(e)\) are nonnegative.

Let \(Z\) be the directed zero-edge graph. Choose a set \(R\) of terminals containing \(r\) and one representative of each other source SCC of \(Z\). Every vertex \(v\) is reachable from a terminal \(a(v)\) by a zero-cost directed path. Fix one such color \(a(v)\), with \(a(a)=a\) for terminals, and a zero-path forest whose roots are the terminals: start a simultaneous traversal at all terminal vertices, mark each new vertex when first reached by a zero edge, and record its predecessor. This is linear. Write \(k=|R|-1\).

Define \(K\) to be the directed metric closure on terminals \(R\), with arc cost \(D(a,b)=\operatorname{dist}_G(a,b)\) (omit infinite arcs). We never explicitly construct \(K\).

**Zero-cover metric lemma.** The minimum rooted spanning arborescence cost in the normalized original graph equals the minimum rooted terminal arborescence cost in \(K\).

Proof. Any terminal-metric tree expands by taking one original shortest path for each arc. Their union reaches every terminal from \(r\), and its distinct-edge cost is at most the sum, since all original costs are nonnegative. Extend reachability to all vertices through the fixed zero-cover forest, and extract a rooted graph-search arborescence. Thus the original optimum is no greater than the metric optimum.

Conversely consider the complete directed metric closure on *all* vertices. Its optimum equals the original optimum: replacing original arcs by metric arcs does not increase costs, and expanding a metric tree via shortest-path union gives a rooted reachable graph of no greater cost. Start with an optimal full-vertex metric arborescence and remove nonterminals one at a time. Let \(v\) be removed, let \(p\) be its parent, and let terminal \(a=a(v)\) zero-reach \(v\), so \(D(a,v)=0\). If \(a\) is outside \(v\)'s current subtree, reparent every child \(u\) of \(v\) to \(a\): \(D(a,u)\le D(v,u)\); delete \(v\) and its incoming arc. If \(a\) lies below \(v\), let \(u_0\) be the child on the tree path to \(a\). Replace \(p\to v\to u_0\) by \(p\to u_0\), costing at most the two old arcs, and reparent all other children to \(a\) at no higher cost. In either case the new tree remains rooted and has no larger cost. The cover vertex \(a\) is never deleted. Removing all nonterminals therefore produces a terminal-only arborescence of cost at most the full-vertex optimum, proving equality. This argument is special to a genuine zero cover; arbitrary directed Steiner problems do not have such a metric equality.

For implementation, transform the original graph into a distance-preserving degree-two port graph by replacing each vertex with a directed zero-cost cycle of ports, one port per incident original arc (and at least one port even if isolated). Retain one named port per terminal and a map from every port to its original vertex and zero-cover terminal. Each original arc connects its incident ports with the same cost; opposite traversals of a port cycle incur zero cost. This has \(N=O(n+m)\) vertices and arcs and constant indegree/outdegree, preserves terminal distances, and each port has a fixed zero path from its terminal color. Choose a zero-cover forest on this expanded graph by traversal. From now on let \(H\) be the reversal of this expanded physical graph. The port graph is for metric path computations only; the final answer is reconstructed in the original input graph.

## 2. Conceptual metric balls and the persistent settlement invariant

Run the primal-dual ball algorithm of the main proof conceptually on \(K\), not on its individual physical arcs. At any time its current **owners** are disjoint groups of original terminals. For every terminal \(b\), let \(p_b\) be the sum of all dual increases on previously contracted sets that contain \(b\). This is a mathematical value; the actual priority representation stores lazy offsets rather than updating this per terminal.

For crossing arcs between two current distinct owners, reduced metric slack is exactly
\[
\sigma_K(a\to b)=D(a,b)-p_b\ge0.
\]
Indeed every earlier positive dual set is contained in a current owner, so if the current tail and head owners differ, each previous positive set containing \(b\) excludes \(a\). Internal metric arcs need not have this slack formula and are irrelevant to a crossing query.

The current owners form a forest of tight chosen metric arcs. Parent pointers, active roots, ball admissibility, and round-start trees have exactly the meaning and conceptual primal-dual invariants of Section 1 of REAL-ARBORESCENCE-PROOF.md, with vertices now original terminals. In a phase of an active tree \(T\) rooted at owner \(S\), reverse the crossing metric arcs within \(T\), with their current slack lengths, and write \(d(B)\) for reverse distance from \(S\) to owner \(B\). Put
\[
\tau=\min_{\substack{a\to b\ {\rm crossing}\\ \operatorname{own}(a)\notin T,\ \operatorname{own}(b)\in T}}
\bigl[d(\operatorname{own}(b))+D(a,b)-p_b\bigr].
\]
The reachability test and terminal metric equality imply existence of a terminal route, so this is finite. An admissible ball is parent-closed, contains all owners with \(d<\tau\), only owners with \(d\le\tau\), carries reverse shortest-path next pointers toward \(S\), and has a minimizing terminal metric arc into one of its members.

The conceptual contraction raises the nested ball duals, increasing \(p_b\) by \(\tau-d(B)\) for each terminal \(b\) in child owner \(B\) of the ball. It makes the chosen terminal arc tight. Project these choices onto round-start trees and contract tight cycles as in the main proof. We use the same proven facts:
* All crossing metric slacks stay nonnegative, and every owner has an arbitrary-root expansion respecting older positive dual cuts.
* At most \(k\) initial active roots, fewer than \(2k\) phases, \(O(\log(k+2))\) rounds, and fewer than \(4(k+1)\) total contraction-child occurrences.

For an owner \(B\) and arbitrary physical vertex \(v\), define its exact adjusted distance
\[
D_B(v)=\min_{b\in B}\bigl(\operatorname{dist}_H(b,v)-p_b\bigr).
\]
Let the current owner of a physical vertex mean the current group of its fixed cover terminal \(a(v)\). If \(v\) has owner other than \(B\), then
\[
D_B(v)\ge d_{\rm cross}(\operatorname{own}(v),B)\ge0,
\]
where \(d_{\rm cross}(A,B)=\min_{a\in A,b\in B} (D(a,b)-p_b)\). This is because the reversed zero cover path from \(v\) to \(a(v)\) extends every witness from \(b\) to \(v\) at zero additional cost.

We maintain a set of permanently settled physical vertices. The state of a settled \(v\) has an actual path witness beginning at an original terminal \(b\) of its current owner and ending at \(v\) in \(H\); this witness realizes \(D_B(v)\le0\). Its mathematical adjusted value changes only by uniform subtractions when its owner contracts. The implementation does not store or repeatedly update these shifted values, because once settled a vertex's outgoing edges are processed once, and its retained raw path witness suffices for later output.

All unsettled physical vertices of owner \(B\) have \(D_B(v)\ge0\). Initially no physical vertex is settled; each nonroot terminal group has one seed offer to its own chosen port, of key zero, carrying the empty path witness. The rooted component is never a search source.

**Settlement stability for a metric ball.** Suppose \(C\) is the new owner formed by an admissible ball, and old owner \(B\subseteq C\) has shift \(\tau-d(B)\). Let \(v\) be an old settled vertex of \(B\). After the contraction its old witness has adjusted value
\[
D_B(v)+d(B)-\tau\le d(B)-\tau.
\]
For any other child \(B'\subseteq C\), \(v\) has exterior color relative to \(B'\), so
\[
D_{B'}(v)\ge d_{\rm cross}(B,B').
\]
The reverse metric distance inequality gives \(d(B)\le d(B')+d_{\rm cross}(B,B')\). Consequently every witness from another child has new adjusted value at least \(d(B)-\tau\). The old witness remains exact in \(C\), even under unequal shifts, and its value is nonpositive. Tight cycle merges use the same argument with no shift: old settled labels are nonpositive and exterior labels from other children are nonnegative. Thus each physical vertex settles permanently at most once.

This is the central invariant of the metric approach. It permits the physical graph to be shared among all owners in a phase, rather than maintaining separate all-pairs metric searches.

## 3. One candidate heap per owner, with no dense color rows

When a physical vertex \(u\) first settles in current owner \(B\), scan the constant number of outgoing physical arcs \(u\to v\) of \(H\). For each, create a candidate record with target \(v\), raw path witness (the immutable path witness of \(u\), plus this physical arc), and adjusted key \(D_B(u)+w(u,v)\), unless \(v\) is already settled in the same owner, in which case discard this offer immediately.

A record belongs to the owner of its witness origin terminal, equivalently the owner of its formerly settled generating vertex. Its key is shifted whenever that owner is uniformly subtracted. Each candidate record is created at most once, since each physical tail is scanned once; together with initial seed offers there are \(O(N+k)=O(N)\) records. Records may have internal or external targets, and both are stored in the same heap. Their status is determined lazily by the target's fixed cover color and current DSU owner. There is no per-color table, and when owners merge one need not enumerate records that become internal.

A retained candidate's key is the true adjusted length of its *particular witness*, not necessarily the optimal \(D_B(v)\). If a retained record is ever removed without generating a new candidate, its target is already permanently settled (or is settled at that moment) in the same current owner as its origin. This invariant remains true because owners never split. Apart from generating seeds and future candidate batches, we store no global list of physical labels beyond settled flags and immutable witness references.

**Nonnegative frontier invariant.** For every owner, every live retained record has nonnegative key. Every unsettled physical vertex in that owner has nonnegative exact adjusted distance. Initially true, it is maintained below after each ball. For crossing colors the nonnegative optimal distance follows from the crossing metric slack argument of Section 2. The heap may retain internal offers whose target is already settled, but such offers can only cause nonnegative excursions to the owner and will be deleted when inspected.

We store each owner's records in a leftist heap of binary outdegree, keyed by adjusted real length and a fixed unique record ID for deterministic heap ties. The heap's internal ordering is lexicographic by key and ID, although arc lengths use real key differences only. Let a heap node \(x\) contain \(K_x\) and a lazy addition \(A_x\) to be passed to both child subheaps. \(K_x\) already includes its own pending addition. The effective absolute key includes all proper ancestor tags. A uniform shift of the entire heap is performed by changing its root key and root tag by the same amount. Standard leftist meld pushes both tags as needed during comparisons and recursively melds the appropriate right spines. This takes \(O(1+\log(s_1+s_2+1))\) time for heaps of sizes \(s_1,s_2\), including exact arithmetic, rank repair and tag propagation.

We will search the frozen heap without pushing tags. An access edge from heap node \(x\) to its child \(y\) has real length

\[
K_y+A_x-K_x.
\]

The proper ancestor tags of \(x\) cancel, so this is precisely the difference of their effective keys and is nonnegative. Querying an access node by ID therefore takes constant time even if its ancestors have not been visited by the search. A source-to-heap-root edge has length equal to that root's key. Owner changes are found from the immutable witness origin terminal via disjoint sets, rather than rewriting every heap node's owner field.

## 4. The frozen shared metric phase graph

This section is the principal alternative to the record-block phase graph in the main proof. Fix a round-start active tree \(T\) of owners, rooted at \(S\). During one search, all owner identities, heaps, settled flags and round-start forest membership are frozen.

The following virtual graph is generated lazily. Its vertices are: all owners in \(T\); the record nodes of their live candidate heaps; all unsettled physical vertices with owner in \(T\); and exterior physical terminal nodes when reached from an arc. There are only \(O(N+k)\) possible named IDs, since each candidate record is tied to a uniquely generated physical arc or seed. An exterior physical vertex may be represented by its permanent physical ID even if settled; in this phase it is simply terminal with no outgoing arcs.

* **Owner edges.** From owner \(B\), an edge to its old chosen parent (if any) of length zero, and an edge to the root record of its heap of length equal to that adjusted root key.
* **Record access edges.** A record node has at most two edges to its leftist heap children, each of length the effective key difference. If its target physical vertex \(v\) has cover-owner outside \(T\), the record node itself is terminal; it still has its access edges to children. Otherwise, if \(v\) is unsettled, add a zero-length edge to the physical vertex \(v\). If \(v\) is settled, add a zero-length edge to its current owner. These target edges preserve the record's actual witness and the actual target \(v\).
* **Physical edges.** An unsettled physical vertex \(v\) internal to \(T\) has a zero edge to its cover-owner. For each original reversed physical arc \(v\to w\), keep its length and:
  - if \(w\) is internal and unsettled, go to \(w\);
  - if \(w\) is internal and settled, go directly to its owner, preserving the actual target \(w\) and the original physical arc in the virtual edge metadata;
  - if \(w\) is exterior, go to the terminal vertex \(w\) (no continuation).

Maximum outdegree is at most four (three for a heap record with its target, at most three after degree-two port reduction for a physical vertex, two for an owner). Indegree is unrestricted. All lengths are nonnegative. Parallel virtual arcs with identical endpoints can be locally coalesced by constant many comparisons, resolving ties deterministically while retaining the selected arc's actual metadata. No globally generated adjacency lists are needed. All graph data remain stable during a trial; membership tests use persistent DSU finds.

Every record has exactly one incoming access edge, from its heap parent or owner. Every access path from an owner to one of its records telescopes to that record's effective key. Distances are ranked by the exact real length, hop count and vertex ID, with standard canonical path predecessor tie-breaking. Along a shortest predecessor path the rank strictly increases, even on a zero edge. Thus every access ancestor of a visited record is earlier in the strict prefix.

**Projection lemma.** Any walk between two owners in this virtual graph yields a walk in the reversed reduced terminal-metric phase graph of no greater cost; any virtual path reaching a terminal yields a legal terminal route of no greater cost.

Proof. Split a virtual walk at its owner visits. A direct owner-parent edge is a tight metric reverse step. Every other excursion begins with access through an owner's candidate heap, which represents a real reverse physical witness of adjusted key (including its origin terminal subtraction), and then follows physical arcs. It terminates at a physical vertex \(v\) and transitions to its cover-owner, or at an exterior physical vertex/record. Extend the actual reversed physical path from \(v\) along its fixed reversed zero-cover path to terminal \(a(v)\). Its reduced length is exactly the excursion length. The corresponding metric arc from \(a(v)\) to the witness origin has cost at most this length. If the two owners coincide, discard the nonnegative return excursion. Outside \(T\) the same argument yields a legal terminal route. This projection does not require that the record's witness be a shortest witness.

**Lifting lemma.** A reverse metric path within \(T\), or one reverse metric hop, can be lifted into the virtual graph with cost no greater than its reduced cost, unless the lift reaches an exterior terminal even earlier at no greater cost. The same statement holds for a physical reverse path from a terminal of an owner to an unsettled physical target, after accounting for the origin subtraction.

Proof. Consider a reverse physical shortest witness \(P\) from a terminal \(b\) of owner \(B\), with initial offset \(-p_b\). If \(b\) is unsettled, its original seed offer is live: it cannot have been removed without settling \(b\). Its key equals \(-p_b\), and is nonnegative by the invariant (in particular, such an unprocessed seed still has zero subtraction). Begin with that offer. If \(b\) is settled, skip the maximal initial run of vertices of \(P\) that are all settled in the same owner \(B\). Let \(u\) be its last vertex and \(v\) the next one, if any. Since \(D_B(u)\) is exact and no larger than the path prefix length minus \(p_b\), its generated offer to \(v\) is no more expensive than that prefix followed by \(u\to v\). The offer is still live: otherwise its deletion would certify that \(v\) is settled in \(u\)'s current owner, contradicting the choice of the boundary. Access this offer from \(B\). (If all remaining vertices are settled in that owner, the terminal endpoint is already in that owner, or the physical target is already settled and not a target of this lemma.)

Continue along physical arcs while in unsettled internal vertices. If the next vertex \(v\) is settled in another internal owner \(A\), redirect to \(A\), as the virtual graph does. Now \(D_A(v)\le0\). Skip the next maximal run of the original path whose vertices are settled in \(A\). At its last vertex \(u\), the exact \(D_A(u)\) is at most \(D_A(v)\) plus the skipped physical suffix length, hence at most that suffix length. Its boundary offer, which is again live unless the next vertex is settled in \(A\), lets the virtual walk resume at no additional cost beyond the skipped raw path portion and the boundary arc. Each such step consumes actual progress along the original finite path, so this simulation terminates. If any exterior color is encountered, stop at the first exterior virtual terminal. All remaining physical lengths of the old witness are nonnegative, so the terminal has no greater total reduced path length. If the target is an internal original terminal \(a\), then reach its owner (cover color of \(a\) equals \(a\) itself). This proves the lift. Successive metric hops are lifted after one another; cross-owner reduced costs are nonnegative, so an earlier exterior hit also cannot exceed the full metric-route cost.

The lifting proof uses only the record-retention rule and the nonpositive exact labels of old settled physical vertices. It does not assume the virtual witnesses are canonical or that a physical vertex belongs to the color of each path that enters it.

**Exactness corollary.** Let \(\widehat\tau\) be the first-terminal distance in the virtual graph. Then \(\widehat\tau=\tau\). For every owner occurring before or at that terminal in a correct strict rank-prefix, its virtual distance equals \(d(B)\), the exact reduced metric phase distance.

Projection yields \(\tau\le\widehat\tau\) and \(d(B)\le\widehat d(B)\). Lift a minimizing metric terminal route to get an exterior virtual hit of cost at most \(\tau\); hence equality of terminal distances. If \(d(B)<\tau\), lift that metric shortest path; it cannot hit exterior early, for that would contradict equality of terminal minima. Therefore the virtual graph realizes it. For a returned owner tied at virtual distance \(\tau\), a strictly smaller metric distance would have been realized earlier by the same argument, so its true distance is also \(\tau\).

## 5. Rank prefix, ball recovery, and new settled physical labels

Run the exact prefix engine until the first terminal by rank. Let \(F\) be its returned strict-key prefix through that terminal, not the whole equal-real-distance layer. This distinction is essential: arbitrarily many exterior records can tie at the terminal distance, but only one may be selected.

Begin the ball \(C\) with all returned owner nodes, including \(S\). For every returned nonterminal record, add its target's owner if missing. For every returned unsettled physical vertex \(v\), add its cover-owner if missing. Also, when a returned nonterminal record points to an internal unsettled physical target \(v\) that was not returned, mark \(v\) as an added boundary-settled physical vertex. This is valid because its virtual distance is at most the record's distance \(\le\tau\); if it were strictly below \(\tau\) it would already have been returned. Thus its distance equals the record's offer distance \(\tau\), and the stored candidate is an exact reaching witness. The owner \(A\) of the corresponding target has metric distance at most \(\tau\); if missing from the prefix it is tied at \(\tau\). The same reasoning applies to cover-owners of returned physical vertices. Finally close the collected owner set under old parent pointers, as in the main ball proof. Every new owner is at real distance \(\tau\).

### Exact reverse metric witnesses and tied pointer closure

For every original returned owner \(A\ne S\), take its virtual shortest predecessor path from \(S\). If its preceding owner \(B\) connects through a direct parent arc, that gives the stored old tight metric arc. Otherwise consider the excursion beginning at its last preceding owner \(B\): record access, physical continuation, and a transition to \(A\) using some actual target physical \(v\) of color \(a(v)\in A\). The record witness begins at terminal \(b\in B\). Append the traversed raw physical path to \(v\) and then the reversed zero-cover path from \(v\) to \(a(v)\). Its reduced cost is exactly the excursion length \(d(A)-d(B)\), so the actual reverse metric arc between \(B\) and \(A\) has this length as well: if its true cost were strictly smaller, it would yield a shorter metric route to \(A\), contradiction. Thus this metric edge realizes the required reverse shortest pointer. In original orientation it is \(a(v)\to b\), the desired \(\pi(A)\).

When an owner \(A\) is added at a tied boundary from a returned physical vertex or record, use that vertex/record's last-owner excursion witness in just the same way. The preceding owner \(B\) is returned earlier, and the new metric offer attains \(d(A)=\tau\). For an owner added only by parent closure, use the tight chosen arc of the included child as the reverse pointer toward that child. These added pointers refer to an already included owner, so cannot cycle. The initial pointers strictly descend first-return rank. Iterating all next pointers leads to \(S\).

The first terminal is handled identically: if it is an exterior record use its retained witness; if an exterior physical terminal node use the actual reversed edge that reaches it and the preceding physical witness. Its last-owner excursion yields a terminal metric arc of total offer \(\tau\). If its metric arc weight were smaller than the witness weight, it would contradict exact terminal minimum. Retain that exact arc, including original terminal endpoints and compact path witness. Its destination owner in original orientation belongs to the ball. All conditions of the conceptual metric ball are now satisfied; no complete ordering of physical distances is required.

**Witness caution.** A virtual path redirected at an old settled physical vertex hits that vertex along an actual *new* incoming physical arc or from an arriving candidate record. To certify the preceding owner-to-owner metric hop, use that arriving witness (its original terminal origin, followed by the actual physical path to the target and its reversed zero cover path), not the target's own previously stored settled witness. The latter may start in a different original terminal. Store the actual physical target and crossing arc metadata on every such virtual edge. The same rule applies when adding a tied owner by a returned candidate. This distinction is needed for exact output reconstruction even when the real weights tie.

### Exactness of newly settled physical vertices

Let \(v\) be a returned internal unsettled physical vertex and \(\widehat d(v)\le\tau\) its exact virtual distance. Its last owner excursion witness, beginning at child \(B\) of the ball, realizes a reduced path length \(\widehat d(v)-d(B)\). We claim
\[
\widehat d(v)=\min_{B'\in C}\{d(B')+D_{B'}(v)\}.
\]
The witness gives the right-hand side at most \(\widehat d(v)\). If it were strictly smaller, choose an attaining \(B'\) and reverse physical path, lift first a shortest metric route to \(B'\) and then that physical witness. Its proposed total cost would be strictly below \(\widehat d(v)\le\tau\). The lift cannot hit an exterior terminal (that contradicts the exact terminal minimum); nor can it fail before reaching the unprocessed target. It would produce a cheaper virtual path to \(v\), contradiction. Equality follows, including at the real tie. The same proof applies to added boundary-settled targets, using their candidate-key witness with \(\widehat d(v)=\tau\). Thus after ball shift these new physical vertices have exact
\[
D_C(v)=\widehat d(v)-\tau\le0.
\]
Their immutable raw paths remain valid witnesses. Old settled vertices remain exact by Section 2.

If an internal unsettled vertex owned by \(C\) would have \(D_C(v)<0\) after contraction, lift a witness of total unshifted cost \(<\tau\) in the same manner. It must be returned by the strict prefix and settled. Therefore every *remaining* unsettled vertex of the new owner has nonnegative exact adjusted distance. This proves the unsettled-distance invariant for the new group.

### Record updates and nonnegativity

Delete every returned nonterminal record permanently. Its target owner is inside the ball by the closure step, and its physical target is now settled (old, returned, or added boundary target). Thus the deletion invariant holds. Keep the chosen first exterior record, if that is the terminal type; it remains an external path offer until a later merge internalizes it. A returned physical terminal is not settled, and its arriving candidate will instead be generated by the scan of its newly settled predecessor.

For each child owner \(B\) of the ball, decrease all surviving heap keys by \(\tau-d(B)\). Any surviving record with negative key afterward would have virtual access distance \(d(B)+K<\tau\) before the shift, and would instead be in the returned prefix. Since only a selected exterior record may be kept, and that selected record attains exactly \(\tau\), all surviving keys are nonnegative. Cycle contractions have zero shift. No explicit updates of individual terminal \(p_b\) values are necessary.

Finally scan outgoing physical arcs of each newly settled vertex. For a head already settled in the new owner, discard the candidate. Otherwise its new key equals a true adjusted witness length \(D_C(v)+w(v,u)\). If head \(u\) is unsettled in the new owner, its exact adjusted distance is nonnegative by the preceding argument. If its cover is exterior, the crossing bound gives nonnegative exact distance too. Hence all remaining new candidates are nonnegative. A newly added boundary-settled vertex not actually returned has \(D_C(v)=0\); its outgoing offers therefore satisfy the same condition directly. Generate its raw witness by extending the stored raw path of its tail with the scanned physical arc. Distinct physical settled tails scan once, so only \(O(N+k)\) records are ever created.

These arguments prove every state invariant stated in Sections 2–3 and permit the conceptual metric ball/cycle operation to proceed without building metric adjacency.

## 6. Exact heap pruning and an entropy bound

### Binary leftist heap implementation

Each record vertex has at most two access children. Each returned record has a unique owner-to-record route, and that route is its only incoming access chain. Since rank increases along predecessor/access edges, the returned record set within every affected heap is ancestor-closed. To remove those records, traverse the visited nodes, pushing their lazy tags down so any retained boundary subtree root now has its full effective key as heap-root key. Gather the roots of all boundary subheaps. Since leftist heaps are binary, if q records were visited in a given heap, at most q+1 nonempty remaining subheaps are exposed. The work is O(q+1), and all exposed subtrees are still valid leftist heaps. If the first terminal was a record in that heap, retain its record as a singleton with its effective key and no children; all its untouched children are already boundary subheaps. (No descendant of the first terminal can have appeared earlier since its unique access route passes through that record.)

For each child \(B\) apply the ball's shift \(-(\tau-d(B))\) to every gathered boundary root by a constant-time root tag update. An unaffected child with no visited record contributes its intact heap with one shifted tag. Combine all gathered heaps from the ball's child list. A cycle contraction has no deletions and no shift; combine intact child heaps. Newly generated candidate records of a ball are first made into singleton heaps and combined into one batch heap; append that heap once to the boundary list. All heap tags must be pushed before structuring a meld; this is standard lazy-offset leftist meld, touching only its logarithmic right spines. No per-record owner pointer updates are needed.

### Balanced multi-meld cost

Given q nonempty leftist heaps with disjoint records and aggregate population M, combine them by pairing heaps in rounds, carrying one leftover if needed, until one heap remains. In one round having at most r pairs, every meld costs \(O(1+\log(1+s))\) with s the combined size, and their total sizes are at most M. Concavity yields \(O(r+r\log(1+M/r))\) work in that round. As the number of pairs decreases geometrically from O(q), the entire sequence costs
\[
O\bigl(q+q\log(1+M/q)\bigr).
\]
For example use r≈q/2^j and sum the upper bound \(O\bigl((q/2^j)[1+\log(1+M/q)+j]\bigr)\). This also proves a linear heap build from b singleton records, since q=M=b. Empty heaps are skipped, with an explicit O(1) charge per input owner or boundary pointer for bookkeeping.

### Total heap cost over geometric ball rounds

For a contraction i, let \(q_i\) count the gathered boundary heaps, the kept terminal singleton if any, and the newly generated batch heap. Include one extra constant per contraction and one for each of its children in the bookkeeping bound. Let \(M_i\) be the total live population of its child heaps before pruning, plus newly created candidates in that contraction. Record prefix deletion charges and the child-count lemma give
\[
Q:=\sum_i q_i=O(N+k)=O(N).
\]
Pairwise meld updates of a single large heap are not charged as O(log N) per deleted record; the above multi-meld lemma is applied per entire contraction instead.

Within a fixed round, the child sets of ball contractions are disjoint, and the child sets of later cycle contractions are also disjoint. Each extant record belongs to exactly one owner heap, and each newly generated record is created only once. Thus the sum of \(M_i\) over ball contractions of a round is O(N), and that over cycle contractions is O(N) as well. There are O(log(k+2)) rounds, so
\[
M_{\rm total}:=\sum_i M_i=O(N\log(k+2)).
\]

By weighted Jensen (the perspective of the concave logarithm),
\[
\begin{aligned}
\sum_i q_i\log(1+M_i/q_i)
&\le Q\log(1+M_{\rm total}/Q)\\
&=O(N\log\log(k+4)).
\end{aligned}
\]
Zero q terms are omitted; the function \(x\log(1+A/x)\) is increasing for \(x>0\), so the final estimate still holds if Q is much smaller than N. Add O(N) batch builds, all heap-prune work, child bookkeeping and shifts. This proves the heap maintenance bound, including **all** child melds of balls and cycles and all new-record insertions. It does not rely on sorted runs, color maps, rebuilding heaps by territory scans, atomic dictionaries, or per-contraction O(log N) charges.

For comparison, if the same heap representation is used in sequential zero-cover Edmonds (rather than ball rounds), there may be O(k) unbalanced contractions/queries instead of geometric rounds. The identical argument gives the separate adaptive theorem \(O(N f(N)+N\log(k+2))\), up to the same one-time partition bookkeeping. It avoids the earlier \(Nk+k^2\) overhead but does not break the ordered contraction transcript barrier for large k. The ball rounds are essential to the improvement to \(\log\log k\).

## 7. Search charge and exact final expansion

Each virtual phase prefix consists of owner nodes (all become ball children), live records (all but at most the first terminal are permanently deleted), newly settled physical vertices, and at most one exterior terminal. The added tied vertices are used only in settlement/closure and cost constant per returned record or returned owner plus newly added ball owners. There are O(N) generated records and O(N) physical vertices, each settled at most once. There are O(k) phases and contraction-child occurrences. Consequently all true first-terminal prefix sizes sum to \(O(N+k)\). The quota-doubling routine computes those prefixes with total time \(O(N f(N))\); all adjacency constructions are constant work plus a constant number of membership finds, and do not scan unrelated heaps or territory. Temporary arenas from each trial are reclaimed on its touched/allocation lists.

Maintain current owners and round-start trees by persistent union-find on original terminal IDs. The current owner pointer is updated even for singleton contraction; the frozen round-start partition identifies exterior colors. Once a tree has a chosen parent route to the root, no further active-tree search occurs in its component. No global membership initialization recurs in a phase. The rank-band additive union-find bound of [HM] Lemma 17.4 applies to all finds in the persistent partitions, so the oracle overhead contributes O(total finds + k logloglog(k+16)), already absorbed. Projected-cycle detection, parent path lifts, and contraction records cost O(k) operations apart from finds, as in the earlier ball proof.

### Compact immutable path witnesses

The physical witnesses form a DAG of persistent predecessor records with size O(N+k):

* Each initial seed is the empty reverse path at a named original terminal.
* Each created candidate stores the immutable witness of its already settled physical generating vertex plus one real original/port arc. There are O(N) created candidates.
* In a completed prefix, recover the last-owner excursion witness of each returned physical vertex by following predecessor pointers (memoized). A record→physical edge starts the stored candidate path; a physical→physical edge appends its actual arc. Since each physical vertex settles once, store at most one permanent witness per physical vertex; tied boundary additions use the stored candidate exactly. Shortest predecessor rank strictly increases; a witness constructed within this prefix uses an earlier physical witness or an old candidate, hence no cycle is introduced.
* An owner transition or external terminal may redirect at a settled physical vertex; store a separate exceptional endpoint descriptor consisting of the arriving record witness, or the earlier physical witness plus the actual final arc to that vertex. This describes the *arriving* path, not that vertex's old witness. Each recovered owner arc or selected terminal needs a constant-size descriptor consisting of the original terminal origin, this ending path reference, and the fixed cover-color endpoint for zero extension. The total number of stored metric next/selected arcs and cycle records is O(k) by the child-count bound. A direct chosen-parent reverse edge refers to its already saved metric witness.

The descriptors represent original-direction metric edges by reversing the witnessed H path and prepending the appropriate zero-cover path from its color terminal to its actual endpoint. Store original and port arc IDs and the raw path length (raw lengths add without any shift). Because each chosen metric hop is tight relative to its recovered exact owner distance or the terminal minimum, the raw path plus zero path attains its true metric cost, not merely an upper bound.

Expand the conceptual terminal-metric arborescence using the standard ball/cycle contraction child lists and parent-pointer choices, in O(k) record work: number original terminal leaves by DFS of the contraction forest; scan each child list once to identify the entry child; select next-path arcs and off-path chosen arcs for balls, or the cycle arcs except the entry-child incoming for cycles, exactly as in the main proof. Each selected metric arc has an immutable path descriptor with terminal endpoints and path references.

Take the union of all selected raw path witnesses and zero-cover path witnesses, projecting ports back to the original graph and ignoring artificial port arcs. There is no need to unroll each path separately: traverse immutable predecessor DAG nodes with a global raw-witness visited bit, and traverse fixed zero-cover forest parent paths with an independent zero-forest visited bit. A previously visited raw path node or zero-forest vertex means its entire remaining witness path has already been inserted; stop along that branch. These two visited sets must be separate (the witness families may overlap in physical vertex identities but need not use the same arcs). Since there are O(N+k) immutable nodes/descriptors and the zero-cover forest has O(N) vertices, union expansion costs O(N+k) in total. The chosen terminal metric tree reaches every terminal, so the union of its corresponding original paths also reaches every terminal from r. Add free zero-cover reachability and extract a rooted spanning arborescence by graph traversal. Its cost is no higher than the metric optimum because all normalized costs are nonnegative, and equality follows from the metric lemma of Section 1. Restore original selected arc IDs and normalization constants.

This completes the stated time bound. No linear-space bound beyond the chosen prefix engine's workspace is claimed. The core algorithm stores O(N+k) candidate/witness/forest records at any one time; packed local prefix workspace may be larger.

## 8. References, relationship to prior work, and open integer problem

* Hajiaghayi and Mittal, [Directed Shortest Paths and Minimum-Cost Arborescences with Integer Weights in \(O(m\log\log\log n)\) Time](https://hexagonmath.org/pdf/2612.03177v1), Hexagon v1, 17 Dec 2026: conceptual metric ball contractions, dual/cycle expansion and geometric rounds from §17, first-terminal rank/tie closure style from §19. This earlier proof does not state the real-weight zero-cover/leftist implementation.
* Duan, Mao, Shu, Yin, [A Faster Directed Single-Source Shortest Path Algorithm](https://doi.org/10.4230/LIPIcs.ICALP.2026.81), ICALP 2026: localized exact rank-prefix primitive, with the root quota cap and removal of the indegree requirement as proved in the main checkpoint.
* Hu and Song, [Fixed-Depth Bootstrapping for Directed Shortest Paths](https://arxiv.org/abs/2611.36521v1), 26 Nov 2026: stronger packed local search, adapted to lazy changing phase graphs in the separate appendix.
* Edmonds, optimum branchings, classical dual argument and cycle contraction.
* The zero-cover metric-closure lemma, permanent physical settlement across unequal ball shifts, shared graph with last-settled path lifting, and the lazy-leftist entropy analysis are the specific alternative derivations of this checkpoint. This document is private and unrefereed.

The integer version remains interesting. The strongest known integer prefix primitive in [HM] is \(O(h\log\log\log N)\) expected, but the present leftist-maintenance entropy is \(O(N\log\log k)\) and may dominate it. Substituting atomic queues for small heaps is not automatically a proof of better global melding; large-heap balances and offset shifts must still be paid. A tempting exact polylogarithmic quota partial-ball method would produce ordered groups on the sorting-star example, and a linear integer implementation would imply linear word-integer sorting. Thus any genuinely linear integer method should avoid that transcript, not merely optimize one priority queue. The rooted-basin absorption identity in ROOT-ABSORPTION-RESEARCH.md remains a possible way to avoid ordering distances when rerootability is unneeded.

