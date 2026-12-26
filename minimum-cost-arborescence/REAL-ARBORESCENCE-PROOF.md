# Breaking the sorting barrier for real-weight rooted minimum arborescences

**Research note, 26 December 2026.** A candidate theorem derived from the Hajiaghayi–Mittal ball-contraction framework and localized Duan et al. bounded shortest-path search. This note is not a publication or external verification record. Its proofs identify which known lemmas are reused and which modifications are needed for real weights.

## Theorems and computational model

**Theorem 1 (simpler bound).** Given a directed graph with \(n\) vertices, \(m\) arcs of arbitrary real costs (possibly negative), and a designated root \(r\), a deterministic algorithm returns an exact minimum-cost spanning arborescence rooted at \(r\), or reports that none exists, in time
\[
O(n+m\log^{2/3}(n+2)).
\]

**Theorem 2 (stronger bound).** Under the same conditions, the running time can be reduced to
\[
O\!\left(n+m\sqrt{\log(n+2)\log\log(n+4)}\right).
\]

We use an exact comparison/addition/subtraction model for real arc costs, with unit-cost ordinary integer metadata operations and indirect addressing. No bit operations on a real weight, weight quantization, bounded magnitudes, or assumptions of general position are necessary. All logarithms below can be truncated below by 1. With the known classical Gabow–Galil–Spencer–Tarjan bound, choose the faster algorithm at each density. Both bounds above break the \(O(m+n\log n)\) barrier when \(m=\Theta(n)\).

Remove loops and arcs entering \(r\), and coalesce parallel arcs, retaining the cheapest representative of each ordered pair and its original ID. This takes linear time by scanning each outgoing adjacency list with vertex-indexed stamps. Check reachability from \(r\) by a graph traversal. If not all vertices are reachable, an arborescence is impossible; otherwise \(m\ge n-1\). Let \(m_0\le m\) denote the number of retained arcs; \(m_0<n^2\). Subtract from every arc entering \(v\ne r\) the minimum entering cost of \(v\). This makes all costs nonnegative without changing the optimum, since every spanning arborescence uses exactly one entering arc per nonroot vertex. Recover the weight in original costs from the returned arcs. The case \(n=1\) is trivial.

## 1. Edmonds certificates and ball contraction

This section is the real-cost specialization of Hajiaghayi and Mittal [HM], §17, especially Definition 17.2 and Lemma 17.3. We include the primal-dual proof to establish explicitly that integrality is unnecessary.

Write \(\partial^- A\) for arcs entering a nonempty vertex set \(A\) from outside. Maintain nonnegative dual variables \(y_A\) for \(A\subseteq V\setminus\{r\}\), and reduced slacks
\[
\sigma(e)=c(e)-\sum_{A:e\in\partial^- A}y_A\ge0.
\]
The implementation never explicitly stores the full dual family. Initially each vertex is a supernode and all duals are zero. A forest of current supernodes is specified by a chosen tight arc \(e_x\) entering each nonroot supernode \(x\) of a forest tree, with its original tail lying in the parent of \(x\). A forest root other than \(\{r\}\) is active. The root \(r\) never contracts. The invariants are:

* Every positive dual set is contained in a current supernode; all chosen arcs are tight.
* Each supernode \(x\), when rooted at any original vertex \(v\in x\), admits an internal tight spanning arborescence. For each positive dual set \(A\subseteq x\), the expansion enters \(A\) once if \(v\notin A\), and not at all if \(v\in A\).

These hold initially. At a round's start, freeze membership of every forest tree. Process each active tree \(T_S\), rooted at \(S\ne\{r\}\), independently. Its reverse phase graph has the supernodes of \(T_S\); every original arc \(u\to w\) between distinct such supernodes gives a reverse arc \(w\to u\) of length \(\sigma(e)\). Let \(d(x)\) be the distance from \(S\) to \(x\) in this graph. In particular, the chosen arc entering \(x\) gives a zero-length reverse edge from \(x\) to its parent, so \(d(\operatorname{parent}(x))\le d(x)\). Call \(u\to w\) terminal if \(w\in T_S\) and \(u\notin T_S\), and set
\[
\tau=\min_{\text{terminal }e:u\to w}(d(w)+\sigma(e)).
\]
The value is finite: on an original path from \(r\) to \(S\), reverse the suffix after its last entrance into \(T_S\).

An admissible ball consists of a set \(B\subseteq T_S\) containing \(S\), containing all \(d(x)<\tau\), excluding all \(d(x)>\tau\), and closed under parent pointers; a minimizing terminal arc \(f\) entering \(w_f\in B\); and pointers \(\operatorname{next}(x)\) for \(x\in B\setminus\{S\}\), each carrying an original arc \(\pi(x):x\to\operatorname{next}(x)\) whose reverse realizes
\[
d(x)=d(\operatorname{next}(x))+\sigma(\pi(x)),
\]
such that repeated next reaches \(S\).

**Ball lemma.** Contract an admissible ball into a fresh supernode, save \(f\) as its chosen entering arc, and reduce slacks on external entering arcs at \(x\in B\) by \(\tau-d(x)\). This preserves the Edmonds invariants.

Proof. Conceptually, for each \(q\in[0,\tau)\), increase the dual of the union \(A_q\) of supernodes in \(B\) with \(d(x)\le q\) by the infinitesimal amount \(dq\). Equivalently, use finitely many constant sets over the intervals between distinct observed distance values. These are valid nonempty sets not containing \(r\). No operational sorting of their distance values takes place. For an arc \(u\to w\) whose head is in \(B\), its total slack decrease is
\[
\bigl(\min\{\tau,d(u)\}-d(w)\bigr)_+,
\]
with \(d(u)=+\infty\) for \(u\notin T_S\). This is at most the old slack by the reverse-graph distance inequality (if \(u\in T_S\)) or the definition of \(\tau\) (otherwise). Other arcs do not decrease. Every chosen parent arc into \(B\) stays tight, since the parent has weakly smaller distance than the child. The arc \(f\) becomes tight.

To expand from an arbitrary original vertex \(v\) in the new supernode, let \(x_0\) be its containing old child. Follow next from \(x_0\) to \(S\); its original arcs follow that same orientation \(x_0\to\cdots\to S\). All are now tight: their old slack is exactly the distance drop on that path. For each off-path child, use its old chosen entering arc, whose parent is also in \(B\). This spans \(B\) from \(x_0\): each off-path parent chain meets the path to \(S\). An old chosen arc never enters \(A_q\); the selected next path has nonincreasing distances and enters \(A_q\) exactly once if \(d(x_0)>q\), not at all otherwise. Consequently the new positive dual sets have the required crossing counts. Expand each child at the appropriate original head (or \(v\) for \(x_0\)); the old positive sets lie in single children and inherit their crossing counts. This proves the lemma.

After all phases of a round, each new root receives the chosen terminal \(f\). Project these pointers onto round-start trees. Each active tree has one pointer into a *different* tree, whereas the tree rooted at \(r\) has no pointer. Contract the cycles this creates in the actual supernode parent forest. Each such cycle uses tight chosen arcs; to expand it at any given child, omit the arc entering that child and expand the resulting path over the other children. No dual update is needed. A cycle uses at least two distinct round-start active trees, because no terminal pointer returns to its own starting tree. Thus the number of active roots at least halves each round.

There are fewer than \(2n\) phases and \(O(\log n)\) rounds. Each phase writes one ball record (including singleton balls); each cycle contraction reduces the number of nodes. The sum of (child count minus one) over all contractions is at most \(n-1\), and the number of contraction records is less than \(3n\). Therefore the total number of contraction-child occurrences is less than \(4n\). These counts will pay for all scans of ball members and parent-path walks used in contracting projected cycles.

When no active tree remains, the chosen forest is rooted at \(r\). Expand its supernodes using the invariant, rooted at the head of their chosen entering arcs. The resulting spanning arborescence \(T\) uses only tight arcs and enters each positive dual set exactly once. Hence
\[
c(T)=\sum_A y_A;
\]
any rooted spanning arborescence enters every nonempty \(A\subseteq V\setminus\{r\}\) at least once, so its cost is at least that sum. The output is optimal.

For the record expansion, store each ball's child list, old chosen arcs, and next pointers, and each cycle's child order and chosen arcs. Number original vertices by a DFS of the final contraction forest, so each child spans a contiguous leaf interval. When expanding a record rooted at a specified original vertex, find its child by scanning that record's child list, then perform the path/off-path or cycle construction above. Total expansion work is \(O(n)\), by the child count. To find projected cycles in a round, walk the functional graph on the active round-start trees, marking each walk; only lift detected cycles to actual chosen-parent paths, and charge every walked supernode to a cycle child. These are the exact implementation details of [HM], §17.3.

Two persistent disjoint-set structures suffice: current supernodes (with current object pointers at roots, updated even for singleton replacement) and round-start trees (frozen during a round, then unite along projected pointers). Neither structure is rebuilt globally in a phase. They maintain parent identities and terminal tests via finds.

## 2. Real-weight block maintenance

Use a single-level comparison-sorted block representation, simplifying the multiple integer-specific tiers of [HM], §19.1. Set \(L\) to a power of two in \(\Theta(\max\{2,\log(n+2)\})\). An incoming record retains its original arc ID, endpoints, current block and position. Each supernode owns disjoint flat sorted blocks of live records. A block has a backing array, a head index delimiting its surviving suffix, one additive offset, a current owner and a position in that owner's binary heap. The ordering key within the block is nominal cost \(\nu(e)\) followed by original arc ID; shifting all values of a block preserves this order. The owner heap is keyed by the minimum nominal record of each block (ties by ID). Maintain:

1. Every external arc entering a current owner has exactly one live record there, with \(\nu(e)=\sigma(e)\).
2. Retained internal records have arbitrary nominal values, but all live nominal values are nonnegative.
3. A full block has \(L\le s<2L\) live records. A partial block has \(1\le s<L\). For each owner, at most one partial block belongs to a given class \(\lfloor\log_2 s\rfloor\).

Initialize by splitting each incoming list into groups of \(L\) and a possible remainder, comparison-sorting each, and heapifying the group's heads. Work \(O(m_0\log L+n)\). Original block IDs and record IDs permit direct lookup without searching.

A phase search runs against a frozen representation. It will identify a prefix of each touched block for permanent deletion. Upon contracting a ball, advance the relevant block heads, discard empty blocks, and for every surviving block of each child \(x\) increase its offset by \(\tau-d(x)\), thereby decreasing \(\nu\). In a cycle contraction no offset shifts occur. Combine the child blocks; reclassify partial blocks by their current live sizes. Merge equal-class partial blocks by ordinary two-way linear sorted merge of live nominal keys, resetting the merged offset to zero and updating record positions. A merged block has exactly the next class, or is full; never merge full blocks. Repeat until partial classes are unique. The single owner heap over all resulting block minima is constructed in linear time. Update block owner pointers and heap positions. Use one reusable scratch array of \(O(\log L)\) classes per contraction, not an array per owner. No deletion requires rewriting a sorted suffix.

**Maintenance lemma.** Aggregate maintenance excluding phase searches and membership finds costs
\[
O\left(n+m_0\log L+\frac{m_0\log n}{L}+n\log L\right)
=O(n+m_0\log\log(n+4)).
\]

Proof. Both live sizes in an equal-class merge differ by a factor less than two. Use the global potential \(\Phi=\sum_{\text{live blocks}}s\log_2 s\), summing also full blocks. Each such merge raises \(\Phi\) by
\[
a\log_2((a+b)/a)+b\log_2((a+b)/b)
\ge(a+b)\log_2(3/2).
\]
Each permanent record deletion lowers \(\Phi\) by at most \(O(\log L)\). Offset changes and size-class relabels do not change it. Always \(0\le\Phi\le m_0\log_2(2L)\). Since each record is deleted at most once, total work for merges is \(O(m_0\log L)\). Crucially, demoting a block when its live size crosses a power of two costs no copying; the potential argument therefore handles repeated demotion and promotion without a gap.

A scan/heapify/offset update visits each child block once. Full blocks contain at least \(L\) records; at any time at most \(m_0/L\) exist. In a round, ball contractions have disjoint child sets and disjoint records; likewise cycle contractions occurring after those ball contractions. Accordingly the total number of full-block visits is \(O(m_0\log n/L)\). Each child has \(O(\log L)\) partial blocks, and fewer than \(4n\) child occurrences occur globally. Partial-block visits and class scratch scans cost \(O(n\log L)\). The claimed bound follows. Live backing-array cells plus dead prefixes occupy \(O(m_0)\) memory: each deleted record still present in a backing array occurs there at most once, and arrays are freed after a merge. Temporary copies during one merge add only the size of its newly produced array.

## 3. A bounded-outdegree phase graph and the accounting of prefixes

This is the real-cost adaptation of [HM], Definition 19.2 and Lemma 19.3, with the above simpler block structure. Give original records permanent distinct IDs; each newly created supernode also receives an ID. At most \(N=m_0+4n\) IDs are needed. Within a phase \(T_S\), the implicit graph consists of its supernodes and their live records. It has the following arcs, generated from local storage only:

* Owner \(x\) to its parent, if it has one, with length zero; and to the head record of its root heap block, if any, with length \(\nu(e)\).
* Record \(e\) to the next record \(e'\) of its block, if any, with length \(\nu(e')-\nu(e)\).
* If \(e\) is a block head, to the head of each of its at most two child blocks in the owner's binary heap, again with length the difference in nominal keys.
* Record \(e\) to the supernode of its original tail, with length zero, if this tail lies in \(T_S\). Otherwise \(e\) is terminal (but may still have outgoing access arcs).

There are no block-header vertices: every heap node is represented directly by its first *actual record*. Thus maximum outdegree is four; indegree may be unbounded at owner nodes. This absence of artificial headers is important for the prefix accounting. Every length is nonnegative by the block invariant, and each record has exactly one incoming access edge (an edge not of the final kind). Its backward access chain reaches its owner. Every owner-to-record access path has length exactly the record's nominal value by telescoping. The graph has no parallel arcs or loops between its distinct vertex roles.

The distance from \(S\) to owner \(x\) is precisely \(d(x)\) in the reverse phase graph of Section 1. Indeed, a walk between owners is a concatenation of parent steps and record-access excursions. An excursion through an external record corresponds to an actual reversed original arc with unchanged slack; an internal record yields a nonnegative return walk to the same owner. Conversely each reversed actual arc is realized by an accessible record. The distance to record \(e\) is \(d(\operatorname{owner}(e))+\nu(e)\). Therefore the minimum distance to any terminal record is \(\tau\).

To resolve ties order vertices by the key
\[
(\text{distance},\text{minimum hop count among shortest paths},\text{vertex ID}).
\]
These keys are distinct at different vertices, and along a hop-minimizing shortest predecessor step the key strictly increases, also at zero length. The exact canonical path order, when necessary for a tie at the *same* endpoint, reads reverse vertex sequences after the first two fields. It is implemented by a constant-time comparison of predecessor IDs (accept equality when predecessor agrees, exploiting monotone label updates), as in [DMM+25], §2, and [DMSY26]. No epsilon approximation is involved. In particular every access ancestor of a record strictly precedes it even when their real distances coincide.

Let \(f\) be the first terminal by this key and \(F\) the complete rank-prefix through \(f\), including exact distances and predecessors for its vertices. We only compute this prefix as an unordered set.

**Prefix-to-ball lemma.** The prefix \(F\) determines an admissible ball \(B\), and every record of \(F\setminus\{f\}\) can be permanently deleted. Aggregate prefix sizes satisfy
\[
\sum_{\text{phases}}|F|\le m_0+6n.
\]

Proof. Begin with all supernodes of \(F\): they include \(S\) and every owner having \(d<\tau\), and have \(d\le\tau\). For each such \(x\ne S\), if its shortest predecessor is an owner \(u\), the step is the zero parent arc from \(u\) to \(x\); use original \(e_u\) as \(\pi(x)\), with next \(u\). If its predecessor is record \(e\), use that record's original arc and next its owner. The owner of \(e\) strictly precedes \(e\), which precedes \(x\), so the record is external to its owner and the original arc has the correct slack. Both types give reverse shortest-path pointers to an earlier owner, hence they lead to \(S\). The owner of \(f\) is included, and \(f\) gives the minimizing terminal as required.

For every other record \(e\in F\), add its tail owner \(x\), if missing. The record is nonterminal, so \(x\) belongs to \(T_S\) and \(d(x)\le d(e)\le\tau\); missing from \(F\) implies \(d(x)\ge\tau\). Thus \(d(x)=d(e)=\tau\); \(e\) is external to its owner and provides a valid next pointer back to that already included owner. Finally close the selected set under old parents. A missing parent of an included child has distance at most that child, but at least \(\tau\), hence exactly \(\tau\). Give it a next pointer to the child via the latter's chosen tight arc. Processing the growing list once suffices. Added pointers point to an earlier-added member or the original prefix set, so every next path ends at \(S\). The admissible-ball conditions are proved.

All records of \(F\setminus\{f\}\) are now internal to the ball, because their owner and tail owner are included. Delete exactly these. By uniqueness and strict ordering of access paths, deletions within each block are an initial live prefix. If some retained record of a child \(x\in B\) would have negative nominal value after decreasing it by \(\tau-d(x)\), its graph distance \(d(x)+\nu(e)\) would be strictly below \(\tau\), so it would instead be in \(F\) and deleted. This proves preservation of nonnegative nominal costs. For arcs external to the new supernode the shift is exactly that of Section 1. Internal retained record weights are harmless. The block maintenance remains valid.

Count every nonterminal record of \(F\) against its permanent deletion (at most \(m_0\) total); charge each owner of \(F\) against its occurrence as a ball child (fewer than \(4n\) total); and charge one chosen terminal per phase (fewer than \(2n\) total). This proves the aggregate bound. Notice why we stop at a *single first terminal by rank*, rather than scanning all records at distance equal to \(\tau\): tied terminal records need not become internal. The explicit tail and parent closure above processes only new ball members.

The algorithm obtains each implicit adjacency list in constant work and a constant number of membership finds, and can cache it per trial. All answers are stable during the trial. The two persistent disjoint-set structures can use union by rank and full path compression. Besides the standard inverse-Ackermann result, [HM] Lemma 17.4 gives a directly convenient additive bound: \(F_{\rm find}\) finds/unions in these structures take \(O(F_{\rm find}+n\log\log\log(n+16))\) total. Its rank-band proof is independent of weights and uses no integer priority queues. Thus each generated adjacency edge incurs an amortized constant charge apart from a one-time lower-order additive term, rather than multiplying the entire search bound by a factor of \(\alpha(n)\).

## 4. Localized real shortest-path search: a robust 2025 engine

The known bounded multi-source engine BMSSP of Duan, Mao, Mao, Shu and Yin [DMM+25], Algorithm 3, Lemmas 3.7, 3.9 and 3.12, computes disjoint consecutive shortest-distance parts without sorting all labels. We use its code with lazy label/queue creation. Here we prove the required *quota* modification, rather than treating a full SSSP routine as a black box.

**Quota-prefix lemma (2025).** After global workspace allocation \(O(N)\), in a frozen graph of at most \(N\) vertex IDs, constant outgoing degree, arbitrary incoming degree, and nonnegative real edge lengths, a singleton-source trial for quota \(Q\ge1\) can return an exact strict rank-prefix \(U\) of constant-factor size \(O(Q)\), with either all reachable vertices returned or \(|U|\ge Q\), in \(O(Q\log^{2/3}(N+2))\) time and adjacency queries. It returns exact shortest predecessor pointers. No graph-wide scan is performed per trial.

Proof. Choose \(k=\Theta(\max\{2,\log^{1/3}N\})\), \(t=\Theta(\max\{2,\log^{2/3}N\})\) and ordinary BMSSP levels. For \(Q\le k\), a binary-heap Dijkstra stopped after \(Q\) settlements suffices. For \(Q>k\), choose the least level \(\ell\) with \(k2^{\ell t}\ge Q\); then \(k2^{(\ell-1)t}<Q\). Invoke BMSSP with input bound infinity and singleton input source. Change **only the root call's** loop cap of Algorithm 3 from \(k2^{\ell t}\) to \(Q\). All descendants keep the original cap. Stop at the usual completed-child boundary, or queue exhaustion. The original proof of Lemma 3.7 establishes exactness at every such boundary; the final union with complete prefix vertices of the pivot-discovery set \(W\) is performed as usual. Consequently the result is an exact strict rank-prefix, and if partial, contains at least \(Q\) vertices.

For the size bound, the last child can contribute at most \(4k2^{(\ell-1)t}<4Q\) vertices by Lemma 3.9. Since the root input is one vertex, pivot discovery produces \(|W|=O(k)\). The root return therefore has \(O(Q)\) vertices. The proof at other recursion nodes is unchanged. The crucial charge for the root's partial return, \(|P|\le |U|/k\), is valid because \(|P|\le1\) and \(|U|\ge Q>k\). The pivot set and discovery work remain bounded exactly as for the original quota. Each child level processes disjoint nested portions of the parent's return set; the root return contains all such portions. The root's partial-sorting queue uses parameter \(M=2^{(\ell-1)t}\) with \(O(Q)\) insertions, so its per-insertion logarithm is \(O(\log(2+Q/M))=O(t+\log k)\), since \(Q\le k2^{\ell t}\). Thus the proof of Lemma 3.12 gives the same accounting locally:
\[
O\bigl(Q(k\ell+t\ell/k+t)\bigr)
=O(Q\log^{2/3}(N+2)).
\]

Although [DMM+25] states its algorithm on graphs of bounded in- and out-degree, exactly the outgoing bound is used by this proof. FindPivots scans outgoing edges from discovered sets; its forest of witness predecessors is constructed from the stored predecessor fields or by outgoing scans of the discovered set. Base search and recursive relaxations also scan only outgoing edges. All of the edge counts in the time proof (Remark 3.5 and Lemma 3.12) count these scans and outgoing insertions, and the correctness proof is a shortest-path-tree argument independent of degrees. There is no reason to expand high-indegree vertices into port cycles, which would destroy our prefix charge.

Use persistent arrays for labels, hop counts, predecessor IDs and scratch flags; initialize just the touched entries, restoring them via a touched list after the trial. Queue objects are allocated as required, not preallocated to their nominal capacity. This is precisely the local reset discipline used in Kadria–Roditty [KR26], Appendix D. Thus per-trial initialization and cleanup take \(O(\text{trial work})\). With lexicographic keys, all boundary comparisons and relaxations take constant time. The phase graph remains frozen during trials, so no dynamic graph change invalidates a distance.

To find the first terminal, perform trials from scratch with quota \(1,2,4,\ldots\) until the returned prefix contains some terminal. Choose the earliest terminal in that returned set and filter out every vertex later in rank, obtaining \(F\) exactly. If the rank of the first terminal is \(p=|F|\), the last quota is at most \(2p\): a partial trial of quota at least \(p\) returns at least \(p\) ranked vertices, and full exhaustion must contain the terminal. Total work by geometric summation is \(O(p\log^{2/3}N)\). This is why merely increasing BMSSP's recursion level without a root cap is insufficient: its workloads differ by \(2^t\), leading to excessive overshoot. No known distance threshold is needed.

Together with \(\sum p\le m_0+6n\), Section 2, and persistent partition/expansion bookkeeping, this proves Theorem 1.

## 5. Faster 2026 engine and the incoming-degree repair

Duan, Mao, Shu and Yin [DMSY26], Algorithm 3 and Lemmas 3.8–3.9 of the arXiv version (official ICALP publication §3.3 and Lemmas 9–11), use local Dijkstra pivot forests and a refined mergeable partial queue. Their parameterized sparse bound is stronger. The following specifies two necessary adaptations: arbitrary top quota and no incoming-degree bound. This is the only additional component needed for Theorem 2.

**Quota-prefix lemma (2026).** On the singleton-source, frozen, constant-outdegree graph of Section 4, the same quota interface can be implemented in
\[
O\!\left(Q\sqrt{\log(N+2)\log\log(N+4)}\right)
\]
time and adjacency queries.

Proof. Set outgoing degree \(\delta\) to the fixed constant (four in our application), \(t=\Theta(\sqrt{\log N\log\log N})\) and \(k=\Theta(t/\log t)\), rounded within the parameter conditions of [DMSY26]. Use a quota-stopped binary heap for \(Q\le t^3\). Otherwise choose \(\ell\) minimal with \(t^3 2^{\ell t}\ge Q\), and alter only the root loop's workload threshold to \(Q\). Each child remains capped by \(O(t^3 2^{(\ell-1)t})=O(Q)\). Root has singleton input, so its initial discoveries have \(O(t)\) size; the top-level partial-return requirement \(|U|\ge t|S|\) used in the analysis holds. At a completed-child boundary, the original return correctness argument gives an exact strict key-prefix of \(O(Q)\) vertices, at least \(Q\) if partial. The root's residual bookkeeping and insertion-size bounds hold since it has a smaller workload than its original cap and \(Q>t^3\). Old queue parameters and all descendant rules are preserved; importantly, use the official ICALP §3.3 specification and Lemma 10 of \(M=t2^{(\ell-1)t}\), not the inconsistent \(t^2\) in the arXiv Algorithm 3 display. Pull expands to at most \(O(kM)=O(t^22^{(\ell-1)t})\) source vertices, as required for the child-call invariant.

The **incoming-degree issue** is not resolved by blindly citing the public theorem: [DMSY26] formally assumes bounded degree in both directions. Instead retain the inductive inequality in the proof of Lemma 3.9 (PDF p. 18, equation immediately before the \(\sum_Y|Q_Y|\) bound). In their notation, the aggregate time in a recursion tree rooted at \(X\), whose output is \(U\), is at most
\[
C|U|(\ell+\log t)\log t
+Ct|N^+(U)|+Ct|E(U)|+Ct\sum_{Y\in\mathcal{T}(X)}|Q_Y|.
\]
Here \(Q_Y\) denotes the roots of full small pivot trees of the call \(Y\), or corresponding source-set roots in its partial accounting. The first three terms use only outgoing edges and connected forest partitions; the tree partition operates on explicitly discovered forest edges, not a graph-wide incoming scan. They remain valid with our outgoing bound.

At any recursion depth, the returned sets \(U_Y\) are disjoint and their union is contained in the absolute root prefix \(U\). For partial calls \(Y\), the original proof gives \(|Q_Y|\le |U_Y|/t\). Therefore the total of these terms is at most \(|U|\ell/t\), also at the modified root since its singleton input and \(Q>t^3\) imply the same inequality.

For full calls the published argument groups appearances of a fixed vertex \(v\in Q_Y\), and associates each with the latest valid relaxation from a complete tail that caused insertion of \(v\), except the original source. It proves distinct such relaxations use distinct edges for repeated full appearances: two return sets containing \(v\) are nested, and \(v\in Q_Y\) is not itself passed down as a descendant source; another ancestral appearance requires a new inserting relaxation. The original conclusion bounds the number of these appearances by the incoming degree of \(v\). We instead aggregate **at the absolute singleton-source root**: all full-call \(Q_Y\) vertices belong to their completed \(U_Y\subseteq U\). The charged relaxation tail belongs to a completed child output (Algorithm 3 line 24), the completed pivot-discovery output \(W'\) included in a return (line 37), or the settled set of a base call (Algorithm 4 line 8). Every such return lies in the absolute root's \(U\). The only initially supplied source is the original source \(S\). It follows that the injection of all noninitial full appearances charges distinct directed edges entirely inside \(U\). Hence
\[
\sum_{\text{full }Y}|Q_Y|\le 1+|E(U)|=O(|U|).
\]
This replacement does **not** purport to hold for arbitrary nonroot multisource subproblems: we defer plugging it into the induction until the absolute root. No bound on incoming degree is needed. It is also not necessary to argue that the originally offered label of \(v\) had already been exact.

Combining the terms, \(|N^+(U)|,|E(U)|=O(|U|)\) by constant outdegree and \(|U|=O(Q)\). Thus the total is
\[
O\!\left(Q\bigl(\ell\log t+(\log t)^2+t\bigr)\right)
=O\!\left(Q\sqrt{\log N\log\log N}\right).
\]
The pivot searches, tree regrouping, queue operations and edge insertions all access only outgoing ports and explicit local metadata; none needs the ambient incoming adjacency. Lazy initialization as in Section 4 gives the charged-time implementation. This proves the quota-prefix lemma.

Finally run the same doubling trials, find the first terminal, and charge their total to \(p\sqrt{\log N\log\log N}\), where \(p=|F|\). Sum over all phases using Section 3. Since \(N=m_0+O(n)=O(n^2)\), the logarithms of \(N\) can be replaced by those of \(n\). Block maintenance and all other costs are asymptotically smaller. Theorem 2 follows.

## 6. Example, limitations, and next checks

The classical sequential cycle-contraction transcript can intrinsically sort. For example, take root \(r\), center \(c\), and leaves \(v_i\). Arcs \(c\to v_i\) have cost 0, arcs \(v_i\to c\) have distinct costs \(x_i\in(0,1)\), and \(r\to c\) costs 2. Sequential minimum entering-edge contractions absorb the leaves in sorted \(x_i\) order although the only optimum rooted tree uses the same root edge and zero outgoing leaf edges regardless of their order. The ball method instead processes the center's phase as one shortest-distance ball, handling all such leaves together without outputting their internal activation order. This illustrates why the speedup does not give a faster comparison sorter or contradict the Gabow et al. transcript lower bound.

The present design is deterministic, works on arbitrary real weights, and computes the actual optimal tree, not just its cost. It does not claim \(O(m+n f(n))\) for every density with a sublogarithmic \(f\) independent of \(m\), nor the triple-log integer bound on arbitrary reals. Its output and basic graph bookkeeping are independent of the numerical size of input costs.

Research status: child agents independently checked the sorted-block potential and frozen graph construction, and the simpler 2025 quota modification. The stronger 2026 modification depends on the precise relaxed-edge injection in the published Lemma 3.9 and was checked against the displayed proof. No new reference implementation or external referee has checked these algorithms at this checkpoint. Further work: seek the November 2026 \((\log\log n)^{1/4}\) improvement in a local unknown-terminal setting, and independently validate the complete stronger proof. Do not attribute the ball contraction itself as new here; it is the core contribution of [HM], with predecessor variants in Edmonds and subsequent arborescence algorithms.

## References

* [HM] M. Hajiaghayi and D. Mittal, *Directed Shortest Paths and Minimum-Cost Arborescences with Integer Weights in \(O(m\log\log\log n)\) Time*, Hexagon, 17 December 2026, version 1. [PDF](https://hexagonmath.org/pdf/2612.03177v1). Especially §§17–19 and §20.1. The preprint reports the classical \(O(m+n\log n)\) as the fastest known for real arborescence weights.
* [DMM+25] R. Duan, J. Mao, X. Mao, X. Shu, and L. Yin, *Breaking the Sorting Barrier for Directed Single-Source Shortest Paths*, STOC 2025. [arXiv:2504.17033](https://arxiv.org/abs/2504.17033). Full proof §§2, 3.1–3.4, especially Algorithm 3 and Lemmas 3.7, 3.9, 3.12.
* [DMSY26] R. Duan, X. Mao, X. Shu, and L. Yin, *A Faster Directed Single-Source Shortest Path Algorithm*, ICALP 2026, [arXiv:2602.07868](https://arxiv.org/abs/2602.07868). Algorithms 3–4, Lemmas 3.8–3.9; [formal publication](https://doi.org/10.4230/LIPIcs.ICALP.2026.81), [official HTML with corrected queue parameter](https://drops.dagstuhl.de/storage/00lipics/lipics-vol374-icalp2026/html/LIPIcs.ICALP.2026.81/LIPIcs.ICALP.2026.81.html).
* [KR26] A Faster Undirected Single-Source Shortest Path Algorithm, [arXiv:2609.15247](https://arxiv.org/abs/2609.15247), especially Appendix D, on implementing local bounded BMSSP without scanning the ambient labels.
* H. N. Gabow, Z. Galil, T. Spencer, and R. E. Tarjan, *Efficient algorithms for finding minimum spanning trees in undirected and directed graphs*, Combinatorica 6 (1986), 109–122. Classical real-weight \(O(m+n\log n)\) bound and sequential transcript discussion.
* J. Edmonds, *Optimum branchings*, J. Res. Natl. Bur. Standards B 71 (1967), 233–240.



### Further note: exact comparison-addition model and November methods

If the convention permits addition and comparison on real numbers but not explicit subtraction, encode every real quantity as a pair \((p,q)\) denoting \(p-q\), with original real \(w\) represented by \((w,0)\). Add pairs componentwise, subtract via \((p,q)-(p',q')=(p+q',q+p')\), and compare \(p-q\le p'-q'\) by comparing \(p+q'\) to \(p'+q\). All of these are constant-many permitted additions/comparisons. This preserves all exact key comparisons, normalization, shifts and final cost, with constant-factor overhead. Consequently the stated bound also holds in that stricter comparison-addition convention.

The November 2026 preprints [Grishin–Zabokritskiy, arXiv:2611.26453](https://arxiv.org/abs/2611.26453) and [Hu–Song, arXiv:2611.36521](https://arxiv.org/abs/2611.36521) improve sparse real SSSP to the \((\log\log n)^{1/4}\) factor. Their stopped-invocation machinery is relevant, but the packed base engine assumes orders of short walks precomputed on a fixed ambient routing graph (GZ §7 and eq. (33), HS §3.10). Precomputing for every new implicit phase graph would not satisfy the global prefix bound. Lazy short-walk preprocessing or a nonpacked bootstrapping alternative are promising ongoing directions; neither is a premise of the two completed bounds proved here.
