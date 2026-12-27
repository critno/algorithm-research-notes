# Breaking the sorting barrier for bottleneck AND--OR derivations

## Statement and relation to prior work

Consider a finite directed hypergraph of rules h=(T_h,v_h,w_h), where T_h is a (possibly empty) list of at most r tails, r constant, and the threshold w_h is an arbitrary comparison-model real number or -infinity. The label of a derivation tree is the maximum threshold over all its rule occurrences. A rule with zero tails is a literal (a leaf of its stated threshold). The optimum d(v) is the minimum label over finite derivations of v, or +infinity when none exists. Equivalently, valid finite solutions have the AND--OR semantics

    d(v) = min_{h:v_h=v} max(w_h, max_{u in T_h} d(u)),

with finite derivations, not arbitrary fixed points of this equation.

Write N=n+m+sum_h |T_h| for input size. There is a Las Vegas randomized exact algorithm, in the comparison model with ordinary index RAM bookkeeping, taking expected time

    O(N sqrt(log(N+2)) + sqrt(N n log(N+2) loglog(N+4)))

and linear working space apart from stored recursion records (which can also be O(N)). It returns an optimal witness rule DAG. For sparse constant-arity instances the bound is O(N sqrt(log N loglog N)), below sorting. Arbitrary real thresholds, duplicates, unreachable nodes and -infinity literals are allowed.

This is a bottleneck-only, nonadditive hypergraph result; it does not solve general max-plus rules max_i(d(u_i)+c_i). With one tail per rule it is ordinary single-source/all-destinations bottleneck paths after reversing sign/convention and adding a super-source. That ordinary graph problem has prior and in-progress stronger results; we make no improvement claim for it. Knuth 1977, *A generalization of Dijkstra's algorithm* (https://web.engr.oregonstate.edu/~huanlian/papers/knuth77.pdf), introduced the superior-function AND--OR generalization of Dijkstra, including this model. Our algorithm extends the sampled split and initial-capacity grouping of Duan, Lyu and Xie, ICALP 2018, *Single-Source Bottleneck Path Algorithm Faster than Sorting for Sparse Graphs*, especially Sections 4.1 and 4.3 (https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.ICALP.2018.43). The new point is that the split and amortization also hold when a rule waits for ALL tails.

## 1. Elementary facts

A derivation branch that repeats a vertex may be shortened by substituting its descendant occurrence for its ancestor occurrence: max never increases. So every reachable vertex has an optimal finite derivation among depth-at-most-n trees. Every optimum is one of the input thresholds (possibly -infinity). The ordinary generalized Dijkstra/Knuth algorithm settles a vertex of smallest candidate value, scans every tail occurrence in outgoing rules, and fires a rule when all its tails have settled. Its candidate is max of those settled tail labels and the rule threshold. Literals are initial candidates. A smallest-optimal unsettled vertex has an optimal derivation whose necessary descendants of smaller value have settled; for ties, take a lowest unprocessed occurrence in a finite optimal derivation of any smallest-value unsettled vertex. Hence a correct minimum-key event exists. Equivalently, processing thresholds in increasing order computes Horn reachability closure as rules become available. Equal-key processing must exhaust the closure rather than suppress same-key activations.

Keep only the minimum-threshold zero-tail rule per vertex (and its immutable original witness ID); this loses no optimum. A rule with threshold +infinity is unavailable and can be discarded.

## 2. Sampled buckets

At a recursive instance all finite thresholds currently relevant to the instance lie in its open real interval (L,U); thresholds below that interval have already been replaced by -infinity. The top instance has unbounded interval. The current rule records are a subcollection of original rule IDs, with some tails removed. Decompose into weakly connected components of the undirected head-tail incidence graph; solve components independently. No rule couples different components, since its head connects to each of its remaining tails. Isolated vertices with only literals are solved by the minimum literal directly.

Fix a global integer parameter k>=2. For a component, let q count finite non--infinity thresholds of its current rule records, including literal thresholds. If q=0, solve all values by one unweighted Horn reachability closure of the -infinity literals. If q<=k, sample all q records; otherwise sample k distinct record IDs uniformly without replacement. Sort the sampled thresholds and deduplicate their values. Partition the extended value line into ordered buckets:

* singleton -infinity;
* open intervals before, between, after the finite sampled values;
* singleton buckets at each sampled value;
* singleton +infinity for unavailable labels.

Empty intervals may be ignored. Compare to thresholds to test bucket membership in constant time once a bucket is given; locating a fresh index by binary search costs O(log(k+1)). The singleton buckets are important: duplicates are exact ties, even if all sampled values coincide. Every sampled finite threshold will permanently leave the finite restricted-threshold list in every open-interval descendant.

Replacing each threshold value by its bucket index is a monotone homomorphism for max and min over the finite set of derivations. Thus the quantized problem's optimum at each vertex is exactly the bucket I(d(v)). No approximation is involved. Compute these indices with the split below.

## 3. Quantized all-tail search

Use integer buckets, in increasing index order, to store pending vertex labels. After a vertex is settled, decrement the remaining-tail counter of every incident rule. A nonempty-tail rule is evaluated only on the last settled tail; because labels are settled in nondecreasing order, the largest tail index i is then known. Let j be its candidate index.

* If its real threshold w is in bucket i or lower, test this with the upper endpoint of i (inclusion depends on open/singleton); set j=i without searching.
* Otherwise search I(w)=j>i by binary search.

Offer j to the head, with the usual minimum candidate and bucket update. Equal current-bucket insertions are processed until closure. A rule containing an unavailable tail never fires. All unsettled vertices after finite processing have label +infinity.

The only issue is initialization from arbitrary literal thresholds, which should not individually pay log k at every recursive depth. Section 4 gives the initialization optimization. For now assume literal candidates are inserted at the right time or suppressed by no-worse already known rule candidates.

**Nonliteral index-charge lemma.** If a rule uses the expensive second case, its final head index is at most j (the rule gives a feasible candidate j), and EVERY tail's final index is at most i<j. If the head index is smaller than j, the threshold is above the head bucket and this rule can never be used in that child; delete it. If the head index equals j, all its tails lie in strictly lower buckets; after splitting, the rule has no tails and becomes a literal (or its head is a singleton and it is finished). Therefore each original rule record incurs this type of binary search at most once while it has a nonempty tail list. It may subsequently participate in literal initialization only. No assumption of one tail or distinct vertex levels is used.

## 4. Efficient literal initialization

Use the initial-capacity grouping idea of DLY, adapted to the minimum direction. Let s=ceil(log2(k+1)). Components with fewer than s vertices may instead be solved directly by generalized Dijkstra with a Fibonacci heap: O(N_component+n_component log(s+2)). Otherwise find a spanning tree of the underlying undirected head-tail incidence graph (ordinary tree edges correspond to chosen rule-tail incidences). Partition its edges into O(n/s) edge-disjoint subtrees each having O(s) vertices. This is the standard linear-time tree partition used by DLY Section 4.3.2; intersections at boundary vertices are allowed. Assign every vertex to one subtree that contains it. In each subtree group, store the literal vertices belonging to it, sorted by literal threshold, into a deletion-only doubly linked list. Multiple literals into a vertex have already been reduced to their minimum. Sorting all lists costs O(n log(s+2)).

Each nonempty group is represented by the real threshold of its first surviving literal vertex. Initially locate this representative's bucket and assign the group to that bucket. Process bucket i as follows:

1. For every group currently assigned to i, remove all leading literal entries whose thresholds lie in i and offer their candidate i. A group may have had its representative deleted by an earlier rule relaxation; its first remaining threshold can belong to a later bucket, in which case no entry is popped.
2. Process pending vertex candidates of bucket i to closure using Section 3. Whenever a known candidate j for a vertex is no worse than its pending literal candidate, detect this by comparing the literal to the LOWER endpoint of bucket j (open/closed convention), delete its pending list entry in O(1), and offer j. If the literal has strictly smaller index, the offered candidate may be ignored, as that literal will activate first. At finalization remove any remaining pending literal of that vertex. Pending literal groups are not reindexed immediately upon such deletions.
3. After all vertices of bucket i have settled and its closure is exhausted, for every still nonempty group formerly assigned to i, locate the new minimum threshold index and put the group in that strictly later bucket. Empty groups vanish.

Groups assigned to a bucket larger than the current bucket never gain a smaller representative (their lists only lose entries), so postponing their reindexing is safe. By induction on the bucket index, these operations implement the exact literal candidates of the quantized generalized Dijkstra, allowing a literal to be suppressed only when a no-worse known candidate exists.

**Literal index-charge lemma.** Suppose a group performs c index searches at increasing assigned indices i1<i2<...<ic. For its j-th search let v_j be the then-minimum literal vertex. Its true final index is at most i_j, since this is its literal candidate. For j>1, all buckets up to i_{j-1} were finalized when the next search was initiated, and v_j was still an unfinalized pending entry (finalization deletes entries). Hence its true final index is strictly greater than i_{j-1}. The c vertices therefore have c distinct true indices. In the group's subtree, deleting tree edges whose endpoints have different final indices leaves monochromatic connected components, so at least c-1 such edges must exist. Each tree edge corresponds to a distinct chosen rule-tail incidence with endpoints in different head/tail buckets. Such an incidence is removed by the recursive split (either its entire rule is deleted or its tail is dropped). Since the group subtrees are edge-disjoint, these charges are disjoint. The total number of literal index searches in this split is at most O(n/s) plus the number of permanently deleted cross-level incidences. These incidences never reappear in descendants.

All group list deletions and bucket operations are linear, except the stated binary searches and initial small-list sorting. No claim is made that the arbitrary real literals are all known in sorted order.

## 5. Build exact open-interval descendants

Having computed I(d(v)), singleton bucket vertices have their exact original numeric value. Store the original ID of the rule that settled each such vertex; its threshold is <=that value and all its tails were finalized first in the current quantized search. The +infinity bucket is unreachable and needs no witness.

For each nonempty open bucket J=(l,u) of finite values, create a child whose vertices are exactly those with true index J. Keep or remove a rule according to its HEAD bucket (it belongs to at most one child):

* If a tail belongs to any higher bucket, discard the rule: its true candidate exceeds the head's known bucket, so it cannot be optimal.
* If the real threshold belongs to a higher bucket, likewise discard.
* Remove every tail in a lower bucket. It behaves as -infinity relative to the child's values.
* Replace a threshold in a lower bucket by -infinity. Retain unchanged thresholds in J.
* Combine zero-tail rules to their minimum literal per head, retaining its original rule ID.

All tail-incidence records are either retained within one child or permanently removed. All finite restricted-threshold records likewise remain within at most one child or become permanently unneeded. There is no duplication.

**Exactness.** Consider each v in J and any original optimal finite derivation for v. Weak causality means every descendant value is <=d(v), so no higher-bucket tail/threshold is used by an optimal rule. Removing lower-bucket subderivations and lowering below-J thresholds to -infinity yields a valid child derivation with value <=d(v). Conversely any child derivation can be expanded by restoring lower-bucket tails using their optimal original witnesses (finite, since a lower bucket than J is not +infinity), and restoring the original threshold of each chosen rule. The restored parts all have values strictly below every x in J. If the child derivation had value in J, its value is unchanged; if it had value below J, the restored witness would still have value below J, contradicting the known true bucket of the root. Therefore the child optimum equals the original value d(v). This argument also covers -infinity replacement and multiple literals. The child instance retains enough information (immutable original rule ID) to reconstruct all removed tails without scanning deleted records again.

**Witness DAG.** For an open child choose its recursively returned original rule pointer per vertex. For singleton vertices take the pointer recorded in the current quantized Horn search. Deleted lower tails point to vertices in lower ordered buckets; any remaining same-bucket tails of a singleton were finalized before its head; recursive same-open-bucket pointers are ordered by the deeper split. Thus the resulting original-rule graph is acyclic (lex order of recursive bucket indices, then chronological singleton activation). Every restored rule evaluates to the exact head label. The witness graph itself stores each chosen original rule once and all its original tail IDs; no derivation-tree expansion is required. Small directly solved components and the zero-threshold Horn base case similarly store rules at first settlement.

## 6. Complexity

At one split of current size N', sorting the sampled list costs O(q_sample log k). Since sampled values are singleton buckets, every sampled finite threshold record is removed from all open children or becomes unrestricted; an original record is sampled at most once in the entire recursion. Bucket-array construction is O(q_sample). By Section 3 every nonliteral costly lookup permanently removes or turns a record into a literal; charge each original record at most once of this type. By Section 4 total expensive literal lookups are O(n'/log k) plus permanently deleted cross-level incidences; the former cost O(n') and the latter each charge log k once. The linear scans, connected-component decompositions, tree partitions, counter updates, and recursive record distribution cost O(N'); sorting the literal lists costs O(n' loglog(k+2)). Direct small components are leaves, with same asymptotic per-component error term. Summing permanently deleted records/incidences charges and sample sorting over the whole recursion gives O(N log k).

For q>k, any gap containing at least q/sqrt(k) sorted finite-threshold records and no sampled record has probability at most exp(-Omega(sqrt(k))). This includes endpoints and remains valid with repeated weights: a dangerous open interval between singleton sample values must contain an unsampled consecutive block of that size. A union bound over positions and at most N nonbase calls bounds failure by N^{O(1)} exp(-Omega(sqrt(k))). There are at most N such calls, even without a depth guarantee, because each consumes at least one previously unsampled finite threshold record. If q<=k we sample all and no finite threshold remains in an open child; every finite optimum was some threshold or -infinity, so all vertices are known without further open-interval work (or the trivial q=0 base suffices).

Choose k=2^{Theta(sqrt(log(N+2) * (1+(n/N)loglog(N+4))))}, rounding/capping at N. With probability 1-N^{-omega(1)}, every open child has at most q/sqrt(k) retained finite thresholds, and the recursion depth is O(log(N+2)/log k). At a fixed depth the components and rule/tail records are disjoint, since each rule follows a unique head child. Thus total time is

    O((N+n loglog(k+2)) log(N+2)/log k + N log k)
    = O(N sqrt(log(N+2)) + sqrt(N n log(N+2) loglog(N+4))).

The rare bad sample event affects only time, never correctness. With arbitrary bad samples there are still at most N nonbase calls and polynomial total work, so the same bound holds in expectation. One can also fall back to the plain exact Knuth algorithm on overdeep subinstances to obtain a simple deterministic cap on bad-case time. No correctness error is possible.

For working storage, process child instances depth-first, partition original rule/tail record arrays into disjoint child blocks, and release a parent's bucket/group arrays before descending. Pending siblings have disjoint records, and per-call space is O(N'+q_sample); all immutable original rule IDs/tail arrays and witness pointers occupy O(N). The recursion stack stores only O(1) metadata per pending block/level. This gives linear space.

## Discussion

The old weak-BMSSP pivot counterexample shows that arbitrary weak max-plus rules cannot simply be inserted into the strict causal recursion. This result avoids that issue in the genuinely bottleneck-only model by a threshold-index homomorphism. In ordinary directed graphs the same approach is classical DLY and better ordinary-graph results may be available: the extension here is exact all-tail hyperarcs with no assumption of a graph path witness. We have not obtained the later O(m loglog n)-style ordinary graph improvements for these AND hypergraphs, nor a deterministic analogue of the sampled bound.
