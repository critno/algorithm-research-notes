# Sparse carry events and shared packed macro-routing
## Deterministic offline dominance counts in three dimensions in \(O(n\log^{5/4}n)\)
2026-12-29, research proof. The key packed-routing and carry mechanisms have been partially formalized in Lean; full word-RAM complexity formalization and independent review remain in progress.

### 1. Model, rank space, parameters

The input is a list of \(n\) red/blue points (combined count) with coordinates in a constant number of \(\Theta(\log n)\)-bit words. For every blue point the exact number of weakly dominated red points is required. We work on the deterministic word RAM with arithmetic, comparison, shifts, and memory accesses, and \(w=\Theta(\log n)\). With arbitrary real rather than word-sized integer coordinates, add coordinate sorting time \(O(n\log n)\), absorbed here.

Set \(K=\lceil\log_2(n+1)\rceil\). Rank each coordinate independently, ordering red before blue at ties, then breaking all remaining ties by input index. Weak red-blue comparison becomes strict rank comparison. Put the points in increasing third-coordinate rank, called **time** \(\tau\) (all original occurrences have distinct time ranks). Name the other two rank coordinates \(A,B\). All red-blue pairs in question become \(A_r<A_q,\ B_r<B_q,\ \tau_r<\tau_q\).

Let \(a=\lceil K^{1/4}\rceil\), \(b=a\lceil K^{1/2}/a\rceil=\Theta(\sqrt K)\), and \(C=2^{4a}\). All statements henceforth assume sufficiently large \(K\), so \(C<K^0\,2^K\), \(C\gg K^c\) for every fixed constant \(c\), and \(a\gg\log K\). The finite small cases can use a standard algorithm. Pad ranks to \(K\) bits. Partition \(A\) into strips of at most \(a\) consecutive bits. Partition \(B\) into macrostrips of at most \(b\) bits; each macrostrip is partitioned into microstrips of at most \(a\) bits. Shorten the top block/strip if needed. This preserves a unique first differing strip for two distinct ranks.

The key change versus the ordinary Chan–Pătraşcu packed decomposition and the recent Akiba extension is that a microstrip is **not separately materialized by a full scalar scan**; high parts of counts are instead emitted as sparse geometric events. Only binary splits and table lookups are needed, not fast Walsh transforms. The sole imported nontrivial algorithm is Chan–Pătraşcu, SODA 2010, Theorem 2.2 (individual planar red-blue counts in \(O(m\sqrt{\log m})\) time), https://people.csail.mit.edu/mip/papers/invs/paper.pdf.

### 2. Elementary packed-list operations (including inverse stable rank)

Use logical rows occupying at most \(\eta K\) bits, with a sufficiently small absolute constant \(\eta>0\). A fixed-width \(R\)-bit record has \(p=\lfloor\eta K/R\rfloor\) lanes per logical row. A list is a concatenated packed stream; partial last rows have their actual length stored. Use widths
\[
R_S=O(a+\log K)=O(a),\qquad R_L=O(b+a+\log K)=O(b)
\]
with explicit sufficiently large constants. Both include colors, digit flags, and one count field of \(4a+O(\log K)\) bits. For example \(R_S=32a+32\lceil\log_2(K+1)\rceil,\ R_L=R_S+4b\) are ample. Let \(p_S,p_L\) be their capacities; in particular \(p_S\ge p_L\), and \(C\gg p_S,p_L\). No per-point original rank, group ID, or time ID is included in a packed record.

These are the needed primitives.

* Copy or transform each row by table lookup. Compact long rows to short rows by extracting the required fields and appending each resulting fragment; a length \(\le p_L\) fragment fits in a short row. Conversely, scan long rows and read that many consecutive short results, straddling at most two short rows, and insert them into the long residue positions. Each conversion costs \(O(m/p_L+1)\) for a list of \(m\) records.
* Stable binary split by a selected bit of the records: table returns each row's two stable fragments and their lengths; append each fragment to its child's stream with at most two boundary-word operations. Retain the original packed list, the split bit, and each child's cumulative lengths after all parent rows (ordinary one-word integers). A one-bit split has just two children; there is no expensive \(2^a\)-way split. Time \(O(m/p+1)\), and stored metadata of the same size.
* Inverse merge of child result arrays to the parent: sequentially scan the original parent rows, determine the split pattern and the two fragment lengths, read that many consecutive entries from each child, and use a table to interleave and add into parent count fields. All operations are constant per parent row, and give exact original order in \(O(m/p+1)\) time.
* **Rare reverse lookup.** For a child index \(j\), binary search its monotone cumulative lengths for the unique parent row with previous cumulative count \(\le j\) and next cumulative count \(>j\). A lookup selects the \((j-\text{previous count})\)-th matching-bit occurrence within that parent row; the resulting row number and lane give the original parent index. This costs \(O(K)\), even if many fragments are empty. Copies/transforms or width changes preserving order map index \(j\) identically. A chain of \(O(K)\) splits gives a mapping to an original root position in \(O(K^2)\) time; this is performed **only for rare carry events**, never for every record. A parent pointer and a constant number of prefix words per group are sufficient.

In all uses a group with \(m\le p\) can be handled by a one-row lookup (see its exact predicate below), so every traversed large node has \(m>p\), and the additive per-node/row costs of at most two children are chargeable to that node's \(O(m/p)\). Initial scalar-materialized root groups have at most \(n\) nodes altogether (per scalar scan). Several lookup inputs may be combined (parent row, at most two other rows, masks, parameters, local lane indexes, a short scalar counter); their bit size is \(<K/4\) with \(\eta\) small and \(K\) large. Only the low \(R_S,R_L=o(K)\) bits of individual residue counters are read for table computations. Group metadata and rare event actual times are processed as separate words, not encoded into tables. There are at most \(\operatorname{poly}(K)\) choices for the finite table functions and their bit-width parameters. Every entry can be generated by a naive polynomial-in-\(K\) simulation of split, short list comparison, count addition, prefix counting, or permutation on its \(O(K)\) bits. Uniform preprocessing, including all table memory, is \(2^{K/4+o(K)}=o(n)\). We require no nonuniform tables, circuit search, or multiplications on long strings. Addresses of all allocated arrays below need \(O(K)\) bits.

### 3. Scalar outer groups, the shared macro \(B\)-routing

Enumerate the \(O(K/a)\) choices of an \(A\) strip and the \(O(K/b)\) choices of a \(B\) macrostrip. For one tuple, group the records by the prefix of \(A\) above its chosen strip and the prefix of \(B\) above its chosen macrostrip, retaining original time order in every group. This is a constant number of stable radix passes over the full original integer keys, \(O(n)\) operations. In each group pack the \(A\) strip, the \(B\) macrostrip, and color in long records, with an all-zero short accumulation field; maintain the root list of original positions in uncompressed words. That final list is only accessed per original record when unpacking the entire root result, or by rare reverse event lookups.

For such a group, the desired contribution is the count of earlier reds satisfying strict comparisons on both chosen fields. Every original valid pair occurs in exactly one outer tuple, because the first differing \(A\) strip and first differing \(B\) macrostrip are unique.

Inside the macro \(B\) field, proceed high to low, by microstrips. At a boundary node all records agree on the preceding \(B\) bits within that macrostrip. For the **cross contribution**, make an order-preserving compact copy of \(A\)'s chosen strip, \(B\)'s current microstrip, and color, in short records. Solve the strict two-axis short-list problem of Section 4. It counts exactly the pairs differing in the current microstrip on \(B\); add their short results lane-wise to the long accumulation field. Collect carry events separately. For the **same-microstrip contribution**, split stably on each bit of the current microstrip by the binary primitive. Recurse on the next microstrip in each child with the appropriate stored prefix. Once no \(B\) bits remain, there is no further strict comparison contribution. Unsplit results back through these binary partitions with the inverse merge, adding short results and retaining the parent's already computed cross contributions.

The traversal of each macro field stops a small list of size \(\le p_L\) immediately using a lookup:
- At a microstrip boundary before its cross contribution has been evaluated, count earlier reds by the strict comparison on \(A\)'s strip and the remaining unresolved \(B\) macro bits.
- Inside a microstrip whose cross contribution has already been evaluated, require equality of the remaining bits of that microstrip, and strict comparison on the subsequent unresolved \(B\) macro bits (and strict \(A\) strip comparison). Equivalence follows because this branch is only the same-microstrip part.
These are exactly the still unprocessed pairs. The lookup outputs exact counts bounded by \(p_L<C\) per lane; no scalar work or carry event in a stopped node. In particular, many small or empty children do not require repeated processing on all later bits.

All sublists are stable; the forward branches only restrict by prefix, and each cross short copy retains exactly the parent occurrences and order. The classification by the first differing microstrip ensures no duplicates. One record occurs in at most \(b\) traversed same-branch binary split nodes and at most \(\lceil b/a\rceil\) cross short-copy roots. The short-copy result and its inverse embedding cost \(O(m/p_L+1)\) per cross root (if parent large, additive \(1\) is absorbed). Therefore the long operations, all stored split metadata, and the small-stop overhead cost
\[
O\!\left(n+n b/p_L + n (b/a)/p_L\right)
=O(n+nb^2/K)
=O(n)
\]
per scalar outer tuple. The full roots can later be unpacked by the saved root positions in another \(O(n)\) scan. We never do a scalar scan for each microstrip.

### 4. Short strict-comparison recursion, and exact high-carry events

A short root contains two strip fields of lengths at most \(a\) and an original color bit, sorted stably in time order. Recursively process the first axis, then the second axis. For a not-yet-resolved axis, consider its highest remaining bit. The same-bit subproblem is obtained by stable binary split into two child lists, with this bit ignored and the common prefix updated. The different-bit subproblem is an order-preserving copy of all records whose active axis now stores just the selected bit as a flag; advance to the next axis. No remaining bits on an unresolved axis means zero contribution (strict inequality impossible). A first-differing-bit pair belongs to one branch only. It suffices to retain all records in cross branches: at a terminal leaf a red is eligible exactly if both selected bits are 0, a blue is eligible exactly if both selected bits are 1. For a two-way binary split there is only **one possible strict target bit vector** \((1,1)\); we never enumerate many digit targets per red.

If a list fits one short row, directly tabulate exact counts for earlier red/blue pairs fulfilling the remaining predicate. The already resolved axes require the red flag 0 and blue flag 1; unresolved axes compare their remaining fields strictly. The exact small counts are \(<C\). This handles all unbalanced and shortened lists even when an axis is partly processed. The group is not split further; all queries that would otherwise arrive there are handled together. Copy branches preserve time order; same branches preserve subsequence time order. Results in children are inverse-merged in the exact parent order and added without reduction modulo \(C\).

At a terminal leaf, let \(t_r\) be the number of eligible red records seen up through red record \(r\), and \(F_q\) the number of eligible red records strictly before an eligible blue \(q\). Scan packed rows in order with a scalar counter modulo \(C\) initially zero. Each row's lookup computes the eligible-blue residues \(F_q\bmod C\), the next counter modulo \(C\), and the lane of any eligible red at which the counter crosses a multiple of \(C\). At most one crossing occurs per row since \(p_S<C\). It is located **at that specific red**, not at the row boundary: if the old counter is \(u\), locate the \((C-u)\)-th eligible red in the row (no crossing if there are fewer). This is computable by a lookup on the row and \(u\). If there is a crossing, emit a carry event. The next counter is what would be obtained by incrementing for each eligible red and reducing mod \(C\).

The emitted event has weight \(C\), original time equal to that crossing red's time, and target rank intervals \(I_A,I_B\). For each axis the interval consists of ranks with the exact common prefix of this leaf followed by the selected bit fixed to 1, with every lower bit arbitrary. The group's stored high prefix (outer and prior macro microstrips), selected-axis argument and prefix bits determine these intervals using a constant number of words. They are contiguous inclusive rank intervals. To obtain the original event time, follow this rare leaf index back through short binary splits (reverse-select metadata), through copy branches (identity), through the short-to-long conversion (identity), through long binary splits, then to the macro root's scalar position list. All lists are stable and every step deterministically maps to the exact red occurrence. There are \(O(b+a)\le O(K)\) such steps; the \(O(K^2)\) time is charged per actual event. There is no per-point global ID in any packed row. In particular, a crossing in the middle of a row is recovered correctly.

For a blue \(q\) in this leaf, its exact count is
\[
F_q=(F_q\bmod C)+C\cdot|\{\text{crossings of this leaf before }\tau_q\}|.
\]
For any original blue with \(A_q\in I_A,B_q\in I_B\), this same leaf's branch choices are exactly the ones defining its qualifying predicate: outer and intervening prefixes agree, all selected bits equal 1. All matching occurrences follow the same structural branches because stopping is decided for the entire group, not for individual points. Thus if this leaf exists, **every** blue matching its intervals appears in it in correct order; a blue stopped in an earlier small group cannot match an actually existing descendant leaf along that stopped group. Consequently the same formula makes the carry event applicable to precisely the original blue points satisfying \(A_q\in I_A,B_q\in I_B,\tau_q>\tau_r\) (the only event time condition is strict later time). For a noneligible blue the leaf value is zero. All geometric events refer to disjoint first-differing-bit contributions for each original pair (different structural leaves may have overlapping target intervals, but their distinct red-pair contributions must be summed).

Each leaf emits at most \(\#\{\text{eligible reds}\}/C\) events. At each level along one axis a record follows one same-bit path and copies into at most one cross branch. A record is therefore in at most \(a^2\) terminal leaves, and total record mass of all large digit-processing nodes is \(O(m a^2)\). Each large-node operation/copy/restore costs \(O(m'/p_S)\); one-row children are at most three per parent and charged once. An initial small short root is handled with one lookup; its macro parent pays. Hence short work for a list of \(m\) records is \(O(1+m a^2/p_S)\), with \(O(m a^2/C)\) carry events. Count of terminal/small contributions to any one blue is \(O(a^2)\); never reduce their sum modulo \(C\), using a field with \(4a+O(\log K)\) bits. Across the \(O(b/a)\) macro microstrips the sum is \(O(Cab)\), still within the fixed short/long field size. Short contributions are nonnegative, individually exact except for the high parts shifted to the events.

Across the long nodes at a microstrip boundary, total mass \(\le n\). Thus the total short work, including reverse packed merge and entering a possibly one-row short root, is
\[
 O\!\left(n+n(b/a)a^2/p_S\right)
 =O(n+n a^2 b/K)=O(n)
\]
per scalar outer tuple (we charged the \(O(1)\) per-root terms to large long parents in Section 3). Short-field width \(R_S=O(a)\) is essential. This analysis would not allow full \(K\)-bit counters through the same inner recursion.

### 5. Global high-part recovery over \(B\) macro/microstrips

Fix one outer choice of \(A\) strip, whose lower bit index is \(l_A\). A blue's key
\[
g(q)=\lfloor A_q/2^{l_A}\rfloor
\]
contains its high prefix and complete selected \(A\) strip. For an emitted event, \(I_A\) specifies a prefix within that strip including the selected different bit, and the higher outer prefix. Expand the event to the at most \(2^a\) complete-strip keys \(g\) extending this prefix. For every original blue with \(g(q)=g\), membership in \(I_A\) is then automatic. No blue expansion is necessary. For each expanded key we now need the number of unit events with \(B_q\in I_B=[L,U]\) and \(\tau_r<\tau_q\). Make a plus red point \((L,\tau_r)\) and a minus red point \((U+1,\tau_r)\), with equal key. The difference of the two **unweighted** planar dominance counts of \((B_q,\tau_q)\) is exactly the interval-and-time event count. All query and event times are distinct between red and blue, even if multiple events at a red are generated, so weak time comparison gives the required strict one. The coordinate \(U+1\) may be \(2^K\), still one word with \(K+1\) bits. Each blue occurs once in the plus instance and once in the minus instance, not once per event or macro tuple. Multiply the difference by \(C\) in the final scalar output.

For one scalar outer tuple, carry event count before expansion is at most
\(O(n(b/a)a^2/C)=O(nab/C)\).
Across all \(A,B\) outer tuples it is at most
\[
O((K/a)(K/b)nab/C)=O(n K^2/C).
\]
Thus even their \(O(K^2)\) reverse time lookups, target prefix metadata, and their \(2^a\)-way key expansions plus endpoints take \(O(n K^4 2^a/C)=o(n)\) separately from packed processing (in fact expansion need not repeat reverse lookup). The count for any fixed \(A\) strip is smaller, \(O(nKa2^a/C)=o(n)\) expanded events. All event lists and table/node data have \(n\operatorname{poly}(K)\)-bounded word storage; one can recycle each outer tuple's local routing arrays after resolving its events. The positive and negative count difference is nonnegative and weighted by exactly \(C\), not a large-weight input to the planar algorithm. Multiplication and all accumulations fit \(O(K)\) bits (the actual answer is at most \(n\)).

For each fixed \(A\) strip, process *all* its events from every \(B\) macro/microstrip together. Group plus/minus instances by \(g\), and rank-compress within groups in linear total time by global stable radix sorts on \((g,B)\), \((g,\tau)\), ordering red before blue at ties. This maintains a scalar map to blue original IDs. Apply Chan–Pătraşcu Theorem 2.2 separately to each group, with local ranks (empty event class returns zero); summing times over group sizes \(m_g\) gives \(\sum_g O(m_g\sqrt{\log m_g})=O(n\sqrt K)\) since total blue+red points is \(O(n)\). For this many small calls, employ its local uniform table construction whose cost is \(O(m_g)\), or reuse the tables for rounded local sizes; using local effective word length \(\Theta(\log(m_g+1))\) in a larger word is valid with masks. No \(O(n)\)-size initialization is repeated per group. This gives the entire high-part recovery in \(O(n\sqrt K)\) per \(A\) strip.

### 6. Total complexity (three dimensions)

For each \(A\) strip and \(B\) macrostrip the scalar grouping and root unpacking cost \(O(n)\), the long shared binary routing costs \(O(n+nb^2/K)=O(n)\), and the short computations cost \(O(n+na^2b/K)=O(n)\). There are \(O((K/a)(K/b))\) such tuples, with \(a=\Theta(K^{1/4})\), \(b=\Theta(K^{1/2})\). All carry reconstruction/expansion costs negligible \(o(n)\); the high solver cost over \(O(K/a)\) outer strips is \(O((K/a)n\sqrt K)\). Hence
\[
T_3(n)=O\left(n\frac{K^2}{ab}+n\frac{K}{a}\sqrt K\right)
=\boxed{O(nK^{5/4})}.
\]
This improves Chan–Pătraşcu's exponent \(4/3\), not merely a \(\log\log n\) factor, for exact individual answers. It has a single uniform deterministic word-RAM program once dimension is fixed, including rank sorting, table generation, output restoration and rare event handling. It is not a comparison-only algorithm, and no impossibility or novelty preemption is claimed. The inductive extension to arbitrary fixed dimension is described separately once its macro-stop predicates and cost accounting are written in full.

### Proof review checklist

1. Stable order at every restriction and copy; exact time rank for each crossing, even within a packed row.
2. One strict target bit vector per binary leaf; number of events bounded by red copy mass, not by possible target labels.
3. Count fields store sums of residues (and exact small groups), not reduced mod C across leaves; field size O(a+log K).
4. The only expanded records are sparse events. Per fixed outer A strip a blue point appears in exactly two planar counting instances, regardless of event count.
5. Small-stop lookup during a macrostrip excludes already counted pairs by enforcing equality of the rest of that microstrip. All inverse routing no K-bit global ID on packed lanes.
6. Outer full scans only (A strip, B macrostrip), not microstrip combinations. Uniform lookup generation and local planar group setup are accounted.


## 7. General fixed dimension: one outer axis, \(D-1\) macro axes

Write \(D=d-1\) for the number of value coordinates in addition to the last time coordinate. Define
\[
S_D=D^2-D+2,\qquad e_D=D-1+\frac1{S_D}.
\]
We prove by induction a uniform deterministic exact individual-count algorithm of time \(O_D(nK^{e_D})\), with the same word-RAM model. The base \(D=1\) is exactly Chan–Pătraşcu Theorem 2.2, \(e_1=1/2\). Section 1–6 prove \(D=2\) explicitly; the following argument simultaneously covers every \(D\ge2\). All constants can depend on fixed \(D\); no claim is made for growing \(D\).

### Multi-axis macro routing and its precise stopping predicate

Use one distinguished outer coordinate \(A\) with strips of \(a=\lceil K^{1/S_D}\rceil\) bits and \(k=D-1\) other axes \(B_1,\dots,B_k\), each with macrostrips of \(b=a\lceil K^{D/S_D}/a\rceil=\Theta_D(K^{D/S_D})\) bits (microstrips of \(a\) bits inside). Continue to use \(C=2^{4a}\). Rank-sort all \(d\) coordinates and keep last-coordinate (time) order; tie red before blue. For every tuple of one \(A\) strip and \(k\) chosen macrostrips, group by the vector of prefixes above these selected fields, stable in time, using \(O_D(n)\) scalar radix work. Every qualifying pair has a unique outer tuple. Its local predicate is strict comparison of the \(A\) strip and the \(k\) macro fields. Maintain a word-sized scalar original-position table for each initial group; packed records use fixed widths \(R_L=O_D(b+a+\log K)\), \(R_S=O_D(a+\log K)\), including record fields, flags, and enough short accumulation bits. Set \(p_L=\lfloor\eta K/R_L\rfloor,\ p_S=\lfloor\eta K/R_S\rfloor\). Since \(b\ge a\gg\log K\) for fixed \(D\), these carry data in \(O_D(b)\) and \(O_D(a)\) bits respectively, and \(p_L\le p_S\) by choosing consistent widths.

Let \(t=\lceil b/a\rceil\). Process macro axes in order \(j=1,\dots,k\). In a node beginning or partway through axis \(j\), the preceding axes each have a chosen microstrip (the cross choice), and their prior high bits are fixed equal. Those earlier axes need only compare their chosen microstrip strictly. In axis \(j\), traverse high to low microstrips; at each boundary the earlier bits in its macro field are fixed equal. Make an order-preserving **long-record** cross copy, record this microstrip choice in group metadata, and recurse on axis \(j+1\); all later macro fields still have their full long widths. The copy's strict-comparison requirement on this microstrip will be imposed by the eventual short recursion, or a small-stop lookup. The same-microstrip branch is stably split one bit at a time for those \(a\) bits, then continues at the next microstrip in each prefix child. All returned short accumulations are restored to the exact parent occurrence order by inverse split merges, and added. After selecting one microstrip on every macro axis, compact the records to the \(D\) selected \(a\)-bit fields (the distinguished \(A\) strip plus all selected microstrips), run the short recursion, then embed the returned short values back into the corresponding long rows. This is an order-preserving compaction/embedding, not a sort or a reconstruction using original IDs. A prefix metadata word for each axis per group suffices for reversing event target intervals. Resolved macro axis fields may be kept unchanged in long records; the choice is metadata, not an extra word per occurrence.

Precisely when any long node fits one row, stop without accessing later descendants. Its unprocessed-pair predicate is:
- strict on the distinguished \(A\) strip;
- strict on the already chosen microstrips of axes \(h<j\); common prefix above each is implicit from prior same-branch partition;
- on the active axis \(j\), strict comparison of remaining macro bits if at a boundary before computing its cross contribution, or equality of the remaining bits of an in-progress microstrip *and* strict comparison below that microstrip if its cross contribution was already counted;
- strict comparison on full macro fields of each later axis \(h>j\).

The lookup computes all earlier-red eligible counts satisfying this predicate exactly (each \(<p_L<C\)), in exact list order. At the terminal macro stage with all axes chosen, compact into a short root or equivalently directly compare the \(D\) selected fields if one row suffices. If an active unresolved axis has no remaining bits, return zero (strict comparison impossible). The chosen-strip identity, prefix partition, and listed local predicates give an induction: each unprocessed pair belongs either to the first differing microstrip cross branch at this axis or a same-microstrip continuation, and if stopped early all and only those remaining pairs are counted. This also proves that no individual query is excluded from a leaf whose target intervals and time condition it matches. Every branch is a copy of a stable time subsequence or a same-prefix stable subsequence; no branching decision uses an individual query except the deterministic prefix partition that characterizes its membership. The leaf exists only when the full group on its path was not stopped earlier, so every matching occurrence is present.

At the entry to macro axis \(j\) the total record mass (with multiplicities) is at most \(n t^{j-1}\): along one axis each record passes along one same-prefix path (length at most \(b\) binary levels), and is copied into at most \(t\) cross branches. Thus all large binary split/merge nodes and cross copies on axis \(j\) cost \(O_D(n t^{j-1} b/p_L)\). A one-row child is charged to a large parent, which has two children per bit split or one child per cross branch; initial scalar root overhead \(O(n)\). Summing across \(k\) axes and charging terminal width conversions gives
\[
O_D(n+n t^{k-1} b^2/K)
=O_D(n+n b^{k+1}/(K a^{k-1}))
\]
per outer tuple. There is no additive term per nominal (potentially empty) group or per microstrip tuple; only actual nodes and roots are traversed. At the terminal macro stage total short-root input mass is at most \(n t^k\). The \(O(1)\) per actual short-root/session initialization and compaction cost is paid by the corresponding long macro node, as above (or scalar root if already small).

### D-axis short recursion and carries

Use the elementary binary same-versus-cross recursion on all \(D\) selected short fields of lengths at most \(a\), in order. A same-bit branch performs the two stable split children then inverse merge, or returns zero when strict comparison has no bits remaining. A cross branch retains order, keeps the selected bit as a flag and proceeds to the next axis. At any one-row short group, directly tabulate the remaining exact strict predicates (previously resolved flags must be 0 for red, 1 for blue; remaining unresolved fields must compare strictly). At terminal leaf all \(D\) strict flags decide eligibility; eligible red has the **unique** flag vector \(0^D\), eligible blue has the **unique** vector \(1^D\). For every eligible blue compute a residue from the modulo-\(C\) prefix counter of eligible reds and emit at every \(C\)-th eligible red a sparse event (one crossing max per row). The row lookup gives the exact lane where the counter first reaches \(C\). Thus the number of carry events is bounded by eligible-red record mass divided by \(C\), not by an unaccounted target fanout. Each event's target on every axis is the exact common full-rank prefix of that group's outer/macro/inner partitions extended by that selected bit 1. Lower bits arbitrary. These are full-rank inclusive intervals \(I_A,I_{B_1},\dots,I_{B_k}\), with the common prefix lengths stored as constant-many per-axis words; the macro choice boundaries and earlier inner splits fix them uniquely. Every original blue in these intervals follows the relevant structural branch sequence to the leaf as just proved. A crossing contributes weight \(C\) exactly to those matching blues later in time. The rare reverse lookup uses at most \(O_D(kb+Da)\le O_D(K)\) actual stable binary parent links, each using \(O(K)\) binary search+select, or an identity position mapping through copy/conversion links, then one lookup in the scalar root-position table. This returns the precise original red time. **No extra original time word is stored for the packed records.**

Record mass on the large short split nodes and terminal leaves is \(O_D(m a^D)\) for a short root of mass \(m\), by the same one-path-with-cross-copies induction: reaching axis \(h\) gives at most \(a^{h-1}\) copies, and traversing that axis at most \(a\) levels per record. Each large node cost \(O(m'/p_S)\), small immediate stop children charged once, initial small root overhead already charged. Hence total short operation cost per scalar outer tuple is
\[
O_D(n+n t^k a^D/p_S)
=O_D(n+n b^k a^{D+1-k}/K).
\]
The number of high carry events in this outer tuple is \(O_D(n t^k a^D/C)\). A record in a macro group can participate in at most \(O_D((t+1)^k)\) of the terminal/small-stop macro pieces, and within each terminal short piece at most \(O_D((a+1)^D)\) leaf/small contributions. Every such contribution is \(<C\), and all are added **without modulus reduction between leaves**. A count field of \(4a+\lceil\log_2[2(t+1)^k(a+1)^D]\rceil+O_D(1)=O_D(a+\log K)\) bits holds all these local sums and every intermediate sum. This includes small long nodes that return an entire remaining predicate at once. The fields are included in both \(R_L\) and \(R_S\).

Across the \(O_D((K/a)(K/b)^k)\) scalar outer tuples, unexpanded carry event count is
\[
O_D\left((K/a)(K/b)^k\, n(b/a)^k a^D /C\right)=O_D(n K^D/C)
\]
using \(D=k+1\). Each event is reverse-looked-up only once, costing \(O_D(K^2)\), and the \(A\)-target interval may require expansion to at most \(2^a\) complete chosen-\(A\)-strip keys. \(C=2^{4a}\), with \(a=K^{\Omega_D(1)}\), absorbs the **whole** expansion, any \(2^k\) endpoint choices, and the polynomial-in-\(K\) metadata and reverse routing. More explicitly the total such cost is at most \(O_D(nK^{D+2}2^a/C)=o(n)\); the expanded events for any fixed \(A\)-strip choice have \(o(n)\) mass. All exact short residues from packed roots are added to the original scalar outputs, \(O(n)\) per outer tuple; high coefficients remain separate.

### High-part recovery drops dimension by one

Fix one outer \(A\) strip. A blue point has exactly one key \(g=\lfloor A/2^{l_A}\rfloor\) including the entire strip. Expand each event to at most \(2^a\) keys extending its \(I_A\) prefix, so receiving a matching key certifies \(A\in I_A\). The event now needs only \((B_1,\dots,B_k,\tau)\) coverage: all \(B_h\) in \(I_{B_h}=[L_h,U_h]\) and original event time before blue time. Use the usual endpoint inclusion-exclusion on these \(k\) intervals: for subset \(F\subseteq [k]\) create a signed red point with coordinate \(U_h+1\) for \(h\in F\), \(L_h\) for \(h\notin F\), time \(\tau\), sign \((-1)^{|F|}\). The sum of all signs of points weakly dominated by a blue is its unit-event multiplicity exactly. Thus events create \(2^k\) signed unit points, split into two red sign classes. A blue participates **once** in the positive count and once in the negative count on its own key, with no duplication per event, number of macrostrips, or number of endpoint choices. The difference of their counts, multiplied by \(C\), is the exact sum of all high parts for this \(A\) strip. Event times never tie blue times.

Group the two signed instances by the key, rank-compress their \(k+1\) coordinates within groups by global stable radix passes, and invoke the inductive \((k+1)\)-dimensional unweighted individual-count algorithm separately on each nontrivial group. The inductive coordinate keys have standard \(O(\log m_g)\) local rank space. Total size of all instances per fixed \(A\) strip is \(O_D(n)\); all expanded events from all macro tuples of this strip are included at once. Hence time \(O_D(n K^{e_k})\), because \(\sum_g m_g(\log(m_g+1))^{e_k}\le O_D(n K^{e_k})\). Tables are uniformly generated for each local size, not nonuniform, and each local invocation has its own \(O(m_g)\) rank arrays and \(2^{O(\log m_g)/4+o(\log m_g)}=O(m_g)\) table construction; the larger global word emulates local masks and table accesses in constant time. One can recycle local storage. For finitely small local sizes use brute force with fixed constants. Endpoints up to \(2^K\) take \(K+1\) bits before local ranking. This handling avoids an expanded *query* set even for the induction.

The high-part cost over all distinguished outer strips is \(O_D(n(K/a)K^{e_k})\).

### Balancing and induction

By definition \(S_D=kD+2\), \(b=\Theta_D(K^{D/S_D})\), \(a=\Theta_D(K^{1/S_D})\). With \(k=D-1\),
\[
 b^{k+1}/(K a^{k-1})=\Theta_D(1),\qquad
 b^k a^{D+1-k}/K=\Theta_D(1),
\]
so every scalar outer tuple costs \(O_D(n)\). The total scalar+packed work is bounded by
\[
 O_D\left(n(K/a)(K/b)^k\right)=O_D(n K^{D-1+1/S_D}).
\]
For the high recovery, \(k(1-D/S_D)=k-1+2/S_D\). The inductive exponent \(e_k=k-1+1/S_k\) is no larger, since
\[
 2S_{D-1}-S_D=D^2-5D+6=(D-2)(D-3)\ \ge0\qquad(D\ge2).
\]
Therefore \(n(K/a)K^{e_k}\) fits the same outer-work bound (equality of exponents for \(D=2,3\)). All carry event time, storage, and uniform tables are accounted as described. The depth of dimension-induction is the fixed constant \(D\), not a function of \(n\); local scalar answers after high recovery remain at most the number of reds in the group and fit a word. No arbitrary weights are passed to induction: event weights are the common constant \(C\) of their caller and applied only after unweighted plus/minus counts are returned.

This proves
\[
 \boxed{
 T_d(n)=O_d\!\left(n(\log n)^{\,d-2+1/((d-1)^2-(d-1)+2)}\right)
 =O_d\!\left(n(\log n)^{\,d-2+1/(d^2-3d+4)}\right)
 }
\]
for every fixed \(d\ge2\), with exact individual answers. For \(d=2\) this reproduces the CP main exponent, \(d=3\) gives \(5/4\), \(d=4\) gives \(17/8\), \(d=5\) gives \(43/14\). For all \(d\ge3\), \(d^2-3d+4>d\), so the improvement is in the leading logarithm exponent, independently of the earlier loglog-factor improvement. No claim is made here regarding optimality, linear storage, uniformity in growing dimension, or global formal verification. The original loglog-factor Walsh technique is not necessary for this result.


## 8. Multi-level macro refinement: improving the main exponent to \(2^{-D}\)
This strengthens Section 7 for all fixed \(D\); Sections 1–6 remain the simplest three-dimensional case. The only new device is to refine all macro axes through several decreasing strip widths, so the larger record widths are processed at fewer selected-strip combinations. Sparse carry recovery is unchanged. We prove the stronger bound by induction:
\[
 e_D^*=D-1+2^{-D},\qquad T_{D+1}(n)=O_D(nK^{e_D^*}).
\]
The base \(D=1\) remains Chan–Pătraşcu Theorem 2.2. In \(D=2\) and \(D=3\) the bounds of Section 7 already match this. For \(D\ge2\) again use one distinguished outer \(A\) axis and \(k=D-1\) macro axes, and keep \(a\)-bit \(A\) strips throughout.

### 8.1 Parameters and finite number of layers

Set
\[
 \alpha=2^{-D},\quad \beta_0=(1-2\alpha)/k,\quad
 a=\lceil K^\alpha\rceil,\quad b_0=\lceil K^{\beta_0}\rceil,\quad C=2^{4a}.
\]
If needed increase \(b_0\) to \(a\). For fixed \(D\ge2\), \(\beta_0\ge\alpha\) because \((D+1)2^{-D}\le1\). For \(k=1\) (\(D=2\)), take precisely one macro refinement to \(a\); \(\beta_0=2\alpha\) meets the inequality below. For \(k\ge2\), generate real exponents until \(\beta_L=\alpha\) by
\[
 \beta_{i+1}=\max\left\{\alpha,\frac{\beta_i-2\alpha}{k-1}\right\},\qquad
 b_i=\max\{a,\lceil K^{\beta_i}\rceil\}.
\]
If \(k=2\), the exponent decreases by \(2\alpha\) each nonfinal step, and for \(k>2\) decreases at least geometrically until reaching the minimum. Thus \(L\) is finite and depends only on the fixed dimension, not on \(n\). We have \(b_L=a\), \(b_i\ge b_{i+1}\), and for every layer
\[
 \beta_i-(k-1)\beta_{i+1}\le2\alpha .\tag{8.1}
\]
Equal integer widths from rounding may simply bypass a layer, or use one piece. For sufficiently large \(K\), every \(b_i=o(K)\), all fixed-\(D\) record widths below fit packed rows, and \(a\gg\log K\).

### 8.2 Actual nested strip routing and early stops

Enumerate scalar outer tuples of one \(A\) strip (width \(\le a\)) and one macrostrip of width \(\le b_0\) per \(B_j\). Group by all higher prefixes and time as in Section 7, cost \(O_D(n)\). For a single scalar tuple, layer \(i\) has \(k\) active value fields of widths \(\le b_i\), and common higher prefixes per actual group. The true pending predicate at the entrance to the layer is strict comparison of the chosen \(A\) strip and strict comparison on each of those \(k\) fields; earlier layers have guaranteed equality of every higher prefix. Layer \(i\) refines each active field into consecutive substrips of width \(\le b_{i+1}\). It processes macro axes one by one:
- along one axis keep equal-prefix groups by stable binary splits, and at each substrip boundary make one order-preserving cross copy into the next axis with this particular substrip selected strictly;
- after all axes have selected a substrip, compact/copy just those selected fields and \(A\)'s original strip plus color to the shorter record width and enter layer \(i+1\);
- return its short-sum results via the exact inverse-order compaction embedding or stable split inverse merges, and add the caller's other contributions.

Thus a red-blue pair strict in all entrance fields is assigned uniquely to one tuple of first differing substrips and their higher-prefix intersection. Unlike a nominal enumeration of all tuples, the implementation walks only actual same-prefix nodes and copies at actual substrip boundaries. Cross copies are all order-preserving, retain all occurrences of their group, and prefix splits preserve subsequence order. Every chosen field is a contiguous substring of original rank bits, with its exact bit offset and fixed higher prefix stored once per group as \(O_D(1)\) words of metadata. At the terminal short layer this determines the full-rank target intervals as before.

At each layer use a fixed width \(R_i=O_D(b_i+a+\log K)=O_D(b_i)\) (take a fixed large dimension-dependent constant times \(k b_i+a+\log(K+1)\), plus the short accumulation field). Then \(p_i=\lfloor\eta K/R_i\rfloor=\Theta_D(K/b_i)\) is nondecreasing with \(i\). Width compaction and inverse embedding cost \(O_D(m/p_i+1)\) using the primitives, since each old row produces at most \(p_i\le p_{i+1}\) short records. No record contains an original index or a \(K\)-bit group ID. The possible one-time scalar position table is only at the layer-0 root.

For completeness, an early one-row stop at **any layer \(i\)** solves the following exact predicate on its \(m\le p_i\) records:
1. strict \(A\)-strip comparison;
2. strict comparison on the already selected substrips of the previously resolved axes *in this layer* (the older layers have already restricted all current fields to their selected ranges);
3. at the active axis, strict comparison of the unresolved portion of its current field if at a boundary before the cross subroutine, or equality of the remaining bits of the current substrip and strict comparison on the remaining lower bits if its cross part was already handled;
4. strict comparisons on the full current fields of the later axes.

If the small stop is at a layer entry prior to selecting any substrip, the predicate is just the entrance strict comparisons. If all axes have already chosen fields and a next-layer input fits one row, the same table solves their strict comparisons directly. Count pairs with earlier red and blue in the same stable time list; output \(m\)-bounded values exact, no high carry. This is a deterministic finite function of a packed row and layer/bit parameters; lookup construction is the same as in Section 2. Conditions 2–3 exclude precisely contributions from other cross branches or already-counted substrips. Every qualifying pair assigned to an existing terminal leaf reaches it with exactly its prefix-and-bit branch conditions, irrespective of early stops, because a stop is for the whole node list. A same-prefix child with no unresolved bits contributes zero. This is the earlier single-layer correctness induction applied at each successive refinement; there is no hidden requirement to inspect all later strip tuples for a one-row stop.

Every short terminal leaf still counts the unique binary strict target \(1^D\) and source \(0^D\), emitting one event at each \(C\)-th eligible red. Prefix metadata from the layer choices gives the target interval on each full rank axis. Rare event positions follow \(O_D(\sum_{i<L}kb_i+Da)=O_D(K)\) actual binary parent pointers plus identity copy/compaction maps to the scalar root positions (the number of layers is constant for fixed \(D\)); \(O_D(K^2)\) per event by the same reverse-select. Low contributions of all layers are gathered in order using inverse merges, no separate scalar pass inside a layer. Parent and child packed arrays and per-row prefix offsets need only a constant number of words per occupied row, with the \(O_D(1)\) per-node metadata covered by node costs described next.

### 8.3 All-layer mass, time, and actual memory

Write \(t_i=\lceil b_i/b_{i+1}\rceil\). A record in layer \(i\) is copied into at most \(t_i\) substrip choices per axis, hence at most \(t_i^k\) next-layer roots. Earlier same-prefix splits create unique stable paths before each such choice. Across all roots of layer \(i\), its total record mass is bounded by
\[
 m_i\le n\prod_{h<i}t_h^k
 \le n\,2^{ik}(b_0/b_i)^k
 =O_D(n(b_0/b_i)^k).
\]
The final hidden constant depends on \(L,k\), finite for fixed dimension. Shorter top fields only reduce mass. At layer \(i\), axis \(j\) roots have mass at most \(m_i t_i^{j-1}\); a record traverses at most \(b_i\) one-bit nodes on its same-prefix path and at most \(t_i\le b_i\) cross-boundary copies/returns. Each large list operation is charged \(O_D(m'/p_i)\) for its size \(m'\); a one-row child is charged once to its large parent (two same children, one cross copy), and cross copy to a possibly small next-layer root is charged to that node or its scalar root. Initial scalar root lists cost \(O(n)\) total; **there is no \(O(1)\) additive charge at every potential empty/small tuple**. Each actual next-layer root is paid by its creating parent copy/compaction, including a possibly one-row stop. Consequently the large operations and all short-stop children in layer \(i\), as well as next-layer width conversion and embedding, cost
\[
 O_D(m_i t_i^{k-1} b_i^2/K)
 =O_D\!\left(n\frac{b_0^k b_i}{K b_{i+1}^{k-1}}\right).
\]
Equation (8.1) and \(k\beta_0=1-2\alpha\) imply this is \(O_D(n)\) for **each layer**. There are \(L=O_D(1)\) layers, so their sum is still \(O_D(n)\) per scalar outer tuple.

The actual memory retained for all packed node streams and inverse-routing metadata in one scalar outer tuple is their total number of created words: each created/updated packed row is paid for in those bounds, with ordinary one-word prefix lengths per parent row, fixed parent links/prefixes per node, and scalar root position table \(O(n)\). Thus one may keep all local nodes and metadata until every rare reverse lookup and root unpacking finishes within \(O_D(n)\) words per tuple. Release them before processing the next scalar tuple. No dense table indexed by locations in the underlying large alphabet is allocated, only ordinary uniform small word-lookup tables and actual node streams. High event lists per fixed \(A\) strip will be \(o(n)\) words by the bound below; the dimension induction processes key groups and sign classes sequentially. These statements give actual bounded storage for the new routing; no separate claim about optimal memory for the imported 2D algorithm is needed.

In layer \(L\), all \(D\) selected fields have width \(\le a\). Its mass is \(m_L=O_D(n(b_0/a)^k)\). The complete terminal short recursion of Section 7 uses
\[
 O_D(m_L a^{D+1}/K)=O_D(n b_0^k a^{D+1-k}/K)=O_D(n)
\]
plus the initial short-root overhead already charged to the creating macro nodes. Here \(D+1-k=2\) and \(k\beta_0+2\alpha=1\). All one-row stops and leaf residues from the entire multi-layer recursion contribute at most a polynomial in \(K\) times \(C\) to any single occurrence: the number of selected substrip combinations it visits is \(\le \prod_{i<L}(t_i+1)^k=O_D((b_0/a)^k)\) up to the constant factor \(O_D(1)\), and each terminal short recursion has \(O_D((a+1)^D)\) contributions. Earlier small nodes stop one such branch rather than continuing it. So the total per occurrence remains \(O_D(C K^D)\) (adding a constant \(D,L\) factor); \(4a+O_D(\log K)\) accumulation bits suffice across *all* layers, not just one. The count is never reduced mod \(C\) between distinct terminal or small contributions. Thus \(R_i\) indeed contains the entire accumulated short answer throughout the run.

The number of unexpanded carry events per tuple is at most \(O_D(m_L a^D/C)=O_D(n b_0^k a^{D-k}/C)\), since leaf eligible-red mass is bounded by entire copied red mass and the strict target vector is unique. Across all \(O_D((K/a)(K/b_0)^k)\) scalar tuples this totals \(O_D(nK^D/C)\). Multiplying by at most \(2^a\) distinguished-key expansions, \(2^k\) signed corners, and \(O_D(K^2)\) rare event reverse-time/metadata cost still gives \(o(n)\) operations and event words. The previous high recovery proof is unchanged in structure: all events for a fixed distinguished \(A\) strip are processed together; every blue appears once in each of the positive and negative \((k+1)\)-dimensional counting instances keyed by its \(A\) key. Re-ranking and grouping are one linear pass (constant radix passes) per \(A\) strip, not per key or event or macro tuple.

### 8.4 Inductive total

The scalar tuple count and \(O_D(n)\) per tuple yield
\[
 O_D(n(K/a)(K/b_0)^k)=O_D(n K^{D-\alpha-k\beta_0})=O_D(nK^{D-1+\alpha}).
\]
For high recovery, invoke the dimension-\(k+1\) inductive algorithm, time \(O_D(nK^{e_k^*})\) per distinguished outer strip because summed size is \(O_D(n)\) and all high-event weights are handled by unweighted signed counts. The inductive exponent exactly matches the outer macro factor:
\[
 e_k^*=k-1+2^{-k}=k-1+2\alpha=k(1-\beta_0).
\]
Therefore \(O_D((K/a)nK^{e_k^*})=O_D(nK^{D-1+\alpha})\) as well. All actual layer sizes, event output, input rank mapping and uniform tables remain covered. The dimension induction reduces by one value axis, terminates at the deterministic CP2D bound, and uses a layer count \(L(D)\) constant for each fixed \(D\), with threshold \(K_0(D)\). We do **not** claim this analysis uniform for dimensions growing with \(n\); in that regime \(a=K^{2^{-D}}\) may cease to be large enough to hide event expansion, and the constants \(2^{k L(D)}\), table-width bounds, and small-size thresholds require separate treatment.

Consequently, for every fixed \(d\ge2\),
\[
 \boxed{T_d(n)=O_d\bigl(n(\log n)^{\,d-2+2^{-(d-1)}}\bigr)}
\]
using only elementary packed binary partitions, exact sparse high carry events, and the 2D base algorithm. Example bounds: \(d=3:\log^{5/4}n,\ d=4:\log^{17/8}n,\ d=5:\log^{49/16}n\). The quadratic-denominator bound of Section 7 is an intermediate one-layer special case; the exponential-denominator bound improves it for \(d\ge5\). The \(\log\) main exponents are strictly improved over Chan–Pătraşcu for every \(d\ge3\).

## 9. Finite semantic tests (not a complexity proof)

The one-layer algorithm of Sections 1–7 was independently executed on randomly generated rank permutations with arbitrary red/blue colors, \(d=3,4,5\), several shortened strip sizes and deliberately tiny carry bases/small-group cutoffs so all rare mechanisms were exercised. Total 1,800 cases, 26,894 blue queries, 9,341 actual carry events, 18,129 expanded key entries. For each event, its full-rank target rectangle plus strict time condition was compared to the actual blue occurrences eligible in the corresponding terminal leaf (all matched); high sums were evaluated via expanded distinguished keys and signed endpoint corner counts; low+high was then compared with independent brute-force pair counting. Every answer agreed. Small-stop path coverage: 3,844,008 macro boundary, 134,978 macro mid-strip, 728,691 short stops, and 889,859 terminal leaves. These are semantic (unpacked explicit-list) tests and verify pair accounting, event identity, early-stop conditions, and signed-corner recovery, not asymptotic packed-word operation costs or novelty.


## 10. Modest growing dimension: an explicit uniform range

This section broadens the multi-layer bound, but does not assert a result in dimensions near \(\log n\). Let \(K=\lceil\log_2(n+1)\rceil\) and let \(D=d-1\) satisfy, for sufficiently large \(K\),
\[
 2\le D\le \frac{\log_2 K}{100\log_2\log_2 K}.
\]
All local recursive subproblems below use this same global \(K,D\) for table layout and width choices. Their own point counts may be much smaller. Set
\[
 A_0=100(D+1)^2(1+\log_2 K)^2,\quad
 \gamma=\frac{\log A_0}{\log K},\qquad
 \alpha_j=\max(2^{-j},\gamma),\quad 1\le j\le D .
\]
Then \(\alpha_1=1/2\) for sufficiently large \(K\) and, for every \(j\ge2\),
\(\alpha_j\ge\alpha_{j-1}/2\), \(\alpha_j\le1/(j+1)\).
For the second inequality, \(2^{-j}\le1/(j+1)\), while \(\gamma\le(4\log\log K+O(1))/\log K\), so \((D+1)\gamma<1\) by the assumed range. We use \(j\) value axes plus time in the local subproblem. Let \(k=j-1\), \(\beta_0=(1-2\alpha_j)/k\). The macro layer exponent recurrence of Section 8 uses \(\alpha_j\) instead of \(2^{-j}\). It reaches this floor in \(O(j)\) steps: for \(k\ge3\) repeated division by \(k-1\) reaches \(\alpha_j\ge2^{-j}\) in at most \(j+O(1)\) steps; for \(k=2,j=3\) the fixed floor is at least \(1/8\), and \(k=1,j=2\) is still one direct step (\(\beta_0\le2\alpha_j\)).

**Integer widths with exact divisibility.** For this uniform analysis take all widths to be powers of two:
\[
 a_j=2^{\lceil\alpha_j\log_2K\rceil},\qquad
 b_i=2^{\lceil\beta_i\log_2K\rceil}
\]
and bypass redundant equal consecutive widths. The final width is exactly \(a_j\); \(\beta_0\ge\alpha_j\). Partition a selected field of length \(\le b_i\) into at most \(t_i=b_i/b_{i+1}\) consecutive child strips of length \(\le b_{i+1}\), even for shortened top fields. This exact integer ratio replaces the fixed-dimension \(2^{kL}\) mass loss of Section 8: at layer \(i\), total record mass is now at most \(m(b_0/b_i)^k\) for a scalar tuple group collection of \(m\) records. Rounding losses in the cost formula are only \(b_0^k\le 2^kK^{k\beta_0}\), \(b_i\le2K^{\beta_i}\), \(b_{i+1}\ge K^{\beta_{i+1}}\). For bypassed layers, analyze each nontrivial width change using the last corresponding original adjacent exponent pair. All construction and early-stop predicates otherwise unchanged.

A long stage record width \(c D b_i\) for a sufficiently large absolute \(c\), and the short-stage width \(c D a_j\), contain all fields, flags and short accumulations: their necessary count width is \(4a_j+O(D\log K+D^2)\), including sums across all local contributions. This fits because \(a_j\ge A_0\). Thus a long row's capacity is \(\Theta(K/(D b_i))\), and analogous for short rows. These widths are \(o(K)\) uniformly, since \(b_0\le2\sqrt K\), \(D=O(\log K)\). Group metadata copying, prefix parameters, axis control and allocation can be bounded by \(O(D)\) per actual node/row operation. Hence we may bound each large group operation by \(O(D^2 b_i m'/K)\) in a long stage, and \(O(D^2 a_j m'/K)\) in a short stage, with terminal children/root charges as before.

For a nontrivial long stage \(t_i\ge2\), the axis mass sum obeys \(\sum_{u=1}^k t_i^{u-1}\le2t_i^{k-1}\), irrespective of \(k\). The layer cost on a scalar outer tuple is at most
\[
 O\!\left(D^2 m\,\frac{b_0^k b_i}{K b_{i+1}^{k-1}}\right)
 \le O(D^2 2^j m)
\]
by the exponent recurrence, rounding, and \(k\beta_0=1-2\alpha_j\). The terminal short mass bound has a similar geometric axis sum at most \(2a_j^j\), and its cost is \(O(D^2 m b_0^k a_j^2/K)=O(D^2 2^{j+1}m)\). There are \(O(j)\le O(D)\) stages; initial group data cost \(O(Dm)\). Total per scalar outer tuple at most \(O(D^3 2^j m)\) including all actual routing allocations (so their retained word memory is bounded by this count). The number of outer tuples is
\[
 \lceil K/a_j\rceil\lceil K/b_0\rceil^k
 \le 2 (K/a_j)(K/b_0)^k
 \le 2 K^{j-1+\alpha_j}
\]
uniformly for large \(K\), because \(a_j,b_0\le2\sqrt K,\ k\le D=O(\log K)\) makes the product of the ceiling ratios at most \(\exp(O(D/\sqrt K))<2\).

The unexpanded event count for a local instance of size \(m\) is at most \(O(mK^j/C)\), with \(C=2^{4a_j}\), from exact layer mass, unique strict binary target, and the outer tuple bound (including the factor 2). Each event needs at most \(O(\operatorname{poly}(D,K))\) actual reverse work (now at most \(O(D^2K)\) path steps, each \(O(K)\)), \(2^{a_j}\) distinguished-key expansions, and \(2^{j-1}\) signed corners. Even the total expanded-and-traced work is bounded by
\[
 O\!\left(m\,\operatorname{poly}(D,K)\,K^D\,2^D\,2^{-3a_j}\right)=o(m)
\]
uniformly over the stated range since \(a_j\ge A_0\gg D\log K\). Thus event mass per distinguished strip is at most \(m/10\) for sufficiently large \(K\); the two sign classes together have input size at most \(3m\), counting both blue copies.

**Global uniform table, locally small groups.** All layers and all subdimensions share the original global word \(K\), and tables are generated once, not separately for each small key group. A table descriptor stores the layer/subdimension, field width, processed-bit offsets, masks, etc. in \(O(D\log K)=o(K)\) bits. The largest scalar residue is \(o(K)\) bits. The same fixed finite set of row operations takes a constant number of logical rows plus descriptors of total size \(<K/4\) with sufficiently small absolute \(\eta\). Table entries are generated by naive polynomial-in-\(D,K\) unpacking and direct comparisons (each direct small-list count at most quadratic in the number of packed lanes), with invalid entries handled as zero. All lookup layouts can be encoded in the descriptor; their enumerations are uniform in \(j,K,D\). This creates \(2^{K/4+o(K)}=o(n)\) words and work once per global input. Base CP2D calls have their own standard local preprocessing in the bound below.

For a recursively recovered subproblem of size \(m\), first rank-sort **within that instance**, use local integer ranks \([0,m)\) padded with leading zeros to the global field width \(K\). All outer high prefixes are at most \(m\), even with global strip widths. Rank and prefix grouping sorts use \(O(m)\)-size local radix arrays with radix based on \(\log(m+1)\), a constant number of passes per coordinate; no global-size array is initialized for each local group. For high event recovery, clip every full-rank target interval to \([0,m-1]\) before key expansion, dropping empty intervals; this leaves the predicate on local blues unchanged. All resulting endpoint and key integers are at most \(m\), so grouping events and blue points by their local key and local rank takes \(O(jm)\) scalar work per distinguished strip. A clipped final prefix bucket is harmless: every local query rank is already \(<m\). One either extracts local ranks of both sign classes by these radix passes, or lets the next routine normalize locally. The base planar calls use their own local length \(\Theta(\log(m_g+1))\) logical words in the bigger physical words as before. There is no extra factor \(K/\log m\) incurred on local grouping, and local packed table lookups use the shared global layout.

Thus, excluding the one global sublinear table setup, define \(B_j\) as the uniform coefficient for a local size-\(m\) subproblem bounded by \(B_j m K^{j-1+\alpha_j}\). The base \(B_1=O(1)\) is CP2D since local \(\sqrt{\log m}\le\sqrt K\). The scalar, packed, group, and rare-event work above costs \(O(D^3 2^j m K^{j-1+\alpha_j})\). High recovery uses at most \(2K/a_j\le2K^{1-\alpha_j}\) distinguished strips, each with combined lower-dimensional group mass at most \(3m\). Thus it costs at most
\[
 6B_{j-1}mK^{j-1+\alpha_{j-1}-\alpha_j}
 \le 6B_{j-1}mK^{j-1+\alpha_j}.
\]
The recurrence \(B_j\le c D^3 2^j+6 B_{j-1}\) for an absolute constant \(c\) gives \(B_D=2^{O(D)}\operatorname{poly}(D)\). All memory use is within polynomial-in-\(n\) word addressability: new per-tuple routing allocations are \(O(D^3 2^j m)\), freed after exact root+event recovery; global tables are \(o(n)\), and all high key groups/sign classes are processed sequentially. No per-local-instance global tables/arrays are replicated. Finitely small global \(K\) can use brute force with a universal constant multiplier.

This yields the parameter-uniform upper bound in the stated modest growing range:
\[
 \boxed{T_d(n)\le 2^{O(D)}\operatorname{poly}(D)\,n\,K^{D-1+\max\{2^{-D},\,\log_K[100(D+1)^2(1+\log_2K)^2]\}}.}
\]
With \(D\to\infty\) but \(D\le(\log_2 K)/(100\log_2\log_2K)\), the overhead \(2^{O(D)}\operatorname{poly}(D)=K^{o(1)}\), and both terms in the maximum tend to zero. This gives \(nK^{D-1+o(1)}\) uniformly there. For smaller growing dimensions with \(2^{-D}\log K\gg\log(D\log K)\), the original exponent \(2^{-D}\) applies with explicit multiplicative dependence. This is a logarithmically significant extension of scope, not a resolution of the high-dimensional regime \(D=\Theta(\log n)\).

## 11. Boundaries of the method, including the 2D exponent

The elementary single-macro-axis conversion with field width \(b\) pays \(nb^2/K\) long routing per scalar macro tuple (all \(b\) digit levels carry \(\Theta(b)\)-bit fields); with \(K/b\) scalar macro tuples that is \(n(K/b+b)\). Its minimum has exponent \(1/2\), regardless of the short width inside. Moreover when there is no distinguished outer axis, sparse high carry rectangles are still 2D prefix-interval-by-time range events; translating endpoints leaves the original planar offline counting dimension, not the dimension drop used above. The small number of events \(n/2^{\Theta(a)}\) is not by itself enough for linear recovery against \(n\) arbitrary offline queries. Directly using an online high-space count structure, or decomposing the time suffix into a hierarchy of \(2^{O(a)}\)-ary blocks for evaluation by static 1D scans, naturally incurs about \(K/a\) levels. This is a limitation of those approaches, not an unconditional lower bound. No new two-dimensional main exponent is proved here. The previously documented Walsh method improves its loglog divisor.

For large growing dimensions \(D\gg\log K\), the \(\Theta(D b)\) payload width, \(\Theta(D\log K)\) accumulation width, and event suppression needed to cover \(K^D\) leaf-copy mass change the balance. Enumerating scalar outer tuples of independent strip choices also ignores the classical binomial/entropy analysis of median recursion. In particular the present bound should not be substituted for the classical near-linear \(n^{1+o(1)}\) result at \(D=o(\log n)\), or the Chan 2017 moderate-dimension OV reduction at \(D=\Theta(\log n)\). Those regimes require a different route rather than taking fixed-\(d\) constants uniformly. Targeted literature search for a preexisting \(5/4\) exponent or the exponential fractional improvement found the CP 2010 counting result and later planar refinements, no matching higher-dimensional main-exponent result; this search is preliminary rather than exhaustive.
