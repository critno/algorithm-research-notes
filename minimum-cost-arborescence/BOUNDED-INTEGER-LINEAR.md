# Bounded-residual-integer arborescences via metric balls

Research note, 26 December 2026. This is a separate restricted theorem derived from METRIC-BALL-LEFTIST-PROOF.md; no claim is made for arbitrary word-size integer costs.

## Statement

Given integer arc costs (possibly negative), normalize each nonroot vertex's entering costs by subtracting their minimum, and let \(W\) be the maximum resulting nonnegative residual original arc cost. Let \(k+1\) be the zero-cover terminal count. The zero-cover metric-ball algorithm admits a deterministic implementation with

\[
O(m+n+nW+(k+1)\log\log\log(k+16))
\]

time and \(O(m+n+k(W+1))\) space, including the actual optimal rooted arborescence and original weight. This is a linear-time bucket/search and heap-maintenance bound for W=O(1), even with large per-head common offsets. The displayed extra additive term is for the two persistent membership disjoint-set structures, using [HM] Lemma 17.4. Strict total linear time at constant W and arbitrary k is NOT established by this proof; it requires a stronger membership implementation or an independently proved algorithm.

## Why metric distances do not force large priority keys

Use the same physical graph, terminal-cover metric quotient, exact settlement invariant, ball certificates, virtual graph, rank-independent tie closure and witness reconstruction from METRIC-BALL-LEFTIST-PROOF.md. Every reversed physical arc has length at most \(W\), including zero port-cycle arcs. A retained record generated when a new physical vertex \(u\) settles in its current owner has key

\[
D_B(u)+w(u,v)\le w(u,v)\le W,
\]

because permanently settled vertices have nonpositive exact adjusted distances. Records with already-settled same-owner targets can be discarded. Every other newly generated key is nonnegative by the metric-ball proof. Old record keys only decrease when their owners undergo nonnegative ball dual subtractions; all retained ones remain nonnegative. Singleton seed records have key zero. All these numeric values are integers. Therefore **every live record's adjusted key lies in \(0,\ldots,W\)**, even though metric shortest paths and stored raw witness lengths may be much larger than \(W\).

## Bucket representation and phase search

Replace each owner's leftist heap by an array indexed by \(j=0,\ldots,W\) of concatenable linked lists of records with adjusted key \(j\). Within one nonempty bucket the records may be in any fixed order. The owner has an edge of length \(j\) to the first record in its \(j\)-bucket; every record has a zero-length access edge to the next record of its own bucket. The other target/terminal edge rules are unchanged. Thus the graph's record access subtree still telescopes to the key and has unique incoming access edges; only an owner's outgoing degree grows to at most \(W+2\).

Run ordinary monotone integer Dijkstra with a circular ring of \(W+1\) buckets (maximum edge length \(W\) for all virtual edges), starting at the active owner. Stop at the first terminal popped. If multiple vertices have the same distance, use a FIFO queue for that bucket (never require ordering by full key or by vertex ID). Retain the first predecessor on equal tentative distance. Every settled predecessor is earlier in the actual settlement order; each record has a unique access route, so visited records form prefixes of their owner bucket lists. All vertices at strictly smaller real distances have settled; the chosen terminal is a true minimum. The metric projection/lifting and tie closure argument of the main proof uses exactly these properties, not global ordering within a tied level. In particular add missing record-target or physical cover-owners at tied distance, and add requisite parent-chain ties; only the selected terminal is kept. All other visited record nodes are internal after contraction and permanently removed. Selected exterior physical terminal not returned as a settled physical target is excluded from the permanent-settlement count.

For contraction, advance each touched bucket head past its deleted prefix. Each child owner has a shift \(\tau-d(B)\), a nonnegative integer. Reindex surviving lists by subtracting this shift (any would-be negative key was included and deleted by the strict-distance prefix argument). Concatenate lists for equal adjusted keys into the new owner's bucket directory, costing O(W+1) per child by scanning the bucket array. The order inside a concatenated list can be arbitrary; exact search needs no ordering within equal key. Cycle merges use zero shift. Insert each newly created candidate in its bucket in constant time. This costs O(number of generated/deleted records + k(W+1)) over all rounds, since total contraction-child occurrences are O(k).

All distances in a search are integer. Dial's current minimum value advances from 0 to the stopping terminal distance \(\tau\) and need not scan beyond it. With a circular bucket directory and touched-entry reset, total phase work is O(number of visited record/physical vertices and their constant-degree outgoing relaxations + (W+1) times the number of returned owners + (W+1) + \(\tau\)). The owner directory incurs O(W+1) scans per returned owner; every record/physical vertex has constant outdegree after port degree reduction. Terminal nodes have no outgoing physical arcs. Counting over phases, the visited-record, permanent-settlement and owner/ball-child bounds are exactly those of the metric-ball proof, giving O(m+n+kW) excluding the sum of \(\tau\).

## Charging empty distance scans to the objective

The current metric quotient has ordinary nonnegative crossing slacks. In a conceptual ball contraction of radius \(\tau\), the proof raises one nested positive dual cut at each radius value \(q\in[0,\tau)\), i.e. the sum of all new dual increases for that phase is exactly \(\tau\), regardless of how many owners are coalesced. Cycle contractions raise no dual variables. At termination there is a tight optimal metric arborescence entering every positive dual set exactly once, so

\[
\sum_{\text{phases}}\tau = \mathrm{OPT}_{\rm normalized}
\le (n-1)W.
\]

The equality uses the conceptual dual certificate, which need not be explicitly enumerated or sorted. The inequality follows from reachability: there exists an original spanning arborescence of \(n-1\) arcs, each normalized arc costing at most \(W\). The zero-cover metric equality preserves that normalized optimum. Thus **all scans of empty integer distance values, even across many phases, cost at most \(O(nW)\)**.

Together with the bucket scans, initialization (allocate W+1 list heads per created owner; O(k) created owners), and compact witness expansion, this gives the claimed bucket/search charge. Membership queries invoke the persistent DSUs over k+1 terminals; [HM] Lemma 17.4 adds O((k+1) logloglog(k+16)) beyond the number of finds, as stated. The result also holds at W=0: the zero closure itself solves the instance in linear time.

## Limits and possible next step

The W bound concerns residual original *edge* costs after per-head normalization, not terminal metric arc costs, distance magnitudes, or cumulative potentials. It is particularly useful when the normalized edge spread is small despite huge offsets in the raw input. For arbitrary polynomially large or word-size W the bound is not linear. A possible refinement would maintain sparse bucket directories and charge skipped distance ranges through dual-objective growth, rather than scan all \(W+1\) positions of a child. Simply replacing the array with a sparse integer priority queue incurs update/meld overhead; large jumps in \(\tau\) also defeat unit increments. No general improvement to the triple-log integer theorem follows without resolving those issues.
