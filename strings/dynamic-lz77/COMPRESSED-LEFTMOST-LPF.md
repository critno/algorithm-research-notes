# Dynamic global internal first occurrence in compressed space, and dynamic LZ77

## Theorems

On a deterministic word RAM with a fixed polynomially bounded maximum length N and integer alphabet, maintain a string T under insertion/deletion/substitution of one character. Let z be the current greedy LZ77 phrase count with overlapping copies permitted (source strictly starts earlier). There is a data structure using O(z polylog N) words, with amortized polylog N time per edit, supporting in polylog N time:

* Given an internal pattern by its two current text endpoints, return the leftmost occurrence anywhere in the current text.
* Return the longest previous factor at a given current position, and a source attaining it.

Consequently, all three queries of Boneh–Golan–Kraus's Dynamic LZ77 problem (number of phrases in prefix, select phrase, containing phrase) take O(z polylog N) time with polylogarithmic edits and O(z polylog N) words. This matches their SODA 2026 Theorem 1.4 time while improving its O(n polylog n) space to compressed space. It does not yet give a polynomially sublinear-in-n query when z is large, or the same fast-query bound as their Theorem 1.2. Their Section 1.3 explicitly asks for these stronger compressed-space bounds; distinguish the resolved Theorem 1.4 version.

Preprocessing from a plain text costs O(n polylog N); from an overlapping LZ77 parse O(z polylog N) via the usual nonoverlap conversion and signature-grammar construction. The data structure is exact, not fingerprint based.

## 1. Prior grammar primitives and citations

Use Nishimoto, I, Inenaga, Bannai, Takeda, “Fully Dynamic Data Structure for LCE Queries in Compressed Space,” MFCS 2016, DOI 10.4230/LIPIcs.MFCS.2016.72, and their full version “Dynamic index, LZ factorization, and LCE queries in compressed space,” Discrete Applied Mathematics 274 (2020), 116–129, DOI 10.1016/j.dam.2019.01.014, public preprint https://arxiv.org/pdf/1504.06954.

Their locally consistent signature encoding of T is a run-length straight-line grammar with O(z_no log N log* N) signatures; z_no is the nonoverlapping LZ77 count, at most O(z log N) by doubling overlapped source copies. It has polylogarithmic height. Rules are terminal, binary (or constant-arity, binarize if required) concatenations, or powers Y -> X^m, m>=2. All labels have immutable expansions while live. The compact representation, signature interning, inverse dictionary and ordered lexicographic keys are maintained in polylog time per one-character edit, with exact grammar LCE/LCS. Their Lemmas 4–7 and 9 are particularly relevant: a common signature sequence Uniq(P) represents an internal pattern P independently of its occurrence, with O(log N log* N) run-length encoded entries; it can be extracted from any occurrence in polylog time. The edit algorithm computes the old/new concatenation via these common sequences. Their Lemma 12 restricts all possible primary cuts of an internal pattern to the O(log N log* N) boundaries between unequal adjacent entries of Uniq(P), except for unary patterns, which use the first-symbol cut. Their Lemma 13 and dynamic index already perform two-dimensional lexicographic suffix/prefix rectangle searches over grammar rules. We replace their output-sensitive reporting step by a dynamically weighted range minimum.

The old/new grammar dictionary can retain both successive roots temporarily. Only polylog additional signatures exist on one-character edits (Lemma 9). Use the current root alone to define occurrence minima; keeping the previous root alive is not an occurrence in the current text.

## 2. Crucial edit-locality invariant

Consider the unrolled derivation tree, although it is NOT expanded by the algorithm. One insertion/deletion is the replacement of a one-character central piece between unchanged prefix A and suffix B. Substitution is deletion plus insertion.

For each of A and B, take the common signature sequence furnished by Lemma 4. Both the old and new derivation trees contain the same sequence of complete subtrees for that unchanged fragment, with the same labels and unchanged terminal contents. Pair these subtrees in order, including all copies in a run of equal labels. Every physical node inside such paired subtrees is preserved across the edit. The old and new unpaired nodes consist of the isolated edited terminal, if present, and the ancestors of the roots of these common-sequence subtrees. By the induced-tree bound of Lemmas 5 and 6, there are O(log N log* N) such ancestors. The argument for three concatenated pieces follows by splitting at the two concatenation boundaries; the center is a singleton and has O(log N) ancestors. In a run-length rule a whole sequence of identical child subtrees is specified by the first child, count and offset. Enumerating their distinct parent ancestors does not enumerate the copies.

It follows not only that the newly created/dead grammar *rules* are few, but that there is an explicitly computable set D of O(polylog N) labels such that the physical occurrences of every label outside D are all preserved. The list D is obtained by traversing the same induced trees on the old and new root while obtaining/recombining Uniq(A), Uniq(B) in the grammar update. This requires only polylog time. Include labels of both old and new exceptional nodes, even if the rule already existed and survives. All symbol-ID recycling is delayed until this work finishes.

A preserved occurrence has the same sequence of physical characters and same stable starting coordinate, up to the order-preserving shift of an edit. For any label, the earliest occurrence can therefore change (beyond automatic coordinate shift) only if the label is in D. This fact prevents the usual arbitrary-DAG propagation from becoming large.

## 3. Maintaining earliest starts of every signature

For every label X define f(X) to be the smallest start position of any occurrence of that label as a node of the current derivation tree, or infinity if not reachable from the current root.

For each concatenation Y -> A B, insert two candidate records, in separate ordered multisets for A and B, with keys f(Y) and f(Y)+|A| (one record per child edge, including duplicate children). For a power Y -> X^m, insert just the candidate f(Y) in X's multiset. Indeed the first copy begins earliest among all copies of any occurrence of Y; for the absolute minimum no later copy can beat it. Add a synthetic candidate 1 in the current root's multiset. No other root contributes.

Exact recurrence:
  f(X) = min(keys of these incoming candidates and synthetic root candidate).
This follows by examining the parent of an occurrence of X. Strict growth of expansion lengths along child-to-parent edges makes the recurrence acyclic. Initial values are obtained by one topological traversal, starting at the current root. Multisets of candidate records support logarithmic insertion, update, deletion and minimum; number of records O(number of rules).

### Sparse stable anchors

Store finite position keys as reference-counted anchors in the order of text coordinates. There are only O(w) simultaneous keys where w is the number of live signatures, since each rule has constant outdegree. Use a balanced sparse search tree of distinct numeric coordinates, with lazy suffix increments/decrements and rank/order queries; multiple records at one coordinate share a group or use permanent record IDs as tie-breakers. Position keys are represented by anchored group handles rather than independent raw integers.

An insertion before coordinate p shifts every existing position >=p by +1. A deletion of character p shifts all positions >p by -1; anchors attached to the deleted character p are temporarily mapped to the same coordinate as the next surviving character (or a sentinel after EOF). This is a nondecreasing map. Use split/range-add/join operations on the sparse anchor tree; merge equal-coordinate boundary groups at the deletion point with stable handles, or leave them as two ordered equal-coordinate groups until their records are refreshed. A comparison between keys obtains current coordinates or order in O(log w). Since the coordinate map is nondecreasing, an existing minimum in any multiset or range tree remains a minimum after the shift; tie-order may be defined by old group order, and all aggregates give the same numerical minimum. New anchors are inserted by coordinate and found/created in polylog time. Old handles are released when the referencing records disappear.

No O(n)-size order tree is used. For a surviving unedited occurrence of Y, every child-edge offset points to an unedited character of Y (all children are nonempty); hence f_old(Y)+offset, after shifting, is exactly its old occurrence's correct child start in the new coordinates. If the earliest old occurrence of Y was destroyed or restructured, Y belongs to D and its candidates will be refreshed regardless of whether its first numeric coordinate happens to stay equal. The same statement handles coordinates p that are temporarily tied after deletion. Only a polylogarithmic number of parent labels have an old representative containing p: at most one old node per depth, so no hidden many-invalid-anchor processing is needed.

### Descending-size propagation

Apply the grammar and coordinate shift, keeping old rules during the edit. Add/remove records for newly live/dead rules and move the synthetic root candidate as needed. Set a priority queue of dirty labels, including D (both versions), and the recipients of every added/deleted/modified candidate. Process in decreasing order of expansion length, deduplicating labels. A dirty label's new f is its incoming minimum, with infinity for a removed/dead label. All its parents have already been settled or are unchanged, since each has strictly larger expansion length.

If X is in D, refresh every child candidate using its current f(X) and the immutable child offset, and update its index weight described below. Do this even if f(X) has not numerically changed, since its earliest physical subtree might have been reconstructed. If X is not in D, it is preserved and its shifted old f is its true new minimum by Section 2. Thus there is never any need to propagate further from it (or one can test equality and skip). It is safe to recompute and confirm the minimum when it is marked by a changed edge. Any obsolete label is in D; remove its records, and do not propagate an infinity from an old occurrence that should be excluded only partially. The dirty list has O(|D|) entries because each propagated rule has O(1) outgoing records; no scanning of a large incoming adjacency list occurs.

Formal inductive argument: process the union of old and new labels ordered by expansion length. New root and altered rule records were explicitly set. For every label, the recurrence from already-final parents is exact. If a parent was never visited, it lies outside D and its physical minimum and all of its child positions survived, so its shifted candidate is already correct. The visited labels therefore get exact final minima. This verifies both correctness and the output-sensitive work bound without assuming any transient intermediate minimum is final.

Initialization uses O(w polylog N) time and space; per edit O(polylog N) time because |D| is polylog N and all candidate/anchor operations are polylog N. At the end reclaim dead labels and obsolete anchors. For a fixed N the structures use current O(w polylog N) words.

## 4. Exact global leftmost internal occurrence

For each nonterminal rule Y define left and right strings as in Nishimoto et al.:
  Y -> A B: left=val(A), right=val(B);
  Y -> X^m: left=val(X), right=val(X)^{m-1}.
The right string of a run rule is an internal fragment of val(Y) and need not be explicitly expanded. Use a dynamic two-dimensional range tree of points
  (reverse(left), right)
in lexicographic order, augmented with a minimum weight
  W(Y) = f(Y)+|left|.
A rule with infinity f is absent or has infinite weight. Both coordinate strings are immutable for the rule. Exact lex comparisons use the existing signature-grammar LCE on fragments (including reversed fragments), followed by one character comparison; no expansion is necessary. Dynamic ordered range trees with amortized rebalancing support polylog insertion, deletion, weight change, and rectangle-min query using O(w polylog N) words. Numeric weight comparisons use sparse anchored coordinates; only the O(|D|) explicitly refreshed rule weights may change order beyond the uniform monotonic coordinate shift.

For P of length at least 2, compute the list J of candidate split lengths by Nishimoto et al.'s Lemma 12: boundaries between unequal adjacent entries of Uniq(P), or j=1 if P consists of a single repeated character. This list is obtained in polylog time from internal endpoints. For every j in J, query the rectangle of rules with reverse(left) prefixed by reverse(P[1..j]) and right prefixed by P[j+1..|P|]. Prefix ranges are contiguous lexicographic intervals, located by balanced-tree searches with the same exact LCE comparison. The result W_min yields occurrence start W_min-j. Take the minimum over j. For |P|=1 use the terminal label's f directly.

Correctness for a concatenation rule: every matched primary occurrence begins at the rule's left/right boundary minus j; its first absolute occurrence is obtained from f(Y). Conversely any match returned is an actual occurrence in the earliest copy of Y. The primary occurrence definition assigns every occurrence of P to its lowest spanning rule, or to a terminal, so the canonical cut theorem covers it.

Correctness for a power rule: a spanning occurrence may begin inside any of the identical copies. Shift it left by whole copies until its start is in the first copy; this leaves its text unchanged, and it still fits within val(Y). It now crosses the boundary after the first copy, i.e., exactly the rule's indexed left/right strings, and can only be earlier. All later copies accounted for by the original index's Run_G offsets are nonnegative shifts, never relevant to the leftmost occurrence. An occurrence contained wholly within one child copy is already handled in its smaller spanning rule. Thus the minimum of primary representatives computed above equals the global earliest start, without enumerating either grammar occurrence multiplicities or run offsets.

The analogous latest-occurrence index can be obtained by reversing T, maintaining the earliest structure there, and mapping coordinates back. This is a constant-factor extension, not needed for LZ77.

## 5. Exact LPF and LZ77

Given position i, the prefix of suffix T[i..n] of length ell has a previous occurrence iff its leftmost occurrence returned by Section 4 starts <i. This predicate is monotone in ell, so binary search finds LPF(i) with an additional logarithmic factor. Retrieve the source for the final positive-length prefix by the same minimum query. Use max(1,LPF(i)) for phrase length; an empty string has no phrases. Overlap is automatically allowed because only the source's start, not its endpoint, is constrained.

Starting at 1 and iterating i += max(1,LPF(i)) yields the exact greedy LZ77 parse. Answer prefix count, select phrase, or containing phrase from this list; the query costs O(z polylog N), is exact, and needs O(z) additional words or only constant additional words if scanning stops at the requested answer. Polylog edit cost and current compressed space remain the same.

Reference: Itai Boneh, Shay Golan, Matan Kraus, The Complexity of Dynamic LZ77 is Õ(n^(2/3)), SODA 2026, DOI 10.1137/1.9781611978971.67, https://arxiv.org/html/2502.12000v3, Theorems 1.2, 1.4 and Section 1.3. Their Theorem 1.4 uses dynamic LPF derived from range-restricted substring matching in uncompressed space. Here global minimum alone suffices, and compressed dynamic index weights are maintained across edits via actual parse-locality.

Do not claim a general polylog compressed range-restricted occurrence query. The latter has substantial BMM barriers already for static grammar-compressed symbol occurrence, see “Hardness of Frequency-Related Queries on Compressed Strings,” ESA 2026, https://drops.dagstuhl.de/storage/00lipics/lipics-vol388-esa2026/html/LIPIcs.ESA.2026.143/LIPIcs.ESA.2026.143.html. The global earliest query avoids that obstacle.
