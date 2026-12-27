
# Fully dynamic Lyndon factorization in deterministic polylogarithmic time

Private research theorem, 2026-12-26. Independent composition of existing Lyndon concatenation lemmas and deterministic dynamic LCE with persistent factor-length ropes. The concatenation lemma itself is not new; the persistent dynamic composition appears to improve the known fully dynamic sqrt(n)-time bound. No exhaustive novelty/peer review claim.

## 1. Main theorem

Maintain a string S of current length n<=N over an ordered integer alphabet of polynomial size in N. Updates are arbitrary single-character insertions, deletions and substitutions. Deterministically on a word RAM with O(log N)-bit words:

* Initialization O(n polylog N).
* Each update O(log^3(N+2) log*(N+2)) worst-case.
* Longest Lyndon substring length and position, and number of Lyndon factors, O(1) query (position may instead be retrieved O(log N) if not cached).
* Select the ith Lyndon factor and return its start/length in O(log(N+2)).
* Internal queries for an arbitrary current substring's Lyndon factorization representation: O(log^3(N+2) log*(N+2)) time, then longest/count O(1), select O(log N). Reporting k grouped factors takes O(k) from the returned list plus query construction; reporting decomposed factors expands powers in output-linear time.
* O(n) live factorization-tree records, plus O(n) dynamic LCE records and O(polylog N) transient update/query space.

Here grouped Lyndon factorization means S=L_1^{p_1}...L_m^{p_m}, p_i>=1, each L_i Lyndon and L_1>...>L_m strictly lex decreasing. The decomposed list has sum p_i factors; both counts supported. The longest Lyndon substring is a longest decomposed factor (Urabe et al. CPM2018 Lemma 3). No need to dynamically maintain the Lyndon tree or suffix array.

The theorem assumes a known length cap N and word-size alphabet. An amortized doubling wrapper handles changing capacity if desired. The O(log^3 N log* N) is a simple conservative bound; no attempt to optimize log factors further.

## 2. Classical concatenation lemma and explicit algorithm

The main combinatorial ingredient is **not new**. See Urabe, Nakashima, Inenaga, Bannai, Takeda, *Longest Lyndon Substring After Edit*, CPM 2018, Section 3.1, Lemmas 6 and 7 (the latter based on I et al.'s SLP Lyndon factorization algorithm). Amir et al., *Dynamic and Internal Longest Common Substring*, Algorithmica 2020, Section 9.2 also use the same fact, then obtain a sqrt(n)-time fully dynamic scheme by rebuilding.

Let grouped LF(U) and LF(V) be

    U = A_1^{a_1} ... A_m^{a_m},
    V = B_1^{b_1} ... B_k^{b_k}.

Each list has strictly decreasing bases. Given random access to factor boundaries and ordinary lexicographic comparison of indicated substrings, the concatenation lemma computes grouped LF(UV) using O(log(m+2)+log(k+2)) comparisons. More precisely, only a suffix of U's groups and a prefix of V's groups can be replaced by one medial Lyndon group; all remaining groups survive. Use the following explicit algorithm (paraphrase of Urabe et al. Section 3.1).

If either word is empty, return other list. Compare A_m,B_1.
* If A_m>B_1, concatenate lists unchanged.
* If A_m=B_1, concatenate after combining these two adjacent equal bases, adding their exponents.
* If A_m<B_1, exactly one new decomposed Lyndon word Z spans the boundary. Define S_i as the suffix of UV starting at U's ith grouped-factor boundary, i=1..m, with S_{m+1}=V. By the concatenation lemma the sequence is strictly decreasing until its unique minimum S_i, then strictly increasing (weak signs are sufficient; suffixes of distinct lengths cannot be equal). Binary search the first i with S_i<S_{i+1}. In this case i<=m. Let T_j be V's suffix starting at its jth group, j=1..k, T_{k+1}=empty. These suffixes are strictly decreasing, by descending bases and lex order of suffixes at Lyndon factor boundaries. Binary search first j with T_j<=S_i. (The two strings have different lengths, so equality cannot occur.) Then the medial decomposed word is the substring of UV from U-group i start through just before V-group j start, i.e. Z=(suffix of U starting at A_i group)(prefix of V ending after B_{j-1} group). It is Lyndon by Lemma7. Remove exactly that suffix and prefix from the lists, insert Z with exponent1. If surviving left last base or right first base equals Z, pack entire such equal group by adding exponent. No other changes.

This procedure uses only substring endpoints, group lengths and counts, and O(log n) lex comparisons; it never iterates through deleted/merged factors. Its correctness is the stated existing concatenation lemma, including the two monotonic suffix searches (Urabe et al. Lemma7). The original article explicitly gives these searches and equality packing. We rely on that established lemma; we are not presenting a new Lyndon combinatorial proof.

For numerical caution, group comparisons always compare the Lyndon BASE word, not the entire power. The suffix-search strings include all copies of groups, as specified. The new group's base length is obtained by subtracting its two endpoint indices; exponent becomes 1 plus neighboring packed exponents. The case of equal boundary bases does not create a new decomposed word. The resulting list has strictly decreasing bases and exactly covers UV.

All comparisons in this algorithm concern contiguous substrings of UV (suffixes and base occurrences). Even if using a variant of the cited lemma whose comparison operands are 2-substrings, each operand has at most two contiguous fragments and can be compared with O(1) capped LCE calls.

## 3. Persistent factor-length list data structure

For every current rope node u representing a contiguous substring S_u, store its grouped LF as a persistent balanced sequence tree (e.g. AVL split/join). A list leaf is ONLY the integer pair (length of Lyndon base, exponent). In particular it stores no copied text, character pointer, suffix rank, absolute position, or dependency on a possibly later edited string.

Augment each list node with:
* number of groups,
* total decomposed factor count (sum exponent),
* total character length (sum base_length*exponent),
* maximum base length, and relative character offset of one attaining factor.

All aggregates combine in O(1). The offset of group i is the sum of character lengths of preceding groups, retrieved by rank selection in O(log n). A decomposed factor rank is found similarly by exponent-weighted selection and offset within a group, so select takes O(log n).

When a list represents a current substring starting at global index a, the actual text for any group base or suffix is recovered simply by a+relative offsets. No materialized string corresponding to a factor is required. If S_u moves because of insertion/deletion earlier in S, the relative-length list remains correct; only a changes. If an edit lies inside S_u, its node will be recomputed from updated children before further use as a valid list for that substring.

Persistent split at a group rank and join of two lists use O(log n) time and allocate O(log n) new records, sharing untouched subtrees. A constant number of such operations implement the result of Section 2. Sequence trees may be keyed implicitly by list rank; no lex comparisons of keys are needed for their balancing.

Let Q(N) bound one lexicographic comparison of current contiguous substrings by dynamic LCE plus character access (capping the LCE at substring lengths and comparing next character if neither exhausted). Each binary search in Section 2 takes O(log |S_u|) iterations, obtains queried boundaries by rank selection O(log |S_u|), and uses comparisons in current UV. Thus computing parent LF from child LFs takes

    O(log(|S_u|+2) * (Q(N)+log(|S_u|+2)))

time and allocates only O(log(|S_u|+2)) new list records. The O(log^2) search/rank pointer operations do not allocate new nodes. Only the final persistent split/join operations do.

Note this is different from recomputing a Lyndon factorization by scanning characters or factors. A single edit may change Theta(n) decomposed factors globally, but the affected node's recomputed list can share arbitrary large untouched prefixes/suffixes of its children's correct lists.

## 4. Maintain a balanced character rope

The actual current string S is stored in a standard balanced binary leaf rope, leaves single characters, internal nodes concatenate their left/right children. Nodes cache substring length and the factor list root of Section 3. Maintain an AVL or equivalent deterministic logarithmic-height sequence tree whose single-character insertion/deletion causes O(log N) changed internal nodes/rotations. Substitution changes one leaf's character and O(log N) ancestors.

Separately maintain deterministic dynamic LCE data for the entire current S. Use Nishimoto, I, Inenaga, Bannai, Takeda, *Fully Dynamic Data Structure for LCE Queries in Compressed Space*, MFCS 2016, Theorem 1/arXiv:1605.01488. For polynomial word universe M>=4N, its LCE query time is O(log N+log ell log* M)=O(log N log* N), where ell is answer length. Single-character insertion/deletion time O((1+log N log* M) f_A)=O(log^{1.5} N log* N), using their stated f_A<=O(sqrt(log w/loglog w)) for size w=O(n); the bound is more than sufficient. Substitution is deletion plus insertion. The rope itself allows character access O(log N), so Q(N)=O(log N log* N). This LCE is deterministic, not hash-based, and has O(n) size.

Operation order matters: apply text edit to dynamic LCE structure first, then update rope shape/characters. Recompute every changed rope node's LF bottom-up after its children finalized, using their exact current intervals in the updated text. All untouched rope nodes still represent identical substrings (possibly shifted in global position), so keep their LF roots. When recomputing a changed node, obtain its current global start coordinate by accumulated subtree lengths along root path (O(log N)); child starts and all factor offsets then determined. An AVL rotation recomputes the O(1) involved nodes, after all relevant children carry valid LF. If shape updates done first, collect affected nodes and compute in final bottom-up order. No LF comparison is made against a stale text interval.

Outer rope contributes O(log N) recomputed nodes. Per-node Section 3 time O(log^2 N log* N), giving O(log^3 N log* N) worst-case per edit. Dynamic LCE update, rope rotations and offsets are dominated.

Initialize balanced rope bottom-up. Sum of log(|S_u|+2) over nodes of balanced rope is O(n): for perfect size-balance, sum by size scale; for AVL height balance, log subtree size <=height+O(1), nodes of exact height h have disjoint leaf sets of size at least Fibonacci Omega(phi^h), giving sum over h O(n sum h/phi^h)=O(n). Thus total initialization O(n Q(N)+n log N)=O(n log N log* N) besides dynamic LCE build, which is nearlinear polylog. One may state more generally O(n polylog N).

## 5. Space and worst-case reclamation

Persistence must not accumulate historical factor list roots indefinitely. Maintain only list roots of CURRENT character-rope nodes and temporary roots for in-flight merges/queries; reference count every list record.

At the moment a current rope node u's LF is constructed, every reused list subtree belongs to one of its current child LF roots, and only O(log(|S_u|+2)) fresh list records were created for that merge. Every child root is independently retained at its own character-rope node. Since parent recomputed whenever a child text/list changes, the relation holds for the current tree, recursively. Thus every currently reachable list record is one of the records freshly contributed by some CURRENT rope node's last merge (or single-character leaf). Sum over nodes is O(n) by height/size argument above. There is no hidden O(n log n) historical factor storage. It is also safe to give the simpler upper bound O(n log N) if not exploiting balanced-height sum.

For a worst-case edit, only O(log N) rope nodes are removed/rebuilt. Newly allocated persistent list records total O(log^2 N). Keep old affected roots temporarily until the new shape and all updated LFs are installed. A node freed on releasing those old roots cannot have been a fresh contribution of an unchanged rope node, because that unchanged node still retains its LF root. Thus all freed records are among O(log^2 N) fresh contributions of the old affected rope nodes, plus temporary records (also O(log^2 N)). Recursive reference-count release therefore costs O(log^2 N) worst-case, not a potentially linear traversal. Each record has constant number of pointers, so standard free-list memory reclamation suffices. The same applies to temporary internal substring queries: old live rope roots retained, only O(log^2 N) query-created records can become unreachable.

This establishes O(n) live LF records with polylog transient overhead and worst-case update bound. Dynamic LCE storage O(n) separate. If N is merely a prior max capacity, bounds use log N; no need allocate arrays of size N in our LF scheme.

## 6. Global and internal queries

Root LF aggregates yield longest factor length, stored relative offset, grouped and decomposed counts in O(1). The root starts at 0 (or 1), so offset gives actual longest Lyndon substring. The longest-factor property is standard (Urabe et al. Lemma3). Select a factor by group rank or decomposed count in O(log N) with prefix character lengths.

For an arbitrary current substring S[l..r], obtain O(log N) maximal rope nodes whose leaf intervals partition it, in left-to-right order. Their exact LF roots are already maintained. Successively merge these roots using Section 3 with their current interval starts, producing the exact LF of queried substring. All compared strings are contiguous substrings of current S, so global LCE continues to apply. O(log N) merges cost O(log^3 N log* N), creating O(log^2 N) temporary list records. Result supports longest/count/position/select exactly as root. Return answer, or an ephemeral representation while current string unchanged; do not retain arbitrary historical query roots as part of the stated space bound.

Enumerating all m grouped factors is in-order traversal of list tree O(m). For decomposed factor reporting unfold exponent in O(sum p_i) time. If one wants indices of all longest factors, maintain max base length in each subtree; prune subtrees with lower max and report qualifying groups or expanded copies. Output-sensitive O((output+1)log N) safe without further augmentation.

## 7. Lightweight local verification

The merge search of Section 2 was checked against independent Duval factorization on:
* every binary word of length <=11, every split position (including empty halves);
* 30,000 random words of length up to 200 over four letters, random split.

Total 75,056 concatenation checks, zero mismatch. The full rope/persistent allocator/dynamic LCE has not been implemented; correctness and memory bounds are theoretical composition of standard components. The check is not a substitute for the cited concatenation lemma.

## 8. Primary literature and status

* Urabe et al., *Longest Lyndon Substring After Edit*, CPM 2018, https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.CPM.2018.19. Section 3.1 Lemmas6,7 give the exact concatenation structure and searches; Lemma3 longest-factor property. Their after-edit result handles reverted edits, not fully dynamic.
* Amir, Charalambopoulos, Pissis et al., *Dynamic and Internal Longest Common Substring*, Algorithmica 2020, https://doi.org/10.1007/s00453-020-00744-0 (preprint https://arxiv.org/abs/1804.08731, section 9). Their Theorem6 provides fully dynamic time O(sqrt(n) log^{1.5} n) whp for longest Lyndon substring and factorization count/select. They also use the concatenation lemma in cross-substring static queries. Our claimed improvement is exploiting persistent grouped factor lists at all nodes of a dynamic rope together with dynamic LCE instead of snapshot epoch rebuilds.
* Nishimoto et al., *Fully Dynamic Data Structure for LCE Queries in Compressed Space*, MFCS 2016, https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.MFCS.2016.72 ; https://arxiv.org/abs/1605.01488. Deterministic compressed dynamic LCE and word-model costs.
* I et al., *Faster Lyndon factorization algorithms for SLP and LZ78 compressed text*, TCS 2016, and *Lyndon Factorization of Grammar Compressed Texts Revisited*, CPM 2018 (https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.CPM.2018.24). These are important for attribution: processing factorization at concatenation rules in grammar-compressed strings is established, and our dynamic tree composition shares that idea.

Search through public primary sources found the cited sqrt(n) fully dynamic Lyndon bound, plus static compressed concatenation and dynamic LCE, not a published fully dynamic polylogarithmic factorization theorem. This is not an exhaustive originality certification. The construction is elementary once those tools are combined, so carefully distinguish new dynamic application/space proof from the classical concatenation lemma and compressed string algorithms.

