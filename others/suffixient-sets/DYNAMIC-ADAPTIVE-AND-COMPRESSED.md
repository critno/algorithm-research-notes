# Adaptive and compressed-space variants for dynamic suffixient sets

Supplement to the fully dynamic square-root theorem and worst-case upgrade.

## 1. Exact output-sensitive SRE recomputation via BWT run boundaries

We maintain S=reverse(T)$ in a dynamic suffix array. For row r, its color is S[SA[r]−1], interpreted cyclically for start position 1 (color $). From the color counting interface of the main dynamic proof, one can compute the number of occurrences of any given color c in any SA rank interval in polylog time, without accessing the interval entry-by-entry.

Starting at the first rank l of a BWT run, read its color c by SA/access and binary search the largest r≥l such that every rank in [l,r] has color c (test count_c([l,r])=r−l+1). This predicate is monotone. Report [l,r], move to r+1, and repeat. Each run costs one logarithmic number of color-count queries, so all runs can be enumerated in \(\widetilde O(r(S)+1)\) time. Use dynamic SA and LCE only, no explicit BWT string.

At every boundary between adjacent runs, take the two neighboring rows in SA, their colors a≠b, and their LCP prefix p. Make two candidate keys (a,p),(b,p), using the corresponding rows as witnesses. Each candidate is a mixed prefix of its color. Conversely, every SRE key (a,p) must occur among these candidates: consider the SA interval of suffixes having prefix p. The interval has at least one row color a and one of another color. Some adjacent pair inside this interval has colors a and not-a. Its LCP has p as a prefix and cannot be longer than p, since p is a leaf in K_a. Thus its LCP equals p. That boundary is among the enumerated run boundaries.

For each color, sort candidates by the prefix string (substrings compared by LCE without copying), deduplicate, and remove any prefix that is a proper prefix of another one of the same color. In sorted order a proper-prefix domination is detected by checking the immediate next distinct string: all strings extending a given prefix form a contiguous interval in lex order. Exactly the maximal mixed-prefix leaves remain, because all actual leaves were included and any nonleaf mixed prefix is extended by some leaf. Attach one witness row for each remaining key; distinct keys automatically have distinct same-color representatives. Construction time and temporary space are soft-linear in r(S)+1.

For ordinary nonempty T, the recent theorem of S. Inenaga, *Tight bounds on the sensitivity of BWT runs under string reversal*, Hexagon 2612.06427v1 (Dec23 2026), Theorem 2, proves
\[
r(U\$)=O(\chi(U\$)\log(|U|+2)).
\]
Here their χ(U$) equals our χ(U). Applying it with U=reverse(T), and the earlier reversal bound χ(reverse(T))≤2χ(T)+O(1) from Fujimaru et al. arXiv:2506.05638v7 (Lemma 11 with unmarked/sentinel constant adjustment), proves
\[
r(\operatorname{reverse}(T)\$)=O((\chi(T)+1)\log(|T|+2)).
\]
The logarithmic r-vs-χ bound is Inenaga's recent result, not ours. Thus exact current χ and a smallest suffixient set can be recomputed in \(\widetilde O(\chi(T)+1)\) time/extra space from the current dynamic SA, with no dependence on n except logarithms. We are not recomputing suffix array itself.

## 2. Deterministic adaptive update, including rotations

**Theorem.** Combine the output-sensitive recomputation with the worst-case cover method from the main dynamic theorem. Each single-character edit (insertion/deletion/substitution) or arbitrary rotation has deterministic worst-case update time
\[
\widetilde O\big(1+\min\{\sqrt{n+1},\chi(T)+\chi(T')\}\big),
\]
with soft-linear space. Maintains χ, actual minimum set of representatives and the dictionary, and supports reporting added/removed SRE strings in old/new interval form within this update bound. This is useful for highly repetitive texts where χ is much less than √n.

Algorithm. Let n be the maximum old/new length (known from the requested edit), and threshold h=ceil(√(n+1)). If χ_old>h, use the previously proved worst-case cover algorithm directly. This has the required bound since χ_old+χ_new>h.

Otherwise χ_old≤h. Snapshot the old text (persistent auxiliary PILLAR handle), and record old leaf keys as old-text (position,length,color) intervals and their representatives' IDs; obtaining all of these is \(\widetilde O(\chi_{old}+1)\). Tentatively execute the actual edit in the main dynamic SA and stable-order rope. Do not use the old dictionary comparator while the text is modified; it remains stored for possible rollback. Run the procedure of §1 on the new text, stopping if the number of runs exceeds K=h ceil(log(n+2)). If the run list finishes within the cap, obtain exact new candidates and leaf keys, build a fresh dictionary and compare with old keys by LCE comparisons across persistent snapshots. Both candidate generation and comparison cost \(\widetilde O(\chi_{old}+\chi_{new}+1)\) because of §1, and also \(\widetilde O(h)\) because χ_old≤h and r_new≤K. Output exact net SRE word differences by interval; discard old dictionary. If stable representatives should be preserved when convenient, test each retained old key's former representative in the new text and reuse its ID if it is still a valid occurrence; otherwise take its freshly computed witness. All such tests are within the same time bound. The known additive sensitivity also implies χ_new=O(h) on this branch, so actual count of representative-record changes is O(h).

If run enumeration hits the cap without completion, undo the tentative actual edit in the dynamic SA and rope (using a stored deleted/replaced character ID when needed, or inverse rotation). Restore the auxiliary live text from its saved persistent handle and continue with the old untouched dictionary, whose key semantics are now valid again. Then perform the cover algorithm normally on this old snapshot toward the requested new text. Worst-case work so far is \(\widetilde O(h)\). By the bound r_new=O((χ_new+1)log(n+2)), r_new>K implies χ_new+1=Ω(h) up to absolute factors, so this branch satisfies the adaptive target. The few attempted/reverted edits and extra queries do not change the PILLAR deamortization proof: count one user update for its reconstruction schedule and log only the final actual edit; time/allocations within one attempt + rollback + main path remain soft-square-root.

This selects adaptively without knowing χ_new in advance. Since dictionary words and representatives are tied to logical rows, not underlying persistent grammar pointers, swapping to the freshly computed dictionary or reverting a temporary edit is exact. The alternate count-only mode can drop the χ_old threshold and skip old-word comparison if one does not want change recourse, paying soft-min{√n,χ_new+1} for the new count/set (old dictionary can be discarded via arena recycling on success; if trial aborts, old dictionary remains available to main algorithm).

## 3. Compressed-space version for small χ

A separate direct recomputation variant avoids the uncompressed dynamic SA and global position rope entirely, at the cost of inheriting randomized compressed-index bounds and dispensing with arbitrary constant-time rotation.

Nishimoto and Tabei, *Dynamic Suffix Array in Optimal Compressed Space*, arXiv:2404.07510v3 (Nov8 2024), state a dynamic δ-optimal compressed index with SA query O(log^7 n), ISA O(log^5 n), random access and LCE O(log n), and single-character insertion/deletion expected O(log^8 n), using expected δ-optimal space. Their update correctness failure probability is O(n^{−w}) for any user-chosen constant w≥2. This is their theorem (a long preprint); the following corollary inherits its assumptions/probabilistic guarantee, not an independent reproof.

Use this index directly on reverse(T), adding the terminal conceptually: the unique empty/sentinel suffix is one extra lowest-rank entry, other suffix order unchanged. The first character's preceding color at text position 1 is the marker, and the color of the sentinel row is the last actual character (if T nonempty). LCE of distinct rows stops before reaching the marker, so finite-text LCE suffices. All color-count and run enumeration queries from §1 use only SA, RA, and LCE on the compressed index; ISA is also available but not necessary if rank is obtained by search. An edit in T is the translated reversed-text edit; substitution delete-then-insert. After each update rebuild the exact SRE dictionary/output by §1. If only the current count and representative set are needed, discard old candidate/output records first and need not store or compare old string contents. Fresh numeric representatives are in current coordinates, not persistent ID guarantees. No dynamic IPM or auxiliary uncompressed position rope is needed.

Since δ(reverse(T))=δ(T)≤χ(T), the expected compressed index size plus O(r(reverse(T)$)) candidates and χ representatives is \(\widetilde O(\chi(T)+1)\) words in each maintained state (working space across an edit is expressed in max old/new χ). The time per single-character edit is expected \(\widetilde O(\chi(T')+1)\), including compressed-index update and recomputation, with correctness probability inherited from the index; deterministic bounds and arbitrary rotation are not claimed for this variant. For fixed small χ this gives polylog edit time in space polylog n. This is complementary to the deterministic worst-case square-root algorithm: not a simultaneous worst-case compressed-space square-root theorem for large χ.

References (complete author lists in cited papers):
- Inenaga, Hexagon 2612.06427v1, https://hexagonmath.org/2612.06427v1, Theorem 2.
- Fujimaru–Navarro–Romana–Urbina, arXiv:2506.05638v7, https://arxiv.org/abs/2506.05638, Lemma 11, definitions.
- Nishimoto–Tabei, arXiv:2404.07510v3, https://arxiv.org/abs/2404.07510, abstract and §1 contribution.
