# Dynamic internal bordered-prefix counting: results and entry point

## Problem

For current text S, query any [l,r) and count how many nonempty prefixes of S[l:r) have a nonempty proper border. Equivalently, count endpoints j in [l,r) for which some start k>l matches the prefix S[l..l+j-k] at S[k..j]. Multiple borders of one prefix are counted only once.

The objective was a deterministic exact polylogarithmic update/query data structure for arbitrary single-character substitutions, with possible extensions to block operations. **The arbitrary point-substitution objective is not solved.** The results sharply separate different edit models.

## Established results

| Model | Exact guarantee | Status |
|---|---|---|
| Static arbitrary interval | O(N log^4 N) preprocessing, O(N log^3 N) words, O(log^3 N) query | Prior project result; see source below |
| Arbitrary point update (incl. substitutions, single-char insert/delete); also noncopying block rearrangement | Soft-O(B) update, soft-O(N/B+1) query with near-linear polylog space | Prior project block method; balanced soft-O(sqrt N) |
| Point substitutions, query-sensitive | Soft-O(L^2) update, soft-O(L(1+C)) query, O(NL) records; L=O(log N) binary short words, C long-prefix occurrence clusters | New exact upper bound, not worst-case polylog query |
| Append-only and arbitrary end push/pop (deque) | O(log^5 N) amortized end edits, deterministic polylog query, O(N log^4 N) static-index words plus exact string backend | New exact extension of the prior static/crossing block machinery |
| Arbitrary block move (pure forward cut-paste, no copy, no character edits) | Conditional exclusion of simultaneous O(N^(1/2-epsilon)) update/query for any fixed epsilon>0, even binary | New unconditional reduction from OMv; conditional time lower bound. Matches prior balanced block exponent |
| Copy insertion only | Conditional exclusion of simultaneous O(N^(1/3-epsilon)) | New extension of reduction, max N~m^3 log m |
| Point substitutions, unconditional basic lower bound | Dynamic prefix rank reduces, standard logarithmic-word partial-sums lower bound | Not an OMv barrier; consistent with polylog updates/query |

All operation/query bounds that mention exact dynamic string primitives inherit the deterministic PILLAR backend's stated amortization and space conditions. The conditional lower bound assumes the standard OMv conjecture (STOC 2015), with polynomial preprocessing; it does not purport to settle the conjecture.

## New standalone notes

1. [BLOCK-MOVE-OMV-LOWER-BOUND.md](BLOCK-MOVE-OMV-LOWER-BOUND.md): the most important negative result. Simple large-alphabet and binary row marker construction. Pure block moves already suffice, so the separation is not an artifact of block copies. Includes a separate basic point-edit lower bound. [verify_binary_reduction.py](verify_binary_reduction.py): passed 20,736 independent row-vector checks.
2. [DEQUE-EDITS-POLYLOG.md](DEQUE-EDITS-POLYLOG.md): positive result under insertion/deletion at either end. Maintain O(log N) immutable blocks via a redundant binary counter, keeping child indexes so splits require no reconstruction. [verify_deque_counter.py](verify_deque_counter.py): passed 60,000 stack operations, including repeated popping/pushing, block layout, and per-level merge bound.
3. [POINT-EDIT-ADAPTIVE-PERIODIC-CLUSTERS.md](POINT-EDIT-ADAPTIVE-PERIODIC-CLUSTERS.md): cheaper arbitrary point updates with adaptive query time. Use uniqueness of a shortest unbordered border, exact short-word ranks, and compressed periodic occurrence clusters. [verify_periodic_clusters.py](verify_periodic_clusters.py): passed 141,074 exhaustive/random queries.

The tests verify reductions, counter amortization invariants, and combinatorial query formulas respectively. They are not full implementations of prior static index or dynamic PILLAR backend, and no wall-clock application claim is made.

## Prior source and literature accuracy

The exact static aggregate benchmark is the project's existing strings/dynamic-classical-strings/internal-prefix-dictionary-queries/static-internal-prefix-dictionary-count.md. Its dynamic extension is dynamic-internal-prefix-dictionary-blocks.md. A distinct fixed immutable pattern grammar cache is grammar-prefix-boolean-profile-monoid.md; its polylog operations do not solve arbitrary freshly chosen internal patterns.

External literature on internal pattern matching and periods/borders (e.g. Kociumaka et al., *Internal Pattern Matching Queries in a Text and Applications*, SICOMP 2024, https://doi.org/10.1137/23M1567618) gives efficient border/period enumeration in arithmetic progressions for ONE substring. This is not the same aggregate as counting how many of its prefixes have any border.

Dynamic exact string/PILLAR: Kempa and Kociumaka, *Dynamic Suffix Array with Polylogarithmic Queries and Updates*, https://arxiv.org/abs/2201.01285; see also literature on internal pattern matching for short windows. The static block crossing proof uses these exact primitives and does not require dynamic range occurrence counting to be free.

The earlier fully-dynamic-internal-dictionary-count.md maintains weighted TOTAL occurrence multiplicities for arbitrary dictionary words. Our Boolean endpoint aggregate is different. The identity using unique unbordered shortest borders removes double counting but leaves a query-dependent chain of many words, so the single-pattern or fixed-dictionary total interface does not immediately imply a polylogarithmic answer.

## Remaining central question

For arbitrary point substitutions, can one maintain in polylogarithmic time the weighted aggregate over all unbordered prefixes of a fresh internal pattern? The desired count equals the sum, over its unbordered nonempty prefixes W, of the number of W occurrences in the query interval minus one. The occurrences in this sum are disjoint BY ENDPOINT, which is why the identity is exact. But there can be Theta(N) unbordered prefix lengths, and neither dynamic suffix array queries nor short-window IPM reports this aggregate at once. The static heavy path profile solves that summation for an immutable text; dynamic maintenance of that profile without large rebuilds remains open here.

A direct OMv point-edit lower-bound construction using a single shared gate per matrix column would require encoding arbitrary matrix incidence using suffix/prefix overlaps. Known general overlap-label readability bounds are not polynomial (see Chikhi et al., https://arxiv.org/abs/1504.04616 and https://arxiv.org/abs/1805.04765); no polynomial-size reduction of that kind has been established. This is why the block-move reduction above must not be misapplied to point edits.
