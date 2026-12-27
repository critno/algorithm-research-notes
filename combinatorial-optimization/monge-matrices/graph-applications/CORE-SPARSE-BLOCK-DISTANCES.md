
# Output-sensitive core-sparse block distances

Private follow-up to BLOCK-GLOBAL-DISTANCES-AND-DIRECTED-GATES.md. This uses the same structural short-path theorem and bridge materialization as that note.

## Result

Aligned complete real Monge W, absence of negative cycles, supplied condensed representation of W (core of its mixed second differences, size delta, and first row/column) and arbitrary consecutive interval blocks B with disjoint interiors, at most shared endpoints. Compute GLOBAL shortest distances between all ordered pairs in the same block in soft-O(n+delta+sum_B |B|^2) time and O(n+delta+sum_B |B|^2) space. Witnesses polylog overhead or via storing per-pair bridge witness. As in the base note, directed forward/backward gates give O(1) exact distance oracle with such preprocessing on the two respective gap families. This is a compressed representation result, not a claim to extract the core for free from a dense black-box oracle.

## Proof
Use the corner minimizer ranges of the earlier note: E1/E2 for block B can restrict exterior p and q to intervals determined by the two corner minimizers. Across blocks, for each of the constant many exterior orientations, the p ranges are ordered with only possible shared endpoints, sum lengths O(n); same q. Block intervals B themselves have the same property.

Each relevant factor of the min-plus products is one of the contiguous rectangles W(B,p), W(p,B), W(p,q), W(q,B). All its core entries are precisely the original density entries whose two indices lie in the interior respective intervals. Across blocks in one orientation, these rectangular cores are disjoint (or at worst bounded multiplicity with an endpoint convention; interior mixed differences do not share a common boundary). Hence their total size O(delta) per factor family. Retrieve them by static orthogonal range reporting over the given core, O~(n+delta) including queries and output. Retrieve first row/column of every factor by an entry oracle; core-based orthogonal range sums yield polylog random access (or use original constant-time oracle when supplied), total lengths O(n).

Invoke *Core-Sparse Monge Matrix Multiplication: Improved Algorithm and Applications*, Gawrychowski–Gorbachev–Kociumaka, ESA2025, https://drops.dagstuhl.de/doi/10.4230/LIPIcs.ESA.2025.74. Its general rectangular condensed product theorem computes product in nearlinear total dimension plus input core size with output core bounded by constant times total input core. Two products for E2 still constant factor. Their condensed witness-recovery data structure allows finding intermediate p,q with polylog overhead (one query per product layer); alternatively only values and later local verification. Thus all E1/E2 compressed representations cost O~(n+delta). Materialize each final b_B by b_B bridge matrix using the core-based entry and witness oracle, total O~(sum b_B²). Then use two bridge rounds plus within-block shortest-path closures from every source as in the base note, O(sum b_B²) on materialized bridge matrices. If original W only has the polylog entry oracle from condensed data, every local matrix-search access gains a polylog factor absorbed in soft-O. Corner optimization initially O(n log n) queries using base proof, likewise polylog.

For directional-gate distance oracle, find gate defect tests by original or condensed oracle in O~(n), form two block families, apply above. Space for all compact factors and final output matrices within claimed bound. No requirement that gate intervals are balanced.

Earlier related literature: condensed product algorithms also used for weighted edit distance and planar distance emulators; our contribution here is reducing global shortest paths of an aligned complete digraph to the selected sparse-core rectangular products using the two-external-vertex and monotone-corner properties. No general low-rank or arbitrary Monge ordering claim.

