# Near-Linear Time Maximum-Weight Clique in Circular-Arc Graphs

**Abstract.** We give a deterministic O(n log² n)-time and space algorithm for maximum-weight clique on a supplied circular-arc representation with n arcs and arbitrary nonnegative real weights. The algorithm returns an actual optimal clique and does not depend on the number of implicit edges. Its main ingredient is a weighted bichromatic quadrant oracle with O(n log² n) preprocessing and O(log n) exact value queries. The weighted prefix and augmented across matrices have O(n log n) nonzero mixed differences and can be constructed in O(n log² n) time.

**Importance and approach.** Moschetti, Polak and Schmidt ([SODA 2027 preprint](https://arxiv.org/abs/2610.24339v1)) gave a near-linear unweighted algorithm, identified the weighted core-size question in Section 8, and obtained a weighted running time O(n log n + d n log log n) in terms of the minimum load d. We preserve their geometric reduction and sweep, but use a different weighted monotone-threshold data structure: each threshold carries a persistent profile of optimal scores over starting positions, and a range of thresholds can share lazy additions and maxima. The single-crossing and normalized-jump structure bounds the number of newly created leaves independently of weight magnitudes.

- [Paper (PDF)](paper/main.pdf)
- [LaTeX source](paper/main.tex)
- [Proof notes](proof-notes.md)
