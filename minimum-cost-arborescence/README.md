# Faster Minimum-Cost Arborescences with Real Weights

**Abstract.** We study exact minimum-cost spanning arborescence in directed graphs with arbitrary real arc costs. The algorithm reduces the problem to an implicit metric over zero-cover terminals, implements metric-ball contractions on one persistent physical reversed graph, and maintains candidate offers by lazy leftist heaps. With a localized packed prefix-search engine, the resulting deterministic running time is O(n + m sqrt(log n) (log log n)^(1/4)); a simpler alternative is O(n + m sqrt(log n log log n)). The cost model uses exact real additions, subtractions, comparisons and ordinary word operations on combinatorial metadata.

**Introduction and significance.** Classical minimum-cost arborescence has an O(m + n log n) algorithm that also works for real weights. Recent directed shortest-path results improve that sorting barrier, and Hajiaghayi and Mittal ([Hexagon 2612.03177v1](https://hexagonmath.org/2612.03177v1)) developed a ball-contraction framework for integer weights. This manuscript adapts that framework to real costs using zero-cover metric closure, stability of already-settled physical vertices under unequal dual shifts, and lazy binary heap access. It uses the localized prefix primitives of [Duan et al.](https://doi.org/10.4230/LIPIcs.ICALP.2026.81) and [Hu and Song](https://arxiv.org/abs/2611.36521v1).

- [Paper (PDF)](paper/main.pdf)
- [LaTeX source](paper/main.tex)
- [Metric balls, shared graph, and heap accounting](METRIC-BALL-LEFTIST-PROOF.md)
- [Localized packed-prefix engine](PACKED-PREFIX-APPENDIX.md)

This is a minimum-cost optimization problem; the arborescence Gray-code project in the separate directed-arborescence folder concerns enumeration, not optimization. The manuscript establishes the real-weight bound and does not assert a linear unrestricted word-RAM algorithm.
