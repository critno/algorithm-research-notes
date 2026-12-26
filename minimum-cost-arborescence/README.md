# Faster Minimum-Cost Arborescences with Real Weights

**Abstract.** We study exact minimum-cost spanning arborescence in directed graphs with arbitrary real arc costs. The algorithm reduces the problem to an implicit metric over zero-cover terminals, implements metric-ball contractions on one persistent physical reversed graph, and maintains candidate offers by lazy leftist heaps. With a localized packed prefix-search engine, the resulting deterministic running time is O(n + m sqrt(log n) (log log n)^(1/4)); a simpler alternative is O(n + m sqrt(log n log log n)). The cost model uses exact real additions, subtractions, comparisons and ordinary word operations on combinatorial metadata.

**Introduction and significance.** Classical minimum-cost arborescence has an O(m + n log n) algorithm that also works for real weights. Recent directed shortest-path results improve that sorting barrier, and Hajiaghayi and Mittal ([Hexagon 2612.03177v1](https://hexagonmath.org/2612.03177v1)) developed a ball-contraction framework for integer weights. This manuscript adapts that framework to real costs using zero-cover metric closure, stability of already-settled physical vertices under unequal dual shifts, and lazy binary heap access. It uses the localized prefix primitives of [Duan et al.](https://doi.org/10.4230/LIPIcs.ICALP.2026.81) and [Hu and Song](https://arxiv.org/abs/2611.36521v1).

- [Paper (PDF)](paper/main.pdf)
- [LaTeX source](paper/main.tex)
- [Metric balls, shared graph, and heap accounting](METRIC-BALL-LEFTIST-PROOF.md)
- [Localized packed-prefix engine](PACKED-PREFIX-APPENDIX.md)

This is a minimum-cost optimization problem; the arborescence Gray-code project in the separate directed-arborescence folder concerns enumeration, not optimization. The manuscript develops the real-weight bound; the stronger exponent relies on the localized packed-prefix engine, and its full integration remains a research proof. We do not assert a linear unrestricted word-RAM algorithm.

## Further results and proof material (December 26, 2026)

- [Original real-weight ball-contraction proof](REAL-ARBORESCENCE-PROOF.md): the simpler deterministic bounds, explicit primal–dual certificates, and the original prefix accounting.
- [Density-sensitive extension](DENSITY-IMPROVEMENT.md): a separate proof candidate specialized to the density-dependent prefix costs.
- [Precise relation to SSSP](ARBORESCENCE-SSSP-EQUIVALENCE.md): a logarithmic-round reduction to full nonnegative SSSP, and the converse using an all-root arborescence-cost profile. This is not an equal-time equivalence with a single ordinary rooted arborescence call.
- [Edge sensitivity and exchange cycles](ARBORESCENCE-EDGE-SENSITIVITY-EXCHANGE.md): an exact transformation of optimum-tree single-edge stability into shortest cycles in a sparse, nonnegative exchange graph, plus one-edge updates using a maintained split certificate.
- [Bounded residual integer costs](BOUNDED-INTEGER-LINEAR.md): a separate restricted result, not general linear-time integer arborescence.

The [paper](paper/main.pdf) and its two principal supporting notes above remain the primary reading path. The additions retain their precise assumptions and proof status. In particular, breaking the sorting factor is distinct from proving a linear bound for arbitrary word-size integers.
