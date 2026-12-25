# A Near-Linear Monge Core for Weighted Range LIS

**Abstract.** Consider the matrix of maximum-weight increasing subsequence values for every contiguous interval of a sequence, with arbitrary positive real weights. After the standard backward linear extension, its Monge core (the positions with nonzero adjacent mixed differences) has O(n log n) entries. We construct the entire condensed matrix deterministically in O(n log² n) time and space in the exact real-arithmetic model.

**Why this matters.** Weighted range-LIS queries can access individual entries, but this alone does not bound the size of the full matrix needed in core-sparse Monge composition. Gawrychowski, Gorbachev and Kociumaka explicitly ask about its core size in Appendix B.1 of [their ESA 2025 paper](https://arxiv.org/abs/2408.04613). Korogi's [weighted range-LIS data structure](https://arxiv.org/abs/2610.20983) supplies an important single-crossing property. The November 2026 [paper by Koo and Moschetti](https://arxiv.org/abs/2611.37563v1) provides near-linear weighted query algorithms and highlights the stronger linear core-size question. The representation here stores persistent jumps rather than raw values: one envelope splice creates at most one new leaf, and monotonicity charges every mixed difference to a distinct leaf value at an absolute position.

- [Paper (PDF)](paper/main.pdf)
- [LaTeX source](paper/main.tex)
- [Detailed proof notes](proof-notes.md)

The paper treats the static core-size theorem and its construction. It is separate from dynamic weighted LIS and two-dimensional query algorithms.
