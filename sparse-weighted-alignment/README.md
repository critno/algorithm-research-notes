# Sparse Weighted Alignment: Semi-Local Cores and Rectangle Queries

**Abstract.** For a monotone alignment grid with n columns, m rows, M explicitly supplied weighted diagonal arcs, and K horizontal reward-band descriptors, let N=2+n+m+M+K. In the zero-horizontal case the four natural semi-local score matrices have O(n+m+M log N) nonzero mixed differences; their condensed representations are constructible in O(N log² N) time. For the band model, deterministic N^{1+o(1)} preprocessing and space support exact comparable-corner rectangle score queries in O(log^7 N). Sparse vertical reward changes and sparse obstacles are also covered by a potential transformation.

**Approach and importance.** Semi-local alignment generalizes weighted LCS and sparse increasing-chain optimization; compressed boundary matrices are useful for composing dynamic programs. Koo and Moschetti ([arXiv:2611.37563v1](https://arxiv.org/abs/2611.37563v1)) provide the prior single-crossing and collapsed profile update for bichromatic dominance. We extend the recurrence to simultaneous sparse diagonals and horizontal bands, count weighted core entries, and extend the guide strategy of [Akiba, Hexagon 2612.06589v1](https://hexagonmath.org/2612.06589v1) to a general sparse weighted grid. Input sparsity is explicit; no subquadratic bound for dense weighted alignment is claimed.

- [Paper PDF](paper/main.pdf)
- [LaTeX source](paper/main.tex)
- [Semi-local proof](SPARSE-WEIGHTED-SEMILOCAL-ALIGNMENT.md)
- [Rectangle proof](SPARSE-WEIGHTED-RECTANGLE-ALIGNMENT.md)
- [Vertical and obstacle extension](SPARSE-VERTICAL-AND-OBSTACLE-ALIGNMENT.md)
