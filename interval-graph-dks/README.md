# A Quasipolynomial-Time Exact Algorithm for Densest k-Subgraph on Interval Graphs

**Abstract.** For n intervals and an integer k, select exactly k intervals maximizing the number of intersecting pairs. We give a deterministic exact algorithm in n^{O(log n / log log n)} time. With clique number ω and a=min(ω,n-k), the time is n^{O(1)}(ω+1)^{O(1+log(a+2)/loglog(a+4))}. In particular, bounded clique number exp(O(sqrt(log n log log n))) gives polynomial time.

**Why this matters.** The exact complexity on general interval graphs remains a longstanding problem; [Nonner](https://doi.org/10.1007/s00453-014-9956-7) established a PTAS. The 2026 bounded-window endpoint interleaving method of [Alimi, Mömke, Popa and Ruderer](https://arxiv.org/abs/2611.04889v1) addresses related interval optimization problems. Here we use a canonical anchor representation of an optimal selection, reconstruct center families using asymmetric spatial tolerances, and replace most physical endpoint correction labels with online rank bits. A global exchange bound on minority errors amortizes expensive corrections across all centers. Exact boundary dynamic programming glues reconstructed families. This is an exact quasipolynomial algorithm, not a general polynomial-time claim.

- [Paper PDF](paper/main.pdf)
- [LaTeX source](paper/main.tex)
- [Complete proof notes](proof-notes.md)
