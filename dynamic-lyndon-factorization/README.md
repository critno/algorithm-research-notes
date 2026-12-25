# Fully Dynamic Lyndon Factorization in Deterministic Polylogarithmic Time

**Abstract.** Maintain a string of length at most N under arbitrary single-character insertions, deletions and substitutions. The deterministic worst-case update time is O(log³ N log* N). The longest Lyndon factor and factor count are available in O(1), selection in O(log N), and internal substring factorization in O(log³ N log* N) with subsequent output-sensitive reporting. The paper also derives canonical rotations, primitive power roots, range full-suffix minima, implicit Lyndon-tree navigation, and least periods no greater than half the substring length. A binary-alphabet cell-probe reduction gives an Ω(log N/log log N) amortized lower bound for global factor-count queries.

**Importance and approach.** The grouped-factor concatenation lemma is classical ([Urabe et al., CPM 2018](https://doi.org/10.4230/LIPIcs.CPM.2018.19)); [Amir et al.](https://arxiv.org/abs/1804.08731) used it in a fully dynamic square-root-time structure. Here persistent balanced lists store only relative factor lengths and exponents. A balanced character rope updates a logarithmic number of summaries, using exact dynamic LCE for comparisons. Persistent sharing is charged to current tree nodes, not a history of edits. The Lyndon-tree/Cartesian equivalence is classical and is credited separately.

- [Paper PDF](paper/main.pdf)
- [LaTeX source](paper/main.tex)
- [Detailed research proofs and optional extensions](proof-notes/)
- [C++ reference prototype](dynamic_lyndon_demo.cpp) (Monte Carlo hash-based implementation, not the deterministic LCE backend; see the reproduction README in proof-notes).

The deterministic single-character theorem is the main manuscript. The block-edit and faster randomized-handle variants have distinct model and space assumptions and are recorded as companion proofs.
