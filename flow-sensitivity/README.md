# Polynomial-flow-value sensitivity oracles for directed graphs

[Formal paper (PDF)](paper/main.pdf) · [LaTeX source](paper/main.tex)

Given a fixed source and sink in a unit-capacity directed multigraph, preprocess the graph to answer exact maximum-flow and minimum-cut queries after a small number f of failed edges. Let lambda be the original maximum-flow value.

- For fixed f, the value/cut oracle uses O_f((lambda+1)^f n log n) words, answers the value in O_f(log n), and reports a minimum cut with O_f(n) additional work. Las Vegas polynomial-time preprocessing.
- A compact flow-difference oracle uses O_f((lambda+1)^f n) words and reports an exact maximum flow as a difference from a stored decomposition in O_f(n) query time.
- Near-minimum-cut edge sparsity and a fault-tolerant flow preserver have polynomial dependence on lambda for fixed excess/failure budget.

The main idea is to cancel the at most f original flow paths hit by failures. The remaining residual problem has optimum value at most f, so exponential dependence on the original flow value is avoided. This answers the fixed-f polynomial-lambda question in Section 9 of Ahi et al., ITCS 2026, for the stated oracle tradeoff. Their one/two-failure bounds remain stronger; algebraic quadratic-space oracles provide another regime.

The proofs use directed flow augmentation and fault-tolerant reachability preservers with attribution in the paper. See the proof notes for complete construction and scope.

AI-assisted research and drafting: ChatGPT GPT-6.2 Astra and Claude Opus 5.5.

