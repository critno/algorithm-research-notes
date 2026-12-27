# Weighted Tree k-Center in Linear Time

This paper gives a deterministic exact O(n)-time, O(n)-space algorithm for weighted tree k-center with arbitrary input k, covering both continuous and vertex-restricted center locations. Nonnegative real edge lengths and arbitrary nonnegative real vertex weights are supported in the exact real arithmetic/comparison model.

- main.pdf: complete English manuscript, including the theorem, full unified proof, illustrative affix diagram, bibliography, and AI disclosure.
- main.tex: self-contained LaTeX source, with no external figure or bibliography dependencies.

Build with a standard LaTeX installation (article, geometry, amsmath, amssymb, amsthm, microtype, hyperref), or with Tectonic. The proof derives the weighted ball-packing state, geometric and vertex-projected barriers, affix-only repair, nested square-scale decomposition, and exact parametric optimization. The discrete distinction and original facility locations are handled explicitly.

This manuscript contains mathematical proofs; it is not a complete optimized executable implementation.
