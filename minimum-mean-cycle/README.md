# Minimum Mean Cycle

[Manuscript (PDF)](paper/main.pdf) · [LaTeX source](paper/main.tex)

## Abstract

Conditional on the exact near-linear real-weight bipartite matching result of Matoya (Hexagon 2612.06996v1), we give a Las Vegas strongly polynomial algorithm for minimum mean cycle with arbitrary real arc costs in expected O_epsilon((n+m)^(3/2+epsilon)) operations, for every fixed epsilon > 0. The result covers nonnegative polynomially bounded integer transit times with positive total transit time on every directed cycle. The external matching preprint reports a Lean development; we have not replayed it independently.

## Introduction and significance

The classical Karp algorithm takes O(nm) time, quadratic on sparse graphs. Our approach obtains a relative-gap certificate from matching, uses weak expander decomposition to sample low-congestion cycle witnesses, and prunes arcs with multiplicative progress. A final small feedback vertex set permits exact slope-rank localization without dependence on real weight precision.

The [complete manuscript](paper/main.pdf) contains the main proof. The `proofs/` directory contains the intermediate expander and pruning lemmas, slope-rank proof and audit, and scoped companion extensions. The 5/3 exponent companion allows real transit times with bounded intrinsic scale ratio; the 3/2 dictionary extension requires fixed-dimensional real features and bounded integer coefficients. Arbitrary real transit times without these restrictions are not covered. No unconditional optimality claim is made.
