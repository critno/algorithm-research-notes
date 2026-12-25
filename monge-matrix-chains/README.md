# Sparse Monge Matrix Chains

[Manuscript (PDF)](paper/main.pdf) · [LaTeX source](paper/main.tex)

## Abstract

We study finite real Monge matrices given by their first row, first column, and nonzero adjacent mixed differences, with arbitrary rectangular dimensions. For k factors, let D be the sum of dimensions and T = 2 + k + the total number of nonzero mixed differences. A direct ordered-envelope sweep computes the whole min-plus product in O(D + T log² T) operations, with O(T log T) nonzero mixed differences. We also construct a static exact interval-product entry oracle with O(D + T^(1+o(1))) preprocessing and O(log³ T) query time, plus dynamic structures for fixed dimensions and small factor cores.

## Introduction and significance

Sparse Monge multiplication is a common component in sequence alignment, LIS, and structured dynamic programming. Repeated multiplication of a chain can accumulate large intermediate representations if analyzed by the known pairwise core bound alone. Our method stores actual persistent profiles rather than materializing intermediate density cores; simultaneous interface compression removes redundant dimensions. The interval oracle extends ordered-envelope guides to arbitrary finite real anti-Monge chains without a geometric realization. The known sharper two-factor bound of Gawrychowski, Gorbachev and Kociumaka remains distinct.

The paper contains all three proof components with their exact assumptions. The `proofs/` directory also includes a faster hybrid word/real-RAM guide schedule as a companion note. The main paper uses the purely algebraic logarithmic bound.
