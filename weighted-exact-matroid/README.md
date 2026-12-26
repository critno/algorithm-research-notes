# Weighted Proximity and Sensitivity for Exact Matroid Optimization

[Paper (PDF)](paper/main.pdf) · [LaTeX](paper/main.tex) · [Proof notes](proofs/)

## Abstract

Given arbitrary real rewards and bounded integer resource labels of dimension d, an exact resource target change of L1 size Delta permits recentering an optimal basis within (1+dB)^O(d)(1+Delta) Hamming distance. An optimal vertex of the exact-constraint LP has an exact optimum within (1+dB)^O(d). This holds for arbitrary matroids, without representability. A related theorem treats separable concave resource utilities under a single local edit.

## Why this matters

Exact bounded statistics occur in spanning trees and other matroid optimization problems. Proximity bounds let algorithms restrict their search to a small neighborhood of a relaxed or previous optimum. These results extend the unweighted feasibility proximity and sensitivity problem of Eisenbrand, Rohwedder and Węgrzycki (FOCS 2024) to arbitrary real optimization weights. A singly exponential proximity radius is not itself a singly exponential optimizer. The additional proof notes record algorithmic and kernel developments separately.

