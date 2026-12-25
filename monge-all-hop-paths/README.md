# All-Hop Shortest Paths in Core-Sparse Monge Graphs

[Manuscript (PDF)](paper/main.pdf) · [LaTeX source](paper/main.tex)

## Abstract

We study fixed-source exact-hop paths with real weights in a concave Monge forward DAG, represented by a first row, neighboring weights and kappa nonzero adjacent mixed differences. A deterministic O((N+kappa) log³ N)-time, O((N+kappa) log² N)-space build supports every destination and exact hop count, with O(log N) value and hop-range maximum queries and O(h log N) witnesses. The output mixed-difference matrix may itself be dense. We maintain persistent hop profiles and one-crossing winner envelopes instead of explicitly building the output core.

## Introduction and significance

Classic Monge shortest-path algorithms are designed for a single specified hop count; the recent Chi–Lian fixed-link algorithm is near-linear for each such count. Our data structure serves all counts and destinations from one sparse input. The same argument supports streaming, monotone staircase legality, all cardinalities of nonnegative weighted interval stabbing and weighted independent sets in proper interval graphs. A nested-edge exchange criterion yields O((N+M) log² N) time for explicitly listed arcs, and a column-convex partial Monge matrix admits an exact minimum-core completion. A signed-core parameterized extension and conditional MinConv lower bounds delimit the general interval and signed stabbing settings.

The paper presents complete proofs of these results. The proof note additionally contains a bounded-cross-core extension to arbitrary sources and destinations. No near-linear claim is made for unrestricted signed cores or general interval graphs.
