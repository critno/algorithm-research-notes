# Deterministic strongly polynomial near-linear network optimization

## Research overview

Building on Kazuki Matoya's weighted edge filter and binary isolation ([Hexagon 2612.06996v1](https://hexagonmath.org/2612.06996v1)), our AI-assisted research notes develop a uniform candidate time bound
\[
T(N)=N\,2^{O((\log N)^{3/4}(\log\log(N+2))^{1/4})}=N^{1+o(1)},\qquad N=n+m+2.
\]
The proposed algorithms are deterministic and exact, with arbitrary real costs handled through addition, subtraction and comparison. For fixed polynomial bounds on integer data, the hidden constant may depend on the degree.

- Minimum-cost perfect and maximum-weight bipartite matching: arbitrary real costs. [Main argument](proofs/phase2/MAIN_PROOF.md).
- Directed single-source shortest paths: arbitrary real lengths, including unreachable vertices and distances of negative infinity. [Reductions](proofs/FLOW_AND_SSSP.md), [updated parameters, Section 6](proofs/phase2/MAIN_PROOF.md).
- Minimum/maximum mean cycle, and minimum cost-to-time ratio cycle with positive polynomially bounded integer times (nonnegative times also work in the absence of negative-cost zero-time cycles). [One-column extension](proofs/phase2/SIDE_CONSTRAINT.md), [cycle recovery](proofs/phase2/alternative/RATIO.md).
- Minimum-cost flow with arbitrary real costs and polynomially bounded integer supplies, demands and finite integer arc bounds. The same setting with one additional polynomially bounded integer equality admits an exact **fractional** optimum. [Transportation reduction](proofs/FLOW_AND_SSSP.md), [one-column extension](proofs/phase2/SIDE_CONSTRAINT.md).

For real-weight directed SSSP, Hair, G. Z. Li, J. Li and Zhang already obtained an exact randomized Las Vegas almost-linear algorithm in [Bellman-Ford in Almost-Linear Time](https://arxiv.org/abs/2607.19346), July 2026, Theorem 1.1. The proposed distinction here is determinism and the negative-infinity handling in the flow reduction, not the first exact almost-linear real-weight SSSP algorithm.

The main complexity improvement groups consecutive refining partitions on the same original vertex set, charging errors additively within a window rather than multiplying all intermediate losses. We then extend protected price fitting and reporting to a single additional global column. The [window argument](proofs/phase2/WINDOWS.md) and the [one-column argument](proofs/phase2/SIDE_CONSTRAINT.md) are the main new directions.

These are research-level mathematical proof notes, with explicit dependencies and implementation interfaces. The new arguments have not yet been independently reproduced or formalized in Lean. We do not claim a general polylogarithmic overhead or a near-linear algorithm for simultaneously unrestricted real costs and real capacities; see [obstacles](proofs/phase2/OBSTACLES.md) and [mixed flow](proofs/phase2/MIXED_FLOW.md).

The underlying original filter, binary isolation and local constructions are due to Kazuki Matoya; we cite his [preprint](https://hexagonmath.org/2612.06996v1) and [Lean development](https://github.com/tomabou/weighted_bipartite_matching_near_linear). These extensions are AI-assisted research notes by Xiangle Chen.
