# Adaptive Algorithms for Directed Replacement Paths

[Paper (PDF)](paper/main.pdf) · [LaTeX source](paper/main.tex) · [Proof notes](proofs/)

Given a directed graph with nonnegative real edge weights and a supplied simple shortest path, compute the shortest source-to-target distance after deleting each of its edges in turn. This is a basic exact fault-sensitivity problem, with classical fine-grained reductions and model-specific lower bounds. The 2018 integer minimum-weight clique hypothesis was refuted in October 2026; the manuscript cites this update.

An extremal shortest-attachment inversion interval at each vertex determines which failures require an internal shortest-path search. The total vertex and edge incidence of these intervals bounds the work, with additional filtering by certified upper bounds. Independent exact algorithms use pivots, local SCCs, ordered separator width, nested rank boundaries, and the number of distinct heads of positive reduced-weight arcs. These are adaptive structural guarantees, rather than a universal subquadratic result.

The PDF includes the mathematical proofs and primary references. The proof notes preserve the derivations of each method.
