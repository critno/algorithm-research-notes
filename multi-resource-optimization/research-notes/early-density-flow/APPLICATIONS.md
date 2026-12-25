# Direct consequences and research directions

## Already implied by the path theorem

- LogBgt-Path, with a logarithmic number of disjoint edge classes and budgets.
- Nonnegative multi-resource path gap feasibility and optimization when all coordinates can be relaxed multiplicatively.
- Robust min-max shortest path with \(d=O(\log n)\) explicitly listed cost scenarios. Binary search on a common budget (including the zero case) gives a randomized PTAS; any fixed accuracy gap is absorbed by splitting the tolerance.
- Min-max regret shortest path on nonnegative cost scenarios: use shortest-distance potentials in each scenario so that each reduced edge cost is nonnegative and the total reduced cost of an \(s\)-\(t\) path is its regret relative to the shortest path under that scenario. Restrict to vertices that can occur on an \(s\)-\(t\) path. The same algorithm applies for logarithmically many scenarios.
- More generally, polynomial-size directed state graphs with additive nonnegative resource costs, including ordinary sequential DP transitions. The method does not require the graph to be an original network.

## Planar undirected s–t cut (direct reduction)

Fix an embedding and a primal s–t path P. Create two copies of the dual graph; a dual edge switches parity layers precisely when its primal edge belongs to P. For every face f, search a budget-feasible path from (f,0) to (f,1). Any inclusion-minimal primal s–t cut is a bond whose dual is a separating cycle, and that cycle intersects P oddly. Conversely, a returned odd-parity closed dual walk decomposes into cycles, at least one of which has odd intersection with P and separates s and t. Delete the corresponding primal edges (or take the boundary of the component containing s after deleting all projected edges). Costs can only decrease coordinatewise; loops and parallel edges are handled in the dual. This gives a randomized (1+ε)-augmentation algorithm for undirected planar s–t cuts with logarithmically many resources, and, by rank slots, a PTAS for the planar minimum-norm s–t cut objective. The projection/cycle erasure may remove repeated edges, which does not increase a symmetric monotone norm. No general nonplanar cut claim.

## Open extensions, not claimed by this draft

1. **Deterministic constructive extraction.** The SDP already solves the gap decision, but extracting a path deterministically without multiplying the tolerance by the number of edges remains open in this draft.
2. **AND/OR dynamic programs.** A fixed binary-tree DP skeleton with at most q states per node and explicit nonnegative additive costs compiles exactly to a layered path graph of size N^{O(1+log q)} times the explicit transition size: traverse the heavier child first in a postorder; store the completed heavier child's state only when processing its lighter sibling. The latter nesting depth is O(log N) because subtree size halves each time. After both children finish, choose a valid local transition and count its cost. Thus q constant gives a polynomial-size graph and logarithmically many resources admit a randomized PTAS. This includes suitable bounded-treewidth Steiner tree/forest and finite-state weighted tree-DP formulations. For nonconstant q or a shared compressed AND/OR DAG, this compilation may be too large. Direct efficient density joins remain open.
3. **MinNorm perfect matching / Steiner trees / cuts.** These are not single paths in a polynomial-size transition graph in general. A useful reformulation of their combinatorial structure is needed. The original ICALP 2025 paper explicitly identifies true approximation for minimum-norm perfect matching as an unresolved direction.
4. **Signed resource coordinates or equality constraints.** Nonnegative accumulation makes the first-exit flux proof work. A signed walk can leave and reenter a safe region many times, and cannot be handled by that proof without another invariant.
5. **Many-resource regimes.** The exponential dimension dependence is explicit; no polynomial bound for arbitrary input dimension is claimed.

## Background references

- K. Chen, J. Li, Y. Rabani, Y. Zhang. *New Results on a General Class of Minimum Norm Optimization Problems*. ICALP 2025. https://doi.org/10.4230/LIPIcs.ICALP.2025.50
- S. Li, C. Xu, R. Zhang. *Polylogarithmic Approximations for Robust s-t Path*. ICALP 2024. https://doi.org/10.4230/LIPIcs.ICALP.2024.106 (general scenario count, distinct from the logarithmic-dimensional regime studied here).
- *Approximating the shortest path problem with scenarios*. Theoretical Computer Science 2025. https://doi.org/10.1016/j.tcs.2024.114972
- *Approximation Algorithms for Integer Programming with Resource Augmentation*. STACS 2026. https://doi.org/10.4230/LIPIcs.STACS.2026.20 (related but not the same model).
