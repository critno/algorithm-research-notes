# All eleven induced four-vertex graph patterns

Companion corollary to the [dynamic diamond proof](PROOF.md), 2026-12-31.

## Theorem

Given an arbitrary initially empty simple undirected graph on fixed n vertices, maintain simultaneously the exact counts of **all eleven unlabeled induced four-vertex patterns** under arbitrary legal online edge insertions and deletions. Deterministic worst-case update time O~((m+1)^.940), O(1) time to return any count (or the constant-length list), polynomial space. Here m is the current edge count. The mathematical dependencies are the independently established exact dynamic non-induced counts listed below; the matrix multiplication exponents needed for the stated .940 theorem are all from the published 2025 bounds, not the newer Uznański preprint.

HHH (SAND 2022, https://arxiv.org/html/2106.15524, Theorem 21) give a conditional linear update-time lower bound for **combinatorial** algorithms maintaining connected induced patterns, via the combinatorial 4-clique conjecture. The algebraic algorithm here (through K4 and other matrix-based subroutines) does not contradict their conjecture. The statement is a corollary, not a new independent K4 or C4 algorithm.

## Counts to maintain

Let C(P,G) count non-induced subgraphs isomorphic to each 4-vertex pattern P, including the isolated vertices specified by P. Count each labeled vertex subset and designated edge set once; host may contain additional edges. Enumerate 11 types by edge counts:

0. Empty set of four vertices: binom(n,4).
1. One edge plus two isolated vertices: m * binom(n-2,2).
2a. Two disjoint edges: binom(m,2) - W, where W=sum_v binom(deg(v),2).
2b. Two-edge simple path plus isolated vertex: W*(n-3).
3a. Simple 3-edge path P4: dynamic sqrt-m worst-case; [dynamic-local-subgraph-counting](../dynamic-local-subgraph-counting/README.md), independent proof via sum_{edges}(d_u-1)(d_v-1)-3 triangles.
3b. Claw: sum_v binom(deg(v),3), O(1) updates using only two endpoint degree changes.
3c. Triangle plus isolated vertex: Tri*(n-3), ordinary dynamic triangles sqrt-m worst-case.
4a. Paw (triangle plus pendant edge): .603 worst-case and constant total-count query; same dynamic-local-subgraph-counting topic using the absent-edge identity and independent weighted common-neighbor/local triangle data structures.
4b. 4-cycle: .603 worst-case and constant total-count query, [2025-independent version in dynamic-four-cycle-counting](../dynamic-four-cycle-counting/README.md). Ignore the later-bound-dependent .589 version for this theorem.
5. Diamond: 2/3 worst-case and O(1) query, [complete proof](PROOF.md) in this companion package.
6. K4: .940 worst-case and O(1) query, [dynamic-four-clique-counting](../dynamic-four-clique-counting/README.md) (uses SODA 2025 interpolation, independent internal pivot split).

Assume n>=4; otherwise all desired four-vertex counts are identically zero. The simple identities for disconnected patterns follow by choosing the designated connected edge/path/triangle and then the remaining isolated vertices from outside its vertex set, or by subtracting the pairs of edges sharing a vertex from the unordered total edge pairs. Extra host edges are allowed for these NON-induced counts. Each specified chosen edge set and chosen four vertex subset counted once. W and claw update using exactly the old and new endpoint degrees; maintain n,m fixed/current scalars. Triangle dynamic count can be shared or maintained independently.

The constant number of independent substructures each sees the same real chronological edit sequence; their internal phases and tags need not agree. Each has its own current-m worst-case guarantee, so total per-real-edit cost is at most a constant times the largest exponent, .940, plus simple count arithmetic. All counts of constant-size subgraphs are polynomial in n and fit O(log n)-bit words.

## Constant conversion to induced counts

Index the 11 patterns by increasing edge count (arbitrary order within equal edge count). Fix a representative four-labeled-vertex graph for each. For two pattern types P_i and P_j, put b_ij equal to the number of edge subsets S of the representative P_j such that the graph with the same four vertices and edge set S is isomorphic to P_i. These are fixed nonnegative integers, independent of G, computable by checking at most 64 edge subsets and 24 vertex permutations per representative.

Let I_j(G) be the number of four-vertex subsets whose induced graph is isomorphic to P_j. Partition the host four-vertex subsets by this type. Within each actual subset, the designated non-induced subgraphs of type P_i are exactly the indicated spanning edge subsets. Hence
\[
C(P_i,G)=\sum_j b_{ij} I_j(G).\tag{2}
\]
The matrix b is upper triangular with diagonal one: if P_i has strictly more edges than P_j then no subset qualifies; if equal edge count, only the entire edge set is possible, so b_ij is zero unless the two types are the same, and then exactly 1. Solve (2) in descending edge-count order:
\[
I_i=C(P_i,G)-\sum_{j>i}b_{ij}I_j.
\]
This is a constant integer computation for 11 types, no division or dependence on graph size. It works equally for disconnected patterns with isolated vertices; all chosen subsets still have exactly four vertices. Run it after each user graph edit or on count query. This proves all induced counts with the stated worst-case cost.

No priority claim beyond the cited existing lower bounds and precise subroutines. [The companion test](test_induced.py) enumerates all 64 labeled graphs on four vertices, extracts the 11 canonical unlabeled types, checks the coefficient matrix and telescoping inversion, and tests the identities and induced conversion on changing small graphs by exhaustive four-vertex enumeration. It does not use a matrix multiplication implementation to claim asymptotic timing.
