# Linear-time weighted Upper Clique Transversal on interval graphs

Research manuscript, 26 December 2026.

## Abstract

A clique transversal meets every maximal clique of a graph. Upper Clique Transversal (UCT) seeks a largest inclusion-minimal clique transversal, or its maximum-weight generalization. Milanic and Uno (WG 2023) asked the complexity on interval graphs; Jaffke, de Lima and Nikabadi (MFCS 2026, Theorem 1) settled polynomial solvability in O(n^3) time. We give a direct O(n+m)-time and space algorithm on an explicitly supplied n-vertex, m-edge interval graph, valid also for arbitrary real vertex weights in the arithmetic/comparison model. The proof identifies minimal clique transversals with interval covers having a private discrete position for each chosen interval. A pair-of-consecutive-intervals dynamic program uses only a linear-in-input number of states, and its transition bottleneck reduces to ordered prefix maxima. No general-graph or permutation-graph result is claimed.

## 1. Discrete clique path and minimality

An interval graph has a maximal-clique ordering Q_1,...,Q_h in which, for every original vertex v, the clique indices containing v form one nonempty integer interval [l_v,r_v]. There are h<=n maximal cliques. The clique path and endpoint indices can be computed in O(n+m) time by standard interval-graph recognition/clique ordering algorithms. An explicit interval representation also allows obtaining this order by an endpoint sweep; the bounds below are expressed in n+m, not in the size n of an implicit representation without its edges.

A clique transversal is exactly a set of these indexed intervals covering every integer position 1,...,h. It is inclusion-minimal exactly when each chosen interval has a private clique index, i.e. an integer position contained by that interval and no other chosen interval. For optimization assign a real weight w(v) to choosing v. We seek a maximum sum of weights over inclusion-minimal transversals. Negative weights are permitted as well, because the DP below keeps all feasible covers rather than discarding negative items.

We assume a nonempty graph; the empty graph has optimum empty transversal of weight zero. A graph with multiple connected components can be processed by a single clique path (components concatenate) or independently.

## 2. Characterization by consecutive triples

Let C be an inclusion-minimal cover by nonempty integer intervals. If two chosen intervals are in a containment relation, including equality, then the inner one has no private position; impossible. Consequently sorting the chosen intervals v_1,...,v_s by increasing l gives strictly increasing l and strictly increasing r.

If s=1, coverage requires l_{v_1}=1 and r_{v_1}=h, and this condition suffices for minimality. If s>=2, the exact conditions for coverage are

    l_{v_1}=1,
    r_{v_s}=h,
    l_{v_{i+1}} <= r_{v_i}+1 for 1<=i<s.

Because right endpoints strictly increase, a point between consecutive intervals is uncovered exactly if the latter starts more than one unit after the former ends. The first and last chosen intervals automatically have private positions: respectively their first and last points, by strict endpoint order.

For an internal chosen interval b=v_i, let a=v_{i-1} and c=v_{i+1}. All earlier intervals end at or before r_a, and all later intervals start at or after l_c. Therefore a private position of b exists exactly when some integer j in [l_b,r_b] satisfies r_a<j<l_c. The two coverage conditions l_b<=r_a+1 and r_b>=l_c-1 imply that such a j exists if and only if

    r_a+2 <= l_c.                                        (1)

This also proves that no other chosen interval can cover the private point. The characterization is necessary and sufficient, with no condition on further neighbors required.

## 3. Pair-state dynamic program

A directed pair (a,b) of distinct vertices is feasible if

    l_a < l_b,   l_b <= r_a+1,   r_a < r_b.                 (2)

Such a pair can appear consecutively in a minimal interval cover. Let D(a,b) be the maximum weight of a sequence of selected intervals ending in a,b, covering integer positions continuously from 1 to r_b, with strictly increasing endpoints, and such that every selected interval except possibly the last b already has a private position within the current sequence that can never be spoiled by a future extension satisfying (1). More explicitly, require the initial l to be 1 and (1) for every internal consecutive triple of the current sequence; the first interval has its first point private. With these conditions a future appended interval only needs to witness the previous last interval, because its starting point is beyond all previously protected private positions.

Use -infinity for an infeasible state. If l_a=1, the two-item prefix is feasible, thus D(a,b) has candidate w(a)+w(b). In general,

    D(a,b) = w(b) + max {
        w(a), if l_a=1;
        D(p,a) over feasible pairs (p,a) with r_p+2 <= l_b
    }.                                                    (3)

An absent candidate contributes -infinity. Conditions (2) ensure continuous coverage through r_b. Condition (1) for the new triple p,a,b ensures a's private point. It is immaterial whether an earlier prefix could be extended further; the recurrence retains every feasible prefix and every possible optimum. The recurrence has no cycles, because its first item in the pair moves to a strictly larger right endpoint upon extension.

The answer is the maximum over D(a,b) with r_b=h and over w(v) with l_v=1,r_v=h. Store a maximizing predecessor p or the two-item start indication at each finite state and recover an optimal transversal by backtracking. The last item b of a finished sequence has r_b as its private point, while all internal intervals and the first have private witnesses by (1) and strict ordering. Thus all outputs are inclusion-minimal covers. Conversely every inclusion-minimal cover satisfies these recurrences, so the optimum is exact.

## 4. Efficient transitions and number of states

For each vertex a, define P_a as its incoming feasible pairs (p,a), sorted by increasing r_p, and S_a as its outgoing feasible pairs (a,b), sorted by increasing l_b. Process original vertices a in nondecreasing r_a. Every incoming D(p,a) is already computed, since r_p<r_a. Sweep S_a in order of l_b; maintain a prefix maximum over P_a as the threshold r_p<=l_b-2 increases. The value in (3) is the maximum of this prefix maximum and the possible fixed starting value w(a), plus w(b). Every incoming and outgoing pair is scanned O(1) times. This is an ordinary two-pointer ordered prefix-max DP, not a per-state linear search.

The number of feasible pairs is O(n+m), including pairs whose intervals do not intersect in the original graph. If l_b<=r_a, then a,b are adjacent in the original interval graph, so these oriented pairs number at most m. If l_b=r_a+1, they are disjoint but cover consecutive clique positions with no integer gap. Put

    A_i = number of vertices v with r_v=i,
    B_i = number of vertices v with l_v=i.

All such pairs can be enumerated from the Cartesian product of the group of intervals ending at i and the group of intervals starting at i+1. Their total size satisfies

    sum_{i=1}^{h-1} A_i B_{i+1}
       <= (sum_i A_i^2 + sum_i B_i^2)/2
       <= n+2m.                                           (4)

The first inequality is 2xy<=x^2+y^2. Within every group of equal right endpoints all vertices form a clique (at that endpoint), and one original edge can be counted in at most one such group. Thus sum_i binomial(A_i,2)<=m, so sum_i A_i^2<=n+2m. The argument for equal left endpoints is identical. It follows that (4) is linear in explicit graph size. Feasible pairs impose strict left and right ordering; filtering during enumeration is harmless.

To build pair arrays in linear time, scan each original edge once, retain its uniquely oriented pair if (2) holds, and enumerate the adjacent endpoint-group Cartesian products described above. Assign one identifier to every pair, so incoming and outgoing adjacency lists refer to the same D record. All indices, both endpoints and vertex identifiers, lie in [n]; integer counting/radix sort can order the pair records by (a,l_b) for outgoing lists and (b,r_a) for incoming lists in O(n+#pairs) time. The topological vertex order by r is another counting sort. A nonempty interval graph's maximal-clique endpoint indices and group arrays use O(n+m) preprocessing and space. The recurrence scan and reconstruction therefore take O(n+m) arithmetic/comparison time and O(n+m) space.

The argument is also valid when m=0: h=n, all singleton intervals form consecutive endpoint-group pairs, and the unique minimal cover includes all vertices.

## 5. Remarks on input models

This is linear time in the explicit adjacency-list graph, with arbitrary real weights and no dependence on their magnitude in the arithmetic operation count. In a bit model the cost of weight arithmetic must be accounted separately, as usual. If the input is a compact list of n geometric intervals and no graph edges, m may be quadratic; the given algorithm is then O(n+m), not necessarily near-linear in the compact n-item input. For that representation one can enumerate intersecting pairs by an endpoint sweep in O(n log n+m) and obtain the same time bound; after integer ranks are available, sweeps and pair sorting can be linear in n+m. The possible O(n log n) or better bound independent of m remains a separate goal.

The closure problem here is Upper Clique Transversal, not ordinary minimum clique transversal; no claim is made about approximation of the latter. The private witness characterization is on the maximal-clique path, not arbitrary representatives of continuous intervals, because maximal clique coverage is the problem definition. Replacing discrete positions by all real points without accounting for adjacent clique indices would give an incorrect condition (1).

## References

- Milanic and Uno, Upper Clique Transversal, WG 2023; they established the open interval-graph case and gave a linear-time proper interval result.
- Lars Jaffke, Paloma de Lima, Amir Nikabadi, Upper Clique Transversal on Interval Graphs and Beyond, MFCS 2026, Theorem 1 O(n^3), Theorem 2 O(n^5) for rooted directed path graphs, DOI 10.4230/LIPIcs.MFCS.2026.99. https://drops.dagstuhl.de/storage/00lipics/lipics-vol386-mfcs2026/LIPIcs.MFCS.2026.99/LIPIcs.MFCS.2026.99.pdf
- Standard maximal-clique path construction for interval graphs, via Booth–Lueker consecutive-ones/interval graph recognition.

The present pair-state/private-discrete-witness algorithm gives a new simpler acceleration of the MFCS 2026 O(n^3) interval result. A separate literature search did not identify a faster published algorithm for arbitrary interval graphs at the time of this note; proper interval graphs already had a linear algorithm.
