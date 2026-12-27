# Clone-based matching sparsification: a precise obstruction

Wahlstrom, "Representative set statements for delta-matroids and the Mader delta-matroid" (SODA 2024; arXiv v2 https://arxiv.org/abs/2306.03605, November 2025), proves O(k^3)-vertex unweighted Mader path-packing mimicking networks. The key structural Lemma 15 says that for any infeasible terminal set only O(k) nonterminal vertices can repair feasibility by being cloned. A representative family then marks all such "dangerous" vertices, and safe bypasses shrink the graph.

For ordinary matching signatures, after normalizing to a perfect matching on nonterminals, a natural analogue clones a matched *pair* together, preserving its two ports and the internal matching edge. The following example shows that the analogue of the O(k) danger-count lemma fails, even for k=2 and arbitrary long graphs. It is not a lower bound on matching mimicking-network size.

Take r disjoint triangles D_i={x_i,y_i,z_i}, for i=1,...,r. Add r mandatory vertices A_i. The boundary consists only of terminals s,t; define D_0={s}, D_(r+1)={t}. Every A_i is adjacent to every vertex of D_(i-1),D_i,D_(i+1) where defined. There are no other edges except the triangle edges. All costs may be zero.

The empty coverage state has the perfect matching on nonterminals
  M0={ A_i x_i, y_i z_i : i=1,...,r }.
The state S={s,t} has no perfect matching: removing all r vertices A_i leaves r+2 odd components, the r triangles and the two terminal singletons. Tutte's odd-component inequality is violated by two.

Now fix any i. Clone the matched pair (A_i,x_i): introduce A_i' and x_i', adjacent to the original neighbors of A_i and x_i, respectively, and include the edge A_i'x_i' so the clone pair itself can be matched. This adds two mandatory vertices. Define a matching covering all mandatory vertices and s,t:
* D_i plus x_i' is internally perfectly matched by x_i-y_i and x_i'-z_i.
* For j<i, match A_j to a vertex of D_(j-1); these include D_0={s} and D_1,...,D_(i-2).
* For j>i, match A_j to a vertex of D_(j+1); these include D_(i+2),...,D_r and D_(r+1)={t}.
* Match A_i into D_(i-1) and A_i' into D_(i+1).
* Every triangle other than D_i receives exactly one external match; match its two remaining vertices together.

The same argument works at i=1 or i=r because the neighboring terminal singletons are legal external partners. Every edge used belongs to the described clone graph. Thus each of the r distinct normalized matched pairs (A_i,x_i) repairs the same infeasible S. The size of the danger family is unbounded as a function of k=2.

The geometry of the obstruction: in the original Tutte barrier A={A_1,...,A_r}, a clone pair crossing the barrier places one new vertex inside A and one in a nontrivial odd component D_i. This simultaneously raises |A| by one and changes that odd component to even, erasing the deficiency-two gap. Many old matched pairs may be of this type, even when the number of boundary terminals is tiny. A direct transfer of the Mader marking argument therefore cannot rely on the number of repairing pair clones being O(k).

This counterexample does not preclude other reduction operations, use of tight-cut contractions before clone marking, or a different certificate for ordinary matching signatures. In fact the example itself has a trivial k=2 exact mimic (two isolated terminals), emphasizing the algorithm-specific nature of the obstacle.
