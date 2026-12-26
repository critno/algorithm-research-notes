# Algebraic refinement: unit-weight chordal CVD in n^{omega-1+o(1)} I expected time

Research supplement, 26 December 2026. Applies to the unweighted theorem in proof-maximum-closure.md. The deterministic weighted theorem and simple O(I^2) unit-weight algorithm remain unchanged.

## Theorem

Given chordal G on n vertices with total maximal clique incidence count I<=n+m, exact unweighted Cluster Vertex Deletion can be solved by a Las Vegas algorithm in expected O(n^{omega-1+o(1)} I) arithmetic/word time, or O(min{I^2, n^{omega-1+o(1)}I}) by choosing the appropriate algorithm. On dense graphs the expected bound is n^{omega+1+o(1)}, about n^{3.372+o(1)} with current matrix multiplication. The algorithm outputs the actual retained cluster graph and complementary deletion set, not merely the optimum cardinality. The proof uses the look-ahead dynamic matrix rank algorithm of van den Brand, Nanongkai and Saranurak, FOCS 2019 (arXiv:1905.05067), instead of the ordinary online rank bound.

## Dynamic matrix model

In the main note, fix a maximal clique Q, q=|Q|. Original left vertex v becomes active at its home. Right node Z gains L_Z clones when L_Z becomes known. Each clone becomes a column whose q entries are independent random field elements on incident left rows and zero on all nonincident rows. These clone columns are never deleted. A separate identity column e_v is present exactly while left vertex v inactive; upon activation replace it by zero. The rank of the complete matrix minus the number of inactive left vertices gives the bipartite matching size on active left vertices, with high probability on all required states. This follows by projecting away the coordinate axes of inactive rows and applying generic rank to the remaining bipartite matrix. The same Schwartz–Zippel argument as the main note applies.

Throughout a trial prevent sum_Z L_Z from exceeding n. The correct sum equals the optimum retained cardinality <=n. Thus each Q has at most n clone additions and q identity deletions. Schedule these as individual column updates in the appropriate global clique-tree dynamic program; within a group use a fixed deterministic order.

## Two ordered streams supply sufficient look-ahead

The update stream for a Q is a merge of two monotone sequences:

1. The q identity columns are deleted in the fixed bottom-up home order, with a fixed tie order for vertices of the same home.
2. Each newly introduced clone occupies the next available slot in the clone-column array. Its entries are not known in advance.

The interleaving is unknown, because L_Z may depend on rank outputs from this and other Q. Nevertheless, from any current update index t the next h updates can touch only the next h entries of each stream; this is a candidate set of at most 2h columns. It satisfies the nested interval condition of Definition 6.3 in arXiv:1905.05067: if a future interval of operations is contained in an earlier prediction interval, then its candidate positions lie within the earlier prediction set. To check this directly, if d operations have occurred since the earlier prediction, each cursor can have advanced by at most d. For a remaining interval of length h'<=h-d, its last possible column in either stream is no later than the earlier cursor plus d+h'<=h.

The cited dynamic inverse algorithm allows such constant-accuracy, rather than exact, index prediction; Theorem 6.8 with full linear look-ahead gives O(N^{omega-1}) field operations per update for N-by-N matrices, after O(N^omega) preprocessing. Its rank reduction is adaptive but preserves constant-accuracy prediction by adding a constant number of operations per original update and modifying only indices within O(h) of the current rank-dependent cursor in the next O(h) operations, as explicitly shown in the proof of Theorem 6.1 and Appendix C.9. Thus it applies to our two ordered streams, even though their interleaving depends on earlier rank results. The future values of each updated column need not be known.

Prediction-set encodings are inexpensive: the next h slots of either stream are consecutive positions in fixed arrays, with empty portions after exhaustion, so their union can be listed in O(h) time whenever requested. Even explicitly giving the rank-ordered candidate insertion lists once per update costs O(N) per update, within O(N^{omega-1}) since omega>=2. We use the current rank output after each individual column update and need no additional inverse queries.

## Compress historical clone columns blockwise

Using a full n-column matrix per Q would give O(n^omega) time each. To obtain the incidence-sensitive bound, divide the Q update sequence into consecutive blocks of q operations. At the start of a block retain a column basis B of *all historical clone columns*, excluding identity columns. It contains at most q vectors of dimension q. Keep the q fixed identity slots (zero for already activated vertices), and at most q new clone slots for this block. Thus after padding, the matrix order N is at most 3q. The historical basis slots are never updated within the block. This representation preserves the span of all clone columns independently of identity columns. In particular the total matrix rank is preserved for every future deletion of any identity subset and every future addition of a clone vector.

The two monotone streams of Section 2 apply within the block, with predictions truncated at stream ends and the block horizon. Preprocessing the look-ahead algorithm and carrying out up to q updates take O(q^{omega+o(1)}) field operations. To obtain the next historical basis, compute a column basis of B together with all new clone columns of this block by standard fast Gaussian elimination, also O(q^{omega+o(1)}). This is performed over the same finite field as the generic rank evaluation; the preserved span is therefore exact over that field. Choose an arbitrary deterministic order for columns in the basis. The identity columns do not participate in this compression.

If a Q has fewer than q updates in some final block this only decreases its cost. Since it has at most n+q updates total, its time is

    O((1+(n+q)/q) q^{omega+o(1)})
      = O(n q^{omega-1+o(1)}).

All Q together use time

    sum_Q O(n |Q|^{omega-1+o(1)})
      <= O(n^{omega-1+o(1)} sum_Q |Q|)
      = O(n^{omega-1+o(1)} I).

Column generation costs O(q) per clone, using a membership array for each vertex and clique-tree node, or a q-length list of incidences for each Q and right node. This fits the bound (global O(n^2) incidence lookup initialization, or O(nI) list preprocessing). Per-stage control and global bottom-up recursion costs O(nI) or less. Storage need not be linear for this algebraic algorithm; the earlier deterministic algorithm has that stronger space guarantee.

## Las Vegas correctness and reconstruction

Retain all safeguards in the main proof. Choose a polynomial-size field so the probability that a determinant minor representing the generic rank vanishes in any matrix of the all-correct DP path is sufficiently small; the path of correct deficits and thresholds is fixed by the input. Dynamic-rank algorithm failure probability can likewise be made sufficiently small using its field/repetition parameters. Compression does not alter the evaluated span and introduces no generic-rank condition beyond those of the original clone matrices along the correct path. If a trial computes an impossible L value or exceeds the n-clone cap, restart.

After the DP, independently reconstruct retained components using static exact closure networks at at most one occurrence of each maximal clique. Check the solution is induced cluster and its weight equals sum_Z L_Z. Check every final clique network saturates all its source arcs under all computed L_Z; this proves |C|<=sum_{Z in union T_v,v in C} L_Z for every clique C, by Hall's inequality. Unions of clique subtrees for different retained components are disjoint, so this is an upper bound sum_Z L_Z for any solution. Therefore every accepted trial is optimal, even if an algebraic error happened earlier. Use deterministic exact flow for capacities bounded by n+1, so reconstruction and certification take n^{1+o(1)} I total (sum_Q I_Q<=nI). This is dominated by the rank runtime. The probability that a trial follows the correct path and passes all checks is at least a fixed positive constant; independent retries give the expected bound.

## Reference

van den Brand, Nanongkai, Saranurak, Dynamic Matrix Inverse: Improved Algorithms and Matching Conditional Lower Bounds, FOCS 2019, arXiv:1905.05067, Section 6, Definition 6.3, Theorems 6.1 and 6.8, and Appendix C rank reduction. https://arxiv.org/abs/1905.05067

The key additional observation here is the merge of two monotone column streams, so known-order one-sided update results extend to this specific active-left / growing-right problem with adaptive interleaving. The field basis compression is needed for the I-sensitive rather than just worst-case bound. No extension to arbitrary real vertex weights is claimed by this rank argument.
