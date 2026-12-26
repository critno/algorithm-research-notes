# Polynomial-parameter dynamic near-proper matching with a finite vertex-profit palette

## Theorem

Extend the polynomial randomized cardinality algorithm of DYNAMIC-NEAR-PROPER-INTERVAL-MATCHING-TUTTE.md to maximum total weight of matched vertices, for nonnegative real vertex weights drawn from a fixed known palette containing L distinct positive values (and zero is allowed). Arbitrary insert/delete/endpoint and palette-valued weight changes are supported. Under the same declared inversion-cover bound p, obtain

- update O(L(p+1)^3 log(N+2)) field operations plus ordinary comparisons/arithmetic on the palette and endpoint data;
- storage O(L(p+1)^2 N) field elements;
- preprocessing O(L(p+1)^3 N log(N+2));
- O(1) cached value query.

For an answer-only adaptive sequence of at most T operations, all answers are exact with probability >=1-delta over a field of odd characteristic size exceeding (N+1)L(T+1)/delta. The palette can consist of arbitrary real nonnegative values, but is fixed: introducing entirely new threshold values would require building additional structures. L=0 is trivial. The theorem is not a polynomial dependence on p for arbitrary many distinct weights. The deterministic exponential-parameter companion covers arbitrary nonnegative real profits.

The reduction uses rectangular, rather than alternating, rank compression. The sparse band TWO graph from the sharper layer lemma preserves nonnegative vertex-weight matching exactly. Keep all exception-incident edges. Random variables are assigned independently to each current distance-one or distance-two proper pair, each proper vertex/exception-slot potential edge, and each exception-slot pair, in the same discipline as the cardinality proof; O(1) pair keys change upon each proper leaf edit because the band is constant. The same actual random Tutte matrix is used in all L structures. Independence is required across actual edges, not across threshold structures.

## 1. The row rank characterization

Let T be the generic Tutte matrix of any graph over a field of odd characteristic with independent formal edge variables. For subset S of vertices define R(S) as the maximum number of S vertices that can be simultaneously saturated by a matching of the full graph. Then

 R(S) = rank T[S,V].

Proof of upper bound. A nonzero r-by-r minor of the displayed row submatrix uses row labels A subset S and column labels B subset V. Consider nonzero Leibniz determinant terms, each encoding a bijection from A to B along graph edges, hence a directed collection of paths and cycles: outdegree one on A, indegree one on B, otherwise zero. Odd directed cycles have length at least three. Terms containing any odd cycle cancel in pairs by reversing a canonically chosen odd cycle (e.g. whose smallest label is minimum). Reversal preserves its vertex set and all other components, so the operation is a fixed-point-free involution. The permutation determinant sign is unchanged: replacing a directed cycle permutation by its inverse changes the permutation by an even permutation (a square). The product of skew matrix entries changes sign because the cycle length is odd. All such terms cancel. Since the determinant is nonzero, there must be a surviving term with no odd directed cycle. From each even cycle choose alternating matching edges (in a 2-cycle this is its single unordered edge). From a directed path v_0->...->v_l, exactly v_0,...,v_{l-1} are its row labels. Pair (v_0,v_1),(v_2,v_3),...; if l even, leave v_l unmatched, and if l odd, pair all vertices. In both cases cover every row label of the path. Combining component matchings saturates all A, so r<=R(S).

Proof of lower bound. Pick a matching saturating r distinct S labels A, let B be their matched partners. B has r distinct labels. The r-by-r submatrix T[A,B] has a determinant term assigning each row to its actual matched partner. Its monomial uses one variable per corresponding matching edge (two copies if both endpoints are in A). This monomial arises from no other permutation, since each row is incident to exactly one of these matching edges. Hence coefficient is nonzero and rank>=r. This proves equality. It also shows the family of synchronously matchable vertex subsets is represented by the row linear matroid of the generic Tutte matrix.

For an actual randomly specialized Tutte matrix, row rank cannot exceed the generic value, and it equals that value with probability >=1-N/|F|, by Schwartz-Zippel on a witnessing nonzero minor of degree <=N.

## 2. Weighted optimum from palette thresholds

Write 0=w_0<w_1<...<w_L for the positive palette sequence with leading zero. Define S_j={v:weight(v)>=w_j}. For any matching M, its total matched vertex weight is

 sum_j (w_j-w_{j-1}) |S_j intersect matched(M)|

by telescoping each vertex's weight. Every summand count is at most R(S_j), giving upper bound

 W* <= sum_j (w_j-w_{j-1}) rank T[S_j,V].

Equality follows by ordinary greedy basis of the row linear matroid: process rows in decreasing vertex weight and add a row iff independent of previously chosen rows. For every threshold S_j, the set chosen from it is a basis of the row span on S_j (a maximal independent set among that prefix). Its size is rank T[S_j,V]. The final independent vertex set is simultaneously matchable by the row-rank characterization. A matching saturating it has total nonnegative weight at least the sum of its weights, which equals the displayed upper bound. Hence equality. No matching extraction is necessary for the value formula. Treat zero weight rows as optional; they contribute no objective.

By the band-two lemma, the sparse near-proper graph has an optimum of the full graph for every nonnegative weight assignment, hence it suffices to use its T in this identity. The proof does not require every arbitrary edge-weight objective to be preserved.

## 3. Rectangular context-stable rank reduction

For threshold j, the true local extended matrix for segment S is a ROW-RESTRICTED version of the extended alternating matrix in the cardinality proof. Keep proper rows only for vertices whose profit >=w_j, all proper columns, and both conceptual exception row variants and both conceptual exception column variants (actual and full) regardless of slot weights. No conceptual-conceptual entries initially. Thus each segment has potentially different row and column index sets. Proper boundaries are first/last two vertices, retaining their columns and their rows if present. Conceptual row and column labels remain boundary. All exterior attachments enter only these boundary rows/columns.

General rectangular lemma: Let matrix A have internal rows I_r, boundary rows J_r, internal columns I_c, boundary columns J_c. Its rank under arbitrary subsequent maps on the boundary row/column spaces (separately and possibly singular/rectangular), and any outside attachments only through boundary rows/columns, equals rho plus the rank of a summary keeping the same boundary labels and at most |J_c| private internal rows and |J_r| private internal columns.

Proof. Pivot any nonzero entry in the internal-row/internal-column block, using ordinary rectangular elimination. After permuting, write [a D; E F] with a nonzero scalar pivot. Rank is 1 + rank(F-E a^{-1} D). The pivot row/column has no outside attachments, and any boundary row or column map commutes with the Schur formula by multiplication on the respective side. Record pivot contribution +1 and continue until the internal×internal block is zero. The matrix then has form

 [ 0 R ]
 [ C D ].

Internal rows of R can be reduced by invertible internal row operations to an independent row basis plus zeros, keeping <=|J_c|. Internal columns of C can be reduced by independent invertible internal column operations to an independent column basis plus zeros, keeping <=|J_r|. These two operations do not interfere because the internal×internal block is zero. Delete zero internal rows/columns. They have no exterior attachments and remain zero under any later boundary row/column map. Therefore the resulting summary and rho satisfy the universal gluing and transformation property. Reducing an O(p+1)-size matrix uses O((p+1)^3) field ops.

The rectangular reduction does not need to preserve any skew symmetry. Rank offsets need not be even because selected-row rank counts arbitrary saturable subsets, not twice cardinality.

## 4. Lazy range updates and root rank, threshold by threshold

Merge child threshold summaries by identifying conceptual row labels and separately conceptual column labels; keep child private indices distinct, sum all entries on shared-label pairs. Add cross-band proper edges between children: put each oriented entry only if its proper row is present, always retaining the destination proper column. Use the fixed random value from the common current band-pair dictionary. Child elimination operations are valid when glued since no child internal row/column connects to exterior except through boundary. Add child offsets. Retain parent's proper boundaries and conceptual rows/columns, and compress all newly internal rows/columns via the rectangular lemma. O((p+1)^3) per merge. This reproduces the actual threshold submatrix's rank under any future boundary maps.

For a whole-segment assignment of one slot's actual adjacency bit, replace its actual conceptual row by its full row (or zero) and independently its actual conceptual column by its full column (or zero). This is a pair of boundary maps on the original local matrix, also valid when some proper rows are absent. Apply to reduced matrix with offset unchanged; doing both maps by left/right multiplication, or copying rows and columns sequentially from preserved full variants, yields exactly the transformed intersection entry. A previously discarded row/column remains zero. Preserve full variants forever. Lazy tag pushes, partial updates, and child remerges work identically to the cardinality proof, and preserve all potential random edge values. A proper weight change removes/inserts its row at leaf for each affected threshold; it never deletes its column or its stored full random vector. Thus adjacency random values do not change merely from a weight update.

At root, discard full conceptual columns and inactive actual columns; keep all active actual columns. Discard full conceptual rows, inactive actual rows, and the actual rows whose active vertex weight is below threshold; keep all other actual rows. This is a rectangular principal row/column selection, allowed by universal boundary property. Add actual exception-exception entries for the retained exception row labels and all active exception column labels. Compute remaining rank and add rho_root, giving rank of the actual Tutte row submatrix on S_j for the common sparse graph. No divide-by-two here.

Run L threshold summaries in parallel, using the same backbone partition and active slot weights, the same band pair variables, and the same proper-slot full vectors. Each update causes the same O(log(N+2)) structural/range nodes per threshold, plus proper row inclusion changes or new leaves as required; a slot weight change merely changes root actual row selection. Thus per-operation L factor. Evaluate all L root ranks, sum with fixed palette differences, and cache exact value. Correctness probability: on any fixed update path, for each threshold the generic rank minor degree <=N and actual edge variables independent, even across reuse of slots. Union bound over thresholds and operation results. An answer-adaptive path equals the true-answer fixed trajectory until its first error, giving the same probability argument as cardinality. Correlation across the L matrices is no problem.

## 5. Tests and limitations

A JavaScript field F_100003 simulation on 3,000 random general graphs up to 12 vertices, weights in {0,1,2,3,4}, compared threshold row-rank sum with exact exponential matching DP. Every value matched (no observed specialization failure); this is not a replacement for the algebraic probability bound. A separate 3,000 random rectangular matrices, including singular/zero internal blocks, tested the compression under independent random rectangular boundary row and column maps and arbitrary outside attachments over F_101. Every rank equality held. Prior cardinality proof tests the analogous lazy gluing and assignment pattern. No optimized implementation benchmark.

The palette may have arbitrary real levels but must be known and fixed; complexity depends on its number of positive levels. The generic Tutte row representation and weighted matroid greedy are standard algebraic facts (the characterization is proved explicitly above). The new aspect is integrating selected-row rank with the stable polynomial-size segment summaries and lazy exception-column/row replacement. For arbitrary many distinct weights, one would need a substantially stronger weighted rank-basis summary to avoid L factor; no such claim here.


