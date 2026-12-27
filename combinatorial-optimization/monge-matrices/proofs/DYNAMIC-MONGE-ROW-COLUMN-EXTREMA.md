# Dynamic global extrema of Monge matrices with row/column potentials

## Theorem

Given an m-by-n finite real Monge or anti-Monge matrix M supporting entry queries in time q (and any separate preprocessing/storage for those queries), maintain two active index sets of rows and columns with arbitrary real offsets a_i,b_j, and

   max_{active i,j} M(i,j)+a_i+b_j

(or min) under arbitrary offset changes and activations/deactivations. After possibly reversing one axis and/or negating values, use the anti-Monge/max orientation. There is a deterministic data structure with ~O(q (m+n)) initialization time beyond the entry oracle, ~O(m+n) additional space (in fact O((m+n)log(m+n)) for the envelope component), ~O(q) amortized update, and O(log(m+n)) result read (can cache heap minimum with constant-time read). More explicitly the nearest-neighbor oracle costs O((q+log N)log² N) or conservatively O((q+1)log³ N) per update, O(q+log N) query, N=m+n+2; Eppstein's reduction adds O(log² N) amortized factors, yielding O((q+1)log^5 N) update. The entry oracle is NOT required to store a dense matrix.

This is a direct combination of standard single-crossing envelopes and Eppstein's arbitrary binary-function dynamic closest-pair reduction, not a new generic closest-pair theorem. Primary source: David Eppstein, "Dynamic Euclidean minimum spanning trees and extrema of binary functions", Discrete & Computational Geometry 13 (1995), 111--122, https://doi.org/10.1007/BF02574030 , freely readable https://ics.uci.edu/~eppstein/pubs/Epp-DCG-95.pdf , Theorem 1 and Section 5. The later simpler generalization is "Dynamic Generalized Closest Pair: Revisiting Eppstein's Technique", SOSA 2020, DOI 10.1137/1.9781611976014.6. The envelope principle is standard in Monge submatrix search; see Kaplan--Mozes--Nussbaum--Sharir SODA 2012 and Gawrychowski--Mozes--Weimann ICALP 2014/ACM TALG 2020.

## 1. Dynamic one-sided nearest neighbor

Assume anti-Monge:
   M(i,j)+M(i',j') >= M(i,j')+M(i',j)  for i<i', j<j'.
For a row object (i,a_i), define f_i(j)=M(i,j)+a_i. For ordered row groups L entirely before R, define f_L=max_{i in L} f_i, f_R likewise. Then f_R(j)-f_L(j) is nondecreasing in j when both groups nonempty. Indeed for j<j', take k maximizing R at j and i maximizing L at j'. Use
   f_R(j)-f_L(j) <= f_k(j)-f_i(j)
                    <= f_k(j')-f_i(j')
                    <= f_R(j')-f_L(j').
The middle follows anti-Monge. Therefore the merged upper envelope uses f_L on a prefix and f_R on a suffix (choose row index tie rule consistently, e.g. smaller row wins ties). Every row's winning interval in any group's envelope is contiguous; index of winner nondecreasing with j.

Maintain a sparse balanced segment tree over fixed row order with only active rows. Each tree node stores its upper envelope over all fixed column indices as a persistent balanced rope of winning row intervals. Point evaluation finds its winning index in O(log N), then one entry query to get true value. A merge of child envelopes requires binary search for first column where right envelope strictly exceeds left, O(log N) evaluations per merge, and splices left prefix and right suffix at that cut in O(log N) rope work. Empty child uses other directly. Changing row offset / activating row / deleting row updates O(log N) ancestors and recomputes each merge, so O((q+log N) log² N) update (we may state conservative (q+1)log³). Query column j and external value b costs O(log N+q) to find row maximizing f_i(j), then add b. The query returns witness row.

Each node envelope has at most number of active descendant rows pieces. Summed over tree nodes O(k log N) pieces if k active rows; sparse tree storage same order. Persistent splicing shares untouched fragments; even fully materializing active envelopes would have O(k log N) total pieces, so with reference-counted rope nodes and discarding obsolete roots memory stays O(k log N), aside from polylog transient update scratch. One need never allocate all m rows in a subset instance. If implementation permits duplicate row-index objects with different offsets, use max heap of offsets per index, since max dominates in every column, with witness object ID.

Symmetrically maintain column envelopes for functions M(i,j)+b_j over row query index. The anti-Monge transpose satisfies same inequality, so all bounds also hold.

## 2. Reduce global two-sided extrema to dynamic closest pair

Treat each active row-offset object as red (i,a) and each column-offset object as blue (j,b), fixed binary cost
   d((i,a),(j,b)) = -(M(i,j)+a+b).
This is an arbitrary binary function, not necessarily nonnegative or a metric. For a query red object nearest blue minimizes d, exactly column-envelope query (a is constant). For blue query use row envelope (b constant). Updates are insert/delete objects in their fixed index, with new offset represented by a new object. The one-sided oracle above meets Eppstein Theorem 1 hypotheses (monotonic polylog time, fixed dimensions).

Eppstein maintains bichromatic closest pair with amortized insertion O(T(N)log N), deletion O(T(N)log² N), plus O(N) auxiliary space beyond one nearest-neighbor structure; Section 5 explicitly permits arbitrary binary functions and negation for maximum. Here we supply two color-specific nearest-neighbor structures with total O(N log N) storage. The theorem's ordered nearest-neighbor paths temporarily remove objects to query among unchosen elements and then restore; our structure supports these arbitrary active-set changes. Thus all deletion, offset edits, activation/deactivation work within advertised polylog. The closest pair value is negative of desired maximum and witnesses give row/col. As usual process delete+insert atomically for an offset edit. Empty row or column set gives infeasible -infinity.

The result does not attempt to explicitly update all affected row/column envelope pieces of the two-sided maximum. Generic closest-pair reduction is what makes simultaneous arbitrary row and column changes easy.

## 3. Single-entry base matrix changes preserving Monge

Suppose the entry oracle supports editing one base M(i,j), and the matrix remains anti-Monge after the edit. Temporarily delete row object(s) at index i and column object(s) at j from the closest-pair structure (if active). Then modify the base entry. Among remaining objects all binary costs are unchanged; moreover the row-envelope structure excludes i so its functions at EVERY column query index are unchanged, and the column-envelope structure excludes j so its functions at EVERY row query index are unchanged. Reinsert the saved objects (if active) with their offsets. All maintained data is correct and the operation is polylog plus base edit. This proof does not require rebuilding all envelopes or a certified unchanged active closest pair.

Important limitation: a whole row change is different. Deleting only that row from active objects leaves symmetric column envelopes defined on a domain that includes the deleted row and whose values might now all change there. Likewise a quadrant addition (one density/core update) changes many binary costs among remaining objects. Neither directly transfers through the fixed-function Eppstein theorem. One-sided envelope oracle for a quadrant-add can itself be updated with O(log N) straddling row-tree nodes (groups wholly in affected suffix receive common shift on suffix columns, hence their winning labels unchanged), but this does NOT establish fast global two-sided extrema after arbitrary quadrant updates.

## 4. Restricted dynamic weight updates in fixed antichain-layer 2D dominance posets

As an application, assume a fixed point set partitioned into h ordered antichain layers, with any increasing chain taking at most one point from each in this order (e.g. rank layers from longest-chain lengths), and arbitrary weight changes restricted to AT MOST TWO specified antichain layers. All geometry and other layer weights fixed. For constant h, enumerate the <=2^h allowed layer subsequences, taking exactly one point from each selected layer. Between any two selected antichains, sort points by increasing x (and decreasing y, with strict tie convention). For each source index i, compatible destination indices form interval [l_i,r_i] (possibly empty), and both l_i and r_i nondecreasing in i. For strict dominance this follows from the x lower and y upper threshold scans; duplicate/coordinate ties can be assigned consistent orders within antichains.

Define a finite anti-Monge transition penalty
   M(i,j)= -K * (max(l_i-j,0)+max(j-r_i,0)).
Allowed edges get zero; invalid transitions have penalty at most -K. Source/destination weights are row/column offsets. The negative convex hinges are anti-Monge with monotone thresholds (verify adjacent mixed differences), and total nonzero mixed differences O(number of rows+columns), because threshold increments telescope; separately each threshold family contributes only O(cols) changes. Use K larger than total possible absolute vertex-weight sum given a known bound, so any feasible path dominates every infeasible path. Alternatively use lexicographic ordered pairs (negative violation count,true score), compare first component then true score. All operations of the envelope and Eppstein reduction require only comparison, addition and negation and work unchanged in a lex ordered group; core-sparse multiplication transfer needs its own arithmetic-model check. Empty transition interval has positive penalty for every j, as desired.

For one subsequence, absorb all fixed-weight layers into fixed max-plus products of transition matrices. Products of anti-Monge matrices remain anti-Monge under max-plus: for two crossing optimal middle witnesses, swap paths using one matrix's anti-Monge inequality depending on witness order. With both dynamic layers included, get a single fixed matrix between the two layer choices, plus static prefix/suffix scalar offsets and the two dynamic vertex offsets. Use global dynamic Monge extrema theorem above. If exactly one dynamic layer included, use static prefix/suffix scalar array and ordinary max heap; if none, fixed answer. Determine feasibility by penalty or lex leading component, take max across all subsequences and empty chain if allowed.

Static in-between products may be precomputed explicitly in polynomial time (so the polylog dynamic update claim does not rely on a sparse-core theorem). In finite bounded-weight variant, their O(n)-size condensed input cores permit using existing core-sparse Monge product algorithm (Gawrychowski--Gorbachev--Kociumaka ESA 2025, arXiv:2408.04613) and its entry oracle for nearlinear preprocessing when h fixed, subject to its core bound and model. Lex extension requires verifying comparison/add arithmetic-only operations; do not assert it if not checked. Crucially this only handles two dynamic layers / fixed geometry; arbitrary weight edits on three or more layers remain an open extension of this approach.

This is one application of the general dynamic extrema lemma; the lemma can also serve in static-transfer sensitivity and dynamic Monge matrix chain subroutines.
