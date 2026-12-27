# Defect-adaptive exact weighted intersection of two graphic matroids

## Main theorem

Let G1,G2 be two explicitly represented graphic matroids on a common m-element set, both of rank r (or truncate to a requested common cardinality r). Let w be arbitrary real element profits. Suppose w=w1+w2 is any supplied weight split, and B1,B2 are separately maximum-weight bases of M1 under w1 and M2 under w2. Define

    d = r - |B1 intersect B2|.

There is an exact strongly polynomial algorithm finding a maximum-profit common basis, or certifying that none exists, in O~((m+n)(1+d)) real evaluation/comparison and indexing operations; n counts nonisolated graph vertices. It needs at most d successful shortest augmenting-path searches, plus an optional final infeasibility test. It returns an exact Frank weight split at the optimum. The bound is independent of profit magnitudes. With no useful initial split the worst d can be r, and the theorem does NOT imply a universally subquadratic algorithm.

A standard application takes w1=w,w2=0, lets B1 be a maximum-weight basis in the first matroid, and computes B2 by greedy with all elements of B1 first. Then d=r-rank_M2(B1) is simply the rank defect of the unconstrained optimum when regarded in the second matroid. If B1 itself is valid in M2, d=0 and no improvement search is required.

A second application is exact reoptimization after t arbitrary element-weight edits, given an old optimal common basis and its weight split: O~((m+n)(1+t)) time. This includes decreasing, increasing, and signed new profits.

This note implements and warm-starts classical weighted independent-assignment/row-dictionary augmentation in explicit graphic representations. The row-price augmentation and backward pivot argument used below are the ones explicitly stated in Matoya 2026, *A Strongly Polynomial Las Vegas Algorithm for Weighted Linear Matroid Intersection over Arbitrary Fields*, Sections 3.1--3.2 (https://hexagonmath.org/pdf/2612.05444v1), building on Frank's weight splitting (1981) and older independent-assignment work. The new emphasis here is the deficiency parameter and sparse exchange structure. The ordinary integer weighted graphic intersection literature (Gabow and Xu 1989) already gives O~(m sqrt(r) log W) bounds; the theorem here is about arbitrary real weights and warm starts, not a claimed improvement to that general integer bound.

## 1. Two basis forests and partial matching

Index the rows on each side by r slots, each carrying the element label of its current basis. For a represented matroid and current basis B, the dictionary support (i,e) is nonzero exactly when replacing the basis element in slot i by e leaves a basis. In a graphic matroid this means the slot's tree edge lies on e's fundamental path, or (after truncation) that e joins two different components and hence any slot may be exchanged. If e itself is a current basis label, its support is just its own slot (the unit column).

Store a set I of labels matched on the two sides. Each matched label is a unit in one left and one right slot, and those slots are linked as mates. Other slots are called free. Let p_i, q_j be real row prices satisfying

    p_i + q_j >= w(e) whenever e has support in both row i and row j;
    equality for every matched label's two slots.                    (1)

Initially take the two separate maximum bases B1,B2, match their intersection I, and set p_i=w1(b1_i), q_j=w2(b2_j). Ordinary optimal basis exchange gives p_i>=w1(e) on left support and q_j>=w2(e) on right support, hence (1); matched equality follows from the split. No other condition is imposed on "free row prices." In particular, they need not have a common minimum floor initially. The free-row floor condition in Matoya Section 3.1 is needed for certificates of all intermediate cardinalities, NOT for the final full-basis certificate or the augmentation of (1).

Define the deficiency f=r-|I|. The aim is to augment the number of matched labels until f=0, preserving (1). This does not assert that the intermediate partial common set I is already an optimal set of its own size.

If no rank-r common basis exists, the method detects infeasibility via the absence of an augmenting path, as below.

## 2. Shortest augmentation and price update

Use a graph with a left-row vertex i, right-row vertex j, and a label-mediated arc i->j whenever e has both supports, with lexicographic length

    c(i,j,e) = (p_i+q_j-w(e), 1).

This is positive in the ordered group R x Z. A matched right slot j has a zero-length arc to its left mate. All free left rows are sources of distance (0,0). Seek a shortest path to any free right row, comparing real cost first and then number of triples.

If none exists, let U be the reached left rows and V the reached right rows. Every reached right row is matched, its mate is reached, and every reached left row is either a free source or a reached right mate (each matched left has no other type of incoming edge). Thus |U|=f+|V|. There is no support triple edge from U to right rows outside V. But a rank-r common basis would have nonzero determinant matchings to the slots of both dictionaries; composing these matchings gives a perfect bijection on the two row sets through supported triples, which would inject U into V, impossible for f>0. The same argument uses basis exchange/Hall in the abstract matroid formulation. This is an infeasibility certificate.

Otherwise let z be the shortest lex distance to a free right row. Cap every row distance at z (unreachable also gets z). Denote the left and right capped distances by d_i, d'_j. Update lifted row prices

    P_i = (p_i,0) + d_i - z,
    Q_j = (q_j,0) + z - d'_j.                                      (2)

Triangle inequalities with c>=0 give P_i+Q_j >= (w(e),-1) on every old supported triple, and equality on each predecessor triple of the shortest path. Matched linked rows have identical distances and their real-part equality is preserved.

Apply the path's triples backward from the free right slot, pivoting each named label into its two row slots and displacing the old matched label if present. Matoya Section 3.2 Lemma 3.2 proves exactly the required two invariants by the dictionary row operation: all new supported entries have a witness at no larger lifted price, and the earlier predecessor entries cannot cancel because their lex hop heights differ strictly. For completeness, the latter fact uses that if pivot (i,j,e) cancels an earlier left entry (u,f), both old entries (u,e) and (i,f) are nonzero. Their price inequalities together with tightness of paired predecessor triples imply P_i=P_u and thus equal second components of the corresponding Q rows, impossible for distinct predecessor stages. The analogous right argument is symmetric. Therefore every backwards pivot is legal, matched columns remain units, and the number of matched labels increases by exactly one. Keep real parts of P,Q for the next iteration; (1) holds for the new dictionaries. The free-row floors are irrelevant to these two pivot statements and were used in the source only to additionally support intermediate-cardinality objectives.

For graphic matroids no numerical pivot matrix is computed: the conceptual row operations are certified by the lemma, and the actual basis-label assignment simply swaps the labels in the indicated slots. Thus one can apply the whole returned predecessor path in O(r) row-record operations; reconstruct the two new basis forests for the next search.

After at most d successful searches, f=0 and the matched labels form a common basis I. Every slot's selected label is matched and unit, so for each ground element e choose

    w1'(e)=min p_i over its left support,  w2'(e)=w(e)-w1'(e).

For a loop in one matroid, assign its split so the other matroid's exchange inequalities hold (e.g. if left support is empty and right nonempty choose w1'=w-min q; if right support is empty and left nonempty choose w1'=min p; if both empty choose any). For nonloops, (1) implies w1'(e)<=p_i on every left supporting row and w2'(e)<=q_j on every right supporting row. On each selected matched label these are equalities by unit support. Therefore I separately maximizes w1',w2' in the two matroids. Summing the inequalities certifies that I globally maximizes w. This yields the desired exact split.

## 3. Sparse shortest-path implementation

A support triple may form a dense complete product of left and right fundamental-path rows. We never list triples.

For a label e with nonempty left support let a_e=min_{i supporting e} p_i. Use one label vertex e. The left half-arc i->e has length (p_i-a_e,0), and the right half-arc e->j has length (a_e+q_j-w(e),1). Both are nonnegative lex keys by (1), and their sum exactly equals the desired triple (including its one-hop secondary component). Labels with empty support on a side need not be used.

Compress these support arcs with static path blocks in the two current basis forests.

Left: each tree-edge row enters its leaf block. For a path block B write mu_B=min_{i in B} p_i. Create increasing-block arcs from child to parent of length (mu_child-mu_parent,0). The row leaf has min p_i and a zero entrance. For each canonical block B of e's fundamental path put B->e of length (mu_B-a_e,0), nonnegative since the whole block supports e. Any leaf-to-label path exists precisely for a legal left support, with the desired length p_i-a_e.

Right: for block B put nu_B=min_{j in B} q_j. From label e to each canonical block B of its right fundamental path use length (a_e+nu_B-w(e),1), nonnegative by (1). Descend the block DAG with weight (nu_child-nu_parent,0); exit at right row leaves. This exactly encodes the right half-arc to each legal supporting row.

Universal support in a truncated matroid uses a full-basis block with min over all rows; no paths through block gadgets connect arbitrary labels other than the specified exchange triples. Non-tree path membership, loops and parallel edges are handled by the ordinary fundamental-path construction. The matched right-to-left links and free source arcs are explicit.

With straightforward heavy-light decomposition and segment-tree blocks the resulting explicit graph has O(m log^2(n+2)+n) size and is built in that time (up to the same polylog factors for mins). Lex Dijkstra solves one augmentation in O((m+n) polylog(n+2)). Standard static Alon--Schieber tree path semigroup blocks could replace the heavy-light decomposition with fewer logarithms; a nonnegative SSSP sub-sorting implementation can also be used (the proof uses only ordered additive keys and comparisons). These are optional engineering/theoretical refinements, not needed for the asserted soft-O bound.

To recover the path, contract each row->label and label->row block segment in its predecessor path, obtaining exact supported triples of the proper lex length. (The label vertex may be shared between possible paths, which is correct since the cost factors through it.) Repricing uses row distances only. Store p_i,q_j on the slots, update their real values by (2), and apply the backward assignment of labels. The next static forest/block construction uses the new actual bases. At full overlap, the final split can be read out using one path-min scan per edge in each side.

The initialization of two separate maximum forests can use ordinary greedy sorting + DSU within O((m+n) log(m+2)), and any given warm basis pair avoids this. Every successful search reduces f by one; there are at most d, and one possible final infeasibility search. This proves the total.

## 4. Useful choices of initial split

### 4.1 Rank-defect adaptive exact optimizer

Take w1=w, w2=0. Compute B1 as an unconstrained maximum-weight basis of M1. In M2, greedily choose as many B1 elements as possible, then extend to a basis using other elements. This B2 is trivially w2-maximal and |B1 intersect B2|=rank_M2(B1). The theorem gives exact optimization in terms of this readily computed deficiency r-rank_M2(B1).

For comparison, if the two linear representations have been normalized in a common coordinate chart and their difference has rank at most t, every full-rank column subset of the first has rank at least r-t in the second (rank perturbation inequality). Thus the same theorem applies with d<=t. In the graphic case such a rank condition can be viewed over GF(2); it is an optional structural bound, not needed to run the algorithm.

### 4.2 Arbitrary batch of t profit edits

Suppose a common basis B_old is optimal for w_old and its exact split w1_old,w2_old is supplied. A batch changes only t ground-element profits and yields w_new. Take

    w1_new = w1_old + (w_new-w_old),   w2_new=w2_old.

B_old remains a maximum basis of M2 under w2_new. Compute a maximum basis B1 of M1 under w1_new that maximizes its overlap with B_old among ties (greedy comparing pairs (w1_new(e), [e in B_old])). Then |B1 intersect B_old|>=r-t:

**One-coordinate sensitivity proof.** For any matroid maximum basis B of a weight vector, changing only the weight of element e admits a new maximum basis differing from B by at most one exchange. The only nontrivial cases are increasing an outside element or decreasing an inside element. For the decrease case, take any new optimum T not containing e. Strong symmetric basis exchange gives f in T\B with B-e+f and T-f+e both bases. Old optimality against T-f+e implies w_old(B-e+f)>=w_old(T); as neither B-e+f nor T contains e their new scores retain this inequality, so the one-exchange basis is new-optimal. For increase of an outside e, interchange roles of e/f using symmetric exchange between T containing e and B; the same old-optimality inequality w_old(B-f+e)>=w_old(T) holds after adding the common increase on e. If the new optimum retains the old status of e, B is already optimal among that status and may be chosen. This proves the lemma. Applying it t times exhibits a new maximum basis at distance at most t exchanges from B_old. The overlap-maximizing greedy choice is at least this close.

Start the defect-adaptive algorithm with these two bases B1 and B2=B_old. This returns the exact new optimal common basis and split in O~((m+n)(1+t)) time, for arbitrary signs, arbitrary magnitudes and arbitrary simultaneous edits. The result also applies to a specified fixed-size or padded unrestricted-size common independent problem, using truncation/dummy edges as in the negative-cycle legalization note. If the old split is absent, it can be recovered by the almost-linear verification/split theorem there, conditional on the cited HLLZ preprint.

## 5. Open direction

A useful weight split with small overlap defect is enough for fast exact optimization. However computing such a split for an arbitrary instance may be as hard as the original problem. An approximate dual with tiny absolute or relative objective gap does NOT necessarily force small defect: many elements can have arbitrarily small positive violations. Matoya's general real-weight reduction uses generic mixed-column projections of external pairs (Section 5.3), which destroy the direct graphic/cographic structure. The present warm-start theorem and sparse search implementation do not remove that projection obstacle. A batch weight-class algorithm preserving sparse graph minors and controlling the sum of overlap deficiencies across adaptive scales remains open here.
