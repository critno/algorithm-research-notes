# Fully dynamic shallow depth distribution for comparable planar boxes

## Theorem

For any fixed T≥0, maintain an arbitrary dynamic set of n axis-parallel rectangles with side lengths globally comparable in each coordinate: widths in [s_x,Λs_x], heights in [s_y,Λs_y], fixed s_x,s_y>0 and fixed Λ. We can deterministically maintain the exact continuous area of the regions of fixed depth 1,2,...,T, the area of their union, and the area of depth >T, with Õ((T+1)^4) amortized update time, Õ((T+1)^2 n) live space and preprocessing Õ((T+1)^4 n). The dimension is 2. A query for a particular stored level is O(1), and reporting the whole T-entry histogram takes O(T+1).

The same dynamic structure supports arbitrary weighted red point insertions/deletions/weight edits and computes the exact total red weight at each depth j=0,...,T and >T. With m live red records, space Õ((T+1)^2(n+m)), preprocessing Õ((T+1)^4(n+m)), blue and red edits Õ((T+1)^4) amortized. Signed red weights allowed. In particular every fixed T, or T=polylog(n+m), gives fully-online polylog update and nearlinear space for fixed T (polylog factors for T polylog). Arithmetic is over exact reals; symbolic coordinate cuts handle endpoints. The case T=0 recovers coverage/union weight.

The continuous histogram refers to positive depth levels on the entire plane; depth 0 outside all blue rectangles has infinite area and is not asked for. Red depth-0 weight is finite and included. We do not claim polylog for an arbitrary T=Θ(n), dynamic maximum depth, or unbounded rectangle scale ratios.

## Status and known technique

Agarwal, *An Improved Algorithm for Computing the Volume of the Union of Cubes*, SoCG 2010, Section 5 Lemma 5.1 (https://users.cs.duke.edu/~pankaj/publications/papers/improved-cube-vol.pdf) gives continuous-area query/update for corner squares and bars via super-edges; its main 3D sweep assumes size-preserving updates and prespecified coordinates. The T=0 continuous comparable-box result is a natural application of this known local geometry, not a claim of discovering polylog area from scratch. Our T=0 persistent-profile reconstruction with arbitrary dynamic weighted red point measures is made explicit in DYNAMIC-PLANAR-COMPARABLE-SQUARE-KLEE-POLYLOG.md.

The static all-depth problem for arbitrary boxes is studied in *Computing the depth distribution of a set of boxes*, TCS 883 (2021), DOI 10.1016/j.tcs.2021.06.007. Dynamic maximum-depth and union-measure problems are studied in SoCG 2025 and ICALP 2026 (e.g. DOI 10.4230/LIPIcs.ICALP.2026.34). They are distinct from maintaining the exact total weight/area at each fixed small depth. A focused literature search for dynamic shallow-depth histograms of unit/comparable squares did not find the local rank-profile extension below. This is a candidate new result, not an exhaustive novelty certification.

## 1. Convert shallow depth to a family of strips

Within a fixed coarse rectangular cell C, all clipped comparable blue rectangles are corner orthants as in the T=0 theorem: LL, LR, UL, UR according to x prefix/suffix and y prefix/suffix. Full coordinates are represented by sentinel thresholds in one chosen orientation. Put L=T+1.

For each x, list the y thresholds of ALL downward (y-prefix) active orthants, in nonincreasing order. Let F_j(x) be the j-th largest endpoint for j=1,...,L; missing rank is −infinity. Define F_0(x)=+infinity. For all upward (y-suffix) active orthants let U_l(x) be the l-th smallest endpoint for l=1,...,L; missing rank is +infinity. A red coordinate y's downward coverage count equals exactly j (for j≤T) iff
    F_{j+1}(x) < y ≤ F_j(x).
Its upward coverage count is at most t−j iff y<U_{t−j+1}(x). These include all equality cases: duplicate thresholds can make an exact-j interval empty; if a threshold equals y the relevant orthant covers y.

For any x subinterval K define
    W(f,u;K)=weight{x in K, f(x)<y<u(x)}
within C. Thus cumulative depth ≤t weight (0≤t≤T) in K is exactly
    H_{≤t}(K) = ∑_{j=0}^t
                  [W(F_{j+1}, U_{t−j+1}; K)
                   − W(F_j, U_{t−j+1}; K)].
Indeed the difference includes precisely F_{j+1}<y≤F_j and y<U_{t−j+1}, and disjoint exact-j downward-count slices are summed. W(F_0,u)=0. The identity holds pointwise, hence for arbitrary weighted red points and for continuous area. The desired exact depth j≤T is H_{≤j}−H_{≤j−1}, with H_{≤−1}=0; remaining depth>T weight is total − H_{≤T}. No signed-weight assumption in comparing thresholds; comparisons depend only on geometry.

## 2. Rank staircases for each orientation

In a primary-tree interval J of elementary horizontal slabs (cuts at current blue x endpoints), maintain not one but L threshold profiles per orientation:
- LL j-th largest endpoint among blockers assigned to slabs at or right of x: nonincreasing in x.
- LR j-th largest endpoint among blockers assigned to slabs at or left of x: nondecreasing.
- UL l-th smallest endpoint among blockers assigned to slabs at or right of x: nondecreasing.
- UR l-th smallest endpoint among blockers assigned to slabs at or left of x: nonincreasing.

Missing endpoint ranks have the same infinities as above. When ordering equal thresholds, use a fixed consistent comparison by family and within-family rank. Sentinels of missing ranks can be ordered arbitrarily among equal infinities; their numerical values are all correct. Each profile is stored as a persistent monotone threshold rope with rectangle weights A_f(K)=weight(y>f(x)) and B_u(K)=weight(y<u(x)) respectively. A leaf has local constant thresholds obtained from ordinary endpoint multisets (retrieve top/bottom L). No red-coordinate leaf insertion is needed: blue endpoint cuts partition the x coordinate, and red records locate their slab; old/new red weights handled by the same global range-sum tree.

### Rank-list merge lemma

When combining two child intervals, for each orientation exactly one child's rank list remains unchanged. The other child receives all blockers of the opposite child uniformly in x. This is the same propagation as T=0, except it merges two length-L lists of endpoints: the local rank values f_1(x),...,f_L(x) (or u_1,...,u_L) and the CONST top/bottom L endpoint list c_1,...,c_L from the other child. Looking only at L extrema from each list is sufficient to determine the first L of their union; ties do not cause a loss because an omitted element is no more favorable than L retained elements of its own list.

For each local rank a and constant rank b, their relative ordering crosses at most once as x varies, since the local profile is monotone. A tie plateau is handled by the fixed source-priority tiebreak: the predicate local≥constant or local>constant is still monotone, choose the one corresponding to that tie rule. Find the crossing by one profile threshold search. The O(L²) cuts partition the affected child interval into O(L²) consecutive subintervals on which the complete interleaving order of the two sorted lists is fixed. Ties inside a source use rank order. At each subinterval use any elementary slab representative to determine the interleaving (merge length-L lists, or sort with each threshold evaluated by rope lookup). For each output rank j≤L, the new threshold throughout this subinterval is either one fixed local rank profile or one fixed constant.

Build each output profile by concatenating the subropes of the selected local rank profiles (clip in x) and the constant blocks. The other child's corresponding rank profile is concatenated unchanged. This proves an Õ(L³) merge cost for all ranks of one orientation, counting O(L²) intervals × L ranks and polylog rope/lookup operations. All output rank profiles remain ordered and monotone because they are actual order statistics of the suffix/prefix growing sets. The partition cuts can always be taken at elementary slab boundaries; a constant-threshold block may span many slabs, but threshold crossing never needs to cut between red x values inside a slab.

## 3. Pair rank strip ropes

At every primary node maintain strip ropes S_{a,b} for every pair of ranks a,b in [L] for the two SAME-monotonicity orientation pairs:
    decreasing LL_a and UR_b;
    increasing LR_a and UL_b.
Thus O(L²) strip ropes. A block either has two constant thresholds or is a virtual constant-lower or constant-upper block referencing a descendant's current monotone rank rope. The exact range evaluator is identical to T=0:
    W(c,u;K) = B_u(K∩{u>c}) − weight(y≤c on that interval),
    W(f,d;K) = A_f(K∩{f<d}) − weight(y≥d on that interval).
The relevant monotone cutoff is one interval, and one referenced profile query plus one ordinary rectangle query suffices. Splitting a virtual block at an x boundary produces two descriptors with exact totals; no full staircase expansion.

### Decreasing pair merge

On the left child the LL rank profiles change by the rank-list merge against the constants from right-child LL. All local UR rank profiles remain unchanged. For any desired output pair (a,b) and any subinterval from the O(L²) rank-list partition on the left child, its desired lower profile:
- equals a local LL rank a' throughout that interval: use exactly the clipped subrope of the existing child S_{a',b}; or
- equals a constant c throughout: use a virtual lower-constant block referencing child UR_b.

Concatenate all these pieces. On the right child the UR ranks change by rank-list merge against constants from left-child UR; LL ranks are unchanged. Analogously select an existing S_{a,b'} subrope or a virtual upper-constant block referencing LL_a. Concatenate the left and right strip outputs to get the exact new pair rope. No condition on crossings between the two selected same-direction profiles is needed.

### Increasing pair merge

Mirror left/right. In the left child UL ranks merge with constants from right-child UL while LR ranks are unchanged; in the right child LR ranks merge with constants from left-child LR while UL ranks are unchanged. Use existing rank-pair strip pieces or virtual constant blocks accordingly. The same proof applies.

There are O(L²) pair ropes and each uses O(L²) pieces per merge, so all pair merges cost Õ(L⁴) time per primary node. Leaves create constant-pair descriptors directly from their constant rank lists. Red weight update changes one primary slab, followed by O(log n) ancestor recomputations for all ranks and pairs. Blue endpoint cut insertion/deletion changes constant many slabs and O(log n) ancestors. This gives Õ(L⁴) amortized local edits including persistent rope reclamation.

### Reference lifetime and space

Exactly as T=0, every virtual strip block references a CURRENT F/U rank-profile root of a proper descendant primary node; fresh blocks point to a current child and inherited blocks come exclusively from current children. Recomputing changed primary ancestors bottom-up after a red delta and recomputing every node whose interval/children are changed in a rotation preserves this invariant. A block's span is contained in its referenced descendant's interval, and no superseded descendant root is retained as a formula merely because it once appeared. Structural sharing within current threshold ropes is harmless. Thus there is no unbounded historical-reference cache.

At a primary node with g leaves, each threshold or pair-strip rope has O(g) blocks because every permanent partition cut is an elementary slab boundary. Total profiles per node O(L²). Sum over primary nodes gives Õ(L²(b+1)) live space for a local collection of b orthants. Intermediate ranks/cuts can be processed pair-by-pair; deduplicate cuts at primary boundaries and avoid retaining all temporary pair-split versions, so peak working space stays within the same soft bound. Reference counts charge each immutable allocation's eventual disposal once. The global red range-sum index is shared, not duplicated per local profile.

## 4. Root interleaving of opposite orientations

At the root, the true F_j list combines LL ranks (nonincreasing) and LR ranks (nondecreasing), whereas U_l combines UL ranks (nondecreasing) and UR ranks (nonincreasing). For any two ranks from opposite directions, their comparison crosses at most once. Compute the O(L²) comparison cuts per pair of families by binary search on primary slab ranks with threshold lookup; every cut is again a slab boundary. Their combined partitions have O(L²) intervals. Throughout one such interval relative ordering of LL versus LR and UL versus UR is fixed, so each global F_j,U_l comes from one root orientation and one fixed local rank.

For a global pair W(F_j,U_l) on that interval:
* same monotonicity: use the root rank-pair strip rope's arbitrary x-interval aggregate;
* opposite monotonicity: f<u holds on one contiguous interval (prefix/suffix). Restrict to it and compute A_f+B_u−total via the individual threshold ropes and one rectangle count.

Thus each needed W on one interval costs polylog. Use the formula from Section 1 for every t≤T. There are O(L²) terms over all t on one subinterval, hence O(L⁴) pair evaluations over the entire root partition (or reuse identical local pairs). Total root evaluation Õ(L⁴). Cache all exact-depth weights 0,...,T and >T. A particular cached quantity is queried O(1), full vector O(L).

## 5. From local mixed orthants to comparable boxes

Use the immutable sparse coarse grid of the planar T=0 theorem. Each axis cell width ≤s_i; short cells fill a whole small gap and are flanked by long ones, so any rectangle coordinate interval of length ≤Λs_i meets O(Λ+1) cells. Allocate only on demand without floors; existing boxes have all their projections' intervals allocated at insertion (including closed endpoints), so no later new cell changes their recorded membership. Every clipped rectangle is a corner orthant because rectangle sides are at least s_i. Each blue update touches O((Λ+1)^2)=O(1) cells. Each red record belongs to at most one cell. New local structures start with one primary slab and evaluate only ordinary red range sums/area, without scanning already-present red points.

For each touched coarse product cache its local cumulative/exact depth weights. Since different coarse cells are disjoint, sum their positive-depth histogram entries to get global positive depth levels and residual >T. For red depth zero, subtract the sum of all positive levels including >T from total live red weight; this also counts red points outside instantiated cells. Continuous zero level outside the union is infinite, so no global zero-area output is requested. If a cell is empty of blue boxes its positive depths are zero; a historical cell can retain constant bookkeeping.

Reset immutable coarse grids after Θ(n_capacity) blue insertions or blue-population capacity factor change (hysteresis). Reconstruct by re-inserting the live boxes into an empty grid, querying the existing global red tree or ordinary area as needed. No red scan needed. Charge cost Õ(L⁴ n_capacity) and disposal to triggering blue edits. Live local structures have total capacity Õ(n), since each live box belongs to constant many products and historical empty cells are bounded by epoch insertion count. Thus the claimed Õ(L²(n+m)) space and Õ(L⁴) amortized edit time follow.

## 6. Caveats and additional concrete applications

This is a direct extension of the planar profile framework, not a higher-dimensional mixed-orthant signed-vertex theorem. It applies to globally comparable side lengths (e.g. unit squares) and fixed T. It provides exact area at positive shallow depths, and weighted discrete shallow-depth queries even under arbitrary red coordinate insertions/deletions. It may also answer whether the depth exceeds a supplied T *with positive area*, since residual >T area is nonnegative and finite, but closed boxes can have isolated higher-depth boundary points of zero area, so one must not equate this test to exact maximum depth over all points without additional symbolic boundary treatment. We leave arbitrary T=Θ(n) and arbitrary box scales open.
