
# Deterministic linear exact minimum mean cycle in complete anti-Monge graphs

Private research, 26 Dec 2026. This strengthens prior randomized/nearlinear structured variants. Model: complete loopless directed graph on ordered vertices, O(1) finite real offdiagonal oracle, promise of a finite aligned ANTI-Monge completion (reverse inequality W(i,j)+W(k,l)>=W(i,l)+W(k,j) for i<k,j<l). No arbitrary independently permuted order, no sparse-mask claim.

## 1. A minimizing cycle has length <=3

Choose shortest cycle attaining optimum mean, relabel visited vertices 1..k. Its successor map pi is a single k-cycle. Any pair i<j with pi(i)<pi(j), nonadjacent in this cycle (pi(i)!=j and pi(j)!=i), can swap successors by anti-Monge. This does not increase combined weight, splits cycle into two legal shorter cycles, hence one has no larger mean. Contradiction. Thus every increasing pair is adjacent.

Let q=pi(1) >=2. For each image y>q its preimage j>1 forms increasing pair (1,j). Adjacency forces j=q (alternative pi(j)=1 impossible since image y>q), so at most one such image, q>=k-1.
If q=k, either pi(k)=1 gives a two-cycle, or r=pi(k)>1. Let h=pi^{-1}(1), h<k. Increasing pair (h,k) (1<r) forces pi(k)=h since pi(h)=1!=k, hence h=r. Then 1->k->r->1 is a 3-cycle.
If q=k-1, the sole higher image k must be pi(k-1). If pi(k)=1, cycle length3; otherwise r=pi(k)>1 and h=pi^{-1}(1)=r exactly as above. As this is one simple cycle containing 1,k-1,k, we have 1<r<k-1 and pi(r)=1. Then increasing pair (r,k-1) is nonadjacent (pi(r)=1, pi(k-1)=k), contradiction. This proves k<=3.

## 2. Maximal virtual diagonals and the unique exception

For interior j define
 d_j = min( W(j-1,j)+W(j,j+1)-W(j-1,j+1),
            W(j+1,j)+W(j,j-1)-W(j+1,j-1) ).
The adjacent anti-Monge inequalities with (j,j) in anti-diagonal give precisely these two upper bounds. Other adjacent inequalities involving (j,j) put it in the main diagonal, hence increasing that value never hurts. Existence of a finite completion implies replacing every interior diagonal by its own upper bound is legal simultaneously; anti-Monge over arbitrary rectangles follows by summing all adjacent 2x2 inequalities. Endpoints 1,n have no upper bound of this type; choose finite large values satisfying adjacent main-diagonal lower bounds after interior choices, e.g. max(0,W(1,2)+W(2,1)-d_2) at 1 and analogous at n. For n=2 can handle directly (only cycle length2), n=1 no cycles.

Compute min two-cycle mean mu2=min_{i!=j}(W(i,j)+W(j,i))/2, attaining pair. M=W+W^T is anti-Monge including virtual diagonals; reverse its column order to be Monge, full row minima via SMAWK. Selected minimizing columns (leftmost ties) nondecreasing over rows. Forbidden actual self column is n+1-i, strictly decreasing, so selected minima hit a self at MOST ONE row. Scan that one row's legal offdiagonal entries directly. All remaining row minima legal, hence exact mu2 in O(n) time and O(n) words. This avoids any anti-triangular partial-matrix complication.

Anti-Monge for rows i,j and columns i,j gives
 d_i+d_j >= W(i,j)+W(j,i) >= 2mu2.
Consequently at most ONE virtual diagonal d_j can be strictly less than mu2.

For a triple i<j<k, both cycle orientations have total at least W(i,k)+W(k,i)+d_j, by applying anti-Monge to W(i,j)+W(j,k) and the transpose counterpart. If d_j>=mu2, either triple mean>=mu2. Hence if no exceptional diagonal, mu2 is overall optimum; if exactly one exceptional interior j, only triples with that middle j can improve. For that j, minimize the two orientations over row i<j and col k>j:
 F(i,k)=W(i,j)+W(j,k)+W(k,i),
 G(i,k)=W(i,k)+W(k,j)+W(j,i).
Each is anti-Monge, since only the mixed term W(k,i) or W(i,k) plus row/column constants. Reverse columns and SMAWK for O(n) exact minima, compare their thirds to mu2. Endpoints cannot be middle so no need compute triples if exceptional endpoint. Store attaining short cycle.

Total deterministic O(n) comparison/arithmetic time and O(n) space. This is stronger than expected linear via random partitions, confined to anti-Monge complete graph. In particular if a given legal virtual completion has all diagonals nonnegative, no negative cycle exists iff all two-cycles nonnegative, and when negative cycle exists the minimum mean is attained by a two-cycle.

## 3. Dynamic row/column fee updates: adaptive exact result

Fix base matrix W and any finite legal virtual diagonal completion. On each update replace a row fee a_i or column fee b_i, so current W'(i,j)=W(i,j)+a_i+b_j remains anti-Monge automatically; its virtual d'_i=d_i+a_i+b_i. Let h_i=a_i+b_i (only this sum matters for closed cycles). Maintain mu2 under point changes of h. If mu2<=min_i d'_i, answer exactly mu2. If there is a unique exceptional middle j with d'_j<mu2, maintain its two fixed-middle triple matrices. Their entries are base anti-Monge matrices plus h_i+h_k+h_j. Thus each h update is one row or col fee change in these matrices (or a uniform shift if changing j). If unique exceptional vertex changes, rebuild two structures for new middle in O(n polylog n). If no exceptional vertex, can keep previous structures updated to avoid rebuilding on later return of same j. Track min d' and mu2 independently.

Here is a polylogarithmic dynamic matrix-minimum backend for ANY complete Monge or anti-Monge rectangle with row/column fee updates; uses known general dynamic closest pair reduction.

### Dynamic nearest-neighbor structure
For a fixed active subset of rows with arbitrary offsets, maintain balanced binary tree over row indices (sparse lazy nodes for empty index ranges). Each internal node with nonempty children stores the first column where right-child lower envelope becomes strictly preferable to left, ties left. In Monge orientation (reverse cols for anti), min left minus min right is nondecreasing across columns: compare attaining row from left at later column and right at earlier column and use Monge. Consequently this single integer crossover suffices. Query at a column by descending the tree to winning active row, O(log N) for fixed universe size N. Empty child goes to the other child. Additive column fee does not change row choice.

On inserting/deleting a row or replacing its fee, recompute at O(log N) ancestors, binary search crossover on column rank using two child queries per comparison, O(log² N) per changed node, O(log³ N) update. Symmetric structure for nearest active column to a fixed row: transpose and reverse as needed. Initial structure by inserting each element, O(m log³ N), space O(m log N) for m active points. Sparse allocation ensures no O(N) cost to create a small recursive subset structure.

### Generalized closest pair
Apply Eppstein 1995 / Chan SOSA 2020, *Dynamic Generalized Closest Pair: Revisiting Eppstein's Technique*, Theorem 1, https://tmc.web.engr.illinois.edu/dyn_cp.pdf . It explicitly allows arbitrary distance function d:X×Y->R, no metric assumptions, and dyadic recursive subsets with dynamic nearest-neighbor backend in both directions. Plug the previous structures (treat objects as physical row/column index plus fee, fee change deletion+insertion). Conservatively O(polylog N) amortized update (O(log^5 N) suffices), nearlinear space and construction, cached exact minimum pair and argmin. No infinity values needed for full rectangular submatrices.

For mu2 over i<j, pair matrix M_{ij}=W(i,j)+W(j,i)+h_i+h_j is anti-Monge. Partition upper triangle into full left-row/right-column rectangles for internal nodes of a fixed balanced rank tree. Each pair belongs exactly one rectangle, each vertex O(log n) memberships. Maintain each rectangle's generalized closest pair and a heap of minima; point update O(log n) structures, giving conservative O(log^6 n) amortized time, O(n polylog n) space/preprocessing. Query O(1).

For fixed exceptional j, its 3-cycle matrices are two full rectangles, direct backend no triangle decomposition needed. Thus maintaining exact mu over Q updates costs O~(Q+nK) including K rebuilds of the exceptional-middle structure, with nearlinear storage. Here K counts distinct actual switches (including first nonempty case; cache previous identity on no-exception periods). If virtual diagonals always nonnegative, dynamic negative cycle decision and attaining minimum negative mean need only min2, so O(polylog n) amortized update unconditionally. If exceptional identity stable, full exact minmean has polylog update. Worst-case arbitrary frequent identity switches give O(n polylog) per update; no unrestricted dynamic nearlinear total improvement claimed. There may be ways to specialize this classical closest-pair backend further, not investigated.

## 4. Related all-vertices cycle minimum
Independently for complete aligned Monge (not anti), assumed no negative cycle, every shortest nonempty closed walk through a prescribed vertex can be taken as a simple cycle of length <=3: any nonadjacent inverted successor swap splits off a nonempty cycle not containing that vertex, which has nonnegative weight and can be dropped, contradiction to minimum hops. The earlier Monge inversion argument bounds resulting minimum cycle length. This proof is for TOTAL cost (not local minimum mean, which may benefit from cheap external cycle).
All n vertex-specific minimum costs/witnesses in O(n log n): best pair through each via two Monge triangular minima; for triples i<j<k, fix each of the three roles in turn, both orientations. Feasible triples strictly ordered form a meet/join sublattice, and the componentwise smallest minimizing pair for each fixed role is nondecreasing across the fixed index. Apply midpoint plane-SMAWK from the earlier triple cycle proof, O(n log n) each role; take best by vertex. No negative cycle given or verify first. Does not assert O(n) all-vertices minima nor arbitrary local minimum mean.

