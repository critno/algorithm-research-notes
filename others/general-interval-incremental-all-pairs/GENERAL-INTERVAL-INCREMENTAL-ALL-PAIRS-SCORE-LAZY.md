# Incremental all-pairs edge connectivity in arbitrary interval graphs via lazy score minima

## Main theorem

Given an insertion-only sequence of N closed intervals (arbitrary nesting, duplicates, equal endpoints, point intervals), interpret the current undirected intersection graph with unit edge capacities. Also given Q queries, each naming two distinct intervals already inserted at that time, return the exact local edge connectivity, i.e. the minimum s-t edge cut capacity. There is a deterministic algorithm using

    O((N^{5/3} + Q N^{1/3}) polylog(N+2)) total time,
    O(N log(N+2)) words plus the input/output, or O(N log(N+2)+Q) if all queries are retained.

No explicit intersection edges are generated. The algorithm requires the list of insertion endpoints in advance to rank/compress them; **it is an offline-coordinate, chronologically processed oracle**, not a claim of fully online unknown endpoints. Query pairs themselves can be adaptive once insertion coordinates are registered. Comparison of arbitrary real endpoints suffices; all subsequent scores/capacities are integers of polynomial magnitude. This is a genuinely subquadratic total bound when Q=O(N), not polylog updates. The prior proper-interval all-pair theorem is stronger and separate.

A tunable bound for integers B,T≥1, K=ceil(2N/B) is

    O((N(B+K+T) + (Q+N^2/T)K + K^2) polylog(N+2)),

with O(N log(N+2)+K^2) structure space. Choose B=T=ceil(N^{2/3}), K=O(N^{1/3}).

## 1. Static score formula

We use the previously proved exact all-pairs score formula for unit incomparability graphs (ALL-PAIRS-SCORE-MINCUT-ORACLE.md). An interval graph is the incomparability graph of the strict interval order u<v iff end(u)<start(v). At current size n define

    p_v = number of active finishes strictly before start(v),
    R_v = number of active starts at or before finish(v),
    d_v = R_v-p_v-1,
    x_v = p_v+R_v.

Thus d_v is the degree, x_v=n+p_v-q_v with q_v strict successors. Both obtainable from endpoint rank counts; 1<=x_v<=2n-1. Let

    h(z)=z^2+sum_v min(0,x_v-2z), z=0,...,n.

For any distinct terminals s,t set a=min(x_s,x_t), b=max(x_s,x_t), D=min(d_s,d_t). The static theorem asserts

    lambda(s,t)=min(D, min_{0<=z<=n} [h(z)+dist(2z,[a,b])]).

We recall the key nonnegativity fact: for subset S of size r, put H(S)=sum_{v in S}x_v-r^2. The score theorem's counting identity says H(S)=cut(S)+2 inv(S), where inv is the number of poset inversions across S (outside predecessor, inside successor). Hence H>=0. The identity h(z)=min_S[H(S)+(r-z)^2] proves h>=0. To explain the static formula, the preceding theorem shows a min s-t cut either is bounded by a terminal degree or has an ideal representative, so minimizing the surrogate H over separating S and capping by D is exact. Minimizing tangent H+(r-z)^2 by independently selecting negative coefficients x_v-2z, and imposing the two terminal pins, costs precisely dist(2z,[a,b]); the orientation with smaller score selected is never worse. Minimizing over z proves the formula. We rely on that structural ideal theorem, not on a false common-prefix claim for general interval graphs.

For contrast, intervals A=[10,13], B=[5,11], C=[2,7], D=[10,11], E=[12,14] have edges AB,BC,AD,BD,AE. Terminals A,B both degree3, but edge connectivity2. There is no common start/finish prefix gap strictly between their start ranks. Thus the global common-gap formula with terminal degrees would incorrectly give3. The score formula is needed.

## 2. A monotone copy operation for h

Insert J=[a_J,b_J]. Let X=x_J denote its score in the **new** graph. In the old graph compute p_J=#old finishes<a_J and R_J^old=#old starts<=b_J, so X=p_J+R_J^old+1. Each old vertex v has an old score x_v and increment

    delta_v = 0 if end(v)<a_J,
                2 if start(v)>b_J,
                1 otherwise.

This follows directly from the two endpoint rank counts. Moreover sum_v(2-delta_v)=X-1: each old interval entirely left contributes 2 to the sum, each overlap contributes 1, and each entirely right contributes 0. This includes the endpoint-touch and duplicate cases.

Let k=floor(X/2), so 0<=k<=n for old n. Map **new** z to old index z for z<=k, to old index z-1 for z>=k+1. This copies old cell k once, and shifts the right sequence by one. All new h values are the corresponding old h plus a nonnegative increment, as proved next.

For the left part 2z<=X, new vertex has zero hinge contribution. For an old vertex, change in the hinge min(0,x_v-2z) equals min(delta_v,max(0,2z-x_v)). Thus

    A_L(z) = sum_{end(v)>=a_J} 1[x_v+1<=2z]
           + sum_{start(v)>b_J} 1[x_v+2<=2z] >=0.

This is a monotone nondecreasing integer ramp in z, with plateaus. The two sums are not disjoint; an entirely-right interval intentionally contributes two unit events.

For the right part 2z>X, compare old h(z-1) and new h(z). Put q_v=2-delta_v and y_v=x_v-2z+2. The identity

    min(0,y_v-q_v)-min(0,y_v) = -q_v+min(q_v,max(0,y_v))

and z^2-(z-1)^2+X-2z=X-1=sum q_v give

    A_R(z) = sum_v min(q_v,max(0,x_v-2z+2))
           = sum_{start(v)<=b_J} 1[x_v+1>=2z]
             + sum_{end(v)<a_J} 1[x_v>=2z] >=0.

It is monotone nonincreasing. The split convention works for both even and odd X: at even equality put z=k on the left, and the right starts k+1. Every old cell persists exactly once, except k persists twice. No negative changes after this mapping.

## 3. Lazy lower bounds with quantized errors

Fix threshold T>=1. Maintain a dynamic sequence of lower-bound values L(z)<=h(z), initially one cell L(0)=h(0)=0. At each insertion duplicate cell k (the right copy inherits old lower bound), shift right ranks by one. On the two new subranges, add the **exact** increment A whenever A<T, and add 0 wherever A>=T. This is always a lower bound. Inductively at each active cell the residual h-L is either 0 or >=T: exact additions preserve the old residual, omitting a positive large increment makes the residual at least T, and duplication copies the old residual before adding. Point corrections to exact h reset residual to zero.

How to compute and apply small increments efficiently: for A_L collect the T smallest scores from the end>=a_J subset and the T smallest from the start>b_J subset, add 1 and 2 to these lists respectively, and merge to get the first T unit thresholds (or all if fewer). Because adding a constant preserves sorted order, the first T from each suffice for the first T from their multiset union, including multiplicities. If there are T or more thresholds, let theta be the Tth smallest. The small-increment region is exactly 2z<theta; for each collected event x, add one on z>=ceil(x/2) restricted to 2z<theta and the left-part range. If there are fewer, use the whole left part. Ties at theta correctly fall in the omitted region because A>=T. At most T range additions.

Similarly collect T largest scores in the start<=b_J subset (threshold x+1) and T largest in the end<a_J subset (threshold x), merge descending. If T or more thresholds with Tth largest theta, small region is 2z>theta; each collected threshold x adds one for z<=floor(x/2), restricted to that small region and right part. No need to know increments anywhere else. These computations use the old scores before inserting J.

Maintain L by an ordinary balanced implicit sequence tree (e.g. deterministic leaf AVL). Each node stores length and the minimum and argmin of L(z)+C*z for C in {-2,0,+2}, using **local** zero-based rank z within that node. Concatenating two children adds C*len(left) to the right objective. Lazy L+=d changes all three minima by d. Insertion of a copy at rank k+1 only changes ancestors, no explicit mass coordinate shifts required. Range addition, point correction, duplication and restricted minima all O(log N); for a query node add its global offset to convert objectives. Standard split/join or canonical-subtree range operations both work. No convex hull needed in this lower-bound tree.

## 4. Exact query through lower-bound search

For pair scores a<=b and cap D compute the minimum lower-bound expression L(z)+dist(2z,[a,b]) over all z. Use the three disjoint integer ranges

    z<=floor((a-1)/2): L(z)-2z+a;
    ceil(a/2)<=z<=floor(b/2): L(z);
    z>=floor(b/2)+1: L(z)+2z-b,

clipped to [0,n]. Ignore empty ranges. The tree returns the smallest lower bound ell and an attaining rank z0 in O(log N). If ell>=D, return D (the two degree cuts are feasible). Otherwise evaluate exact h(z0) using Section 6. If h(z0)=L(z0), return ell: the lower bound is attained and all other ranks' true objectives are >=ell. If h(z0)>L(z0), set that leaf value to exact h(z0) and repeat. The predicate ell<D ensures a cell is tested only while L(z0)<D<=N-1 (since distance nonnegative). All values L along an identity's lifetime are nondecreasing, including small increments and corrections. Each nonzero correction advances at least T by invariant, so each identity undergoes at most floor(N/T)+1 positive corrections; one final jump can leave L>N. There are only N+1 identities ever created (one fresh copied cell per insertion, all old cells persist), even if a stale identity is copied. Therefore at most O(N^2/T+N) positive corrections in the entire workload; Q queries each have at most one zero-residual evaluation because that returns immediately. This is independent of the chosen query terminals and their time order. It is not a bound on a single worst-case query.

## 5. Ranked endpoint grid: updates and storage

Rank all 2N endpoint occurrences by coordinate, with all starts before all finishes at an equal coordinate, and unique ID order within each type. Positions are distinct. Consequently a finish position is strictly less than a start position iff its coordinate is strictly less, while a start position is less than a finish position iff its coordinate is at most that finish. This precisely implements closed interval intersection even for degenerate/duplicate intervals.

Partition the entire ranked list into contiguous blocks of B occurrences (last shorter); K=ceil(2N/B). An active interval point lies in the cell (r,c) of its start block r and finish block c. There are at most B potential starts in each row and at most B potential finishes in each column over the whole sequence, not just currently active. Let P_r=#active finishes in blocks strictly before r and S_c=#active starts in blocks strictly before c. Use sentinel P_{K+1},S_{K+1} for totals; blocks indexed 1..K. Write actual score

    x_v = P_r+S_c+b_v,

where b_v counts the active finishes of block r before that start plus the active starts of block c before that finish. Thus **0<=b_v<=2B**. Keep each interval's base b_v explicitly, per-block active lists, and for each cell a sparse dynamic integer histogram of bases. A sparse segment tree on [0,2B] stores count, sum, min/max nonempty coordinate, order-statistic selection; update/delete/insert O(log B), count and sum below any threshold O(log B), select kth score O(log B). Reclaim any node whose count becomes 0. Each present histogram has at most O(number of points * log B) live nodes; across all cells O(N log B). Empty cells need only a pointer or zero record.

For each row keep a balanced segment tree on its K cell columns. A leaf stores count and sum of (base+S_c), min and max of (base+S_c), obtained from histogram + S_c; empty leaf has count0,sum0, min=+infty,max=-infty. Internal nodes combine by addition/min/max, and support lazy range add d to all scores (sum+=d*count, min/max+=d if nonempty). The row offset P_r is kept separately and added at query. Column offset increments are applied to the appropriate whole-column range in **every row** tree, so O(K log K). Store scalar arrays P,S (suffix increments O(K)). Row offsets need no corresponding row tree updates. Point histogram changes reset the respective cell leaf after pushing tree tags; leaf data computed with current S_c, including any offset while empty. No stale offset problem on first insert into a formerly empty cell. Initial K^2 leaf-grid metadata, O(K^2) space/time, no N^2 materialization.

On inserting J there are two rank suffix increments from the endpoints:
- increment P_r for all start blocks strictly after J's finish block; within that finish block update base +1 for precisely old intervals starting after J's finish occurrence (scan their row list of at most B active points).
- increment S_c for all finish blocks strictly after J's start block; perform a suffix +1 range update on **every** row tree; within that start block update base +1 for old intervals ending after J's start occurrence (scan their column list of at most B active points).
A point qualifying for both partial updates is correctly incremented twice. Each base edit changes its histogram and resets cell leaf in O(log N). As discussed, threshold retrieval for Section 3 uses the **old** grid before these updates. After geometry updates insert J into its cell with b_J=X-P_row-S_col in [0,2B]. Also insert its endpoint occurrences into two ordinary Fenwick rank-count arrays. The new score X was computed before insertion as p_J+R_old+1; offset formulas after insertion are consistent. Then each pair's exact score obtainable directly from stored base+offsets (or Fenwick). Its degree R_v-p_v-1 obtainable from the two endpoint counts in O(log N). Total geometry update O((B+K)log N).

The grid enables both exact h(z) in O(K polylog N) and retrieving T relevant extreme scores in O((B+K+T)polylog N) as follows.

## 6. Exact h evaluation using a staircase of cells

At threshold W=2z, every cell (r,c) has scores in

    [P_r+S_c, P_{r+1}+S_{c+1}].

If upper bound<=W, its entire contribution is sumScore-W*count; if lower bound>=W, zero. A cell satisfying both yields zero and can be classified wholly low. Otherwise ambiguous iff

    P_r+S_c < W < P_{r+1}+S_{c+1}.

For row r, all wholly-low cells form a prefix (using the upper bound), all definitely-high cells outside that prefix form the ending suffix. Find the prefix and ambiguous interval boundaries by binary search in the nondecreasing S array or a monotone sweep. One row-tree prefix sum gives count and sum of (base+S_c) over its wholly-low prefix, adding P_r*count before subtracting W*count. For each ambiguous cell, query its histogram for count and sum of b<W-P_r-S_c and add the exact hinge contribution; equal scores contribute zero.

**Only O(K) ambiguous cells exist, even when many offsets repeat.** Intervals [P_r,P_{r+1}] form an ordered partition of the active finish count axis, possibly zero-length. The reversed intervals [W-S_{c+1},W-S_c] similarly partition another axis. Ambiguity is strict overlap of their bounds: each pair with both positive lengths has overlapping interiors, so a simultaneous sweep of two ordered nonoverlapping-interior partition families yields O(K) such pairs. For a zero-length interval in one family, strict inequalities require its point to lie in the interior of a positive-length interval of the other family, unique if any; hence at most K additional pairs per family. Both zero-length cannot be ambiguous. This explicitly covers flat rank blocks while many intervals share coordinates or remain inactive. Consequently K row prefix sums, boundary computations and O(K) histogram queries total O(K log N), returning z^2 plus contribution sum. Memory O(K^2+N log B). No assumption on distribution of endpoints or active points.

## 7. Extract the first T scores subject to one endpoint prefix/suffix

We need four kinds of endpoint condition on the old graph: finish >= new start coordinate, start > new finish coordinate, start <= new finish coordinate, finish < new start coordinate. They are precisely prefix/suffixes of the ranked endpoint axis, each decomposes into all whole blocks to one side plus at most one boundary block. For a start-axis condition, whole qualifying rows contribute their entire row tree; scan active points of the partial row (<=B) and test original occurrence rank. For a finish-axis condition, for every row qualify a contiguous column prefix/suffix; use its O(log K) canonical row-tree nodes, scan active points of partial column (<=B). Thus initialize a priority queue with O(K log K+B) entries, each node representing a disjoint whole-cell set with its min actual score or max (row tree extreme + P_r), plus scanned individual boundary points satisfying condition. Empty subtrees ignored.

For smallest T scores, pop best entry. If it is a row-tree internal node, descend immediately along the child with the better extreme and enqueue the other nonempty child, until a cell leaf is reached. Push lazy offsets as necessary (or carry them; no geometry update during extraction). This direct descent ensures O(log K) new queue operations per emitted score, **even when all scores tie**; do not best-first expand arbitrarily many identical-key internal nodes without emitting. At cell, get its first remaining base occurrence by histogram order statistic; enqueue a cell cursor with the next occurrence's score if any. If cursor popped, emit that occurrence and enqueue next. Boundary point emits once. Extrema of all remaining disjoint subsets are always represented by heap keys; greedy emits globally sorted scores with multiplicities. Stop after T occurrences or exhaustion. For maximum symmetric. Cost O((B+K+T) log^2(N+2)) including initialization, heap operations, histogram selection. Additional temporary queue size O(K log K+B+T log K); at T<=N this is O(N log N). Use two such retrievals per side and merge sorted thresholds; endpoint filter includes/excludes equality correctly by occurrence order. No need scan dense graph or full score list.

## 8. Total accounting and boundaries

Pre-rank known endpoints in O(N log N), build K^2 row-tree grid. At every insertion:
1. query old endpoint counts for X;
2. use Section 7 to compute small left/right increments, then Section 3 updates L (copy + at most 2T range additions);
3. perform Section 5 geometry updates and set new endpoints.

All are O((B+K+T) polylog N) per insertion. Every actual h evaluation O(K log N); from Section 4, O(Q+N^2/T+N) evaluations total, and the same number of lower-bound search/point operations within the evaluation cost. Endpoint query deg/score O(log N). Thus stated tunable total time. For B=T=ceil(N^{2/3}) and K=O(N^{1/3}), N B, N T and N^2 K/T are all O(N^{5/3}); Q K=O(Q N^{1/3}); K^2 is lower order. Structure memory O(N log N+K^2), plus input/output. All scalar quantities (h, score sums, bounds) polynomial in N; histogram/segment tree counts and rank arithmetic exact; arithmetic uses O(log N)-bit words up to constant factor.

This proof provides a deterministic subquadratic total algorithm for interval graph vertex insertions and arbitrary local connectivity queries with advance endpoint registration. It does not imply an O(polylog N) insertion/update bound for general interval graphs, nor an unknown-coordinate online result, arbitrary deletions, or weighted edges. It is independent of prior proper-interval polylog all-pairs and general-interval global-only theorems. No novelty claim until literature screening. Implementation/benchmarks are future work; exact mathematical mechanisms specified here.
