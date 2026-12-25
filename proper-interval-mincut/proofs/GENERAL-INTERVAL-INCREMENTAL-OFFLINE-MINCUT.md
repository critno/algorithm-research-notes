# Global cuts in arbitrary interval graphs: incremental and offline dynamic polylogarithmic algorithms

Private research supplement, December 26 2026. No properness, no clique-size restriction. Unit edge capacities throughout. The all-pairs formula in the proper-interval paper is NOT claimed for general interval graphs.

## Theorems

(1) In any interval graph with unit edge capacities, global edge connectivity equals the minimum of minimum vertex degree and the capacities of prefixes in the order of left endpoints. Moreover, if the minimum cut is strictly below minimum degree, every minimum cut, oriented to include the first vertex on its left side, is a prefix in BOTH the left-endpoint and right-endpoint orders (using the tie convention below).

(2) For arbitrary intervals with real endpoints, online insertion-only updates admit deterministic O(log^2(N+2)) time per insertion, with O(1) cached exact global mincut value and descriptor queries. One may use fully persistent O(log N) new nodes per insertion. O(N log N) space retaining all insertion versions suffices (a mutable version can reduce reachable storage to O(N), with amortized or deferred reclamation).

(3) If a sequence of insertions/deletions is given offline, maintain exact global mincut value and a singleton/prefix descriptor at any time, in total O(K log(Q+2) log^2(N+2)) time and O(K log(Q+2)+N log(N+2)) space, where K is the number of interval lifetimes (including initial intervals), Q number of update times, and N maximum active count. This gives polylogarithmic amortized cost per historical update, with additive setup for initial intervals. It is NOT a fully dynamic online result. Offline queries can all be answered during one time-tree traversal. Query descriptors are with respect to the interval IDs/order at their own time.

Intervals have positive length, all closed or all half-open with fixed convention. Identical intervals represent distinct vertices (unique IDs). N<2 uses any chosen no-nontrivial-cut convention. No arbitrary pair query beyond global mincut claimed for this general class.

## 1. Global structural formula

Let delta=min vertex degree and L be global mincut. Clearly L<=delta and <=every prefix cut. If disconnected, some consecutive gap between interval components in left order has no edges crossing, and is also a prefix in right-endpoint order. It suffices to consider a connected graph, so L>0; both sides of a minimum cut induce connected subgraphs (otherwise a component of a disconnected side has a smaller positive cut).

If L=delta, a singleton suffices. Suppose L<delta, and take any minimum cut (S,T) with first left-start vertex in S.

### No containment edge can cross

If interval I_u is contained in I_v, every neighbor of u other than v is also a neighbor of v. If u,v in opposite cut sides, map each neighbor z of u on u's side to cut edge zv, and each neighbor z on the opposite side to uz. These images are distinct, including the original uv edge. Thus cut capacity >=deg(u)>=delta, contradiction. Hence no pair of contained intervals, including identical intervals or those sharing an endpoint, crosses the cut.

In particular for vertices of OPPOSITE colors their left-endpoint order agrees strictly with their right-endpoint order. Within the same color, arbitrary nesting is possible.

### Nonprefix cut contradiction

Assume S is not a prefix. Let v be first T vertex in left-start order. There are S vertices before v and after v. Connectivity of G[S] implies an S--S edge zw with z in the initial S run before v and w after v (choose an edge crossing the partition of S into initial run vs remaining S).

Every T neighbor u of v starts at or after v. If u starts before w, then z,u,w are in that start order; z and u have opposite colors, so end(u)>end(z). Since zw is an edge, end(z)>=start(w) in the closed convention (strict in half-open). Thus u intersects w. If u starts after w, edge vu gives end(v)>=start(u), while v,w have opposite colors with starts increasing, so end(w)>end(v); again u intersects w. Opposite colors cannot tie starts or finishes, as that would imply containment.

Consequently the cut contains all original crossing edges incident with v PLUS, for every same-side neighbor u of v, the distinct crossing edge uw. None of the latter is incident with v. Their count equals deg(v)>=delta, contradicting L<delta.

Thus S must be a left-endpoint prefix. As no containment crosses, every S interval also ends before every T interval, so S is a common prefix of both endpoint orders. This proves the structural theorem and, crucially, justifies considering only common-prefix cuts together with singleton minimum degree. No explicit computation of containment components required.

## 2. Endpoint orders and common gaps

Use deterministic strict total orders:
- start order: lexicographic (a, b in descending order, ID);
- finish order: lexicographic (b, a in descending order, ID in descending order).

Then any containment pair is reversed between the two orders, including shared endpoints and identical intervals. Every noncontainment pair has strictly increasing starts and finishes in the same order. Consequently a left prefix that does not split a containment pair is also a right prefix (and conversely); the structural proof above already gave this for a minimum cut below delta.

For each rank x from 0 through n (current active size), call its gap VALID when the set of first x intervals in start order equals the set of first x intervals in finish order. Keep empty/full gaps 0,n always valid for bookkeeping, but do not consider them as nontrivial cut choices. Define c(x) as the number of graph edges crossing this common-prefix partition when valid.

Let sorted endpoint coordinates be start_1,...,start_n and finish_1,...,finish_n (their respective tie orders). If x is valid then its capacity can also be computed as

    c(x) = sum_{i=1}^x max(0, R_i-x),
    R_i = number of starts <= finish_i

for closed intervals, with strict < for half-open. Indeed the first x finishes are exactly the first x starts' interval records; these are precisely the left-cut-side intervals, and their neighbors in the right side are all suffix starts up to their respective finish. For invalid x we do not need a capacity value.

## 3. Effect of one arbitrary interval insertion on valid gaps

New interval J=[a,b] is inserted at rank t in the START order and rank u in the FINISH order, on the OLD universe with ranks ranging 1..n+1 at insertion. Determine t,u in balanced endpoint order-statistic trees. Define from OLD endpoints:
- L = first finish rank with finish coordinate >=a (or n+1 if none); use >a for half-open.
- R = last start rank with start coordinate <=b (or 0 if none); use <b for half-open.

For any prospective NEW gap x, compare its two prefix sets:
- if x<min(t,u), both omit J; equality holds iff old gap x was valid;
- if x>=max(t,u), both include J; equality holds iff old gap x-1 was valid;
- if min(t,u)<=x<max(t,u), exactly one prefix contains J, so invalid.

This is purely set identity, requiring no assumption on containment components. Thus if t!=u, among old valid gaps keep all x<=min(t,u)-1 unchanged in rank, discard all x in [min(t,u),max(t,u)-2], and shift all old x>=max(t,u)-1 to new rank x+1. The new middle interval of ranks is invalid, so we need not ever create those gaps. If t=u, old gap t-1 is handled on both sides: if valid, duplicate its record into a left copy at t-1 and right copy at t; otherwise no record is created. Keep old lower ranks and shift old higher ranks +1. Outside these changes, no formerly invalid gap becomes valid on insertion.

For kept left gap x, old crossing edges unchanged; J is on right side, so new crossing neighbors are exactly the first x finishes with coordinate >=a. Their count is max(0,x-L+1). For kept right gap NEW rank x, J is on left, and original right-side starts from old rank x onward; new crossing neighbors are those with old start rank <=R, count max(0,R+1-x).

Therefore on the sparse sequence of valid gap points (x,c(x)), insertion consists of a constant number of:
- splits by x, discard an entire contiguous middle range, optional duplication of one valid gap, join;
- coordinate translation x+=1 on the kept right part;
- left affine ramp y+=x-L+1 wherever x in [L,min(t,u)-1];
- right affine ramp y+=R+1-x wherever x in [max(t,u),R].

The intervals may be empty; apply only to stored points within the numeric x range. At t=u the ranges apply separately to the two split copies if present. All retained points have strictly increasing x, even when many missing gaps, and all cut counts correct. Start/end rank ties do not enter L,R comparisons except through the strict/weak overlap convention.

Use OPTIMIZED-IMPLICIT-AFFINE-HULL.md: balanced sparse sequence indexed by numeric x (not necessarily consecutive), each node stores only lower supporting bridge, first/last point, size and lazy affine tag. Split by x bound is standard search on transformed first/last/x-key metadata, taking O(log N) changed outer nodes. The rank shifts occur on disjoint retained subtrees before joins, so x remains distinct and ordered. Each recomputation takes O(log N) simultaneous tangent search, hence O(log^2 N) per insertion. Cache minimum y ignoring endpoint gaps via canonical range query on x∈[1,n-1] in O(log^2 N). Returned minimizing x describes a genuine common prefix of active intervals, not hypothetical pairing of unrelated intervals.

Crucially a large containment merge can invalidate Theta(n) gaps, yet discarding their contiguous subtree is a single split/join operation, not a scan. For offline rollback retain old roots, so even freeing a large subtree is unnecessary. Section 5 explains persistence.

## 4. Minimum degree via containment-minimal representatives

If I_u strictly contained in I_v, deg(u)<=deg(v), since closed neighborhoods nested. Therefore a minimum-degree vertex can be chosen from intervals containing no other strictly smaller interval. Keep a single representative per geometrically identical such minimal class. Any finite family has a containment-minimal interval beneath each interval by descending strict containment; hence minimum degree over representatives = global minimum degree. Identical intervals have same degree (both adjacent to all other neighbors and each other), so one is enough. Distinct representatives cannot contain one another and thus their starts and finishes have the same strict increasing order.

Maintain:
1. all active intervals in start and finish order-statistic trees (as above), with minimum finish augmentation on the start tree;
2. the minimal-representative ordered sequence, with actual degrees as values and usual lazy range-add/min.

Before inserting J:
- find all old minimal representatives overlapping J; since their starts and finishes increase together, this is the contiguous range satisfying end>=a and start<=b (strict for half-open). Increment their degrees by one. All other old minimal degrees unchanged, even when no new representative is added.
- test whether ANY old interval I has start(I)>=a and finish(I)<=b, i.e. contained in J with equality allowed. This is a suffix query in the all-start ordered tree (numeric start threshold a), checking whether the minimum finish there is <=b. It takes O(log N). If such an interval exists, do not insert J as a new minimal representative. A strict contained interval rules it out, while an identical class is already represented if itself minimal. In this case no existing minimal representative is strictly demoted: a proper container of J would already contain that contained old interval, contradict its minimality. If J equals an existing minimal class, its existing representative remains and just had its degree incremented.
- if no contained old interval exists, J is a new strict minimal class. Old minimal intervals containing J (start<=a, finish>=b) form a contiguous range in the minimal order (intersection of a prefix and a suffix); they cease being minimal, so discard that entire range by two splits. Every other old minimal remains minimal; previously nonminimal intervals can never become minimal by insertion. Compute new J's degree among ALL old intervals by

      degree(J) = n - number of finishes < a - number of starts > b

  in closed convention (<=a and >=b for half-open). The two nonoverlap sets are disjoint since interval lengths positive. Get counts from endpoint trees. Insert J into the minimal sequence at appropriate ordered position.

Finally insert J into both all-active endpoint trees. The minimal sequence remains exactly one representative of each geometric minimal class, with correct degrees. Each operation is O(log N) using balanced split/join and range addition, regardless of how many old minimals disappear. Cache a minimum representative ID and degree.

The global mincut answer is minimum of this degree and the interior valid-gap minimum. Empty alternative ignored. This yields the insertion-only result with O(1) value/descriptor query.

## 5. Persistence and offline mixed updates

All four root structures (all starts, all finishes, minimal degree sequence, valid gap affine hull) can be made fully persistent by path copying of balanced sequence/order-statistic nodes. No node needs a separate explicit hull: bridge endpoints and extrema are O(1) metadata. Bridge search itself is read-only and carries composed transforms, so each structural or range operation allocates only O(log N) outer nodes. A whole-subtree lazy transform clones one root and updates its metadata/tag. Endpoint augmentation and minimal degree min are also O(1) per node. A constant number per insertion gives O(log N) new nodes and O(log^2 N) time. Old roots describe old interval sets exactly. Inverse deletions are not needed for online insertion-only.

For an offline sequence of Q updates, represent each interval vertex's lifespan by its half-open active time range in [0,Q+1), assigning distinct permanent IDs to distinct insertions. Place its record in the O(log(Q+2)) canonical nodes of a balanced segment tree on times whose subtree intervals partition the lifespan. Standard offline dynamic connectivity pattern: DFS from empty state. On entering a time node, remember parent roots and insert all intervals stored at that node using the arbitrary insertion algorithm; recurse to children; on exit restore the parent roots. At each leaf the active graph is exact, since each active lifespan covers that time in exactly one canonical node on its root-to-leaf path; insertion order within nodes is immaterial to correctness. Answer global mincut at leaf, recording the active singleton ID or common prefix rank and optionally its boundary interval ID (lookup O(log N) or store from successor). Restore roots by pointer assignments; no deletion algorithm.

Total K lifetimes have O(K log(Q+2)) placements. At all DFS states number of inserted distinct active intervals <=N, witnessed by any leaf in the current node. Thus total O(K log(Q+2) log^2(N+2)) time, plus linear traversal/output/setup. If retaining all historical roots, space O(K log Q log N); with a stack/arena allocator, on leaving a node discard all allocations since entry after resetting to parent roots. Ancestor roots never point into later allocated nodes, so arena reset is safe, and sibling processing reuses memory. At any point along a DFS path, total insertion count <=N, with O(log N) nodes per insertion. Therefore peak working structure storage O(N log(N+2)); add O(K log Q+Q) placements, query outputs, and tree indexing (Q<=O(K) for ordinary insertion/deletion sequences except standalone query times). Reclamation is by freeing/resetting arena blocks or amortized allocation work; no need recursive scans of old gap subtrees.

Online arbitrary deletion would be harder: deleting a single container may expose Theta(n) valid gaps and minimal representatives. We do not claim that these can be recovered in polylogarithmic time online. The offline reduction is exactly what avoids processing those reactivations.

## 6. Optional numerical observation

For unweighted intervals, define hypothetical h(x)=sum_{i=1}^x max(0,R_i-x) even when the first x finishes A do not match first x starts. Let B be last n-x starts, and K=A∩B nonempty; omitted set H=V\(A∪B) has |H|=|K|. h counts ordered pairs (i in A,j in B) with start_j<=end_i (strict for half-open). Choose v in K. Every neighbor u of v in A∪B can be injected into one counted pair involving v, either (v,u) for u∈B or (u,v) for u∈A; these pairs are distinct. In addition, all |K| self pairs (u,u) are counted (positive lengths), disjoint from the mapped neighbor pairs. They pay for all |H| possible remaining neighbors. Thus h(x)>=deg(v)>=delta on invalid gaps. Therefore global mincut can equivalently minimize delta and h(x) over ALL numerical ranks, even without checking common-prefix validity. This is a useful static characterization but does NOT immediately give online dynamic min because insertions shift the two rank orders differently on the intervening gaps.

Tested the basic all-interval unit formula on random interval families through n=11 with no violations; the proof above is independent. The optional invalid-gap inequality also has a direct proof above.

## 7. Literature and scope

Primary results on dynamic interval graph representations and dynamic vertex connectivity address different quantities. An old research question by Yixin Cao (2013, https://cstheory.stackexchange.com/questions/15055/edge-cut-of-interval-graphs) asks about interval-graph minimum edge-cut structure, in part for specified dominating pairs and partitions with pinned extreme clique vertices. Our theorem is for GLOBAL edge cuts and does not claim to resolve all variants in that question. Unit interval sparsest cut characterization of Bonsma et al. (JDA 2012, volume 14) minimizes normalized capacity, not global absolute cut. No priority claim without broader literature screening. Main proper-interval all-pair dynamic theorem remains stronger in allowing online mixed updates and arbitrary pair queries.
