# Weighted bichromatic dominance, sparse staircase cores, and weighted circular-arc clique

Private research proof, 2026-12-26. This extends the earlier weighted range-LIS jump technique in a new direction. The concrete motivating open problem is Section 8 of *Near-Linear Time Maximum Clique in Circular Arc Graphs*, arXiv:2610.24339v1 (October 2026), which obtains a near-linear unweighted algorithm but explicitly lacks a subquadratic weighted core bound. We prove a direct weighted quadrant algorithm, both weighted grid core bounds, and consequently near-linear weighted circular-arc maximum clique. The reduction from arcs to weighted bichromatic points is credited to that paper; the monotone-threshold lazy persistence construction below is the new algorithmic ingredient.

## 1. Main results

**Theorem.** Given n red/blue points with distinct ranks on each coordinate and arbitrary nonnegative real weights, preprocess in O(n log^2(2+n)) time and space to answer, for any lower-left quadrant (-infinity,X] x (-infinity,Y], the exact maximum weight of a subset containing no red point strictly NE of a selected blue point. Online query time is O(log(2+n)), including rank predecessor searches. A single optimum subset can be reconstructed in O(n log(2+n)) time (for the entire queried subset plus all needed points). Zero weights cause no difficulty; negative weights can be discarded for maximum weight independent-set/clique objectives. The computation uses exact real addition, subtraction and comparison and ordinary integer ranks/pointers, independent of weight magnitudes.

In addition, both the weighted prefix matrix M and the weighted augmented across matrix Nhat defined in arXiv:2610.24339v1 admit O(n log(2+n)) nonzero mixed differences, and their condensed representations can be constructed in O(n log^2(2+n)) time/space. The augmentation uses upward edges of weight equal to the horizontal line's point weight, as stipulated in its Section 8.

**Corollary.** Given a circular-arc intersection model with n arcs carrying nonnegative arbitrary real weights, a maximum-weight clique and its weight can be computed in O(n log^2(2+n)) time and space, independent of the number m of graph edges. This uses the weighted form of the paper's geometric reduction, its existing sweep, and the new weighted quadrant oracle. The statement assumes the arc representation is given (not just its adjacency matrix).

The cited 2026 paper states the fastest previously known weighted bound as O(n log n + m log log n) (its Section 9) and identifies weighted matrix core size as the obstacle to making its unweighted near-linear algorithm work. The present result is a private proof candidate, not a claim of publication or independent review.

## 2. A general monotone-threshold scoring problem

We first solve an abstract ordered sequence of n reward events. Each event r has a threshold rank z_r and a nonnegative weight w_r and is either:

* lower-bound type, earning w_r if our current threshold t is >=z_r;
* upper-bound type, earning w_r if t<=z_r.

Thresholds are integer ranks in 0..N, with N=O(n). As events are processed in their order, the chosen threshold may increase but never decrease. At the start its minimum allowed value is 0 (we may increase freely before scoring any event). No negative reward is ever paid: failure to meet the condition earns zero.

For l in 1..n+1 and processed time r in 0..n, let h_t^r(l) be the maximum reward of the interval of events l,l+1,...,r under maximum allowed final threshold t, and zero if l>r. Equivalently, a path starts at threshold 0 just before event l, uses zero-cost upward steps and horizontal reward steps, and ends at threshold t just after event r. Free upward movement at the end means the exact endpoint t and the cap-at-most-t definitions agree. The entire threshold-indexed profile h_t^r(.) is a function of the left interval endpoint l. At any fixed time r these profiles are nondecreasing pointwise in t.

### 2.1. Weighted single crossing between TRUE threshold profiles

For t1<t2 and l1<l2<=r, consider optimal paths for h_{t1}^r(l1) and h_{t2}^r(l2) in the directed planar grid of horizontal event edges and upward zero edges. Along its bottom/right outer boundary the endpoints occur in order source l1, source l2, lower target t1, higher target t2. The two paths have alternating endpoints and must meet at a grid vertex. Swap their tails at an intersection to obtain feasible paths with the crossed target assignments, preserving the total reward. Hence

    h_{t1}^r(l1)+h_{t2}^r(l2)
       <= h_{t2}^r(l1)+h_{t1}^r(l2).

This also holds when l2=r+1 (empty suffix) because the higher-cap advantage is nonnegative. For all later l both are zero. Therefore

    h_{t2}^r(l)-h_{t1}^r(l) is nonnegative and NONINCREASING in l.

In particular, the set where the higher-threshold profile strictly exceeds the lower-threshold one is a prefix in l. This property concerns the true profiles at a common time. We will carefully use it even when comparing an intermediate stale representation to a new lower bound: the sign of that comparison coincides with the sign of a difference between true final profiles.

The planar grid has one horizontal edge crossing each event at each threshold, with its stipulated reward. There are no diagonal crossings or edge-interior intersections, so the tail exchange is valid for arbitrary positive real weights just as for unit weights.

### 2.2. The pointwise recurrences

At time r add one event of weight w at cutoff z. Write u(l)=w if l<=r and u(l)=0 otherwise. All right-hand profiles below are from time r-1.

Lower-bound type:

    h'_t = h_t + u   if t>=z,
           h_t       if t<z.

Indeed when t>=z we can always raise to z at this last event and collect w without harming earlier rewards; no other new reward is possible.

Upper-bound type: put g=h_z+u. Then

    h'_t = h_t + u        if t<=z,
           max(h_t,g)     if t>z.

For t<=z, the crossing can earn w. Above z, either omit the event, or cross it at a threshold <=z and then increase freely to the final cap. This proves the formula. It also identifies g as the TRUE final profile h'_z.

For a lower-bound event the update is one suffix range-add on the threshold index. For an upper-bound event it is one simultaneous partition update: prefix add and suffix profile-chmax, with g extracted from the old cap-z profile before the event.

## 3. Persistent one-dimensional profile primitives

The inner coordinate is l=1..n+1 (left interval endpoint), not threshold. Represent any profile f(l) by its initial bias f(1) and signed consecutive jumps f(l)-f(l-1), l=2..n+1. A balanced persistent segment tree stores subtree sums of jumps. A prefix evaluation returns its value in O(log n). Signed jumps are allowed, as are nonpositive biases; we do not need their individual monotonicity to locate a single crossing by prefix-value comparisons.

Three operations cost O(log n) time and copied nodes and create at most ONE new real jump leaf each (plus a bias change when necessary):

1. Add a constant U on the prefix l<=t. Change the bias and the unique boundary jump at l=t+1 (if within the domain); all other absolute-coordinate leaves are unchanged.
2. Splice the prefix of one complete profile with the suffix of another at a specified boundary. Reuse subtrees on their ORIGINAL absolute coordinates. The sole potentially new jump is the difference across the splice boundary.
3. Pointwise maximum of two profiles when the strict-win set of one over the other is a prefix or suffix (empty/full allowed). Find its boundary by simultaneous prefix-mass descent in O(log n), using the initial biases and child sums. Monotonicity of the SIGN suffices; the numeric difference need not be monotone. Then one splice constructs the maximum, ties favoring the designated other profile.

The crucial representation is normalized jumps, not raw leaf scores. Large uniform translations of a profile do not create many distinct jump values. No hashing/interning is required.

## 4. Outer threshold tree and the collapsed lazy invariant

Build an outer binary segment tree over ranks t=0..N. At a node I=[s,t] maintain the roots of its two extreme TRUE profiles:

    m_I = h_s,     M_I = h_t.

These are pointwise minimum and maximum over all thresholds in I, because cap profiles are ordered. Intermediate thresholds need not have their up-to-date profiles materialized unless accessed. The outer tree has O(N) nodes; initially every profile is zero.

Each internal node also stores

* a synchronization time r0 at which its children were last made true,
* U = sum of all uniform reward-add constants applied to the entire node since that synchronization (a single nonnegative real scalar),
* a dirty flag recording whether any uniform operations are pending.

A pending sequence consists only of operations applied uniformly to every descendant threshold in the node: each is either the step addition w * 1[l<=event time], or a pointwise max with some common external profile g(l). Later max operations and later step additions can be interleaved arbitrarily.

**Collapsed lazy lemma.** If a descendant's stale profile f is true at the node's synchronization time r0, its TRUE current profile under all pending operations is exactly

    f_new(l) = max(f(l)+U, m_I(l))   for l<=r0,
               m_I(l)                for l>r0.

Proof. At fixed l, the composition of all pending affine translations and maxima has form f -> max(f+u(l),v(l)) for an additive u(l) and a common lower bound v(l) (if no max, ignore the second term). Let m_old be the minimum-threshold profile at sync time. Every descendant h was pointwise >=m_old then, so

    max(f+u,v)=max(f+u, max(m_old+u,v))=max(f+u,m_I),

where m_I is the actual updated minimum-threshold profile. For l<=r0 every later event's step addition includes l, so u(l)=U, the sum of constants. For l>r0 every stale profile is zero, including m_old, so all transformed descendants have the same value m_I(l). This proves the formula. In particular we never need to store the complicated function u(l) on future left boundaries or the composed max tag v(l).

**Efficient push.** To synchronize a stale child, apply the lemma to each of its two extreme-profile roots f:

* add U on l<=r0 (one prefix-add primitive);
* splice in the parent's actual m_I on l>r0 (one boundary splice), producing an intermediate profile a;
* take max(a,m_I) by one single-crossing splice.

Why can the last max be computed by sign bisection? The resulting function max(a,m_I) is its TRUE current profile by the lemma. Its threshold is >= the parent's minimum threshold, hence Section 2.1 says its strict superiority over m_I is a prefix in l. The inequality a>m_I holds EXACTLY on that prefix, since max(a,m_I)>m_I iff a>m_I. Therefore this intermediate comparison has the required one crossing even though a need not itself be a true profile. This argument avoids any unsupported closure property for arbitrary max tags.

Each child synchronization costs O(log n) inner operations/new nodes and O(1) newly created jump leaves (two extremes, each three primitives). If the child itself has stale grandchildren, its pending additive scalar is increased by the parent's U, and its own earlier sync time is kept. Its new actual minimum root supplies the new collapsed lower bound. This is correct because the grandchildren have merely experienced the child's former uniform operations followed by the parent's uniform operations, again of the same form. Set the child's dirty flag. After synchronizing both children, reset the parent's dirty flag and pending scalar and set its child sync time to the present time. If a node is already clean, its children are current; advancing their sync time past events that did not change any of those threshold profiles is harmless because future-start values remain zero.

**Fully covered range-add node.** Update both extreme roots by the step add on l<=r; increase U by w and mark dirty. Children's sync time stays unchanged.

**Fully covered range-chmax node.** Replace each of the two extreme roots f by max(f,g), where g=h'_z is the actual smaller-threshold profile at the current upper-bound event. The affected thresholds are all >z. The result is their true final profile by the recurrence, hence strict superiority over g is a prefix by Section 2.1. Equivalently f>g has that prefix sign pattern, so one crossing splice per extreme suffices. Mark dirty; additive scalar is unchanged. The new minimum root absorbs this max operation for eventual pushes by the collapsed lemma.

**Partially covered node.** Push its pending operations before descending, while they still describe the old true profiles. Recurse on children, then set its now-current minimum/maximum roots to the minimum of the leftmost child and maximum of the rightmost child respectively—these are simply references, not another envelope merge. Reset its parent-level pending tag, and synchronize to time r.

Implementation detail for an upper-bound event: first extract the old h_z by one root-to-leaf threshold access (pushing tags at time r-1). Form g by a step addition. Perform a SINGLE recursive threshold traversal whose left-side fully covered nodes get prefix add and right-side fully covered nodes get chmax. At mixed nodes push the OLD pending state before this event, then recurse and rebuild the extreme references. Do not interleave two separate traversals that might attempt to push a partially updated (not yet globally true) profile. Within each fully covered suffix node, the max result is its true final profile mathematically, even before other tree branches complete, so the comparison argument to g remains valid. A lower-bound event uses one analogous range traversal.

These rules establish the invariant inductively. No claim is made that an arbitrary externally chosen max tag can be merged: the exact true-profile property of m_I or g is what makes every update efficient.

## 5. Complexity and complete profile indexing

Each event uses O(log N) threshold-tree node visits/pushes: a one-sided range update or a single prefix/suffix partition traversal, plus one point lookup for an upper-bound event. Each such operation manipulates O(1) inner profile roots using O(log n) time/space each and creates O(1) new absolute-coordinate real jump leaves. Thus over n events,

    total preprocessing time/new nodes = O(n log(N+2) log(n+2)),
    total new jump leaf creations = O(n log(N+2)).

With N=O(n), this is O(n log^2(2+n)) time and persistent space and O(n log(2+n)) distinct pairs (absolute left coordinate, jump value) across all materialized profile versions. Initialization uses shared zero trees, contributing at most O(n) absolute zero pairs. No operation moves a leaf to a different coordinate.

The complete outer tree can then be synchronized at final time by pushing every internal node once, O(N log n) additional time/new nodes and O(N) extra jump leaf creations. Each cap t now has its final persistent root h_t^n(.). Evaluating arbitrary cap t and left endpoint l is O(log n). Alternatively, save the current maximum-threshold root h_N^r(.) after every event; this costs O(1) per event and gives all interval optimum queries with no threshold cap, since h_N^r(l) is exactly the score on [l,r].

A focused independent simulation of the outer lazy invariant (array profiles rather than trees, random deferred pushes) was run on 5,000 instances of up to 20 events, arbitrary positive real weights and random lower/upper types. Every sampled cap profile and every current max root matched the straightforward complete DP, and all assumed prefix sign comparisons during push/chmax held. This is a sanity check, not a substitute for Sections 2–5.

## 6. Weighted bichromatic quadrant queries

A red point dominates a blue point if both its coordinates are strictly larger. Sort points by x in DECREASING order and process as events in that order. Compress y coordinates to distinct ranks z=1..n. A nondecreasing threshold in this reverse scan describes a downward staircase when viewed in ordinary increasing x order.

* For a red point of rank z, use lower-bound reward t>=z (red lies below the staircase).
* For a blue point of rank z, use upper-bound reward t<=z-1 (blue lies above the staircase).

Distinct ranks allow this exact strict-boundary convention, with caps indexed 0..n. A compatible set of points is equivalent in optimum to a staircase-score set. Indeed if no selected red dominates a selected blue, during the decreasing-x scan choose threshold equal to the maximum rank of all selected reds seen so far (or 0 before any). It scores every selected red. Any selected blue has rank strictly above all earlier selected reds, otherwise an earlier red (greater x) would dominate it; thus it scores every selected blue. Conversely if a red of larger x is scored earlier and later a blue is scored, monotonic threshold gives y_red<=threshold_red<=threshold_blue<y_blue, so dominance is impossible. All weights are nonnegative, so scoring additional compatible points cannot hurt.

A lower-left quadrant x<=X,y<=Y is the suffix of the reversed-x sequence starting at l given by X, with cap t equal to the number of y ranks <=Y. Reds above the cap cannot score. Blues above the cap score for every threshold and must be removed from the answer: they are outside the query quadrant although the model scores them automatically. Therefore the exact query value is

    h_t^n(l) - weight{blue points with x<=X and y>Y}.

The second term is an ordinary static weighted orthogonal range sum, preprocessed via a range tree/persistent prefix tree in O(n log n) time and words, queried in O(log n). The first term uses the complete cap indexing of Section 5. Coordinate rank predecessor searches cost O(log n). This proves the quadrant theorem.

For a single query witness, it is simpler to rerun a one-dimensional threshold DP on the actual points of the quadrant. Its scalar cap array f(t) is nondecreasing; a lower-bound event adds w to a suffix, and an upper-bound event adds w to a prefix and clips the remainder from below by f(z)+w. The latter acts on an interval (because f is nondecreasing), found in O(log n); a persistent lazy range-add/range-assignment tree implements the scalar updates in O(log n). Save the cap root after each event. Backtrack from the final cap: a lower-bound reward is taken iff cap>=z; for an upper-bound reward with cap<=z always take it, else take it and change the previous cap to z if the max recurrence chose f_old(z)+w rather than f_old(cap) (ties can choose omission). This yields an actual scored compatible subset in O(n log n), with ordinary nonnegative weights including zeros. No full multi-root witness construction is required for the circular-arc application.

Equal coordinates may be handled by the paper's rank reassignment (put reds before blues on a tied coordinate so no new strict red dominance is created); for arbitrary quadrant queries with original real coordinate ties, use the rank range containing all tied original points. Arc endpoint ties require the given circular-arc intersection convention and a matching tie order, as usual; the cited algorithm's distinct-endpoint model is enough for the corollary.

## 7. Weighted prefix and across core bounds

For the grid construction of arXiv:2610.24339v1 (rightward horizontal crossings with weight of an unscored point, zero downward edges), the prefix matrix M indexed by a start row i and rightmost column c has the score relation

    M(i,c) = total weight of all points crossed up to column c - h_i^n(l(c)),

where the cap i corresponds to the y row, and l(c) is the suffix cutoff after reversing x. This follows from Section 6: the profile includes the correct staircase score, including always-scored blue points above cap i and no scored reds above that cap. The subtraction of a column-only total does not alter mixed-density support.

The cap profiles h_i^n(.) have pairwise Monge monotone differences by Section 2.1. At a fixed absolute left-coordinate jump, its value is monotone as cap increases. Thus every strict change introduces a new distinct jump value at the same coordinate. Section 5 bounds all such pairs by O(n log n). Consequently M has O(n log n) core even though its weights are arbitrary real. The condensed representation is extracted by comparing consecutive cap roots' subtree masses: coordinatewise jump differences all have the same weak sign, so equal subtree sums mean no changed leaf inside. Visit O(log n) nodes per changed leaf and O(1) per root pair. Add the boundary row and column by linear traversals/prefix sums. This costs O(n log^2 n). Reversing coordinate order or negating score does not change the count.

For the across matrix of downward paths from row i to row j<=i, restrict points to the y-strip between the two row boundaries. Scores of compatible subsets of such strips are interval-query optima of Section 5 with event order y decreasing and threshold x increasing (swap the roles of x and y in Section 6). Points strictly outside the strip contribute only fixed penalties: red above the start row and blue below the end row cannot score; the other outside colors always score. Therefore across loss equals strip total minus strip score plus additive row-only and column-only outside corrections. Strip total is itself the difference of prefix sums, so core count equals the strip score's mixed-difference count away from the diagonal.

To see sparsity of interval scores F(a,b)=h_N^b(a+1), use planar exchange on the ordered starts and ends on the two opposite boundaries of the threshold grid. If a<a'<=b<b', optimal paths for F(a,b') and F(a',b) have alternating boundary endpoints, so swapping tails gives

    F(a,b)+F(a',b') >= F(a,b')+F(a',b).

For a fixed left-boundary jump coordinate a, the consecutive row difference F(a,b)-F(a-1,b) is therefore nondecreasing in b once b>=a (the sole diagonal activation is excluded from this monotonicity). All corresponding h_N^b profile roots were saved at each event. Each nonzero mixed difference strictly changes that absolute jump value, never repeats later in its monotone tail, so charge injectively to one of the O(n log n) leaf pairs of Section 5. Add O(n) diagonal stencils. Adjacent root comparison with sums can extract off-diagonal core at O(log n) cost per positive change: restrict the comparison to jump coordinates a<=b-1 where sign is uniform; the single diagonal activation and future zero jumps can be handled separately. Total O(n log^2 n).

For completeness, the weighted upward augmentation of that paper adds upward edges whose price is the weight of the crossed horizontal line. When start i>=end j, replacing crossing heights by their clamped prefix minima gives a downward-only optimum; each worsened crossing charges an original upward crossing of its own point's horizontal line, of sufficient weight, and different points charge distinct lines. When start i<end j, use instead clamped prefix maxima, producing an upward-only path. It pays precisely the mandatory net upward line-weight sum. Any worsened horizontal point crossing has its line crossed upward in the old path EXCESS of that mandatory contribution: if the new height is higher than the old, a previous visit above the line (or start above) and later drop imply a later re-ascent because end is at/above the clamped height; if the new height is lower, it was capped at the end row, so the old rise was above that end and is unnecessary. Each such extra upward crossing is again charged at most once because points determine distinct horizontal lines. Thus both monotone claims of the cited weighted extension hold.

For reverse entries i<j in the augmented across matrix, the optimum is an upward-only staircase plus the fixed mandatory net upward weight W(j)-W(i), an additive row/column term. Its within-strip score is the same maximum compatible bichromatic problem with x reflected (or reverse event orientation), so the interval core bound just proved applies to this other triangular half as well. Outside-strip false penalties remain additive row/column terms. The O(n) mixed-difference stencils straddling the diagonal are handled individually by ordinary boundary evaluation. Therefore the entire weighted augmented across matrix Nhat, not just its feasible triangular part, has O(n log n) core and O(n log^2 n) condensed construction. Even if an alternative backward extension is selected, one may construct its off-diagonal triangles directly; our quadrant algorithm does not depend on the augmentation at all.

This closes the specific weighted-core obstacle posed in the cited paper's Section 8, independently of the earlier weighted-LIS-only core theorem.

## 8. Weighted maximum clique in circular-arc graphs

Use the supplied circular-arc representation. Fix a cut point on the circle not equal to an endpoint. The blue arcs contain the cut, hence form a clique; red arcs do not. Any clique using red arcs has a red arc head theta such that all its red arcs contain theta: red arcs are ordinary intervals after cutting, so intersecting red intervals share the leftmost limit or latest head as in the cited paper's structural reduction. Thus suffice to evaluate the all-blue clique and one subproblem for each red arc head theta.

Normalize endpoint ranks as in Sections 3–4 of arXiv:2610.24339v1. Map each red arc with head h, tail t to red point (h,2n-t); map each blue arc to blue point (t,2n-h), following that paper's convention. For every candidate theta the red arcs containing theta and blue arcs not containing theta are exactly the points in lower-left quadrant (X,Y)=(theta,2n-theta). Within red arcs and within blue arcs compatibility is automatic; red-blue disjointness is exactly strict red dominance over blue in these coordinates. Blue arcs containing theta intersect every arc under consideration, so including all of their nonnegative weights is safe. Consequently the optimum subproblem weight equals

    weighted-compatible-quadrant(theta,2n-theta)
        + total weight of blue arcs containing theta.

This is exactly the weighted version of the paper's Lemmas 10, 12, 13 and Section 7. The second term is obtained from sorted blue endpoint prefix sums in O(log n), or by a linear sweep. There are at most n candidates. One weighted quadrant preprocessing costs O(n log^2 n), all candidate queries together O(n log n), and the best candidate is recovered by the scalar staircase traceback of Section 6 on its actual quadrant, adding universally compatible blue arcs. If the all-blue clique wins, return it directly. This proves the stated O(n log^2 n) total time and space with exact arbitrary nonnegative weights.

## Primary references

* *Near-Linear Time Maximum Clique in Circular Arc Graphs*, arXiv:2610.24339v1 (2026), https://arxiv.org/abs/2610.24339 ; Sections 3–7 geometric reduction and grid definitions, Section 8 explicitly identifies weighted matrix core size as the unsolved obstacle, Section 9 states known weighted O(n log n + m log log n) bound.
* Keisuke Korogi, *Near-Linear Preprocessing for Range Weighted Longest Increasing Subsequence Queries*, arXiv:2610.20983v1, https://arxiv.org/abs/2610.20983 ; earlier persistent single-crossing technique for weighted LIS, not the bichromatic threshold data structure here.
* Gawrychowski, Gorbachev, Kociumaka, *Core-Sparse Monge Matrix Multiplication: Improved Algorithm and Applications*, ESA 2025 / arXiv:2408.04613v2, https://arxiv.org/abs/2408.04613 ; core representation, Monge boundary exchange, exact arithmetic model. The present direct quadrant algorithm does not require core-sparse multiplication.
