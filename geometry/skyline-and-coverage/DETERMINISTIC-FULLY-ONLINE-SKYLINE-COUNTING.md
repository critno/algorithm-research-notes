# Deterministic fully online dynamic skyline counting at the semi-online exponent in fixed dimensions

## Theorem

For a dynamic set P of distinct points in R^d, call p maximal (a skyline point) if no other q in P dominates p coordinatewise. We maintain the exact count of the maximal points under arbitrary online insertions and deletions. Let N be a supplied upper bound on the current number of points, and let d>=3 be constant. Put k=floor(d/2)+1. There is a **deterministic fully online** data structure with

* O(N log^{O(d)}(N+2)) construction time and space;
* O~(N^(1-1/k)) amortized update time;
* O~(N^(1-1/k)) worst-case query time.

O~ hides polylogarithmic factors, with d fixed. All answers are exact, and all updates are processed before the next arrives. The amortized bound is deterministic, hence valid for adaptive or adversarial operation sequences and no future deletion information is used. We do not claim worst-case update time. Real coordinates are arbitrary and no coordinate bit operations, floor, spread assumption or random priorities are required. The same bounds apply to a fixed real point-weight sum over maximal points, and to queries counting GLOBAL maximal points inside an orthogonal query box.

For d=3 this gives O~(sqrt N) deterministic amortized insertions/deletions and worst-case queries, improving the O~(N^(2/3)) fully dynamic bound of Chan (SoCG 2019 / DCG 2020). In every fixed odd dimension d=2k-1, this matches the OuMv_k conditional time exponent in Jin and Xu, STOC 2022 (Theorem 1.10). Their matching previous upper bound (Proposition 5.4) was semi-online: when a point is inserted, its future deletion time is supplied. We remove that assumption. In even dimensions the displayed bound still holds, but we do not claim a matching lower exponent.

Our main contribution is a deterministic deletion-only base with nearlinear total cost in any fixed dimension, using static range-tree canonical subsets as shared domination witnesses. A single block emptying invalidates all its registered queries at once, and it can empty only once in a phase. The established static-plus-small-extra-set skyline count operation can therefore use a LIVE base under arbitrary unknown deletions instead of a static base. No shallow cutting, dynamic convex hull, or randomized witness is needed. An earlier random-priority derivation is an optional alternative that uses fewer stored p-to-block incidence records, but is no longer needed for the main theorem.

### Prior work and scope

- T. M. Chan, *Dynamic Geometric Data Structures via Shallow Cuttings*, SoCG 2019, Theorem 5: O~(N^(2/3)) amortized update and nearlinear preprocessing for fully dynamic 3D skyline counting. https://drops.dagstuhl.de/storage/00lipics/lipics-vol129-socg2019/LIPIcs.SoCG.2019.24/LIPIcs.SoCG.2019.24.pdf ; arXiv:1903.08387.
- C. Jin and Y. Xu, *Tight Dynamic Problem Lower Bounds from Generalized BMM and OMv*, STOC 2022, https://arxiv.org/abs/2202.11250, §5.1 Definition 5.1 / Problem 10, Lemma 5.3, Proposition 5.4 (matching upper in semi-online model), Theorem 1.10 (conditional lower in semi-online model, hence also for fully online). They explicitly note the prior fully dynamic 3D bound and no nontrivial fully dynamic upper bound for d>3 at that time. The base-plus-extra-set maximal-set identity and orthant union decomposition are already the key static query routine in their proof. We retain and explicitly credit that part.
- H. Kaplan, N. Rubin, M. Sharir, E. Verbin, *Efficient Colored Orthogonal Range Counting*, SIAM J. Comput. 38(3):982–1011, 2008, DOI 10.1137/070684483. Primary SODA 2007 conference version https://www.math.tau.ac.il/~haimk/papers/krsv-soda07.pdf, Theorem 2.1: union of n same-direction orthants in R^d is partitioned into O(n^floor(d/2)) disjoint axis-aligned boxes, with the same construction time up to logarithmic factors. It is restated for odd d in Jin–Xu Lemma 5.3.
- J. Dallant and J. Iacono, *Conditional Lower Bounds for Dynamic Geometric Measure Problems*, ESA 2022, https://arxiv.org/abs/2112.10095. Their 3D maximal-points lower bound applies even to expected amortized update/query; ordinary OMv gives near-square-root combined time barrier. No old cubic APSP conjecture is needed.
- Classic Overmars–van Leeuwen JCSS 1981 yields polylogarithmic dynamic 2D skyline counting. We do not claim improved planar global counting. SWAT 2026 *New Results on Three-Sided Skyline Range Counting and Reporting* addresses a different planar RANGE-query problem. The 2026 preprint *Unconditional Boolean Dynamic Lower Bounds from Disjointness*, arXiv:2610.10904, also contains an incremental 3D maximal-count lower reduction; it is not an improved fully dynamic algorithm.

Focused searches through Dec 2026 for fully online dynamic 3D/high-dimensional skyline counting, including variants with square-root and sub-n^(2/3) updates, located these prior upper/lower results but no identical fully online data structure. This is a focused comparison, not an exhaustive priority certification.

## 1. Deterministic deletion-only maximal-set lemma

**Lemma.** Let B_0 be a fixed initial set of n distinct points in constant dimension d. Given online deletions of points of B_0, with an entirely unknown deletion order, maintain the exact skyline B_max of the remaining B, with updates to a standard orthogonal range count/sum structure on B_max. Total time for initialization and ANY deletion sequence is O(n log^{O(d)}(n+2)), and space is O(n log^{O(d)}(n+2)). All work is deterministic. Each point of B_0 is deleted at most once; no insertion occurs in this lemma.

### 1.1 A static range-tree representation of every possible domination set

We can remove coordinate ties without changing dominance by ordering coordinate i by the lexicographic key

    K_i(p) = (p_i,p_1,...,p_{i-1},p_{i+1},...,p_d).

For distinct p,q, q dominates p in original coordinates if and only if K_i(q)>K_i(p) for ALL i. In fact, weak dominance with at least one strict increase means each permutation tuple is lexicographically greater. Conversely all K_i(q)>K_i(p) imply q_i>=p_i in each primary coordinate, and distinction supplies a strict increase. Thus the strict upper orthant R(p)={q: K_i(q)>K_i(p), all i} contains exactly the other points dominating p, excluding p itself. Each coordinate key comparison costs constant time because d is fixed; actual coordinates can be arbitrary reals. Equal point coordinates are not multiple different points in the set model (already-present insertion is a no-op). Later reinsertion after deletion is a distinct active record for phase bookkeeping.

Build the ordinary static d-dimensional range tree on B_0, using these ordered coordinate keys. Think of its final associated one-dimensional nodes as a family C of named **canonical subsets** of the original points. A standard range-tree query for any orthogonal box (with finite, infinite, open or closed bounds) returns a disjoint decomposition of the matching original points into O(log^d(n+2)) canonical subsets from this family, by descending the first tree and the recursively associated coordinate trees. Empty sets are omitted. Each original point belongs to O(log^d(n+2)) such named subsets: along each level of the range tree, the point belongs to the O(log n) ancestor subsets in the next coordinate's associated tree. The exact same statement follows by induction on d. We can enumerate these memberships at construction time. Thus the total cardinality of all canonical subsets, counting incidences, is O(n log^d(n+2)), which also bounds their count and any per-subset records. This is the textbook range tree in a fixed coordinate universe; no balancing changes occur in a deletion-only phase. We use a slightly conservative explicit incidence accounting rather than the more compact standard space variant.

For each original p, query its strict upper orthant R(p) ONCE in this static range tree. Let L_p be the returned list of nonempty canonical subsets:

    D_0(p) = {q in B_0: q dominates p}
           = disjoint union of C over C in L_p,
    |L_p| = O(log^d(n+2)).

For each C maintain live_count(C)=|C intersect B|, initially |C|. Also store a reverse list I_C = {p in B_0: C belongs to L_p}, obtained by registering p once at each C in its decomposition. The total reverse-list incidence count is sum_p |L_p|=O(n log^d(n+2)). Independently store, for each original point q, all canonical subsets C that contain q; these membership lists also total O(n log^d(n+2)). Neither family of lists depends on future deletions. If desired we can compose with a conventional range tree that stores only its cached sums; the explicit incidence lists allow direct O(log^d n) updates without any search.

### 1.2 Block-witness invariant

For each p that is currently live, maintain

    w(p) = number of C in L_p with live_count(C)>0.

Then

    p is maximal in B  iff  w(p)=0.

This follows directly from union of L_p being all ORIGINAL dominators D_0(p), so the remaining current dominators are exactly union of C intersect B over those fixed subsets. The sets may become empty as B shrinks, but cannot acquire new points. Initially w(p)=|L_p|, since all recorded subsets are initially nonempty. Points of w(p)=0 are the initial skyline.

Augment the same canonical subsets with a field sky_count(C), initially number of current maximal points in C (or sum of fixed point weights instead of cardinality). On a point's skyline flag changing from absent to present/present to absent, add/subtract one (or its weight) in every subset in its membership list. Also maintain the global current skyline count/sum. Thus any orthogonal range query for all currently live base points uses the live_count fields; a query for currently live base-maximal points uses sky_count fields. Query a disjoint set decomposition as above and sum the appropriate fields in O(log^d n) deterministic worst-case time. Initialization of flags and fields can allocate membership entries and add each initial skyline point to fields in O(n log^d n) total time.

### 1.3 Process one deletion q

1. Mark q inactive. If it is currently maximal, clear that skyline flag and update its subset sky_count fields and global skyline count.
2. For every subset C in q's fixed membership list, decrement live_count(C) by one. If live_count(C) just became zero, send an "empty" notification to every p in its registered reverse list I_C.
3. For each notified p that is still active, decrement w(p) by one; if this makes w(p)=0, activate its skyline flag and update its membership-list sky_count fields/global count.

Deleted p records can remain in reverse lists with an inactive flag; notifications simply skip them. No need to remove old registration incidences. We mark q dead before notifications, so it cannot erroneously reenter the skyline during its own deletion. Processing all subset counters/notifications to completion maintains the displayed invariant; an active p can gain a skyline flag only once before its own deletion, and no still-live maximal point ceases to be maximal while B merely shrinks.

### 1.4 Total complexity proof

- Initial range-tree topology and explicit point-to-subset incidences, and all per-p query decomposition/reverse-registration incidences, cost O(n log^{O(d)} n) time and space.
- Each deletion touches O(log^d n) subset memberships, at most n deletions.
- **Each initially nonempty canonical subset transitions to empty at most once over the entire phase.** Thus each registered incidence p in I_C is scanned at most once. Total empty-notification work over ALL deletions is at most sum_C |I_C|=O(n log^d n), regardless of the order points are removed, their geometry, or how many skyline statuses change in a single deletion.
- Each p has at most one active skyline flag creation, followed optionally by deletion of p itself. Each flag operation costs O(log^d n) via the membership list; total O(n log^d n).

Consequently the total work for *any prefix of any deletion order*, including initialization, is O(n log^{O(d)} n). The data structure is exact and deterministic. Geometric degeneracies are already handled by keys and strict bounds. A single deletion may empty a heavily registered subset or expose many skyline points; we make no worst-case deletion claim. This proof never needs to explicitly list D_0(p), which can be quadratic across all p.

The important idea is using **sets as witnesses instead of individual points**. A single witness point might need replacing many times. Here every dominance range is covered by only polylogarithmically many fixed shared canonical subsets, and every subset loses its nonempty witness status at most once. That is why the entire deletion-only maintenance is bounded by the initial registration size, without any knowledge of the future or random priorities.

## 2. Fully online phases: a shrinking base plus small new set

Choose a parameter b>=1, to be optimized. Divide the update sequence into consecutive phases of b point edits. Queries do not consume an edit budget. At the start of a phase take all currently live points as B_0 and initialize the deletion-only structure of §1. Maintain B as its surviving original points, plus an ordinary dictionary A of live points that have been inserted since the phase began.

- A new insertion goes to A, so |A|<=b at all times.
- A base deletion is applied to §1; deletion of a member of A removes it from A.
- A deleted original point's subsequent reinsertion goes to A while its old base record remains dead, so B really is deletion-only throughout the phase.
- End of a phase: discard the old decomposition and registration lists, collect active B union A, and rebuild a new static-coordinate deletion-only base. No future update locations, types or deletion times are used.

By §1, total deterministic base maintenance plus rebuild cost is O~(N) per phase, even if changes within the phase are adversarially chosen. Thus ignoring count queries, amortized work per edit is O~(1+N/b), including rebuilds. Initial preparation O~(N) is charged separately; total over T_u updates is O~(N+N*T_u/b), with the additive N also covering a final unfinished phase. No assumption about an oblivious sequence required.

## 3. Count maximal points of the live union B union A

We follow the static-plus-extra-set reduction of Jin–Xu Proposition 5.4, substituting §1's live deletion-only flag/range structure for their fixed base.

Let M_B be the maximal points among surviving B alone. These are exactly the maintained skyline flags. Let M_A be those points of A that are maximal in the WHOLE set B union A. Compute M_A in O~(|A|+1) deterministic worst-case time by building a temporary d-dimensional range tree on A and testing each a in A for any strict upper orthant dominator in A, and for any upper orthant dominator in B using live_count queries in the maintained base structure. Distinct key tuples exclude self.

For a new point a, write Q(a) for its closed downward orthant in coordinate-order space. The globally maximal points are the disjoint union of

    M_A      and      M_B \ (union_{a in A} Q(a)).

Proof: any nonmaximal base point remains dominated by some live base point, so it cannot become maximal by adding A. A base maximal point becomes nonmaximal exactly if any active point in A dominates it. All maximal points in A are precisely the explicitly detected M_A. B and A are disjoint live sets, so their point-key ties cannot cause self-domination in Q(a) coverage. It is harmless to use all A in the union, not merely M_A, since domination by any currently present point matters.

Use the cited KRSV08 Theorem 2.1 orthant decomposition, reflected if needed from positive to negative orthants: a union of t downward orthants in fixed d is decomposed into O((t+1)^floor(d/2)) pairwise disjoint axis-aligned boxes in O~((t+1)^floor(d/2)) time. This is the same result stated for odd dimension by Jin–Xu Lemma 5.3. The theorem is applied in the coordinate ORDER space (for real original coordinates with ties we have K_i keys, and the decomposition uses only endpoint ordering/ranks). Rank the A endpoint keys and carry their order-preserving key bounds, plus open/closed conventions, to the base range queries. No base point has a coordinate key identical to an active A point's key, because the K_i tuples are injective on distinct points and B,A are disjoint. Thus shared decomposition-box boundary endpoints cannot cause double counting of base points (or use the given disjoint half-open conventions).

Query the base's sky_count field in each resulting box. Add the returned values: pairwise disjointness gives the exact number or total weight of M_B that are covered by the union. Subtract that covered count/sum from the maintained total base skyline count/sum and add the exact count/sum of M_A. This returns the exact global skyline statistic. All temporary decomposition boxes, orthogonal queries and A checks are constructed only at query time.

Cost is O~((|A|+1)^floor(d/2))=O~((b+1)^(k-1)), deterministic worst case. The temporary storage has the same bound. If A empty, return the maintained base statistic directly. We never have to enumerate M_B (potentially all N) or all base points that A hides.

### 3.1 Optional self-contained 3D decomposition

For d=3 the orthant decomposition lemma has a short direct proof. Each input new point (a,b,c) defines (-infinity,a] x (-infinity,b] x (-infinity,c]. Sweep x down from +infinity, activating a point at x=a. At fixed x the union height as function of y is

    H_x(y) = max {c : (a,b,c) active, y<=b},

with -infinity for no eligible point. This is a nonincreasing step function in y. Assign each current interval (l,r] of constant height a birth coordinate in x. Initially height minus infinity everywhere. Consecutive equal height intervals can be stored separately if births differ.

Upon activation of (a,b,c), change H(y) to max(H(y),c) for y<=b. Because H is nonincreasing, the subset on which it changes is a single y interval (s,b] (or empty); its lower bound s is a prior breakpoint or -infinity, and the upper bound b may split an interval. For every replaced portion (l,r] of an old interval with finite height h and old birth X, finalize the disjoint box

    (a,X] x (l,r] x (-infinity,h].

Its lower x endpoint is open because at x=a the new height applies. Its upper y endpoint is closed to preserve y<=b boundaries. Intervals unaffected by the change keep their old height and birth; if an interval splits, the unaffected remainder keeps its birth. Create the new constant-height interval (s,b] with height c and birth a. At the end, finalize all remaining nonempty finite-height intervals with x-range (-infinity,birth]. Activations with exactly equal x may produce empty (a,a] boxes, skipped. At each x,y this partitions the unique active height over the xy-plane, and covers exactly all z<=that height; therefore the completed nonempty boxes are mutually disjoint.

A balanced ordered interval map supports finding the affected suffix using monotonicity, and deleting/scanning the fully replaced intervals, in logarithmic time per changed piece. Each activation creates at most a constant number of new intervals, deletes any fully replaced ones and finalizes at most two partial boundary pieces. Across t activations the total number of created/deleted/finalized pieces is O(t), and the final remaining map contains O(t) entries. Thus O(t log(t+2)) construction, O(t) disjoint boxes. This is a direct proof in any totally ordered coordinate space, including the tuple keys; no arithmetic or floor is necessary.

## 4. Parameters and dynamic capacity

For d fixed put k=floor(d/2)+1. The amortized UPDATE time from §2 is O~(1+N/b); the independent worst-case count QUERY time from §3 is O~((b+1)^(k-1)). If a count is desired immediately after every point edit, execute one query after it, giving O~(N/b+(b+1)^(k-1)) deterministic amortized combined cost. Balance at b=ceil(N^(1/k))>=1:

    O~(N^(1-1/k)) amortized updates,
    O~(N^(1-1/k)) worst-case queries.

All query temporary storage O~((b+1)^(k-1)) is at most O~(N), dominated by the nearlinear-in-N base static range trees, per-point membership lists and reverse registration lists. Rebuilding retains the old and new version only for a constant-factor peak memory. If desired a base can be constructed for N=0 or 1 using trivial dictionaries.

To handle variable live size without an externally supplied capacity, use a power-of-two capacity U>=2 with hysteresis. Initialize it to place live size m within [U/4,U/2] except constant cases. Double U when m>U, halve U when m<U/4 (stop at constant minimum), and use b=ceil(U^(1/k)) within each capacity epoch. A capacity change starts a new phase regardless of previous phase progress. Just after a change the live size is about U/2, so another capacity change needs Omega(U) point edits (small sizes trivial). This charges the O~(U) extra rebuild and possible interrupted final phase to the intervening edits. Ordinary completed phases charge their O~(U) full work to b edits; over an epoch of t edits the total is O~(U+U*t/b). Initial construction and any unfinished final epoch's additive charge are accounted for as usual at initialization / preceding capacity change. Throughout the epoch U=Theta(max(1,m)), so the data structure uses nearlinear live-size space and the corresponding deterministic amortized live-size time exponent. Query time remains worst case and always uses current A and exact B flags.

For odd d=2k-1, the time exponent matches the conditional lower bound in cited Jin–Xu Theorem 1.10, which already applies in semi-online model with arbitrary polynomial preprocessing; a fully online algorithm must in particular satisfy such semi-online sequences. When k=2 the ordinary OMv conjecture gives the matching square-root barrier (also directly Dallant–Iacono for 3D maximal-point counting). For d even this construction uses the same KRSV08 general-dimensional bound; we do not infer a same-exponent conditional lower solely by dimension embedding.

## 5. Direct variants and limits

- **Weighted global maximal points:** initialize and update sky_count fields with arbitrary fixed real weights, and compute weighted sums instead of counts in §3. A point weight change may be treated as deletion and reinsertion (same geometric point, new phase membership). Exact sum uses ordinary real arithmetic.
- **Spatial filter of global maximal points:** given an axis-aligned query box R in original coordinates, return number or sum of GLOBAL maximal points within R. Intersect the union-decomposition boxes from §3 with R (with tuple-key boundary ranges expanded to include all requested coordinate ties), use base sky_count in R as the base total, and add only the points of M_A that lie in R. Same time bound. This is NOT the skyline of the restricted set P intersect R.
- **Bipartite point coverage by downward orthants:** maintain separately red query points and blue blocker points/orthants, count or sum of red points not covered by any blue orthant. At phase start build static range tree on blue blocker coordinates, registering each original red point's upward-orthant decomposition of its candidate blockers. Only base blue deletions cause block-empty notifications; base red deletions just clear their live flags. Use a separate static-coordinate range sum/count structure on the base red points that currently have no live base blocker, updating those flags when their last nonempty block empties. These are the same total-incidence charges as §1, because dimension fixed and every red registers only polylog many subsets. Phase-inserted blue points supply the small orthant union, and phase-inserted red points are tested individually against all current base/new blue blockers. Thus the same deterministic update/query exponents apply, including arbitrary weights. For equal coordinate points across red/blue, order axis i by (coordinate_i, type, ID) with red type smaller than blue type. Then red p lies in the downward blue orthant of q iff their original coordinates satisfy p_i<=q_i for all i. All live red and blue coordinate keys are distinct, so base-red endpoints never coincide with blue box boundaries. This handles duplicates and no self-exclusion is needed. This is a separate simple corollary, not a claim for arbitrary box union volume or exact hypervolume.
- **General blocker query principle:** whenever a family of initially fixed "objects" admits nearlinear-size canonical subsets with polylog memberships per object and a polylog-size static canonical decomposition of each target's blocker query, then under arbitrary online deletions of the objects we can maintain which of the fixed targets have no live blocker in nearlinear total work. The proof is exactly the nonempty-block count and one-time reverse-list notifications. A full dynamic bound may follow if the influence of a small set of newly inserted blockers on the uncovered targets can be evaluated efficiently. This is not an unrestricted geometric transformation for all nondecomposable objectives.
- The theorem is about exact cardinalities/weights of maximal points, not maintaining the explicit geometric boundary of a 3D union or its volume. Deleting a point can expose many frontier features; the target-point registration argument bounds only fixed base queries. Dynamic exact hypervolume remains a separate problem. For global skyline reporting, one must additionally report all surviving base maximal points without scanning covered points (possible with a suitable disjoint complement decomposition/range reporting, to be separately analyzed if required); the count theorem does not require such output.

## Conclusion

The apparently difficult part of upgrading the prior static-plus-extra or semi-online skyline algorithm is that the old base may lose arbitrary points. A static range tree already organizes all possible dominators of each old point into few named blocks. Monotone deletion turns every block's nonemptiness into a one-time event. Recording who cares about these events yields deterministic nearlinear total deletion-only maintenance. Coupling this with the known efficient orthant-union query gives the fully online exponent previously obtained only with deletion lookahead, including the square-root 3D case and the matching high odd-dimensional OuMv_k exponents.
