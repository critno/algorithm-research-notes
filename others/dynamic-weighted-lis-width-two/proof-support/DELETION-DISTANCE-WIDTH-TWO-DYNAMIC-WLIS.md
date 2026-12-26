# Exact fully dynamic weighted LIS parameterized by deletion distance to width two

Private research note, 2026-12-26. This combines the dynamic width-two flow summary from WIDTH-TWO-DYNAMIC-WLIS.md / WIDTH-TWO-FULLY-DYNAMIC-POSITIONAL.md with a new batch of source-to-target transitions on a dynamically maintained two-chain base. It then maintains a bounded-size outlier set automatically using disjoint decreasing triples. No static rectangle-guide preprocessing or periodic rebuild is needed.

## 1. Main theorem

For a fully dynamic weighted sequence (arbitrary insertions, deletions, substitutions at online ranks, arbitrary nonnegative real weights), let k be the CURRENT minimum number of points whose removal leaves cardinality width ≤2, equivalently a sequence partitionable into two increasing subsequences. This k need not be known, constant, or monotone.

There is a deterministic data structure with n polylog n storage and preprocessing, polylogarithmic worst-case update time of its maintained representation, and exact maximum-weight increasing subsequence query in O((k+1) polylog(n+2)) worst-case time, for either the whole sequence or an arbitrary two-dimensional coordinate rectangle. Hence an operation that updates and immediately returns the global answer has the latter bound. In particular, k=0 recovers fully dynamic width-two polylog update/query; k=O(sqrt n) gives soft-O(sqrt n) update-plus-answer; for k=n the bound is essentially linear and does not solve unrestricted sublinear dynamic weighted LIS.

The model is exact real comparisons/additions/subtractions and ordinary balanced-tree operations on indices. Original repeated values are tie-ordered in descending x order, preserving strict LIS. Maintain global x-rank tree of ALL current points (both clean and dirty); comparing point x keys by current subtree-size ranks costs O(log n), relative order of existing keys unchanged. This supplies deterministic polylog overhead for arbitrary sequence insert ranks without numeric midpoint labels. All weight-zero deletions can be physical coordinate deletions if desired; the structural k is measured on the actual current points.

## 2. Clean width-two list and dynamically aggregated two-chain summary interface

First suppose the points have a designated current clean subset C of width ≤2, and D=B arbitrary dirty points disjoint from C. The clean data structure supports its own arbitrary width-preserving online updates, and dirty points arbitrary insertion/deletion/weight updates in a separate ordered set. We will compute exact weighted LIS of C union D in O((B+1) polylog n).

The clean width-two positional structure maintains ordinally ordered incomparability components, each with two increasing chains or a singleton run. Choose each current component's maintained two color chains arbitrarily as A and B (singleton run assigned A); concatenate A chains in component order, likewise B. Because components are ordinally ordered, these are globally increasing chains, and all intercomponent pairs are comparable. This is only an aggregate view, so flipping a component's colors changes no per-point labels.

Augment the global clean component BST with counts and total weights of each color plus concatenated greedy flow summaries for both orientations. Join ordered components/subtrees: translate later A summary's L/R demand coordinates by earlier total B weight, and join constant-size block summaries; symmetrically later B by earlier A. This is exactly the concatenation rule from the positional proof. Empty-supply subtrees have identity summary but their demand-color total still contributes to translation. One component update, swap, split/merge changes only O(1) records and their ancestors, polylog work.

This supplies all of the following in polylog time:

* Prefix counts/weights WA(i), WB(j) in the two global chains, and select any point by chain index. Given arbitrary x or y threshold, binary search ordered chain ranks via this interface (all components ordered in both coordinates).
* For any contiguous range of GLOBAL A indices, obtain its greedy block summary in GLOBAL cumulative B demand coordinates. Locate boundary components by cumulative A counts; within those query local chain tree interval summaries, translate by preceding global B weight. Whole interior component BST subtrees yield stored concatenated summaries translated by preceding B weight, and join in order. O(polylog) canonical pieces. Empty A components can be skipped as steps but their weights included in global B offsets.
* Standard dynamic weighted clean 2D rectangle LIS query (companion positional proof), including total clean global optimum.
* For any A index interval [l,r], compute the maximum of the values ell_i := L_i-WA(i-1) for that interval: the block summary stores Lmax=max_i(L_i-local_supply_before_i)=WA(l-1)+max ell_i, so subtract WA(l-1).

Here each A_i has incomparable B interval [l_i,r_i] defined by min/max of B x/y predecessor counts, allowing empty intervals l_i=r_i+1. Both index endpoints nondecrease in A order. Let a_i=weight(A_i), L_i=WB(l_i-1), R_i=WB(r_i). A block summary consists of

  f(y)=clamp(y+S,lo,hi),
  g(y)=C-hinge(y-T),
  S=sum supply weights, hinge(x)=max(0,x),
  Lmax=max local-normalized lower endpoint,
  Umin=min local-normalized upper endpoint.

For nonconstant f, T=hi-S. Under greedy matching y is consumed/discarded demand mass, f is output coordinate, g is total matched mass. A block whose demand intervals share a real coordinate admits

  f(y)=S+min(max(y,Lmax),Umin),
  g(y)=S-hinge(max(y,Lmax)-Umin).

Thus replacing ALL upper endpoints by a common cap D1 in a block with all L_i<=D1 gives Umin'=D1-S (all supplies nonnegative) and leaves S,Lmax unchanged, recomputing its summary in O(1). These identities were proved in the companion flow note; we reuse them without numerical approximation.

## 3. The batch transition problem

The usual dirty recurrence for exact WLIS is:

  dp(v)=w(v)+max(
      best clean chain strictly before v,
      max_{u in D, u<v} [dp(u)+best clean chain in (u,v) rectangle] ).

Here u<v denotes strict dominance and the rectangle is (x_u,x_v)×(y_u,y_v). We accelerate all transitions from a fixed group of dirty sources U with known dp scores to a group of dirty targets V, assuming EVERY source strictly precedes EVERY assigned target. Section 7 explains how CDQ and value canonical groups ensure this; no assumption about all dirty points mutually compatible.

Let a0(u) be the number of A points excluded below/left of u, i.e. max(#A x<=x_u, #A y<=y_u). Define b0(u) likewise for B. For target v, a1(v)=min(#A x<x_v, #A y<y_v) and b1(v) similarly. The clean rectangle is exactly the two chain intervals

 A[a0+1 .. a1], B[b0+1 .. b1],

where an interval is EMPTY whenever its lower excluded count is at least its upper retained count. Crucially, u<v alone does NOT imply a0<=a1 or b0<=b1: the x- and y-count extrema can be in reverse order (for example u=(1,1), v=(3,3), and A contains (0.5,4)). Do not use prefix differences for such empty intervals.

**Four-group reduction.** Within a compatible source group U, build a two-dimensional canonical range tree on the integer attributes (a0(u),b0(u)). At each target v partition sources into four disjoint orthogonal quadrants according to a0<a1 versus a0>=a1 and b0<b1 versus b0>=b1. Each quadrant is decomposed into O(log^2(|U|+2)) disjoint canonical source groups; every source belongs to O(log^2(|U|+2)) groups of the data structure (binary primary tree on a0, secondary tree on b0 at every primary node). Ties go to the >= side. For each group and all its assigned targets:
* Both intervals empty: transition value before w(v) is max_u dp(u).
* A empty, B nonempty: transition is WB(b1(v)) + max_u [dp(u)-WB(b0(u))].
* B empty, A nonempty: transition is WA(a1(v)) + max_u [dp(u)-WA(a0(u))].
* Both intervals nonempty: use the remainder of Sections 3--6, now justified because a0<a1 and b0<b1 for EVERY pair in that canonical group.

The first three values are ordinary precomputed group maxima; all have exact source witnesses. The strict nonempty group restriction is important even with zero-weight points: it refers to point counts, not weight mass. Taking the maximum over all four quadrants and their canonical groups gives the complete compatible transition maximum. The extra group incidences cost only O((|U|+|V|)log^2(|U|+2)), aside from sorting/range-tree construction and polylogarithmic clean-prefix queries. Thus it suffices throughout the remaining algebra to assume both intervals nonempty for every source/target pair.

The clean optimum there is sum of weights of these two intervals minus the maximum capacitated incomparability matching flow induced between them (bipartite min vertex cover). Thus write

 c_u = dp(u)-WA(a0(u))-WB(b0(u)).

The best transition before adding w(v) is

 WA(a1(v))+WB(b1(v)) + max_{u in U} [ c_u - flow(a0(u)+1,a1(v); b0(u)+1,b1(v)) ].

We omit empty U. Negative c scores are allowed, using -infinity for absence. The rest derives O((|U|+|V|) polylog n) for this batch maximum, using only the dynamic clean summary interface.

For source u compute

 z_u = max(a0(u)+1, first A index i with r_i>=b0(u)+1),
 y_u = WB(b0(u)).

If no such A index use |A|+1. For target v compute

 e = min(a1(v), last A index i with l_i<=b1(v)),
 k = first A index i with r_i>b1(v),
 p = min(e,k-1),
 D1 = WB(b1(v)).

Use e=0 when no eligible i; k=|A|+1 when none. These indices are found by ordered binary searches: interval endpoints monotone; compare A coordinates with B_{j} to test r_i>=j (at least one B_j coordinate strictly below A_i) or l_i<=j (at least one B_j coordinate strictly above A_i). Handle first/last sentinels if B empty or j outside range.

The selected A supplies potentially intersecting the B demand interval are z_u..e, empty when z_u>e. Start greedy process at consumed demand y_u. All sources before z_u cannot match selected demands and all after e cannot match; those inside retained interval use lower bound max(L_i,y_u) automatically because greedy y never decreases, so original L_i works. Upper endpoint must be clipped to D1. For retained i<=p, original R_i<=D1; for i>p use constant R'_i=D1. Every i in clipped suffix has L_i<=D1, so it is a common-coordinate block. These statements also hold for zero weights and empty original neighborhoods, as in the width-two clipped-query proof. Three cases partition all sources exactly.

## 4. Case I: sources z_u <= p (common full-step sweep)

For every such candidate, apply full original greedy steps z_u,...,p to state (y_u,c_u), where each block summary transforms any state by

  y' = f(y),
  c' = c - g(y).

Then c'=c_u minus matched flow of the unclipped prefix. The batch maintains all competing states while processing source activations and TARGET PREFIX positions p in increasing A-index order.

### 4.1 Only two scalar maxima are needed

For all active source states (y,c), maintain just

  M0=max c,
  M1=max(c+y),

with both -infinity if no active source. This suffices exactly; no state BST, no output enumeration and no approximation.

Apply a whole clean block f=clamp(y+S,lo,hi), g=C-hinge(y-T), so each candidate becomes (f(y), c-g(y)). The first new maximum is

  M0' = max(M0,M1-T)-C,

because max_y(c+hinge(y-T)) = max(max c,max(c+y)-T). If f constant lo=hi, then M1'=M0'+lo. Otherwise the invariant T=hi-S implies

  hinge(y-T)+f(y)=max(lo,y+S)

for every real y (check lower plateau, linear region, upper plateau). Therefore

  M1' = max(M0+lo,M1+S)-C.

These are O(1) exact operations per block summary. For a new activated source (y_u,c_u), replace M0 by max(M0,c_u) and M1 by max(M1,c_u+y_u). No explicit set of states is needed; the two maxima may be achieved by different sources and every update formula still gives the exact independent maxima. A read-only terminal block correction g2=C2-hinge(y-T2) similarly returns max(M0,M1-T2)-C2. This is the constant-dimensional core of the batch algorithm.

The earlier draft implemented state sets with lazy split/join trees, but that machinery is unnecessary after the two-maxima identity. Weighted arbitrary real values are handled directly by these scalar summaries.
### 4.2 Event ordering and target suffix

Activate a source u at boundary z_u-1 (before its first retained supply step), inserting state (y_u,c_u). Process all source activation boundaries and target p positions in sorted order. From previous event position q to next position t, apply the combined clean A summary of steps q+1..t to live states. At a target p answer queries BEFORE activating sources with boundary p (those have z=p+1 and belong to Case II or III). All sources with z<=p are exactly live. Boundary ordering may include sentinel end-of-A but no target p beyond n_A. No source whose start is after a target prefix can be accidentally included.

If target clipped suffix p+1..e is empty, Case-I best value is M0. Otherwise collect its static-current clean block fields S2,Lmax2, replace Umin2 by D1-S2, and compute common-intersection g2(y)=C2-hinge(y-T2). Each live candidate has y<=D1: its starting y_u<=D1 by source-target compatibility, and every processed original R_i<=D1. Evaluate max(M0,M1-T2)-C2, without changing the two live maxima (different target suffixes are read-only queries). This exact score covers all Case-I sources including the clipped tail. If no live states, score -infinity.

Total events O(|U|+|V|), transfers and target queries polylog each.

## 5. Case II: sources p < z_u <= e (entire retained interval clipped)

Now source begins after original prefix boundary; every retained A step z..e uses clipped R'_i=D1. Thus common-coordinate formula applies to whole block. Define target constant

 D = D1-WA(e),

and source scalar s_u=c_u+WA(z_u-1). Recall ell_i=L_i-WA(i-1). For z=z_u,

 S=WA(e)-WA(z-1),
 Lmax=WA(z-1)+max_{z<=i<=e} ell_i,
 Umin'=D1-S=WA(z-1)+D.

Substitute in g=S-hinge(max(y_u,Lmax)-Umin') and expand:

 c_u - flow = -WA(e) + max{
     s_u,
     c_u+y_u-D,
     s_u + max_{z_u<=i<=e} ell_i - D
 }.

This exact algebra is crucial: target dependence is only D,WA(e), and range endpoints [p+1,e]. No propagation of arbitrarily many clean jump entries.

The first and second terms maximize source scalar s_u and c_u+y_u over z_u in [p+1,e], via ordinary range maxima on the z-indexed source set. For third term need

 max_{u:p<z_u<=e} max_{i:z_u<=i<=e} (s_u+ell_i).

Use an ordered pair aggregation monoid on the A index domain: each interval J stores
 P(J)=max source s_u with z_u in J,
 Q(J)=max ell_i with i in J,
 M(J)=max_{z_u<=i, both in J}(s_u+ell_i).
Concatenate adjacent left/right intervals by componentwise P,Q maxima and
 M=max(M_left,M_right,P_left+Q_right).
At a leaf i with sources, M=P+ell_i; if no sources, P=M=-infinity. Build a sparse dyadic tree only along O(|U| log n) paths to distinct source start indices, at missing child ranges obtain Q(J) from the clean summary interface of Section 2, with P=M=-infinity. Every source contributes fixed max weight to leaf. Store also range maxima of c_u+y_u and c_u for the other terms/cases. No clean A jump profiles are enumerated.

A query [p+1,e] combines O(log n) canonical ranges, retrieving missing-node Q directly from clean summaries. This gives all three Case-II maxima in polylog time after |U| polylog preprocessing. A sentinel z=|A|+1 has no associated ell and is used only in Case III; store its source scalars separately or with a -infinity Q leaf.

## 6. Case III: sources z_u > e

Selected source-side/target-side supply constraints leave no retained supply step. Matching flow=0, so take max c_u over z_u>e by the same source range maxima. This includes zero-length A rectangles and absence of eligible B neighborhood. If one entire clean chain is empty, all flows trivially zero and the whole batch simplifies to max source score. Empty B subinterval (b0=b1 for some pair) also works through the three case formulas: y_u=D1, clipped supply residual mass zero, total match0.

Take max of the three case scores, add fixed target WA(a1)+WB(b1) and w(v) to get exact transition. Complexity |U|+|V| times polylog n, temporary storage |U| polylog n, no dependence on total clean length except logarithms. Clean weights/geometry may change arbitrarily between union queries; they are held fixed only DURING one computation of the dirty DP.

## 7. Exact union/global and rectangle queries

Given arbitrary query rectangle R (unbounded for global), keep only dirty points in R, by scanning D. Compute for each such v its initial dp(v)=w(v)+best clean WLIS in R strictly southwest of v (dynamic width-two rectangle query), and after DP its final suffix value dp(v)+best clean in R strictly northeast of v. Every transition between dirty u,v in R uses the full open rectangle between them; it is contained in R, so the batch oracle above directly applies without altering clean chain structure for R. Clean-only candidate is the clean dynamic rectangle optimum inside R.

Process dirty points by CDQ on their x order, recursively finalize left dirty dp before right. At each split consider left dirty sources and right dirty targets. Sort left sources by actual y and decompose strict source y<target y prefix into O(log(B+2)) canonical intervals for each target. For each nonempty source group that is queried, ALL sources precede ALL its assigned targets in x and y. Apply the four-group reduction in Section 3 (strictly positive-length intervals versus empty) on the a0,b0 attributes, then run Sections 3--6 only for the canonical groups whose two intervals are nonempty; answer other groups by their exact scalar maxima. At one CDQ depth the initial y-canonical source and query occurrences are O(B log B); each is multiplied by at most O(log^2(B+2)) by the two-dimensional interval-count grouping. There are O(log B) CDQ depths, hence total source and query incidences O(B log^4(B+2)) before the polylogarithmic per-group work. Thus total O((B+1) polylog n), even with initial/final clean rectangle queries and sorting. The DP is exact by decomposing a chain at its consecutive dirty points, and concatenating each chosen clean gap. Dirty-only path with empty gaps is included. Temporary source-group trees may be freed after group evaluation, or conservatively retain O(B polylog n) per solve. No nearlinear static guide rebuild is needed.

## 8. Maintain the width-two core automatically, with at most 3k outliers

Maintain a partition C,D where C width≤2, and D consists of vertex-disjoint decreasing triples (three-element antichains). Each dirty point has a pointer to its triple. Every such triple in the current sequence must be hit by any set of points whose deletion leaves width≤2, hence the number of triples is ≤k, and |D|≤3k.

### 8.1 Find a width-three witness when attempting to insert q into C

Since C has width≤2, any decreasing triple in C+q contains q. Incomparability is strict NW/SE in tie-compressed coordinates.

* If q has both a NW and a SE neighbor in C, choose one of each; together with q they form a decreasing triple. Find them by the global clean x-tree min/max y searches.
* Otherwise all neighbors of q are on one side (or none); a triple containing q exists iff two of these neighbors are themselves incomparable. Existing incomparability components of C are ordinally ordered, so such a pair must lie inside one component. Neighbor components are contiguous; every entire intermediate component between extrema is FULLY incomparable to q, as in the width-two insertion proof. If an INTERIOR nonsingleton component exists, pick any of its incompatibility edges (any point has a nonempty opposite-chain interval there). Existence of such a record is found in the clean component BST by maintaining count of nonsingleton records in subtrees, and selecting any one in the index range. This yields two neighbors.
* Inspect the at most two boundary nonsingleton components (or one if both extrema in same). In its A and B chains the q-neighbor subsets are each contiguous intervals, found by the x/y threshold endpoints. Restrict to these two intervals. A decreasing pair exists iff some A_i in its restricted interval has r_i >= first restricted B index and l_i <= last restricted B index. In a nonsingleton connected comp all A neighborhoods are nonempty, so these two interval-overlap inequalities suffice; monotone endpoints give a contiguous eligible range by two searches. If nonempty return such A_i and B_j in the intersection; both are q neighbors and mutually incomparable. Singleton-run boundary cannot contain an incomparability edge.
* If no such pair exists, no new triple exists, so C+q still width≤2. Insert q with the proven positional width-two scheme (its component colors may flip automatically).

All operations above polylog; no large neighbor set enumeration. If the position represented by q is currently outside C (dirty or new), compare via its global outer x-rank key.

### 8.2 Updates

Insert a new point q: attempt to insert into C. If succeeds, D unchanged. If forbidden triple (q,p,r) found with p,r∈C, physically delete p,r from C, and put all three into D as a new disjoint witness. This keeps C width≤2 (it never inserted q) and preserves disjoint triples.

Delete q from C: remove it in width-two data structure; all D triples remain present/current. Delete q from D: dissolve its particular triple, remove q globally, and temporarily remove its other two members from D. Attempt to insert those two into C sequentially by the above rule. Each attempt either succeeds or creates a new triple using two points currently in C, hence disjoint from retained D triples. At most two attempts and four core deletions; the invariant restored. If first member reentered C and second yields a triple involving it, the same rule correctly moves it back to D; no additional attempt needed. Substitution = deletion then insertion. Weight assignment affects only the corresponding point's weight record (and width-two supply/demand summary if in C), not geometric triples. Physical zero-weight deletion/reactivation can alternatively be modeled as ordinary point operations.

All operations change O(1) triple records and O(1) width-two core membership operations, plus polylog search work. Outer global rank tree contains all active points, even D; moving between C and D does not alter its x key. As always, insertion creates its global rank-node before comparator uses it, deletion removes rank-node after geometry operations. C's internal x and component trees contain only clean points and compare via outer rank keys, whose relative order is stable.

After any update k may be different. The maintained disjoint triple witness packing is still present in the CURRENT sequence, so every deletion-to-width2 set must hit all of them and |D|<=3k remains exact as a bound without knowing k. No amortized charging to past k, predictions, or rebuilds.

## 9. Complexity, tests, and limitations

Width-two core structure uses O(n) records plus polylog balancing/aggregate operations, and all updates to it from each original update are O(1). The dynamic dirty set/triple pointers use O(n). Per-query union computation takes O((|D|+1) polylog n) <= O((k+1) polylog n), with B polylog scratch. Thus overall n polylog n peak space and nearlinear polylog initial preprocessing (start empty and perform initial point insertions into core/outlier structure without evaluating union query after each). Exact update-plus-global-answer time obeys current parameter k, while separate updates without asking answer can be polylog. Rectangle queries arbitrary unknown bounds.

Independent arithmetic check of Sections 4--6: 2,500 randomized monotone interval-incidence instances with varying lower/upper compatible source/target index bounds, 10,037 grouped target queries and 39,221 source-target comparisons. Explicitly compared clamp-collapse state propagation / three-case batch formulas to direct induced greedy matching per source. Zero failures. Companion tests independently verified scalar greedy summaries, dynamic weights, clipped rectangle matching against explicit max flow, and positional width-two component geometry. This does not replace the algebraic proof, and no complete production implementation of all linked structures has been benchmarked.

The surviving ordinary OMv lower in INSERTION-ONLY-OMV-LOWER-BOUND.md says arbitrary global weighted LIS updates cannot have exponent below 1/2 under OMv, even insertion-only/deletion-only. The present parameterized algorithm may be much faster on width-two-near sequences without contradicting that reduction; it makes no claim that an arbitrary sequence always has k=O(sqrt n). For sequences far from width two, k can be linear. It establishes a dynamic, value-exact structural route and genuinely online arbitrary decreases/deletions in its parameter regime, not the unrestricted open upper bound. Literature novelty not established.



