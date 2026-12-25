# Dynamic exact weighted LIS of width-two point sets in logarithmic time

Private research note, 2026-12-26. This is a structural fully dynamic theorem for arbitrary nonnegative real weight updates in a fixed width-two coordinate universe, not an arbitrary-width theorem. It is independent of the rectangle guide machinery. It overcomes the earlier observation that width-two dominance posets can have large cover-graph treewidth.

## 1. Statement

Let n distinct fixed ordered points form a two-dimensional strict dominance poset of width at most two, i.e. they can be partitioned into two increasing chains. Maintain arbitrary online nonnegative real weights on the fixed points, including deletion and reactivation by setting weight 0. After each weight change compute the exact maximum weight increasing chain. Deterministic O(log(n+2)) worst-case update, O(1) query, O(n log n) preprocessing to find chain partition/rank neighborhoods (linear preprocessing once the two chains are supplied), and O(n) storage. Arithmetic model: exact real comparisons, addition and subtraction, ordinary pointer/index operations. No weight magnitude parameter. A zero-weight vertex can be dropped from any selected chain, so this exactly supports deletions within fixed universe.

The key is a new constant-size composable summary for greedy capacitated interval matching with monotone endpoints, plus a special common-intersection lazy update identity.

## 2. Convert to weighted bipartite vertex cover / capacitated matching

Partition the universe into increasing chains A_1,...,A_p and B_1,...,B_q, each increasing in x and y. Such a partition can be found in O(n log n) by greedy patience partition (assign each incoming point to a chain whose last y is largest strictly below it, otherwise open a new chain; width bound two ensures at most two chains by Dilworth's theorem/standard patience dual). Alternatively supply the partition. Real ties can be made distinct by ordering equal y ranks in decreasing x order, preserving strict dominance.

The incomparability graph is bipartite, with sides A and B; independent sets are exactly chains. Thus maximum chain weight = sum of all vertex weights minus minimum weight vertex cover in the bipartite graph. The latter equals maximum capacitated bipartite matching flow: source→A_i capacity a_i=w(A_i), B_j→sink capacity b_j=w(B_j), edge A_i→B_j of infinite (or larger than total weight) capacity for incomparable A_i,B_j. By max-flow min-cut each finite cut corresponds to vertex cover and conversely. This holds for nonnegative real weights as well as integer capacities.

For fixed A_i, among B indices let X_i=# B_j with x_j<x(A_i), Y_i=# B_j with y_j<y(A_i). A_i and B_j are incomparable precisely when one of these comparisons holds and the other does not. Hence A_i's B-neighborhood is the integer interval

  [l_i,r_i]=[min(X_i,Y_i)+1,max(X_i,Y_i)].

The endpoints l_i,r_i are nondecreasing in i since both X_i and Y_i are. Discard A points with empty neighborhood from matching computations (their weights still enter total vertex weight). After discarding, every interval is nonempty and endpoints remain nondecreasing. If no interval remains, matching value is zero and LIS is total weight.

We will dynamically maintain the maximum real flow for arbitrary nonnegative supply a_i and demand b_j with this fixed monotone interval incidence structure.

## 3. Exact greedy matching, and scalar cumulative-demand process

Process A_i in increasing i. Match its available supply to the earliest remaining eligible demands B_j, in order of increasing j, until either supply exhausted or no remaining demand in [l_i,r_i]. Unmatched demand strictly before l_i can be discarded since later l's never decrease.

This greedy maximizes total matched mass. Exchange proof: assume an optimal flow already agrees with greedy on preceding sources. For source i, fill its earliest eligible residual demand greedily. If some mass of that demand is assigned to a later source k and source i instead assigns that amount to a later demand j', swap the equal amounts: if the earlier j was eligible for k then l_k<=j<=j', while j'<=r_i<=r_k, so later k can take j'. If i has unused supply, transfer later source's mass to i without changing total, or match unused residual demand and increase total (the latter would contradict optimality). If earlier demand is unused and i uses a later demand, shift i's assignment to earlier. Repeat over greedy allocation amounts; for finite graph one can perform these exchanges in finitely many steps on demand/source endpoints, each saturating either a greedy amount or a flow variable. No earlier source is modified. Thus an optimal flow agreeing with the greedy prefix extends to agree with i, and induction proves optimality. This is a fractional exchange proof and does not require integrality.

Define cumulative demands B(j)=sum_{t<=j} b_t, B(0)=0, and real endpoints

 L_i=B(l_i-1), R_i=B(r_i).

Use a real scalar y for all demand mass already consumed OR discarded by preceding sources. Initially y=0. Because R_i nondecreasing and y<=previous R, y<=R_i at the next greedy step. First discard to y0=max(y,L_i); then match as much as possible, giving new consumed coordinate and newly matched mass

 f_i(y)=min(max(y,L_i)+a_i,R_i),
 g_i(y)=f_i(y)-max(y,L_i)=min(a_i,R_i-L_i,R_i-y).

Actual inputs always satisfy y<=R_i, so g_i is nonnegative. For the summary algebra we may extend these formulas to arbitrary real y, allowing formal negative losses outside valid inputs; identities remain exact and final evaluation at 0 is valid. The maximum matching mass is sum of g_i along the scalar composition.

## 4. Constant-size block summaries

Write clamp(z,l,r)=min(max(z,l),r) and hinge(z)=max(0,z). Any contiguous sequence of source steps has a summary of the form

 S = sum of supplies in block,
 f(y)=clamp(y+S, lo, hi),
 g(y)=C-hinge(y-T),

where f is final consumed coordinate and g total matched mass starting at y; lo<=hi. Additionally, if lo<hi (nonconstant f), then T=hi-S.

For a single step (a,L,R),

 S=a,
 lo=min(L+a,R), hi=R,
 C=min(a,R-L), T=R-C.

Direct substitution proves f,g and the invariant.

Composition of block 1 followed by block 2 uses S=S1+S2, lo=f2(lo1), hi=f2(hi1). Standard clamp identity gives f2(f1(y))=clamp(y+S,lo,hi). Matched function g=g1(y)+g2(f1(y)).

Case lo1=hi1: f1 constant. Put
 C=C1+g2(lo1), T=T1.

Case lo1<hi1: T1=hi1-S1. Put
 C=C1+C2-hinge(lo1-T2),
 T=clamp(T2,lo1,hi1)-S1.

Proof: hinge(f1(y)-T2) equals
 hinge(lo1-T2) + hinge(y-(clamp(T2,lo1,hi1)-S1)) - hinge(y-(hi1-S1)).
This follows by considering T2 below, inside, or above [lo1,hi1]. The last hinge exactly cancels g1's hinge (since T1=hi1-S1); the resulting g has the displayed form. If the composed f is nonconstant, both f1 and f2 are nonconstant, and T2=hi2-S2 intersects the linear-input region with T2>lo1. Then hi=f2(hi1)=min(hi1+S2,hi2) (the lower clamp cannot produce the upper bound of a nonconstant function), so T=min(hi1,T2)-S1=hi-(S1+S2). This establishes the invariant by induction. If composed f constant no T relation is needed. Every join uses O(1) operations.

## 5. Extra summaries for lazy endpoint changes

Store additionally

 Lmax=max_i (L_i-S_before_i),
 Umin=min_i (R_i-S_through_i),

where supply-prefix sums are local to the block, S_before_i excludes a_i and S_through_i includes it. For concatenated children,

 Lmax=max(Lmax1,Lmax2-S1),
 Umin=min(Umin1,Umin2-S1).

For one step Lmax=L,Umin=R-a. These fields cost O(1) per join.

### 5.1 Uniform translation of both endpoints

If every L_i and R_i in the block increases by real δ, then f_new(y)=δ+f_old(y-δ), g_new(y)=g_old(y-δ), by induction through the greedy scalar process. Thus S,C unchanged; lo,hi,T,Lmax,Umin each shift δ. This is an O(1) lazy translation rule on ANY block.

### 5.2 Common-intersection identity (the important new part)

Suppose all original demand-index intervals [l_i,r_i] within a block have a common index j. Then there exists real coordinate z0 with L_i<=z0<=R_i for all i (e.g. B(j-1)). This is true even when b_j=0. In normalized variable x=y-supply prefix, each step is

   x <- max(x, ell_i), where ell_i=L_i-S_before_i,
   x <- min(x, u_i), where u_i=R_i-S_through_i.

Its loss in matched mass relative to full supply a_i equals the amount by which the second (upper) clamp decreases x. Indeed the lower clamp represents discarded demand; the later upper clamp means unfinished supply. Therefore total matched = S - total decrease at upper clamps.

For every i<j within the block we have

 ell_j=L_j-S_before_j <= z0-S_through_i <= R_i-S_through_i=u_i,

using nonnegative supplies. So any later lower clamp can be exchanged to before an earlier upper clamp without changing either composed map OR the amount of decrease at that upper clamp. To check: for lower threshold ell<=u, lower raise max(x,ell) and upper lower min(x,u) commute, and upper decrease remains max(0,x-u) because ell<=u. Reorder all lower clamps before all upper clamps. All lower clamps collapse into max(y,Lmax), and all upper clamps collapse into min(x,Umin) with total decrease hinge(max(y,Lmax)-Umin).

Consequently for ANY such common-intersection block,

 f(y)=S+min(max(y,Lmax),Umin),
 g(y)=S-hinge(max(y,Lmax)-Umin).

In constant-size summary parameters this is

 lo=S+min(Lmax,Umin), hi=S+Umin,
 C=S-hinge(Lmax-Umin), T=max(Lmax,Umin).

The formula remains correct if Lmax>Umin (constant f). Crucially, if ONLY the R endpoints of such a block shift uniformly by δ, and its common-intersection property remains true, update Umin+=δ and recompute lo,hi,C,T by these equations in O(1), without descending to individual source steps. Lmax unchanged.

This is not claiming arbitrary uniform upper-bound shifts on arbitrary nonintersecting intervals are lazy-composable. The common-index condition is essential and will be guaranteed by the actual demand-update range.

## 6. Dynamic weights by lazy segment tree

Build a fixed balanced segment tree on the retained nonempty source intervals in A order. Each node stores the summary above of its block and pending shifts of L,R endpoints (two real lazy tags). Also store a fixed boolean 'common-index': max l_i <= min r_i in this block, checked from first/last endpoints by monotonicity. It depends only on the fixed incidence geometry.

For any node lazy update with equal shifts dL=dR, apply translation in Section 5.1, accumulate tags. For unequal shifts, require node's common-index condition (guaranteed below). Shift Lmax by dL and Umin by dR, recompute summary by Section 5.2, accumulate tags. When pushing tags to children, an unequal shift is valid because every descendant of a common-index node also has a common index. If accumulated tags become equal, translation suffices. Child composition uses Section 4 and the Lmax/Umin join. A supply update at one leaf, after pushing old tags, knows its current L=Lmax, R=Umin+old S; recompute the leaf with new a, then update ancestors.

A demand weight b_j changed by δ induces:

 * R_i shift δ exactly for r_i>=j;
 * L_i shift δ exactly for l_i-1>=j, i.e. l_i>j.

Both sets are suffixes of A order; the second begins no earlier because every retained interval satisfies l_i<=r_i. The difference band is precisely the contiguous set l_i<=j<=r_i. All intervals in that band contain common index j. Find the two suffix boundaries by binary search on fixed r and l endpoints. Apply a lazy R-only shift δ to the difference band; every segment node wholly covered by this band satisfies common-index. Apply a lazy both-endpoints shift δ to the remaining suffix l_i>j. Each is a standard contiguous range update in O(log n) worst-case, all visited joins O(1). If δ is negative (deleting/reducing demand), current nonnegative demands still preserve common-coordinate property in every affected node because it is driven by common integer index j, not positivity of b_j. Pushing older tags remains correct by the fixed geometrical common-index predicate.

Maintain total vertex weight separately. Flow after every update is exactly g_root(0) by greedy lemma and composition. Output total-weight minus this value. If retained A set is empty flow=0. Preprocessing compute prefix B sums and all neighborhood endpoints (two pointers O(n) once partition given), build leaves and segment summaries in O(n). Find the chain partition in O(n log n) if not supplied. Each update O(log n) worst case, each query O(1), storage O(n). Unmatched A points with empty neighborhood only change total weight. B with no eligible A still uses the same suffix-bound rules, although maximum matching remains unchanged if appropriate.

## 7. Empirical sanity (not the proof)

Independent pure-JS small checks, integer masses:
* 5,000 random monotone L/R arrays: tested composed f,g against direct step execution over many input y, and common-intersection formulas over subblocks satisfying the condition. All matched.
* 1,500 random monotone interval-incidence arrays, 150,000 interleaved arbitrary supply/demand weight updates using the lazy two-endpoint rules. Root summaries matched direct greedy every step; every twentieth step additionally matched an independent augmenting-path bipartite max-flow implementation. Zero discrepancies.

These tests check scalar formulas and maximum flow, but are not substitutes for Sections 3--6 exchange/composition proof. Exact real-weight formulas are analytic, not integrality dependent.

## 8. Scope and next questions

This proves fixed-universe width-two dynamic WLIS with arbitrary unknown weight changes (including deletions), unlike our small dirty-antichain-only theorem. It does not require the changed set to be an antichain and does not bound the cardinality length of a chain. The previously noted width-two grid-minor obstruction concerns cover graph treewidth, not this bipartite incomparability-flow representation.

The result does not yet support arbitrary new coordinate insertions that require changing the partition into two increasing chains. Deletion/reactivation at previously fixed coordinates is handled by zero weights. A possible next route is dynamic connected components of the incomparability graph: distinct components are ordered by dominance and can flip their two chain colors independently, so positional updates may be maintainable by splitting/merging balanced sequence summaries. This is not proved here.

Extending the scalar common-intersection method to width>=3 would require a different mechanism: incomparability graph is then multipartite, maximum-weight independent set is no longer ordinary bipartite min-cut, though the underlying permutation graph remains a polynomial-time class. No general dynamic theorem is claimed. Literature novelty is not yet established.

