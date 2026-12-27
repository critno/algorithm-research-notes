# Dynamic substring complexity via a position-free BWT-run statistic

Research note, December 27, 2026.

## 1. Main result and scope

For a text T of ordinary length n, define d_k(T) as the number of distinct length-k substrings, and its normalized substring complexity

    delta(T) = max_{1≤k≤n} d_k(T)/k.

An empty text may be assigned delta=0. We give a deterministic dynamic structure with soft O(n) space and preprocessing, soft O(sqrt(n+1)) worst-case update time under single-character insertion/deletion/substitution, rotation, and arbitrary-length cut-paste, and polylogarithmic queries for d_k at any specified k and for delta(T) exactly. In addition, relative to one fixed preprocessed base text, an independent arbitrary-length copy-paste query can return these statistics within soft O(sqrt(n+1)) time, without building a new suffix array. It may maintain the full new piecewise-linear length profile implicitly. These results count **different strings**, not occurrences or subsequences.

The total number of distinct substrings and the multiset histogram of LCP values are also maintained with no extra asymptotic cost. However, the total-count-only problem already has a faster polylogarithmic-update result in our earlier project; we do not claim to improve that simpler problem. The newly important outputs here are the complete length spectrum, arbitrary individual length queries, and its nonlinear normalized maximum delta. Furthermore, Fischer et al., arXiv:2610.39482 (2026), already use irreducible PLCP values for static computation of the length profile in O(n+r log r) time and O(r) working space; that static idea is properly prior art. Our new run statistic avoids the need to know where the irreducible PLCPs are in the text and is invariant under changes of within-color suffix order, which is the key for dynamic edits.

The same statistic yields an exact O(r)-breakpoint representation of the length profile of an arbitrary virtual fragment or power-fragment concatenation from our static base index, including a succinctly exponential power description, in soft O(s(r+1)) time. The extra dependence on s and virtual-input capability comes from our earlier fragment rank/select theorem; static PLCP histogram compression itself is not newly claimed.

Here and below the word RAM has sufficient bits to hold a position in the maximum permitted text length N_max and alphabet symbols. All polylogarithmic factors can be expressed in n+2 and N_max+2; use the ordinary word-RAM convention that N_max is polynomially bounded in the size parameter, or state these factors explicitly in N_max for arbitrary long-running sequences. Arithmetic comparisons involving products of a constant number of word-sized positions/values use a constant number of words. The claimed running time does not require a unit-cost arithmetic operation on an arbitrarily large integer. The earlier dynamic-SA/string-store primitives remain the same ones as in the SRE structures.

## 2. Exact histogram identity using two quantities per color run

Append a unique sentinel \$ smaller than other characters to T, and put N=n+1. All suffixes of S=T\$ are distinct. Let p_i be the LCP of suffix starting at position i and its lexicographic predecessor, with p_i=0 if it has no predecessor. In particular p_N=0 because the sentinel suffix is lexicographically first. Use cyclic convention p_0=p_N for convenience only. The BWT color of a suffix at i is S[i-1] when i>1, and \$ at i=1. These colors in suffix order form contiguous maximal monochromatic runs.

For each run R define:

* u_R = LCP(last suffix of the immediately preceding run, first suffix of R), or 0 if R is the very first run.
* v_R = LCP(last suffix of the immediately preceding run **of the same color**, first suffix of R), or -1 if no earlier run of that color exists.

The two prior runs in these definitions are generally different. These definitions make sense for any lexicographically sorted colored family of finite strings, even one obtained by deleting arbitrarily many suffix rows from a full snapshot.

**Lemma 1.** For the full suffix family of S, if h_k=#{i in [1,N]:p_i=k}, then for all integer k≥0,

    h_k = sum_R ( [u_R≥k] - [v_R≥k] ).

Proof. For a suffix whose row is not the first of its BWT run (both it and its lexicographic predecessor have the same preceding symbol a), the LF transformation sends these two suffixes to adjacent suffixes in the a-starting block, by prepending a. It follows that p_i=p_{i-1}-1. The sentinel color is unique, so such a reducible position never has i=1.

For a suffix at a run head i, its p_i is u_R by definition, including the lexicographically first suffix for which u_R=0. If the color is an ordinary symbol a and there is an earlier same-color run, the LF transformation again sends the last preceding occurrence of color a and this row to adjacent a-starting suffixes. Hence p_{i-1}=1+v_R. If there is no preceding a-colored row, the suffix at i-1 is the first suffix beginning with a; its predecessor begins with a strictly smaller symbol (or is absent), so p_{i-1}=0 and v_R=-1. Finally if i=1, its color is the sentinel, no earlier row has that color, and under our cyclic convention p_{i-1}=p_N=0. Thus at every run head, v_R=p_{i-1}-1, including all boundary cases.

Now telescope:

    sum_i ([p_i≥k] - [p_{i-1}-1≥k])
      = sum_i ([p_i≥k] - [p_i≥k+1])
      = h_k.

For every non-head (reducible suffix), the summand is zero because p_i=p_{i-1}-1. Every head contributes exactly the displayed difference of u_R and v_R terms. This proves the lemma, including k=0. There is no actual sentinel wraparound LCP being used; the cyclic indexing in the telescope is only a reindexing and the special i=1 case above was handled explicitly. End.

This formula differs from representations that require the positions of irreducible PLCPs and their text-order interval lengths. Both u_R and v_R are computed directly from the run sequence and LCP comparisons. The formula can involve negative signed contributions even for a full suffix family; after summing, h_k is of course a nonnegative histogram.

## 3. Compute all distinct-length counts and delta

For n ordinary text characters and any 1≤k≤n,

    d_k = n-k+1 - # {i:p_i≥k}.

Indeed, sorted suffixes that are at least k characters long contribute their first length-k prefix when it differs from their lexicographic predecessor's prefix. There are n-k+1 candidate starts. A shared prefix of length k necessarily occurs wholly in ordinary characters, since distinct suffixes cannot share the unique sentinel, so the p_i≥k correction is always within those candidate starts.

Summing Lemma 1 from k to infinity and writing t_+=max(t,0) gives

    d_k = n-k+1 - sum_R (u_R-k+1)_+ + sum_R (v_R-k+1)_+ .   (1)

The case v_R=-1 simply contributes zero to every k≥1. Also,

    sum_i p_i = sum_R (tri(u_R)-tri(v_R)),
    tri(t)=t(t+1)/2 for t≥0, and 0 for t=-1.

Thus the total count is n(n+1)/2 minus this sum, and each d_k may be obtained from two ordered multisets of u and v storing subtree counts and sums. These support a hinge sum over values t≥k by computing sum(t)-(k-1)count(t). One characterized run insertion, deletion, or value change costs only polylogarithmic time and yields O(log(n+2)) individual length and histogram queries.

The function of k in (1), extended by the same expression for real k≥1, is piecewise affine with slope changes at u_R+1 and v_R+1. There are at most O(r) breakpoints. Static computation of delta therefore requires only sorting these points and checking the endpoints of each integer-length piece, since (A+Bk)/k=B+A/k is monotone on that piece. The exact numerator and denominator of delta fit in a constant number of words.

The main remaining task for full dynamics is to maintain the run terms under an edit. Maintaining their literal suffix-start positions would not suffice, because those positions may change in large numbers.

## 4. The run statistic is invariant under internal-color reordering

Consider two colored sorted families, where distinct-color comparisons (order and LCP lengths) are preserved between corresponding rows. Duplicated rows of a type-offset label are also allowed, provided every type-offset label remains present at least once, and all comparisons between two distinct colors depend only on those labels.

**Lemma 2.** The ordered sequence of run colors and their u_R,v_R values is preserved, after identifying corresponding monochromatic runs. The identities of first/last rows inside a run may change.

Proof. For one color a, two a-colored rows are in the same maximal run exactly when no row of a different color lies between them in lexicographic order. This is determined by which side of all different-color rows they lie on. Consequently varying the relative order of a-colored rows with exactly the same relation to all different-color rows cannot change their run. Duplicating such rows cannot create a separator. The order of two existing different-color runs is directly determined by cross-color order, and the order of two same-color runs is fixed by an intervening different-color row. Hence the run pattern and its global and same-color adjacencies are preserved.

For adjacent runs R,Q of different colors, the LCP of their boundary rows is the maximum LCP among all pairs x∈R,y∈Q. This follows from the usual interval property of lexicographic sorting: for any x≤x'≤y'≤y, LCP(x',y')≥LCP(x,y). In particular the closest pair across the boundary attains the maximum. Therefore u_Q is determined by the cross-color LCP matrix on the run memberships and is invariant.

For two consecutive runs R,Q of the same color a, there is at least one row z of a different color lying strictly between the runs. For all x∈R,y∈Q,

    LCP(x,y) = min(LCP(x,z), LCP(z,y)),

since x≤z≤y in lexicographic order. Both LCPs on the right are cross-color LCPs and so are invariant. The same closest-pair property implies that the LCP of the last row of R and first row of Q, namely v_Q, is the maximum over all such pairs. It too is invariant. Repetition of identical type-offset supports does not change any of these maxima. The absent-run constants u=0 and v=-1 are determined solely by the run order. End.

For clarity, this lemma does not assert that the identities or text coordinates of the boundary rows are invariant. It also does not require that same-color LCPs within a run stay unchanged. Only the stated cross-color information matters.

## 5. Transfer across an edit by the periodic endpoint cover

Our prior single-character and block rearrangement sensitivity proofs furnish the following stronger cover property. Express the old and new circular marked strings as arrangements of the same constant collection of unchanged block types, plus at most O(1) exceptional rows for a single-character edit. For a cut-paste, rotation, or independent copy-paste, all block types are preserved and their multiplicities are at most two. For an ordinary character substitution/insertion/deletion, the common old/new block is the unedited part around the cut, with the edited character and its immediate exceptional boundary discarded.

Index internal rows of every block by the remaining length to its end. A distinct-color pair whose LCP reaches one block's boundary forces precisely the cross-type endpoint equation of the earlier block-movement proof. Partition offsets into intervals of half the prefix scale; by Fine--Wilf each qualifying cluster has at most three endpoint offsets needed for a cover. Choosing prefix scale ceil(sqrt(n+1)) gives O(sqrt(n+1)) discarded rows on each side, and can be carried out deterministically in soft O(sqrt(n+1)) time with persistent PILLAR IPM/LCE. The cover deliberately includes *every* possible different-color pair that reaches a boundary, not just pairs whose final LCP happens to differ. The unique sentinel is just a singleton type; its boundary rows are among the discarded ones when needed.

Every remaining cross-color comparison now differs strictly **within the two unchanged block contexts**, so its LCP and its first differing symbols are identical before and after the operation. In particular its lexicographic order is identical as well. The order used in this section is ordinary suffix order of T\$, so apply the cover to forward contexts rather than to the reversed contexts used for SRE. The combinatorial cover proof is orientation agnostic. For a single copy-paste new retained rows belonging to the same type-offset only duplicate identical cross-color comparison relations. Therefore Lemma 2 implies that the retained run sequence and its (u_R,v_R) statistic are identical between the snapshots.

We can consequently maintain the aggregate in (1) by:

1. virtually deleting every selected old row, one at a time;
2. executing the actual edit and transferring the resulting run representation to the new retained rows without changing their aggregate contributions;
3. virtually adding the selected new rows, one at a time.

At the intermediate states (where arbitrary rows are absent), the signed run aggregate is still defined by §2. It need not be the histogram of any actual text. This does not cause a problem: its invariance is Lemma 2, and the histogram equality of Lemma 1 is used only at the two full actual suffix families. This distinction avoids any invalid reliance on LF being closed under arbitrary row deletions.

The number of virtual row operations per edit is O(sqrt(n+1)). We next prove that each can be processed locally, with no scan of a long affected run.


## 6. Polylogarithmic maintenance of the run representation under one virtual row operation

Work within one fixed snapshot. The complete suffix rank/select/access/LCE oracle is available. For any rank interval, obtain exact counts of any specified BWT color a via the LF rank-prefix identity: for a non-sentinel a and a suffix Q at rank boundary t, the number of a's before t equals rank_<(aQ)-rank_<(a), with the terminal boundary handled by character totals. The sentinel color is unique at the rank of S itself. Maintain the O(sqrt(n+1)) virtual exclusions in total and per-color structures ordered by the fixed snapshot ranks; subtract their counts to obtain active row and active-color counts. A balanced search tree with subtree counts suffices. First/last active row in an interval is found by binary search over these active counts. An arbitrary color count or comparison of interval size with same-color count never scans an entire alphabet.

Represent each current monochromatic run by *any* active representative row, and keep its color, cached u/v values, and its neighbors in a global list and a same-color list. Maintain balanced search trees of run representatives globally and for each color, ordered by current suffix rank. The keys can be compared by finding the rank of the representative's stable row ID via the snapshot oracle. The tree need not be stored with immutable numerical ranks. Distinct runs preserve the order of their representatives when moving between the retained old/new snapshots by Lemma 2; for same-color runs there is an intervening different-color row, which forces their order. Thus the global and per-color search trees remain valid when the underlying text is edited.

### 6.1 Finding containing runs and endpoints

Given an active suffix rank x, search the global representative tree for its predecessor/successor representative. Its containing run is one of these at most two candidates (or the representative itself). Test membership by checking that the candidate representative has the same color as x and all active rows between the two ranks have that color, using active counts. This test is exact even if another run of the same color lies elsewhere.

Given a representative rank and its color, find the maximal contiguous monochromatic active run around it by binary searches to the left and right. The property that all active rows in the interval are of that color is monotone as one extends the interval. Excluded positions at the ends are skipped by finding first/last active row. This uses only polylogarithmically many rank/select and count operations. Endpoints are not stored as permanent representatives; they can be recovered whenever needed in the current snapshot.

### 6.2 Local topology changes

For insertion of an inactive row, find its active predecessor and successor ranks before adding it, if present, and their containing runs. There are only these cases:

* both neighbors in one run: if the new row has that color, that run survives, possibly with changed endpoints; otherwise this run splits into two pieces separated by a new singleton run;
* neighbors in two distinct runs (which must have different colors): the new row extends one run if it matches its color, or forms a new singleton between them;
* one or both neighbors absent: the analogous end insertion or first run.

For deletion, locate its containing run first and inspect its remaining active count. If nonempty after deletion, it remains one monochromatic run and a new representative is chosen if the old one was removed. If now empty, remove it and merge the two global neighbors if they have matching colors. Each operation creates/deletes/modifies only O(1) run handles, and the global and per-color lists/trees can be updated with O(1) searches and edits. For a split, use the active predecessor and successor on each resulting side as representatives; for a merge retain any surviving representative. If an old run needs its new size or endpoints, use §6.1 on the appropriate snapshot, not its stale cached values.

### 6.3 Exactly which cached statistics can change

Changing a run's endpoints or predecessor affects its own u and the u of its following global run. It affects its own v and the v of its following run of the same color. A new run or deleted run likewise changes the corresponding predecessor relations for only its immediately following global and same-color runs. These are all possible dependencies: the u/v definitions consult only those predecessor endpoints. Therefore after one virtual operation, all affected terms lie among the O(1) changed/new/deleted run handles and their O(1) old and new successor handles in the two lists.

Use the before- and after-operation neighbor pointers to collect this set, including the old same-color successor even when a newly inserted color had no run in the local global region. For any surviving affected run, subtract its stored old contribution once, recover its actual first/last active suffix positions and those of the appropriate predecessor runs using §6.1, and recompute u/v by LCE. Add the updated contribution. For each removed run simply remove its cached contribution; for a new run add its new one. Duplicates in the constant-sized affected-handle set are suppressed. This accounts for a surviving outside run precisely when its value may change, without assuming its own membership changed. It also handles removal or addition of the first run and the first run of a color, by using the absent-predecessor constants.

Thus both the run representation and its aggregate change by O(1) terms and polylogarithmically many snapshot oracle operations per virtual row.

### 6.4 Transfer representatives after rearrangement or copying

For a true unique-row edit or cut-paste, stable row IDs are mapped to their new positions by the standard order rope. Deleted old rows are excluded and retained representatives have matching IDs in the new retained family. By Lemma 2 their representative keys remain in the identical global order and per-color order, even if their internal positions within runs change. Cached contributions do not change.

For an independent copy-paste query, retained type-offset labels have extra instances, but the run memberships modulo repeated labels, sequence, and cached values are still identical. Keep a representative from the original instance (which exists because the original block types are preserved). Its mapping to the new coordinate is lazy through the constant number of fragment offsets. Crucially we do not store or rely on old run sizes or endpoints. At any future local operation they are queried in the actual new virtual family; duplicate active instances are counted in that oracle. This is why one need not insert every copied row. Any cached u/v unaffected by local operations remains valid by Lemma 2.

This finishes the dynamic maintenance of (1). An ordinary order-statistic multiset for u,v already supplies exact d_k, LCP histogram and total counts. For delta(T), we additionally use the following independent numeric data structure.

## 7. Maximum normalized length complexity under signed hinge updates

We require a general data structure on integer x∈[1,U], where U≥N_max bounds every possible ordinary text length. The value function is

    y(x)=n+1-x - sum_R (u_R+1-x)_+ + sum_R (v_R+1-x)_+ .

Every insertion/deletion/change of a run term changes y by at most two affine additions to prefixes [1,u_R] or [1,v_R] (empty for nonpositive endpoints); note the off-by-one: the hinge (t+1-x)_+ is positive exactly on integer x≤t. A change of ordinary text length adds a constant to all y. We maintain point access y(k), and the maximum y(x)/x over the whole domain. At the full suffix snapshots y(x)=d_x for x≤n; if x>n, every hinge is zero and y(x)=n+1-x≤0. For a nonempty text delta≥1, so the maximum over [1,U] is exactly delta(T). For an empty text return its convention separately. The extended domain need not be allocated explicitly.

### 7.1 A range-affine upper-hull tree

Use the implicit balanced binary segment tree on integer [1,U]. At each currently represented node with interval [l,r], keep the upper convex hull of the points (x,y(x)) for x within that interval, in increasing x order without internal collinear vertices. Keep the interval endpoint values and an affine flag, plus a lazy affine tag y→y+A+B x. Entirely affine intervals are **collapsed** into a single node with hull consisting of their endpoints (one point if l=r), and no children.

For a full-cover affine update, the transformation is an invertible vertical shear plus translation. It preserves all x coordinates, upper-hull vertex identities, and the order of slopes (every slope gains B). Thus update the lazy affine tag, endpoint values, and hull's lazy tag in O(1) time. For a partial update of a collapsed interval, split it into two affine intervals by interpolating endpoint values; when its length is at least two the slope is integer because all integer x values are integers. Otherwise the node is a singleton. For a noncollapsed node push its lazy transform to both children. Recurse on the affected child or children. If afterwards both children are affine and all their endpoint points lie on one common line, collapse the parent; this constant-time test exactly says the parent's entire set of points is affine. Otherwise rebuild its upper hull from the children's hulls, by the tangent procedure below. A prefix update visits O(log(U+2)) nodes and fully-covered siblings. There is no dependence on the prefix length.

Store hull sequences in a balanced split/concatenate rope with persistent structural sharing; a lazy affine transform is represented by a combined tag at the root, not by adding a new unary wrapper. Standard AVL or weight-balanced binary sequences with subtree sizes and exact lazy tags permit index access, split, concat in O(polylog U) time. Every operation creates only polylogarithmically many new rope nodes. The parent hull is the retained prefix of the left child's hull and retained suffix of the right child's hull joined by one tangent. Persistent rope operations realize that merge without copying either long surviving part. No random hashing is necessary.

### 7.2 Exact upper tangent in polylog time

Let L and R be two upper hulls with disjoint increasing x intervals, all x of L strictly smaller than all x of R. For a rational slope m define their support values

    F_L(m)=max_{(x,y) in L}(y-mx),     F_R(m)=max_{(x,y) in R}(y-mx).

A support maximum on a concave upper hull is found by binary search on its decreasing edge slopes; ties may return the first/last support vertex. With balanced-rope accesses this takes polylogarithmic time. The difference D(m)=F_L(m)-F_R(m) is continuous and strictly increasing. To prove strictness, for m2>m1 use a left maximizer at m1 and a right maximizer at m2 to obtain

    D(m2)-D(m1) ≥ (m2-m1)(x_R-x_L)>0.

As m tends to minus/plus infinity the sign is negative/positive, respectively, by disjoint x ranges. Thus there is exactly one zero m_*, the common upper-support tangent slope.

On each hull independently, binary search its decreasing edge slopes using the signs of D at those slopes. If a tested edge slope is exactly the zero, determine the leftmost support vertex of L and rightmost support vertex of R at this m_*; their chord is the tangent, with collinear intermediate points safely removed. Otherwise the signs locate m_* strictly in a gap between that hull's adjacent edge slopes (possibly an unbounded end gap). The support vertex is precisely the vertex after the edges of slope greater than m_*; find it from the binary search index. This identifies both unique support vertices without having to approximate or iterate over real numeric slope values. The connecting chord slope is then necessarily m_* by the equality of the two support values. When a hull is a singleton, its support vertex is immediate. All slope and support-value comparisons use exact cross products; there is no numerical precision assumption.

The desired merged upper hull is the prefix of L ending at its leftmost tangent support vertex and the suffix of R beginning at its rightmost tangent support vertex. The discarded portions lie below the tangent line, and the retained edge slopes concatenate in decreasing order; choosing extreme support vertices removes collinear duplicate interior points. A polylogarithmic number of index accesses and arithmetic operations finds the bridge, then two persistent splits and a concat realize it. This proves that rebuilding each visited node's hull in §7.1 costs polylogarithmic time.

### 7.3 Query and storage

On an upper hull with x>0, the ratios y/x form a unimodal sequence in increasing x (ties allowed). If the ratio decreases or stays equal along a hull edge, that edge's slope is at most the right endpoint's ratio; all later edge slopes are no larger, so the ratio cannot subsequently increase. Thus binary search identifies the maximum, returning exact numerator/denominator. It suffices to examine the upper hull because for each x the upper envelope dominates that point, and along a line segment of the hull the ratio is monotone or constant. Point y(k) can be queried directly by descending the interval tree and reading/interpolating an affine node, accumulating its tags. Both queries take polylogarithmic time.

The function y has at most O(r+1) discrete slope-change locations (each run contributes at most two hinges), with r the number of currently active runs, including the virtual intermediate states. Every non-affine node contains at least one nonzero discrete second difference strictly inside its interval. At each depth, such non-affine intervals are disjoint; hence there are O(r+1) non-affine nodes at that depth, and the total represented nodes (including affine children) are O((r+1)log(U+2)). Every upper hull of such a point set has at most a constant plus the number of slope-change points in its interval, since internal points of an affine segment are collinear and unnecessary. At each depth the total number of hull vertices is therefore O(r+1), and across all depths it is soft O(r+1). A balanced rope representation of a hull uses O(vertex count) nodes. The total number of distinct rope nodes reachable from all *current* segment-tree nodes is no larger than the sum of these sizes; sharing only decreases storage. Thus live hull storage is soft O(r+1).

We can retain amortized polylog running time immediately by ordinary reference counting of immutable rope nodes. To achieve worst-case updates in the stated soft O(n) total memory, do not recursively free a long unreachable rope synchronously: queue reference-decrement events and process an amount of reclamation proportional to a fixed upper bound on newly allocated nodes and root changes of the current operation. Every allocated rope or interval node creates only a bounded number of child references; reference decrements released during its freeing are charged to the node's creation. The current rope DAG is acyclic. During any consecutive interval of operations that starts with an empty reclamation backlog, all old nodes that can become dead number at most the live storage at its start, and all later nodes charged to releases are bounded by the operations' total allocations. If the backlog never empties during that interval, the scheduled service can match those later allocations and root changes at a sufficiently large constant factor. Thus the amount of outstanding reclamation and unreachable storage is bounded by a constant multiple of the earlier live-storage bound plus one-operation allocation. If it empties, restart this accounting. Since each operation's allocation and root changes are polylogarithmic and all full-text virtual states contain O(n+1) rows, reclamation overhead is worst-case polylog and total stored nodes remain soft O(n+1) in a bounded-length regime. For a fixed declared maximum domain U but a much smaller actual text after many deletions, use the standard geometric-size rebuilding/arena recycling (already used for the dynamic persistent text store); a fresh hull can be rebuilt incrementally from the sorted run-event multiset and catch up by replaying recent O(sqrt(n)) event batches at twice arrival speed. This gives the usual current-size soft-linear bound without assuming immediate garbage collection of an old larger epoch. The live-memory bound itself does not depend on this garbage-collection bookkeeping.

Initializing the structure is soft O(n): start with the affine base and insert the O(r) signed hinges, or construct the piecewise affine endpoint structure directly. A change of one run pair requires O(1) prefix-affine updates, each polylogarithmic by §§7.1--7.2. Exact ratio comparisons are polynomially bounded in U even in intermediate virtual aggregates (their ordinates are sums of O(n) word-sized hinges), so a constant number of words is enough.

This completes the numeric component. It is independent of string operations and applies to any dynamic sum of integer hinge functions.

## 8. Final time bounds, and static compressed variant

In one actual edit we construct the O(sqrt(n+1)) row cover, run O(sqrt(n+1)) virtual updates, and execute one real text edit. The real edit uses the deterministic dynamic SA supporting insertion/deletion/substitution and cut-paste in polylog time (rotations are cut-pastes), and the persistent exact text handles used for LCE/IPM and order comparisons. A stable row-ID rope supports movement of unchanged substrings. The run structure changes only at virtual updates; the retained-family transfer is a change of current rank oracle and interpretation of representative IDs, not a global iteration over stored runs. Update the base term n+1-x by the length change once. Then restore the new selected rows. Section 6 and the affine hull tree give polylog overhead per virtual operation and hence deterministic soft O(sqrt(n+1)) worst-case update time. Standard epoch management of the dynamic persistent string store uses incremental rebuilding and replay as in our earlier dynamic SRE result. The live structures are soft-linear in n, plus the soft-linear bounded-epoch storage and reclamation. Individual length-count and delta queries take polylog time; the total-count aggregate can be cached in O(1) query time if desired.

For a single long copy-paste relative to an explicit static base, the identical process uses the virtual fragment rank/select oracle of the earlier fragment theorem for the new snapshot and the existing static index for the old. There are O(1) pieces, so each primitive costs polylog. All old original type-offset instances are preserved; their run representatives are mapped lazily to corresponding new positions as described in §6.4. Query-specific modifications may be made to transient copies of balanced-tree paths and hull handles, or logged and reversed at the end. Update the length-base term, obtain delta and individual length counts from the resulting implicit profile, and restore/discard the temporary data. This takes soft O(sqrt(n+1)) time; the original base remains intact. It is not a solution for unrestricted evolving copy-paste sequences. Reporting all O(r) affine pieces after the edit would require an additional output term; point queries and the maximum require none.

For arbitrary fragment concatenations or power-fragment concatenations, we can instead compute the full RLE-BWT by the previous virtual suffix rank/select theorem in soft O(s(r+1)) time. At every run head obtain its suffix start by virtual selection; similarly retrieve the preceding run tail and preceding same-color run tail, stored from an earlier run in a dictionary. Their LCPs give u_R,v_R in polylog time. Thus the whole histogram/profile breakpoint structure (1), the complete distinct-length spectrum in piecewise affine form, and delta itself can be constructed in soft O(s(r+1)) time without materializing the virtual text. For s=1, one can use the already known single-fragment RLE-BWT query; the previously published static irreducible PLCP analysis gives related length-profile computation on explicit texts. Our claim here is the multiple/power-fragment virtual-input extension and the position-free dynamic invariant.

## 9. References and novelty boundaries

- J. Fischer et al., *Substring Complexity in BWT-Runs Bounded Space*, arXiv:2610.39482, 2026, https://arxiv.org/abs/2610.39482. Static O(n+r log r) time, O(r) space; uses irreducible PLCP positions, decreasing intervals and affine d_k contributions. We credit these known static ideas.
- *Online computation of normalized substring complexity*, arXiv:2510.16454, https://arxiv.org/abs/2510.16454. Online append-oriented result with O(log n) amortized or O(log^3 n) worst-case per character. This is substantially faster for its restricted update model; our claim is arbitrary internal edits and long cut-paste.
- D. Kempa and T. Kociumaka, *Dynamic Suffix Array with Polylogarithmic Queries and Updates*, STOC 2022, https://arxiv.org/abs/2201.01285. We use its deterministic query/update primitives, including cut-paste. Its OMv-based hardness of unrestricted copy-paste is why we state the independent static copy query separately.
- Previous project proofs (December 27): single-character and block movement/duplication endpoint covers, persistent virtual-row operations, and virtual fragment/power fragment suffix-selection. The cover is based on the periodic endpoint technique of Inenaga, Hexagon 2612.04353v1 (December 2026).
- We do not claim that the total number of distinct substrings alone needs square-root update time, because our earlier project already reached polylog updates for that scalar. The new statistic gives the full length-dependent queries and delta rather than replacing the earlier scalar algorithm.
- Prior-art search focused on dynamic arbitrary-edit substring complexity, length profile, static irreducible-PLCP computation, and online delta. We did not find an identical fully dynamic length-spectrum result in those sources; a separate exhaustive literature review is appropriate before any public novelty claim.

