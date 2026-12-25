# Online decremental global minimum cut of arbitrary interval graphs

Additional private supplement, December 26 2026.

## Theorem

For an initially supplied family of N arbitrary intervals with real endpoints, under ONLINE vertex deletions only, the exact global edge-connectivity value and singleton/common-prefix witness can be maintained with deterministic O(N log^2(N+2)) total update time (O(log^2 N) amortized per deletion over the full deletion sequence), O(1) cached query, and O(N log N) live space (or O(N log^2 N) if never reclaim persistent intermediate nodes). Initial preprocessing O(N log^2 N) or better. Unit edge capacities. No properness/nesting restriction and no future deletion list required. This complements GENERAL-INTERVAL-INCREMENTAL-OFFLINE-MINCUT.md, which gives online insertion-only and offline arbitrary mixing. We still do NOT claim polylogarithmic arbitrary online insert/delete mixing.

All shared conventions and global structural proof from that note apply: start order (a,-b,id), finish order (b,-a,-id); keep common-prefix gaps together with containment-minimal representatives' minimum degree. Closed vs half-open overlap comparisons used consistently.

The key amortization is that deletion can EXPOSE many valid gaps and minimal representatives in one operation, but cannot destroy validity/minimality of surviving records. There are only O(N) such exposures in the whole deletion-only sequence. We give efficient reporting and exact initialization of exposed records.

## 1. Common-prefix gaps are locally mergeable lists

Represent the current interval family as a balanced binary sequence tree in START order, with leaves labeled by their unique FINISH-order keys (b,-a,-id). A gap of rank x is common/valid precisely if every key before the gap is smaller than every key after it, equivalently prefix maximum key M_x < suffix minimum key m_x. This condition applies locally within any contiguous subtree.

At each outer node store min and max finish key of its leaves, and a persistent balanced rope of its INTERNAL local-valid gap records, ordered by their local gap ranks. Each record stores (rank x, prefix max key M_x, suffix min key m_x) computed with respect to that subtree alone. Prefix maxima and suffix minima are both nondecreasing over these records (in fact strictly increasing for distinct valid gaps). Empty/full boundary records are maintained separately in the cut-capacity tree, not in these local internal ropes.

Merge left child X, right child Y. A local valid gap in left child remains valid for the union iff M_x < min_finish(Y), since all extra suffix entries are in Y. Thus retain a PREFIX of its rope, found by binary search on monotone M_x. For each retained record clamp suffix metadata m_x to min(m_x,min_finish(Y)); its prefix metadata and rank unchanged.

A local valid gap in right child remains valid for union iff m_x > max_finish(X). Retain a SUFFIX found by monotone m_x. Clamp prefix metadata M_x to max(M_x,max_finish(X)) and shift rank by |X|. Finally the join boundary itself is valid iff max_finish(X)<min_finish(Y); if so insert record (|X|,max_finish(X),min_finish(Y)). Concatenate retained left rope, optional join record, retained right rope.

Rope operations are height-balanced persistent split/concat and threshold search, O(log N). Applying the same min-clamp to all suffix minima or max-clamp to all prefix maxima preserves their order, and composes as a lazy min/max tag. Rank translation similarly lazy. Each rope node stores endpoints' metadata in transformed coordinates, and search carries composed tags or pushes by path copying. No need to enumerate retained records. Concatenated metadata values are globally correct by their definition. Each changed outer node recomputes its local rope in O(log N). A leaf deletion in the balanced start sequence modifies O(log N) outer nodes including rotations/joins, hence O(log^2 N) work.

Root rope is the current full internal valid-gap list. It supports reporting all valid ranks in any numeric rank range in O(log N+k) via read-only rank-range iteration, with k reports (or O((k+1)log N) using simple searches, sufficient here). No scan of invalid gaps.

Storage: sum of outer subtree sizes O(N log N), bounding total length of live local ropes even without sharing; each rope linear in length. Path copying across a deletion allocates O(log^2 N) rope nodes. Release unreachable nodes by reference counting; eager reclamation costs at most total allocations over all deletions, included in amortized total. Even retaining all nodes ever allocated uses O(N log^2 N) space. Mutable outer nodes and persistent rope roots suffice; old graph versions are not needed.

## 2. Maintain R sums in finish order

Add to the finish order-statistic tree one value per interval, R_i=number of current starts <=its finish (closed, < for half-open). These values are nondecreasing in finish order. Maintain lazy range addition and subtree sums.

Deleting interval J=[a,b] removes one start coordinate and decreases R_i by one for every finish coordinate >=a (strict >a for half-open), i.e. one suffix in finish order. Perform that lazy suffix add and remove J's own finish record. Decrementing its value before deleting is harmless and exact. Update start tree by removal too.

For any current valid gap x, find first finish rank L whose coordinate >= start_{x+1} (strict > for half-open), equivalently R_L>x. If L>x or no such rank, c(x)=0. Otherwise

    c(x) = sum_{i=L}^x R_i - x (x-L+1).

This is precisely the first-x-finish versus remaining-start pair count from the previous note. Range sum and threshold search O(log N). Thus we can initialize newly exposed capacity points without expanding any graph edges.

## 3. Decremental valid-gap capacity updates

Suppose the deleted interval has old rank t in start order and u in finish order (old active size n). Its insertion back into the NEW universe of n-1 intervals would have ranks t,u. Obtain L (first finish >=a for closed) and R (last start <=b) in that new universe after the endpoint-tree deletion.

Recall the insertion survivor rules:
- old current gap with rank x<min(t,u) corresponds to same rank in new universe;
- old current gap with rank x>=max(t,u) corresponds to new rank x-1;
- old current middle ranks min(t,u)<=x<max(t,u) are necessarily invalid, since the deleted interval belongs to precisely one of the two prefixes;
- when t=u, old gaps t-1,t are either both valid or both invalid, and coalesce to new gap t-1.

Thus subtract the previous insertion's two affine ramps from the surviving old valid-gap points:
    y -= x-L+1 on left ranks x in [L,min(t,u)-1],
    y -= R+1-x on right ranks x in [max(t,u),R].
Shift all right kept coordinates x down by one. If t=u and the two adjacent old gap points exist, after subtracting ramps their values are equal, coalesce (remove one copy before joining so x distinct). The two constant-number range operations/splits/joins in the implicit affine hull cost O(log^2 N).

If t!=u, the only possible NEWLY valid gaps are new ranks in [min(t,u),max(t,u)-2]. Indeed these are exactly the records that would be discarded by reinsertion of J. The kept exterior ranks were valid before iff valid after, by prefix-set identity. Use the root common-prefix rope of §1 (after deletion) to report all valid gaps in that numeric middle range. For each initialize its capacity in O(log N) from §2 and insert its (rank,c) point into the sparse implicit affine hull in O(log^2 N). No need to evaluate invalid ranks or identify actual containment components.

### Exposure amortization

Identify an internal gap by its two consecutive interval IDs in start order. If both remain active and consecutive, a common-valid gap cannot become invalid due to other deletions: the same two equal prefix sets just lose the same deleted interval if on their left, or neither loses it if on their right. So any given adjacent ID pair becomes valid at most once during the deletion sequence. Initially there are n-1 neighboring pairs; each deletion creates at most ONE new neighboring pair by connecting its previous and next neighbors. Thus only O(N) distinct adjacent pairs ever exist, and only O(N) newly valid gap records are ever reported in §3. Coalescence handling and exterior rank shifts cost O(log^2 N) per deletion. Total work on exposed gap insertion O(N log^2 N), not O(N^2).

This argument does not imply a worst-case per-deletion polylog bound: one deletion can expose many gaps. Nor does it extend to mixed online updates where a persistent pair can repeatedly lose/regain validity.

## 4. Decremental minimum degree via exposed minimal intervals

Store one representative per geometrically identical containment-minimal class, same as insertion-only proof. Maintain all active intervals in start-order tree (augmented minimum finish) and finish-order counts. Also maintain dictionary of active IDs per identical class, or equivalent keyed endpoint multiplicities.

Deletion of J first removes it from the all-active endpoint structures. Every surviving OLD minimal representative intersecting J loses one degree, a contiguous range in the minimal proper-order tree; apply lazy -1 (skip J itself by removing it first if it was a representative). Otherwise degrees unchanged. There are three cases.

(i) J was not a representative. No new geometric minimal class arises unless its identical representative was also removed, which did not happen. More generally deleting a strictly nonminimal interval cannot expose a container: it had an active strictly contained interval that still remains, and any container of J also contains that smaller interval.

(ii) J was representative of a minimal geometric class but an identical copy remains. Replace representative by one active copy and compute its degree exactly from all-current endpoints (or old rep degree minus one); the set of minimal geometric classes unchanged.

(iii) J was the last representative/copy of a minimal class. Let P and Q be the preceding and succeeding old minimal representatives in increasing start order, if they exist. Remove J from the degree tree. A newly minimal interval must have contained J: otherwise some original strictly-contained witness remains. Such a container has start <=a_J. If P exists, it must also have start>a_P, since start<=a_P and end>=b_J>b_P would make it contain P. If Q exists, it must have end<b_Q, since start<=a_J<a_Q and end>=b_Q would make it contain Q. Thus all candidates lie in the start range (a_P,a_J] (or no lower bound) with finish <b_Q (or no upper bound). These inequalities are strict where equality would create containment of an existing minimal.

We can enumerate all exposed classes by scanning that start range from RIGHT to LEFT, reporting only successive record-low finishes below an initial threshold b_Q (or +infinity). Specifically use the augmented all-start tree to find the rightmost interval in the remaining rank range with finish strictly less than the current threshold; if none, stop. Report its geometric class/ID, set the threshold to its finish, and continue strictly left of its ordered record. Each search costs O(log N) using subtree min finish and rank constraints. The tie order (a,-b,id) ensures the shortest interval at a coincident start is encountered first in this reverse search; strict threshold skips all identical duplicates and all longer intervals at that same start.

Correctness of candidate range: any old interval with start in (a_P,a_J] and finish <b_Q must contain some old minimal geometric class (possibly itself). The only old minimal it can contain is J: P and earlier start strictly before it; Q and later end at or above b_Q; by choice of P,Q there were no other minimal representatives between them. Therefore every surviving candidate contained J before deletion. No other surviving old minimal can be a contained witness for a candidate. The newly minimal candidates are exactly those without another candidate geometrically contained in them, modulo identical copies, and the reverse scan record-low finish procedure selects precisely this antichain. Equivalently, any interval skipped because its finish >= current threshold contains an interval with later/equal start and no greater finish, while each reported interval has no such strictly smaller survivor. This proves completeness and soundness of the enumeration.

For each reported new representative compute degree from ALL current endpoint counts (n_active - #finishes<a_i - #starts>b_i in closed convention; adjust strictness half-open), insert in minimal rank tree. These new exact values are not decremented again (the old-neighbor update already occurred before they were inserted). Existing minimal representatives preserve minimality until their vertex class disappears: removal cannot create a new contained witness. Hence at most N newly minimal geometric classes over all deletions, plus at most N identical representative replacements. Total reporting/degree insertion cost O(N log N). Other range min/add operations O(log N) each, or O(log^2 N) using persistent standard structures if convenient.

## 5. Total and limitations

Initial all-start/end trees, valid-gap ropes and capacity points, and minimal degree sequence can be built by the insertion-only method of the companion note or direct bottom-up merges/sweeps in O(N log^2 N). Each deletion then uses the local rope update O(log^2 N), exterior affine capacity update O(log^2 N), and O(log N) degree operations, plus reported new records charged globally by §§3,4. Total O(N log^2 N). Cache the global min of the exact interior valid-gap minimum and minimal-representative degree minimum after each deletion (interior hull range minimum O(log^2 N), degree min O(1)), retaining the attaining prefix rank or interval ID. O(1) value/descriptor queries.

This is an online decremental result: no advance deletion schedule needed. It combines with the earlier incremental and offline fully dynamic results. Mixed online updates defeat the exposure amortization: a single spanning contained/container interval can be inserted and deleted repeatedly, suppressing/revealing Theta(N) common gaps and minimal classes every time. The persistent local rope compactly represents gap validity in polylog time even under mixing, but reinitializing their capacity values, and reexposed degrees, may require many reports. We do not claim a polylogarithmic mixed online algorithm.
