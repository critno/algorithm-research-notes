# Arbitrary circular-arc graphs: global mincut and incremental/offline dynamic structure

Private research supplement, December 26 2026.

## Results

(A) For ANY circular-arc intersection graph with unit edge capacities, model arc lengths strictly between zero and circumference C, let delta=min degree. Orient each undirected edge in one or both directions by later clockwise start lying in the earlier model arc. Let D be the total number of doubly oriented pairs. Let c(g) be circular gap load, number of oriented clockwise edge routes spanning rank gap g. Then

    lambda = min(delta, minimum over two distinct gaps g,h of c(g)+c(h)-D).

Moreover if lambda<delta, both boundary gaps of an optimal circular segment cut can be chosen VALID in the periodic containment sense below. Static computation O(N log N) arithmetic/comparisons from N circular arcs, without materializing the dense intersection graph.

(B) Online insertion-only arbitrary circular-arc global mincut value/descriptor admits deterministic amortized O(log²(N+2)) insertion time and O(1) cached query with O(N log N) space, using one standard dynamic orthogonal range counting structure (explicit amortized implementation described). Offline arbitrary mixed insert/delete given lifetimes admits O(K log(Q+2) log²(U+2)) total time and nearlinear space in lifetime/event universe up to logarithmic factors, by persistent fixed-coordinate range trees and rollback. U is number of distinct lifetime records, K<=U up to repeated initial conventions, Q number update times. Unit capacities, arbitrary real endpoints, no properness requirement. We do NOT claim fully online mixed arbitrary circular arcs or arbitrary pair formula.

The previous proper-circular companion notes give stronger O(log²) worst-case online mixed and all-pair results when properness holds. The arbitrary-interval linear-host results are also separate.

For N<2 use usual no-cut convention. Closed arcs (including endpoint touches) or uniformly half-open clockwise arcs, with corresponding weak/strict inequalities. Full-circle arcs may be handled separately: each universal, so while any is present global lambda=delta; maintain nonfull structure plus count of full arcs (each raises degree of all nonfull vertices by one, and has degree n-1). Main derivation assumes all lengths<C.

## 1. Periodic orders, orientations and containment

Fix seam at 0 on circle of circumference C. Lift starts s_i∈[0,C), ends e_i=s_i+length_i with s_i<e_i<s_i+C. Sort starts by (s,-length,ID), preferring longer first at equal start, then stable ID. Extend indexing periodically to all integers with s_{i+N}=s_i+C, e_{i+N}=e_i+C and repeated IDs. Ends need NOT be sorted in this start order.

For every i and following cyclic index j=i+1,...,i+N-1, put clockwise orientation i->j iff lifted start_j<=end_i (strict < half-open). Its oriented edge route passes through gaps after i,...,j-1. Every actual intersection edge has at least one orientation (a start lies in the other arc), possibly both. A pair with both orientations has two complementary routes partitioning the circle's rank gaps. Equal-start arcs get at least one orientation in tie order; a wrap by full C cannot be covered, so reverse equal-start orientation does not arise.

For FINISH order, sort finish events periodically by lifted key (e,-s,-ID) where e and s correspond to the same lifted copy. Reducing end modulo C for the base period means also shifting its start by the same multiple of C, so s lies in (e-C,e). This tie rule reverses pairs with equal ends and nested geometry; identical arcs reverse their IDs between start and end orders.

Define a containment inversion if i<j<i+N in periodic start order but finish key of i is GREATER than finish key of j in lifted order. By start-order convention this is exactly a containment relation in which earlier arc contains later (including equal endpoints/identical arcs with tie reversal). Its route from i to j is an existing oriented edge. A rank gap is VALID if no containment-inversion route spans it.

Opposite-color arcs in a cut strictly below delta cannot contain one another: if I_u subset I_v and they are separated, every same-side neighbor of u is also adjacent to v and maps injectively to a crossing edge with v, in addition to all crossing edges incident to u. So cut >=deg(u)>=delta. In particular opposite-color starts cannot tie, nor can opposite-color end lifts tie if comparing copies in the same clockwise span. If u,v opposite colors and lifted s_u<s_v<s_u+C with s_v inside u's arc, then e_v>e_u, for otherwise v contained u. This restricted crossing-color umbrella is the only property of arbitrary arc geometry needed below.

## 2. Global two-gap-minus-double formula

For any distinct gaps g,h, their two circular rank segments define a nonempty cut. For every single-orientation edge, the contribution to c(g)+c(h) is 0,1 or 2, and the true crossing indicator equals 1 iff exactly one gap is spanned. For a double pair its two opposite routes jointly span each gap once; contribution to sum is exactly 2, and subtracting one (its share of D) leaves 1 >=actual crossing indicator. Thus actual cut <=c(g)+c(h)-D. Together with singleton cuts, this gives the formula's upper bound for lambda.

If graph disconnected, no double pair can occur since two arcs covering each other's starts jointly cover the circle, and every other arc then intersects at least one. Different connected components occupy disjoint regions in cyclic start order; more directly any oriented route spanning a start of another component would intersect that arc, so no route spans any gap between consecutive vertices of different components. There are at least two such gaps on a circle, of load 0. Hence D=0 and formula detects disconnected value zero. In addition these gaps are valid (containment routes cannot connect components).

Assume connected and L=lambda<delta (otherwise singleton wins). A minimum cut (S,T) has both sides induced connected. No containment pair crosses, as above.

### It is a contiguous circular-segment cut

Suppose T has >=2 runs in cyclic start order. Consider gaps between consecutive S vertices in their own cyclic restricted order. At most one such gap can be unspanned by ALL S--S oriented routes: if two unspanned, no S edge could join the two resulting nonempty parts (any route between different parts crosses one gap), contradicting connectivity. Therefore some T run is wholly spanned by an S--S oriented edge u->w.

Choose a T vertex v in that run. Every T vertex whose start lies in the lifted u-through-w order span is adjacent to both endpoints: u reaches its start, and as its color opposite u it cannot be contained by u, so its lifted end exceeds e_u >= lifted start(w), reaching w. This holds for starts in the span even if the S edge spans additional runs, not just the chosen one.

For any same-side T neighbor z of v outside this span, choose one orientation of edge vz. Its route crosses a boundary of the u-through-w span. If it is v->z, it exits through w; because w opposite v and cannot be contained in v, the lifted end of w exceeds end(v)>=start(z), so w adjacent z. If it is z->v, it enters through u; z reaches start(v) and hence the intermediate start(u), so z adjacent u. If z is inside span, it connects both endpoints as just proved. Thus map each same-side neighbor z of v to one distinct crossing edge zu or zw. Keep all original crossing edges at v as well. This gives L>=deg(v)>=delta, contradiction. Hence T has one circular run, and S its contiguous complement.

### Two boundary gaps are valid, and equality holds

Let g,h delimit that below-delta optimum. No oriented route of a SAME-SIDE edge can span both boundaries. If it did, its lifted clockwise span would contain the entire opposite-side segment. Every opposite-side vertex is then adjacent to both endpoints by the restricted crossing-color umbrella above. Choose any vertex v of that opposite side. Map every same-side neighbor z of v to a crossing edge from z to a fixed endpoint of the spanning route (distinct), plus all original crossing edges at v. Again L>=deg(v), impossible.

Therefore all double pairs cross the cut: each pair's two complementary routes would otherwise have one route spanning both boundaries (endpoints on same side). Single orientations contribute exactly their crossing indicators to c(g)+c(h), because none can cover both gaps; double pairs contribute two and actually cross, so subtract D yields exact total L. Thus theorem lower bound holds.

Both gaps are valid: a containment-inversion route spanning one boundary either has opposite-color endpoints (forbidden containment crossing), or same-color endpoints, in which case it must span both boundaries (forbidden above). Hence no such route spans g or h. We may minimize only over DISTINCT valid gaps, treating no pair as infinity, plus delta; all such pair sums minus D still upper-bound their actual cuts. If pair expression strictly below delta, the attained boundary pair gives exact mincut descriptor. If tie choose singleton.

## 3. Static O(N log N) computation

Compute for each i its outgoing count q_i of following starts inside its arc (cyclic periodic starts, exclude itself) by binary search/sweep. Its outgoing routes add descending ramp q_i-j to gap ranks i+j for j=0,...,q_i-1, modulo N. Use two difference arrays for affine ramp accumulation, at most two ordinary rank intervals per ramp. O(N) work once counts found.

Process both endpoint lists in event order (closed START before FINISH at same coordinates; half-open FINISH before START; within each endpoint use the endpoint order keys). Maintain active depth #started-not-finished copies, initialized by d0=#lifted ends >=C (arcs whose previous copy is active before seam events; includes finish exactly seam, processed according to event convention). Incoming orientation count of a vertex is the active depth immediately before its start event, excluding itself. Equal starts follow the chosen ID/length order, thus incoming counts earlier equal starts and outgoing later equal starts once. This sweep O(N) after sorting.

For each i, double-neighbor count = number of following starts inside its arc whose lifted ends reach s_i+C (strict half-open). Duplicate point list (start rank,end numeric) into two periods; this is a contiguous rank range query with end threshold. Evaluate all N queries by sorting/querying descending end threshold with a Fenwick count tree on duplicated start ranks in O(N log N). Each double pair contributes to two vertex counts, so D=half sum. Weighted-free degree(i)=incoming+outgoing-double-neighbor count. Thus obtain delta and all loads, min two loads O(N). Static formula does not require computing validity.

## 4. Periodic valid-gap/load identity

Index the periodic FINISH event sequence E_j, j in the integers, with E_1,...,E_N in base period [0,C), tie keys as in §1, and E_{j+N}=E_j+C (including periodic tie-start lift). Let d0 be active depth before all base seam events, computed above. A gap after start rank x (extended integer index) is valid iff every lifted start copy with index <=x has its finish event before every finish of copies with start >x. Indeed failure gives a finish-order inversion across the gap, which is a containment inversion: if j>=i+N then start_j>=start_i+C>end_i, so it cannot invert. Hence inversion always lies within one turn and its containment route spans the gap. Conversely a spanning containment inversion violates the property.

At a valid gap, the finished-end set belonging to all preceding start copies is therefore an entire periodic end-order prefix through some integer index q. Let y be number of finish events processed at this gap, relative to seam (tie events ordered correctly, and counts extended periodically). The active preceding copies number d0+x-y. Validity implies their finishes are precisely the next that-many finish events E_{y+1},...,E_q; hence q-y=d0+x-y, giving

    q = x + d0.

This establishes the indexing offset without assuming any sorted pairing of original intervals. Only valid gaps have this exact end-prefix interpretation.

In particular, for an interval J about to be inserted, or already considered in the new universe, and a valid gap unwrapped BEFORE J's start, the number of oriented incoming edges to J from vertices starting at/before that gap equals
    max(0, x + d0 - L + 1),
where L is periodic first finish rank reaching J's start (>= in closed, > in half-open) and x,d0 of the same universe. Indeed all preceding start copies have ends in periodic prefix q=x+d0, so count those ends at/after threshold. End reaching J.start implies its arc start strictly after J.start−C, so no earlier-period extra copies of the same interval are counted.

At a valid gap (any x), its actual load can also be computed by summing over the active next d=d0+x-y finishes their numbers of later clockwise starts up to each finish. No need this initialization for online insertion, but useful for static/possible deletion extensions.

## 5. Valid gaps under arbitrary insertion

Insert new arc J at new start rank t. Duplicate old predecessor gap into two adjacent gaps if that old gap was valid; shift all later rank coordinates +1. If the old gap was invalid, its spanning containment inversion between old intervals remains and spans each of its two subdivided gaps, so neither newly created gap is valid. For t=1 seam insertion as in proper-circle hull proof, duplicate old seam at new rank1 and shift old ranks. Start from singleton with one valid gap load zero.

No old invalid gap becomes valid: existing containment inversions persist. A previously valid retained/subdivided gap is now invalid exactly if hit by a containment inversion incident to J. Such inversions form two cyclic contiguous ranges:
- containers of J with preceding starts within one period, whose lifted finish key > finish key of J; their routes end at J. Union covers gaps from earliest such preceding start to predecessor of J.
- arcs contained in J with following starts within one period and lifted finish key < J's finish key; their routes begin at J. Union covers gaps from J through predecessor of latest such following start.
Find earliest preceding container via range max-finish-key augmented start tree threshold search, latest following contained via range min-finish-key threshold search, splitting periodic query into at most two base-rank ranges with shifted coordinates/keys. O(log N) operations; use strict unique finish-key comparisons, which capture geometric equal ties as inversions. Search excludes J itself. If none on a side, its range empty. Remove these ranges from the valid sparse sequence by O(1) splits/joins, allowing them to cover entire circle. This is no expensive report; remaining valid points inherited correct OLD oriented-load contribution, including duplicated gap copies.

## 6. O(log² N) oriented-load update on surviving valid gaps

Insert J into all endpoint-order trees, updating d0. All following starts lying in J form a cyclic contiguous range of q_out vertices (query start rank threshold along next N-1 copies). Add outgoing orientation increments to valid gaps after J: in unwrapped ranks t+j, j=0,...,q_out-1, add q_out-j exactly as in proper-circle theorem, split at seam at most twice.

For incoming increments, use NEW universe's periodic identity from §4. Every surviving valid gap g has a unique representative unwrapped rank x in [t-N,t-1] just before J's start around the circle. Its contribution from new incoming oriented edges = max(0,x+d0-L+1), where L is first NEW periodic finish rank reaching J's start (weak/strict overlap). J itself is not counted: this valid preceding gap's end-prefix set excludes J, because its start is after the gap. The formula counts all incoming orientations spanning that gap, no double-orientation exception (we count each orientation's route separately by design). Threshold L in base period is the first qualifying finish event by numeric coordinate and event convention, or N+1 for next-period first finish if none. Thus a single truncated increasing affine ramp on the preceding N-rank window, split into at most two ordinary stored-rank intervals modulo N. Even if the gap immediately after J is lifted into previous period, formula rightly returns zero for that gap (no prior arc starting before J-C can reach J).

This uses validity only of RETAINED NEW gaps, which has already been established. All removed gap values unnecessary. The OLD loads on retained gaps remain correct since adding a start subdivides one gap and existing orientation routes either span both pieces or neither. No old edges changed, merely new incident orientations added.

Use the same optimized implicit affine hull on the sparse valid gap points (rank,load); coordinate shifts, duplicate/split, contiguous discard and constant many ramp updates cost O(log² N). At each insertion query two smallest DISTINCT valid gaps (root min and range min excluding its attained rank) in O(log² N), or infinity if fewer than two. Cache gap sum minus current D (if <delta it is an exact mincut descriptor; ties choose singleton).

For static sanity, the identity and ramp formulas were also tested on 4000 random short insertion sequences of circular arcs, both closed/half-open and endpoint ties, against explicit oriented loads and containment-inversion validity. All passed, independently of proof.

## 7. Degree minimum and double counts

### Dynamic rectangle count

To update total double-pair D when inserting J at lifted start s, end e, count its following vertices within J whose lifted ends reach s+C (strict half-open). This is a rectangle query on active points (start-order key, lifted numeric end) in a contiguous following-start range and a suffix end threshold. Split at seam into at most two base ranges; for the wrapped one shift end threshold down by C. Returns exact incident double pair count q_both. Maintain global D+=q_both; no need update per-vertex double counts explicitly.

Online insertion-only can use a standard weight-balanced 2D range tree: primary start-order tree, secondary end order-statistic tree at each primary node. Rectangle count O(log² N) worst-case; insertion changes O(log N) secondary trees at O(log N) each. Rebuild overly imbalanced primary subtrees when a child grows beyond a fixed ratio (e.g. 3/4) of subtree size. Building all secondary sorted lists via bottom-up merge costs O(s log(s+2)) for s leaves, and an imbalanced subtree has received Omega(s) insertions since last balanced rebuild. Charge O(log s) per responsible insertion per primary level; total O(log² N) amortized over insertion history. O(N log N) space. Secondary equal ends use ID multiplicities. This is sufficient for claimed insertion bound.

For offline persistent version use fixed primary coordinate tree over all lifetime start keys, secondary fixed/compressed end keys per canonical primary node. A point insertion changes O(log U) primary nodes and O(log U) secondary segment tree nodes per one, O(log² U) time/new nodes; counts and rectangle queries standard. Coordinate metadata O(U log U) (or O(U log² U) if simple explicit structures), no rotations or rebuilding of secondary sets needed. Arena rollback as below.

### Minimal-degree representative structure

As in general-interval linear proof, containment implies closed neighborhood inclusion. Thus minimum degree attained by a vertex whose geometric arc contains no strict smaller active arc. Keep one representative of each equal-arc class with that property. Distinct such minimals are a PROPER circular family, so their starts/ends have common lifted cyclic order even though the full family does not.

When inserting J, all old minimal representatives overlapping J gain one degree. In their proper circular sequence this set is union of following starts lying inside J and preceding arcs reaching J.start. The former cyclic prefix located by start threshold, latter cyclic suffix located by monotone periodic end threshold; compute set union and update each once by lazy range-add on constant many ordinary rank ranges. J need not be proper relative to them for this overlap query. Equal-start reps ordered relative to J by start key and still only counted once. This follows from every intersection having at least one start-in-arc orientation.

Test whether any old active arc is contained in J, including equality: among old starts in J's clockwise coordinate span (including same-start ties), query minimum lifted finish coordinate and compare to J's lifted finish. Only an interval whose start and finish are both within J can be contained; split cyclic search into at most two base ranges with shifted lifted finishes. If a contained old interval exists, J is not a new strict minimal class (or its identical class already represented); no old minimal is strictly demoted, as a proper container of J would already have contained that old witness. Otherwise J is new minimal, and all old minimal containers are preceding cyclic starts with lifted finish >=J.finish (numeric containment). Their periodic finish order monotone in the minimal family, so they form a contiguous cyclic suffix, possibly wrapping seam. Remove it as a subtree range, then insert J as minimal.

Compute J's exact degree for potential insertion: number of following starts in J q_out, number q_in of currently active arcs immediately before J.start event (from d0 + earlier start count - earlier finish count, in old universe), minus incident double count q_both computed above. Ensure q_in computed before adding J itself (or subtract self), and q_out counts only other vertices; equal start tie ordering included. This is precisely intersection union. Cache minimum degree among minimal reps, plus representative ID. Every old minimal surviving is updated correctly, nonminimals never become minimal on insertion, and old identical reps remain valid if another duplicate inserted.

The minimal sequence ordinary lazy degree range-add/min, order-statistic splits/joins and endpoint search O(log N) each. A large demotion is one subtree discard, no enumeration.

Combined with valid-gap hull and rectangle counts: deterministic amortized O(log² N) insertion, exact O(1) global mincut cached query/descriptor, O(N log N) space ignoring retained old versions. Eager reference reclamation of discarded hull/degree sequence subtrees is amortized by allocations; no old root retention needed online insertion-only. The range tree is the only O(N log N) live structure.

## 8. Offline mixing through persistence/rollback

For given arc lifetimes in a time segment tree, every node receives the arcs active throughout its subtree but not stored at ancestors, O(log Q) placements per lifetime. DFS enter node, insert its arcs into inherited state, answer leaves, restore previous roots/counters on exit. All structures can use fixed start/finish coordinate universes (including periodic shifts computed as two base-range queries), persistent segment/balanced sequence trees with O(log N) node path copies, and the persistent orthogonal range tree O(log² U) insertion allocations. Implicit hull bridge computation read-only, no extra copies. Store d0,D, cached degree/prefix answer as scalar persistent counters or per-node root fields. Full-circle arc count optional scalar.

Every root-to-leaf path contains at most N_max distinct active interval placements. Stack/arena rollback after restoring ancestor roots releases all newer allocations; no dangling ancestor pointers into later memory. Peak structure allocation O(N_max log² U) plus fixed coordinate metadata O(U log U) and lifetime placement lists O(K log Q). Total time O(K log(Q+2) log²(U+2)), plus sorting/metadata building and time-tree traversal. No deletion of a live intermediate structure needed. This yields offline arbitrary mix, not fully online mixed.

Online deletion-only may be amenable to similar persistence of validity under removing arcs and amortized exposure, but periodic ordinal alignment and new minimal arc reporting require a separate proof. Do not assume that mixed online dynamic loads can be updated by affine ramps at invalid gaps where the end-prefix identity fails. The actual global formula itself is valid for all arcs, but the cheap dynamic point set tracks only valid gaps.
