# Fully ONLINE mixed arbitrary circular-arc global mincut in soft-O(N^(3/4))

Private supplement, December 26 2026. Extends the arbitrary linear-interval mixed snapshot technique to circular arcs; uses only elementary balanced trees/block decomposition and the prior static circular cut theorem. Unit edge capacities throughout.

## Theorem

For a supplied arbitrary circular-arc model, under ONLINE insertion/deletion of arcs (arbitrary nesting, positive lengths < circumference, arbitrary real coordinates), exact global minimum edge-cut value and singleton/two-valid-gap descriptor can be maintained deterministically in amortized O(N^(3/4) log(N+2)) time (or soft-O(N^(3/4)) allowing standard balanced structures), O(1) cached query, and O(N^(5/4)) space, N bounding maximum live count. Initial preprocessing soft-O(N^(5/4)). No arbitrary-pair formula here. Proper circular case has much stronger O(log²) online mixed/all-pair theorem; arbitrary circular monotone and offline mixed polylog theorems also separate.

Use periodic lifted start and finish/event orders from GENERAL-CIRCULAR-ARC-INCREMENTAL-OFFLINE-MINCUT.md, including closed starts before finishes at common coordinate, half-open finishes before starts, start ties longer first then ID, finish ties later-start first then reverse ID on lifted copies. Let n current live arcs, C circumference, d0 active depth just before seam events. Periodic start ranks i and finish ranks j extend separately by n each turn. End-order R_j=#periodic starts preceding finish j in aligned indexing, so R_{j+n}=R_j+n with base R_j count base starts. Let D count doubly oriented pairs (both clockwise start-in-arc directions). Let delta=min actual graph degree.

## 1. Hypothetical FIFO loads suffice, conditional only on D<delta

The actual oriented gap load c(x) was defined for gap after start rank x. From the static general circular theorem:

    lambda = min(delta, min_distinct_g,h (c(g)+c(h)-D)).

If lambda<delta, an optimal pair is periodic-valid (neither boundary spanned by a containment inversion), every double pair crosses it, and there is no route spanning both gaps. Thus if D>=delta, immediately return singleton min degree.

For D<delta we replace actual gap loads by endpoint-order-only hypothetical loads. Let y=#base finish events processed at the gap after base start x; current active-copy count is d=d0+x-y. Define

    h(x) = sum_{j=y+1}^{x+d0} (R_j-x).

This means take the earliest d upcoming finish events after the gap, pretend they are the active arcs' finishes, and count how many future starts each reaches. All summands nonnegative, sum empty if depth zero. At any valid gap, periodic prefix identity q=x+d0 says these are EXACTLY the active arcs' finishes, so h=c. For every gap h<=c, since among all d choices of future finishes the first d minimize counts.

### Invalid-gap lower bound

At a fixed gap let A be actual active arcs (their started copies from preceding period reach gap), and A' the arcs whose NEXT finish event is among first d future finishes. Both cardinality d, considering one finish per arc in next turn. Validity iff A=A': a containment inversion spanning the gap is exactly an already-started arc whose finish is later than some not-yet-started arc's finish (all earlier processed finishes automatically belong to already-started copies). Conversely swapping a future-start finish before an active finish yields such containment inversion.

If invalid, K=A' minus A nonempty, H=A minus A', |K|=|H|. Choose v∈K. Its future copy both starts after gap and finishes within the next turn. h counts ordered pairs between selected d finish events and all future start events, where start precedes finish. Map graph neighbors u of v:
- if u's future start precedes v's future finish, assign counted pair (finish_v,start_u);
- otherwise if u intersects v, its earlier copy must be active at the gap and reach v's future start (v lies wholly within next turn). If u in A', assign (finish_u,start_v);
- only neighbors u in H may remain unmapped.

These assigned pairs are distinct non-self pairs. Every arc k∈K is future-started, with its own future start preceding its selected future finish; hence |K| distinct counted self-pairs, disjoint from all previous mappings, pay at least |H| possible unmapped neighbors. Therefore h(x)>=deg(v)>=delta on invalid gaps. This argument allows a neighbor with two orientations: map just one of its possible witness pairs, not both.

At valid gaps, actual c>=D because every double pair's two complementary routes cover each gap exactly once. Thus under assumption D<delta, ALL h(x)>=D, both valid and invalid. Any pair with an invalid gap has sum h(x)+h(x')-D >=delta. We conclude the exact numerical formula

    if D>=delta: lambda=delta;
    else lambda=min(delta, sum of two smallest h(x) at DISTINCT gap IDs minus D).

If the attained numerical pair expression strictly beats delta, both gaps are valid, and the static circular theorem ensures their contiguous-segment descriptor is an actual mincut. Ties use singleton. Thus no need to dynamically track valid flags. The distinction D<delta is essential: without it a hypothetical invalid load pair can undercut the true value.

## 2. Dynamic periodic R-sums, degree and D

Maintain current start/finish order-statistic trees as in the circular incremental/decremental notes. Base R_j changes by suffix +1 or -1 on inserting/removing start event; inserted finish gets correct R from start count, deleted finish removed. Track d0 by number of lifted ends >=C (prior copies active before seam events). To compute h(x), obtain y by finish count before its start-key gap; sum R_j on interval j=y+1..x+d0 via at most two base-period range sums, using R_{j+n}=R_j+n. O(log N) each. Unique gap ID is ID of its preceding start vertex (always one per active vertex).

Maintain current event-order tree with counts of starts/finishes, sign sum and minimum prefix, plus d0 for absolute depth. Supports event gap depths, reporting all event gaps with depth<=threshold by pruning, and endpoint count queries in O(log N) each or O((reports+1)logN). A depth query around circle can extend periodically; before-seam and after-last-event represent same gap (duplicates harmless, dedup if desired).

Maintain min degree and double counts in deterministic sqrt start-order blocks, each storing its points in lifted finish order, lazy suffix-add/min and range counts. For inserted/deleted J, outgoing neighbor set is contiguous cyclic following starts inside arc J (rank ranges). Incoming set is preceding arcs reaching J.start in one preceding turn: split into base rank intervals with lifted end numeric threshold s or s+C according period. Double neighbors are intersection of outgoing rank ranges and incoming end-threshold ranges. Thus constant number of rectangle operations (start rank range AND finish threshold), including pure rank ranges. Degree update to old vertices adds ±1 on outgoing, ±1 on incoming, ∓1 on their intersection, exactly once per union neighbor. Each rectangle update sqrt-block full blocks suffix adds O(logN), at most two partial blocks materialize/scan O(sqrt N logN), plus block minima. Count double neighbors in same rectangles to update D; outgoing/incoming counts initialize new degree = their sum minus overlap. For insertion calculate incident counts on old vertices (tie order relative to new start); delete exiting record first or exclude it from queries. O(sqrt N logN) per update, O(N) storage. This avoids reliance on a dynamic 2D counting black box. Standard split/merge blocks with fixed scale N; size-epoch rebuild amortized.

Full-circle arcs optional separate case: universal, while any active answer min actual degree trivially. Keep their count and omit them from nonfull-model structures; each contributes +1 to each nonfull degree, and full-degree n-1. When none active the maintained nonfull structure gives actual answer.

## 3. Localize small hypothetical loads by low depth

For a threshold k², assume n>=2k+1 (otherwise directly test all O(k) gap values). In periodic indices use p=x and q=x+d0. If h(x)<k², the (q-k+1)-th finish event must precede the (p+k)-th start event; otherwise all k last prefix finishes reach all k first suffix starts, contributing k². These are periodic events; they may lie in different base periods but have consistent increasing lifted order. Choose periodic event gap z after the former and before latter (strict event order handles equal coordinates). Then

    B(z)>=x+d0-k+1,   A(z)<=x+k-1,
    0<=depth(z)=d0+A(z)-B(z)<=Dlim=2k-2,

and localized candidates satisfy
    A(z)-k+1 <= x <= B(z)-d0+k-1.

This interval has length at most 2k-1. Equivalently for offsets i,j in [-k+1,k-1],
    p=A(z)+i, q=B(z)+j, j-i=depth(z).
Reduce start rank x modulo n to its actual gap ID. No boundary-rank exceptions on circle due periodic lifts.

For high-degree query when delta>k²/2, D<delta, any improving pair has h(g)+h(h)<delta+D<2delta, and both terms nonnegative (indeed >=D), so each h<2delta. Choose k'=ceil(sqrt(2delta)), localize each qualifying gap as above. If none improving return singleton. For small n where k' approaches n, scan all ranks directly (absolute constant regime).

### Circle low-depth cluster bound

For two event gaps at depth <=Dlim, consider clockwise lifted segment between them of less than or equal to one turn. If no ARC COPY has both start and finish events entirely inside this event segment, each intervening start belongs to a copy active at its right boundary, and each intervening finish belongs to a copy active at its left boundary. Total event index separation <=2 Dlim (an arc crossing both boundaries can contribute at most one assigned event to each boundary; this covers arcs whose two modular endpoints lie in region but route goes outside it).

Otherwise let m>=1 be number of arc copies wholly inside. They represent distinct actual arcs within one turn. Any neighbor of one wholly-inside arc either has a copy wholly inside or has a copy active at one boundary (even if a long arc wraps and intersects on both ends, still counted as boundary arc). Thus actual degree <=m-1+2Dlim and delta forces m>=delta-2Dlim+1. Event separation >=2m>=2(delta-2Dlim+1). The same gap-spacing dichotomy as for line holds on either clockwise direction. When delta≫Dlim, group consecutive low-depth event positions around circle with distance<=2Dlim; each cluster spans at most 2Dlim (otherwise earliest prefix crossing that bound spans at most4Dlim, contradiction to large-distance bound). If all events formed one wrapped cluster the same conclusion or small n applies. Distinct clusters separated Omega(delta), so O(N/delta+1) clusters and O((N/delta+1)(Dlim+1)) low positions. Within a cluster A,B counts lifted monotonically vary by O(Dlim), hence union of localized start-rank ranges has O(Dlim+k') length, modulo n. Split wrapped rank ranges and merge overlaps. With k'~sqrt(delta), total low positions and candidate ranks O(N/sqrt(delta)). Enumerate low-depth gaps from event tree and all these candidate ranks, evaluate h each O(logN), choose two lowest DISTINCT gap IDs and compare degree. If delta bounded absolute constant where cluster inequality condition not met, scanning all n fits same high-degree bound with constant factor. This is exact current high-degree query O((N/sqrt(delta))logN).

## 4. Snapshot low-degree tables: periodic analogue

Choose fixed scale k=ceil(N^(1/4)), epoch length T=ceil(sqrt(N)). Low regime WORK ONLY when delta<=k²/2 and D<delta. Then if any improving pair, both loads <2delta<=k², so all candidate gaps localize as above. We seek two smallest distinct candidate IDs/loads. Even if no improving pair, singleton correct. If snapshot or current size n<=2k+O(1), can directly scan current rank loads O(k logN) when current small; if snapshot small but current grows during epoch, mark all snapshot gaps and handle as affected (n<=O(k+T), cost within T k bound).

Snapshot periodic starts/finishes, counts A(z),B(z) in base event gap order z. Define periodic rectangle count
    H(q,p)=sum_{j<=q} max(0,R_j-p).
Although periodic lists infinite, only finitely many terms nonzero. Let L(p+1)=first periodic finish event reaching periodic start p+1 (strict event order as usual). Then H(q,p)=0 for q<L, else prefix sum of R_j from L through q minus p(q-L+1). In all table computations p,q lie in [-k+1,n0+k-1], so O(1) extended periods suffice to tabulate periodic R prefix sums and L for this range (n0>=2k). E.g. use copies covering -2n0..3n0; R_j periodic +n0, L(p+1) obtained by monotone two-pointer sweep of extended lists. Precompute O(N) arithmetic once sorted. This H counts all finish-prefix/future-start pairs in periodic order, and current hypothetical h(x)=H(x+d0,x) since every j before actual gap has R_j<=x.

For each snapshot event gap z store F_z[d], d=0,..,Dlim=2k-2: the TWO smallest H(B+j,A+i) with DISTINCT start cutoff IDs, over i,j∈[-k+1,k-1], j-i=d. (Actual current cutoff rank modulo n identifies gap after that start.) No interior cutoff exclusion on circle. Infinity for absent distinct choices. Store associated offset pair and stable snapshot cutoff start ID. For n0>=2k, p window of length<=2k-1 has no repeated IDs.

### Nearlinear-in-output deque construction

For fixed diagonal sigma=q-p, at z parameters A,B table entry d corresponds sigma=B-A+d. Active sigma band shifts by exactly one when processing one start or finish event. Window p bounds
    lo=max(A-k+1,B-k+1-sigma),
    hi=min(A+k-1,B+k-1-sigma).
Each continuing diagonal's bounds advance at most one per event, monotone. Maintain balanced multiset keyed (H(p+sigma,p),p) for current window, supporting delete departing p, insert new p, and two smallest records in O(log k). When a diagonal becomes active initialize O(k) window entries, when exits discard it. At most one entering diagonal per event, O(k) continuers; total O((n0+1) k log(k+2)) preprocessing and O(Nk) output space. Initial O(k² logk) <= O(Nk logk). Temporary active sets O(k²). This is the same sliding-diagonal trick as in the linear note, with two minima instead of deque single minimum and no boundary-rank constraints.

Build snapshot vector tree exactly as in linear proof: leaf actual depth d0+A-B, node min depth d_min among enabled leaves, table M[r] for r=0..Dlim aggregating top TWO distinct IDs from each leaf F_z[r+depth_z-d_min]. When merging use child offsets nonnegative; combine at most four entries, keep smaller value per ID and two distinct globally. Per-node O(k) update. Whole-subtree depth addition changes min depth and lazy tag only, relative tables unchanged. Permanently disable marked ranges for epoch. At root query M[d_min] (or empty if no enabled or min exceeds Dlim). IDs deduplicated because one actual gap may be localized at many event gaps; taking top two distinct per child suffices to retrieve true top two distinct from their union. At actual depth argument every stored candidate ID/value is a true current hypothetical gap load, so duplicate occurrences agree exactly.

## 5. Periodic local marks and affected-rank enumeration

Adapt the exact locality proof from GENERAL-INTERVAL-FULLY-ONLINE-3-4-MINCUT.md. For EACH modified endpoint event e (two per edit), mark BOTH cyclic coordinate neighborhoods defined by snapshot start-rank distance <=K and snapshot finish-rank distance <=K, with K=k+3 or a fixed constant margin. Each neighborhood contains O(k) snapshot events of its indicated type. Use periodic rank arithmetic: neighborhoods crossing seam split into two base coordinate intervals; if n0 small enough that window covers all, mark all. Mark includes event-gap keys where a copy of e has corresponding snapshot event count difference at most K. Thus all new event gap IDs are marked, removed ones disabled, and every surviving untouched gap keeps its nearest k+few starts and finishes on both sides, in lifted cyclic order.

For untouched gap z, no edited endpoint period copy lies inside either protected cutoff window. Any edited endpoint copy BEFORE z is earlier than all relevant local start/finish cutoffs: an edited start is excluded from start suffix; an edited finish may be in prefix but is before every included start and contributes zero counted pairs. Any edited endpoint copy AFTER z is later than both windows: edited finish excluded, edited start later than every included finish, zero counted pairs. Since H counts periodic pairs between end prefix and start suffix, these arguments for each lifted edited copy apply unchanged on the circle; there are only finitely many nonzero pairs. Unedited cutoff event IDs/order remain unchanged and relative offsets i,j translate to current ranks. Thus exact H value and its start cutoff ID are UNCHANGED at every valid protected offset pair, regardless of current depth and d0. This proves snapshot F_z invariant for all enabled gaps. A wrapping arc insertion/deletion shifts actual depth by +/-1 on its oriented coordinate coverage from start event inclusive to finish event exclusive across seam (split into <=2 ranges). Apply lazy updates to enabled snapshot leaves; if initial sentinel duplicated at seam, both copies update consistently and ID dedup handles them.

Maintain union of marked coordinate intervals separately for start-type and finish-type, split wraps and coalesce in base period. At most O(T) ranges. Their total snapshot indicated endpoint counts O(Tk), total current indicated counts O(Tk+T). In a start-type coordinate interval with current processed start range [A_min,A_max], every localized candidate from any low-depth gap there has x in [A_min-k+1,A_max+k-1] (then reduce mod n). In a finish-type range with [B_min,B_max], candidates x in [B_min-d0-k+1,B_max-d0+k-1]. Count extrema from current endpoint-order trees, allow constant widening at boundaries. Evaluate h for all ranks in these expansions, even those not actual localized candidates; exact numerical formula makes extra candidates harmless. Summed lengths O(Tk); if expansion covers full circle, enumerate each gap once (or repetitions deduplicated). Also directly scan all gaps if n small (<2k) or epoch snapshot n0 too small to form distinct local windows.

Merge the top two distinct candidate IDs from all affected-rank evaluations and unaffected vector query. Under delta<=k²/2 and D<delta, every pair improving over degree uses both loads <k² and is localized to gap of depth<=Dlim. Its localizer is either an untouched snapshot event key or marked affected coordinate region (including newly inserted event gaps). Therefore both optimal distinct IDs present among candidates. Taking their two-minimum sum minus D and comparing delta exact. If below degree, the IDs give valid boundary gaps by the invalid-load lemma, hence actual cut descriptor. If not two candidates or ties, singleton sufficient.

## 6. Complexity

- Endpoint/depth/R structures O(log N) per edit, degree min/D sqrt blocks O(sqrt(N) logN).
- Snapshot preprocessing soft-O(Nk), space O(Nk), every T updates.
- Each edit marks constant many cyclic coordinate ranges and shifts depth in <=2 ranges: O(k log N) vector tree work; coordinate union handling at most O(T log T).
- Low query affected O(Tk logN), unaffected vector lookup/dedup O(log N) or O(1) cached, plus candidate ID retrieval.
- High query O((N/k)logN) when delta>k²/2 and D<delta. If D>=delta bypass all with singleton but still maintain structures or rebuild next epoch for later needs.

Choose k=ceil(N^(1/4)), T=ceil(sqrt N). Amortized epoch cost soft-O(Nk/T+Tk+N/k+sqrt N)=soft-O(N^(3/4)), memory O(Nk)=O(N^(5/4)). Log factors as in balanced multisets and rank trees; exact integer arithmetic for counts/depths, real coordinates compared only. Size doubling/halving epochs pay rebuilds from Omega(N) intervening changes, or use maximum N parameter. This is a genuinely fully ONLINE algorithm, no future edits known.

This extends the previously saved linear-host mixed snapshot theorem but is strictly for global unit-edge cuts. The proper circular-arc polylog all-pair result remains the stronger restricted-model theorem.
