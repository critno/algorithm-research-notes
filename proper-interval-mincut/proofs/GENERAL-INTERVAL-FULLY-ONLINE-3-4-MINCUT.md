# Exact fully online mixed updates: arbitrary interval global mincut in soft-O(N^(3/4))

Private stronger general-interval dynamic supplement, December 26 2026.

## Theorem

For an implicitly represented arbitrary interval graph with unit edge capacities, under ONLINE insertion/deletion of intervals (arbitrary nesting and real endpoints), the exact global edge-cut value and a singleton or common-prefix cut descriptor can be maintained deterministically in amortized O(N^(3/4) log(N+2)) time per logical update, O(1) cached value/descriptor query, and O(N^(5/4)) space, where N bounds maximum simultaneous live size. Preprocessing of initial family O(N^(5/4)+N log N). Standard size epochs give the same live-scale amortized interpretation; if N bound known, use fixed parameters. This does not improve the proper-subclass online polylog theorem or the arbitrary-interval online monotone/offline polylog results. No arbitrary-pair or arbitrary edge-weight claim.

We use the global characterization and invalid-gap inequality from GENERAL-INTERVAL-INCREMENTAL-OFFLINE-MINCUT.md:
    lambda = min(delta, min_{1<=x<n} h(x)),
where delta=min degree and h(x) counts ordered pairs of one of the first x FINISHES and a START after rank x, with start before finish in event order. Valid/common prefix gaps give actual cut certificate; invalid gaps have h(x)>=delta. Therefore, whenever the numerical h(x) is strictly smaller than delta, it describes a true left-start prefix mincut. In ties use a minimum-degree singleton. For completeness the invalid inequality: A=first x ends, B=last n-x starts, equivalently sets of associated intervals. If invalid then K=A intersection B nonempty, H=V minus (A union B) has |H|=|K|. Choose v in K; inject each neighbor of v in A union B to a counted pair (v,u) or (u,v), according whether u is in B or A. All distinct. Additionally |K| counted self-pairs are disjoint from these, paying for omitted H neighbors. Thus h(x)>=deg(v)>=delta.

## 1. Event order, endpoint sums and degree maintenance

Represent each interval with unique start and finish event key (coordinate, type, unique tie ID); for closed intervals order START before FINISH at common coordinate, for half-open order FINISH before START. All intervals positive length. Then start of j precedes finish of i iff relevant numeric inequality (<= closed, < half-open) for intersection when i starts earlier. A gap after any event is a key threshold. Include a gap before all events. Let A(z),B(z) be number of starts and finishes processed by gap z. Depth d(z)=A(z)-B(z) is nonnegative, the number of active-across-gap intervals. Start and finish rank orders use these event keys; for identical geometric endpoints the tie choice can differ from containment tie convention in previous notes, but all numeric h values and equality of prefix sets for a cut strictly below delta are unaffected. Indeed a below-delta cut never splits containment pairs, including any equal starts or finishes. The invalid-gap inequality applies to ANY consistent rank orders. Thus the displayed value characterization still holds.

In the current universe let R_i=number of starts preceding finish rank i (count <=coordinate for closed, <coordinate for half-open). Maintain finish order-statistic tree with R_i as values, lazy suffix-add and range sums. On inserting a start at coordinate a, increment by one all existing finishes whose event lies after that start; this is a suffix. On inserting its own finish b, initialize its R value from current start count. For deletion reverse. Use separate start order-statistic tree and their common event-order tree. Two endpoint insertions/deletions O(log n) each. Given x, first i<=x with R_i>x found via monotone search or finish threshold search for start rank x+1. If none, h(x)=0; else h(x)=sum_{i=L}^x R_i - x(x-L+1). Exact O(log n) query (including order statistics).

The common event tree augments sum of event signs (+1 start, -1 finish) and minimum prefix sum. This gives current depth at a key gap, and reports all gaps of depth <=D in sorted order in O((number reported+1)log(n+2)) by tree pruning/search with carried prefix sum. Insertion/deletion updates constantly many nodes' paths in O(log n). We can also recover A(z),B(z) by rank/count augmentation.

Minimum degree delta: partition current intervals into consecutive START-order blocks of size between L/2 and 2L (end exceptions, split/merge if size out of band) for L=ceil(sqrt(N)). Each block separately stores its vertices in finish order in a lazy range-add/min balanced tree, with references back to the start list; or simply a local sorted array with standard lazy segment tree rebuilt on block changes. Inserting J=[a,b], overlap-neighbor condition is start<=b and finish>=a (strict half-open), an entire prefix of start blocks plus at most one partial block. In each full block add +1 to the finish-suffix of overlapping neighbors in O(log L), in a partial block scan O(L) intervals and point update their degrees. Initialize new vertex's degree by current endpoint counts (n_old - number finishes before its start - number starts after its finish). Insert its record, rebuilding its block and O(1) adjacent blocks if necessary, O(L log L). Deletion removes its own record first, then does the -1 update for surviving neighbors. Retrieve degree minimum by scanning block minima at each logical update and cache it. Thus O((N/L+L)log(N+2))=O(sqrt(N)log(N+2)) exact deterministic weighted-free degree maintenance, O(N) space. Tie intersection conventions consistent in local searches. With fixed N max parameter, worst-case block cost as stated; adaptive grow/shrink epochs possible.

## 2. A candidate localization and low-depth cluster bound

For integer k>=1 and x with k<=x<=n-k, if h(x)<k^2 then the (x-k+1)-th finish event PRECEDES the (x+k)-th start event. Otherwise the last k ends in the first-x prefix all occur after each of the first k starts in the suffix, giving k² counted pairs. Hence some gap z lies after that finish and before that start, with
    B(z)>=x-k+1, A(z)<=x+k-1.
It follows d(z)<=D=2k-2, and
    A(z)-k+1 <= x <= B(z)+k-1.
The first k-1 and last k-1 internal ranks not respecting the initial x bound can simply be checked directly. For any low-depth event gap z its candidate-rank interval above has length <=2k-1.

### Few low-depth gaps when delta large

Consider two gaps depth <=D, and let t denote number of events strictly between the gaps (i.e. their event-index difference). If no interval has both events between them, then each intervening event belongs to an interval active at one of the two boundaries, so t<=2D. If an interval has both events between gaps, let m be number of such wholly-inside intervals. Every neighbor of such an interval either is wholly inside or active at one of the two gaps. (The chosen event tie convention ensures no disjoint outside interval can touch an internal interval without straddling a boundary.) Thus delta<=m-1+2D and t>=2m>=2(delta-2D+1).

Consequently any two low-depth gaps have event-index separation <=2D OR >=2(delta-2D+1). When delta sufficiently exceeds D (e.g. delta>4D+1), group successive low-depth gaps into clusters where consecutive separation <=2D. Each cluster spans at most 2D indices: a first prefix exceeding 2D would have span at most 4D, impossible because it falls strictly below the large-separation bound. Distinct clusters are separated by Omega(delta), so O(N/delta+1) clusters and O((N/delta+1)(D+1)) total low-depth gaps. Within a cluster, A and B each increase by at most 2D, so union of its candidate-rank intervals lies in one interval of O(D+k) length. Hence all candidate-rank intervals across low-depth gaps have union O((N/delta+1)(D+k)) length.

For the HIGH-degree query take k'=ceil(sqrt(delta)), D'=2k'-2. If delta large enough for the cluster argument, enumerate low gaps via the event tree, merge their candidate-rank intervals in order and evaluate h(x) for all ranks in the union, and near-boundary ranks. Since D'=O(sqrt(delta)), total O(N/sqrt(delta)) candidates and low gap reports; each costs O(log N). The merge is linear in #gaps because both interval endpoints nondecreasing. If delta bounded absolute constant (where cluster condition may fail) scanning all ranks O(N log N) also equals O((N/sqrt(delta))log N) with adjusted constant (delta=0 immediate singleton answer). This yields exact high-degree query O((N/sqrt(delta))log N), since all h<delta<=k'^2 covered. We will use it only when delta exceeds a chosen threshold k².

## 3. Snapshot low-degree tables

Fix k for a whole update epoch, D=2k-2, and let the epoch snapshot have n0 live intervals. The LOW-degree case is delta<=k². Set a parameter K=k+3, a safety margin for marking endpoint-rank neighborhoods. Let B0 (later called epoch length T to distinguish finish count) be the number of logical updates per epoch.

For two possibly unequal cut ranks p,q in 0..n0 define the rectangular pair count
    H(q,p) = number of pairs (finish_i,start_j) with i<=q,j>p and start_j earlier than finish_i.
Thus h(x)=H(x,x). Let F(q)=sum_{i<=q} R_i. Let L_j be the number of finishes earlier than start_j, and G(p)=sum_{j<=p} L_j. These arrays are computed in O(n0) from the two sorted endpoint lists. If q=0 or R_q<=p then H(q,p)=0. Otherwise
    H(q,p) = F(q)+G(p)-pq.
To check: H=sum_{i<=q} max(0,R_i-p)=F(q)-pq + sum_{i<=q,R_i<p}(p-R_i). Since R is monotone and R_q>p, all terms with R_i<p lie in i<=q. Their deficit sum is G(p): number of pairs of finish earlier than one of first p starts. This also agrees at equality when R_q=p, but use zero case. Hence H evaluable in O(1) arithmetic for the snapshot, exact integer values.

At each SNAPSHOT event gap z, let A,B be snapshot processed-start/finish counts. Define offset range I={-k+1,...,k-1}. Store table indexed d=0,...,D:
    F_z[d] = min H(B+j,A+i) over i,j in I with j-i=d and
                                        1<=A+i<=n0-1, 1<=B+j<=n0-1.
If no eligible i,j, value infinity. At time when local tables remain valid, A',B' may differ from snapshot and depth d'=A'-B'; the equation j-i=d' says q'=B'+j = A'+i=p', so it selects ranks whose actual h values are represented. Restricting p,q both interior removes spurious empty/full cuts. These tables include all localized candidates for LOW-degree query.

We will preserve exact rectangular values of F_z by marking endpoint neighborhoods, not by rounding or numerical approximation.

### O(n0 k) snapshot construction (sliding-diagonal deques)

Naively one gap's table takes O(k²) offset pairs. Instead compute all tables in output-linear O((n0+1)k) time.

For each event gap with actual snapshot depth d0=A-B, entry d corresponds to shifted diagonal sigma=q-p=d-d0. The active diagonals are the consecutive integers [-d0,D-d0], exactly D+1=O(k). On a fixed active diagonal minimize H(p+sigma,p) over integer window
    lo=max(A-k+1, B-k+1-sigma, 1, 1-sigma),
    hi=min(A+k-1, B+k-1-sigma, n0-1, n0-1-sigma).
Window size <=2k-1. For each currently active sigma maintain standard monotone deque of values H(p+sigma,p), retaining smallest in current window. When next event processed, either A or B increases by one, so for every continuing active sigma both window boundaries are nondecreasing and advance by at most one. Evict stale indices below new lo, append new indices up to new hi (only if inside window), popping larger tail values. If window becomes empty report infinity; when it becomes nonempty after empty, at most one newly entered position needs adding, or initialize at first activation. Work O(1) per append/pop amortized. Deque minimum yields F_z[d].

Every event changes d0 by +1 or -1, so the active diagonal band loses one sigma and gains at most one new sigma. Discard exited deque; construct newly entered one from its O(k)-length current window. At initial gap construct O(k) deques for O(k²) cost (if n0 small, use window length <=n0). Along 2n0 events, continuing deques cost O(n0 k), new ones O(n0 k). Store each table as output; temporary deques O(k²) space or O(n0 k) if n0 small. Each H cell computation O(1) from prefix sums. Total O((n0+1)k) time and space including table array, not O(n0 k²). For k>=1 and N>=2, sufficient bound O(Nk).

### Snapshot depth-min vector tree

Build static balanced segment tree on snapshot event gap keys (including initial sentinel gap). Each enabled leaf z stores its current depth d_z and F_z table. Each internal node with at least one enabled leaf stores
    d_min = minimum actual current depth among enabled leaves,
    M[r] = min_{enabled z in node} F_z(r+d_z-d_min),  r=0,...,D,
where F_z outside [0,D] is infinity. Disabled leaf/subtree treated empty, d_min infinity, vector all infinity.

For children with minima a,b and m=min(a,b), merge
    M_parent[r] = min(M_left[r+a-m], M_right[r+b-m])
with out-of-range/empty terms infinity. Nonnegative offsets ensure no missing indices outside range. O(D+1)=O(k) work. Whole-subtree depth shift +1 or -1 simply changes d_min and lazy tag, relative depths and vector unchanged. Whole-subtree disable mark removes all leaves below it permanently for this epoch. Partial range updates push lazy tags and rebuild O(log N) nodes, thus O(k log(N+2)) time. Snapshot minimum over currently enabled low-depth gaps equals M_root[d_min(root)] if min depth <=D, else infinity. At an attaining leaf, recover actual candidate rank x=A'(z)+i using recorded argmin (table index pair) and current start-order count. Argmin IDs/pairs can be stored along with minima in O(1) per entry. Or use root descent with vector comparisons to recover leaf in O(log N). All current depths at enabled snapshot gap keys are nonnegative.

Build this vector tree bottom-up in O(Nk) time/space. Snapshot depth sequence initial from event sweep. Snapshot gap key z is fixed for epoch, independent of whether other events inserted near it; after edits its actual depth remains count of currently active intervals straddling that key.

## 4. Which tables need invalidating? Local endpoint mark lemma

At each actual insertion or deletion of one interval, there are two edited endpoint keys e (start and finish), each unique. In the SNAPSHOT fixed start order let p_s(e)=number of start keys strictly preceding e; similarly p_f(e) for finish keys. For EACH edited endpoint e mark BOTH coordinate ranges
    A0(z) within K of p_s(e),
    B0(z) within K of p_f(e),
where A0,B0 count snapshot starts/finishes at any key threshold z (not necessarily itself a snapshot event). Use K=k+3 to absorb equality/neighbor cutoff conventions. Each range is a single coordinate interval in total event-key order, with at most 2K+O(1)=O(k) snapshot endpoint events of the indicated type. Implement by snapshot order-statistic indices and inclusive/exclusive numeric key inequalities; can use two extra ranks of widening and infinite sentinels when the lower/upper endpoint is missing. Such widening changes only constants. A region is called start-type or finish-type according to the order used.

Maintain union of all marks over the epoch, separately by type. Disable snapshot leaves in each new mark (range disable; no reenable during current epoch). Every newly inserted event gap key, and every deleted original event gap key, belongs to some mark: its snapshot start/finish rank at that key differs from p_s/e or p_f/e by at most one. An unaffected snapshot gap is therefore still a current event gap. For all snapshot keys update actual depth under interval insertion by +1 on keys >=its start and <its finish, and -1 on deletion (or skip already-disabled leaves). This is correct by fixed event order.

### Lemma: every untouched snapshot F_z table remains EXACT

Let z be an enabled gap, so no edited endpoint throughout epoch lies in either of the two rank-neighborhood marks around z. In particular no insertion/deletion of a start event occurs within K nearest snapshot starts around z, nor of a finish event within K nearest snapshot finishes around z. If a side has fewer than K events, its entire available portion is protected because a rank neighborhood extends to boundary. Thus the k-near start cutoff keys and k-near finish cutoff keys at offsets i,j in I around z are invariant as actual endpoint records (relative ranks shift by count of far edits). Existence of the interior condition 1<=A+i<=n0-1 translates exactly to 1<=A'+i<=n_current-1, and similarly for finish, because the presence/absence of immediately adjacent cutoff endpoints is protected (radius K>k+1).

Now compare original rectangle H(B+j,A+i) to current rectangle H_current(B'+j,A'+i). Its included starts are suffix after the protected start cutoff, included finishes prefix through the protected finish cutoff. All surviving unedited endpoints have unchanged membership and order. Any edited event e before z lies earlier than BOTH cutoff neighborhoods: because its snapshot rank count for each type is at least K below that of z. An edited start before z is excluded from the start suffix; an edited finish before z may be in finish prefix, but it is earlier than every included start, so participates in zero counted pairs. Any edited event e after z is later than BOTH neighborhoods: an edited finish after z excluded from prefix; an edited start after z later than every included finish, hence zero counted pairs. These statements apply to both removed old endpoints and newly inserted endpoints, and remain true even if two edited endpoints are compared to each other. The mark condition for BOTH ranks on EVERY endpoint is what ensures an event distant in start ranks but close in finish ranks (or vice versa) is not incorrectly ignored.

Therefore all protected rectangle pair values are unchanged exactly. No cap, approximation or numeric separation is needed. Relative offsets i,j still refer to the same cutoff records, so the stored table is valid for all eligible d. At actual current depth d' use F_z[d'] as intended, matching the current equal-rank cuts.

## 5. Affected-region queries cost O(epoch length * k)

For marked regions we do not use snapshot tables. We can cover ALL candidates arising from any affected current low-depth event gap z without enumerating those gaps (there may be many high-depth gaps in the region too).

In a start-type coordinate interval, let A_min,A_max be min/max CURRENT starts-count at its thresholds. Every candidate x of any low-depth gap z there satisfies
    x in [A(z)-k+1,B(z)+k-1] subset [A_min-k+1,A_max+k-1],
since depth is nonnegative, B(z)<=A(z). Thus simply evaluate h(x) for all internal integer ranks in this expanded range, even for ranks that are not localized candidates. Any such extra numerical h is harmless by the global characterization/invalid-gap inequality.

Similarly for a finish-type region with B_min,B_max, candidate x lies in [B_min-k+1,B_max+k-1] (use A>=B). Rank extrema can be found by current endpoint order counts at region boundaries; if using half-open interval boundaries take one extra rank conservatively, constant overhead.

After <=T logical updates (each 4 marks), union of start-type intervals has O(T) disjoint ranges and contains O(Tk) snapshot START events in total (each original region contains O(k), union cannot increase sum), hence at most O(Tk+T)=O(Tk) current starts, as each update inserts at most one. This holds even if each such range contains arbitrarily many finish events. Thus sum of expanded rank interval lengths O(Tk+Tk)=O(Tk). The finish-type union has analogous bound. Maintain unions with balanced interval sets; insertion of a marked interval costs amortized O(log T + number merged), O(T) total merge removals per epoch, or simply keep all O(T) regions and merge by sorting at query with O(T log T), absorbed in O(Tk log N) when T<=poly(N). Range overlaps and duplicate rank evaluations don't matter because summed lengths are already bounded; however for merged range proof use per-type union before summing current endpoint counts, to avoid charging newly inserted endpoints once per overlapping region.

Compute h(x) for each affected covered numeric gap in O(log N) from current finish R-sum tree. Include all near-boundary ranks x<k or n-x<k globally (O(k), or all internal ranks if n<2k). Query unaffected minimum from snapshot M_root table. If current delta<=k², every possible h(x)<delta either is a boundary rank, or localized to a depth<=D gap by §2. That gap is either marked (covered by current affected ranges, including all new event keys) or untouched snapshot (its table exact, entry selected by vector min). Hence min(delta, candidate minima) is exactly lambda. Preserve minimizing rank if strictly below delta, which by invalid-gap inequality is valid; if tie use degree-min singleton.

Low-degree per-update overhead:
- four marking operations, snapshot depth range shift, vector query, O(k log N) time;
- interval union/rank boundaries and affected h evaluations O(Tk log N);
- boundary O(k log N);
- degree maintenance O(sqrt(N)log N) and current endpoint trees O(log N).

High-degree delta>k² case can bypass snapshot table queries and use §2 current low-depth enumeration with k'=ceil sqrt(delta). Still mark/update snapshot data each edit so low-degree path available later. Its cost O((N/k)log N) plus degree maintenance and snapshot O(k log N).

## 6. Parameter choice and exact bound

Let k=ceil(N^(1/4)) (or max 1 appropriate constants), T=ceil(sqrt(N)). Rebuild fresh snapshot and table tree every T logical updates from current sorted endpoints; discard old snapshot and old marked unions. Its O(Nk) preprocessing amortizes to O(Nk/T)=O(N^(3/4)) per update. Affected query O(Tk log N)=O(N^(3/4) log N). High-degree query O((N/k)log N)=O(N^(3/4)log N). Degree maintenance O(sqrt(N)log N) is smaller. Thus deterministic exact amortized bound O(N^(3/4)log N). Initial snapshot O(Nk+N log N). This includes answer after every update and O(1) cached query later. Endpoint ID lookup or recovering a prefix boundary record can be done in O(log N) at update/query-computation time.

Snapshot arrays/segment tree O(Nk)=O(N^(5/4)) words, temporary deques O(k²), other trees and block structures O(N), marked ranges O(T). All integer counts and H values polynomial in N and word-size arithmetic up to constant factors; real coordinates only compared for endpoint order. No 3D convex hull, numeric approximation, or external specialized graph primitive is needed.

If maximum live bound unknown, restart size epoch when live size changes by factor two using hysteresis. Rebuilding snapshot O(Nk) and degree blocks O(N log N) due a size change is paid by Omega(N) intervening updates, smaller than stated amortized cost. Near-empty handle directly. Fixed maximum bound is enough for theorem and avoids size-epoch details.

## 7. Scope

The proper interval case still has O(log² N) worst-case update and arbitrary pair query via OPTIMIZED-IMPLICIT-AFFINE-HULL.md; use that when properness known. The general unit-capacity monotone and offline results are in the incremental/offline and decremental companion notes; their polylog bounds are stronger for those update regimes. This mixed online result is sublinear in the number of implicit interval vertices, even though one interval can change Theta(N) explicit graph edges. It concerns GLOBAL minimum cut value/descriptor only, not online all-pairs or weighted nested intervals.

No priority claim until literature search specifically compares dynamic vertex insertion/deletion of interval intersection graphs with this exact global edge-connectivity model.
