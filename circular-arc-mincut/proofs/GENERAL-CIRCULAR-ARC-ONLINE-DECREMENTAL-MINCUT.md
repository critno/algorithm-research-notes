# Online decremental global mincut of arbitrary circular-arc graphs

Private supplement, December 26 2026. Uses the general circular structural formula, periodic valid-gap identity, orientation bookkeeping, and minimal representative structures in GENERAL-CIRCULAR-ARC-INCREMENTAL-OFFLINE-MINCUT.md. Unit edge capacities; all arcs positive length less than circumference, arbitrary nesting.

## Theorem

Given an initial N-arc model, under ONLINE deletions only maintain exact global mincut value and singleton/two-valid-gap descriptor in deterministic O(N log²(N+2)) total time including initialization, O(1) cached query, O(N log N) live space (or O(N log² N) without reclaiming persistent transient separator ropes). Every deletion's ordinary work is O(log² N) plus reported new valid gaps/new minimal representatives, of which there are O(N) total. Not a worst-case polylog individual update and not arbitrary ONLINE mixed insertion/deletion. Together with the incremental/offline note this covers both monotone directions and offline mixed for arbitrary circular arcs.

All periodic lifting, start/finish tie keys, and start-before-finish closed / finish-before-start half-open overlap convention from the companion note apply.

## 1. Find periodic valid gaps from a linear separator list

Fix base start rank order 1..n and its lifted finish keys e_i=(s_i+length_i,-s_i,-ID_i); compare these lexicographically and shift keys periodically by adding C to the coordinate and subtracting C from the stored negative start. Write e+C or e-C for this order-preserving key shift. Numeric finish coordinates lie strictly in (0,2C).

For interior gap x (after base start rank x), let
    Pmax=max_{i<=x} e_i, Pmin=min_{i<=x} e_i,
    Smax=max_{i>x} e_i, Smin=min_{i>x} e_i.
The preceding-start copies with possible latest ends are the base prefix and previous-period suffix; the following-start copies with possible earliest ends are the base suffix and next-period prefix. Therefore the gap is periodic-valid (no containment inversion spanning it) iff

    max(Pmax,Smax-C) < min(Smin,Pmin+C).

Farther period copies cannot affect extrema. Expanding the four comparisons, this is equivalent to:
    (i) Pmax < Smin, a linear common-prefix separator;
    (ii) Pmax < Pmin+C;
    (iii) Smax-C < Smin.
The fourth Smax-C < Pmin+C is automatic, since all base numeric ends strictly between 0 and 2C. Comparisons (ii),(iii) retain their exact shifted tie keys, important when numeric spans equal C.

Property (ii) holds for a PREFIX of interior gap ranks (prefix max nondecreases, prefix min nonincreases), and (iii) holds for a SUFFIX (suffix max nonincreases, suffix min nondecreases). Thus all valid interior gaps are exactly linear separators in one contiguous numeric rank range, possibly empty. Obtain range endpoints by binary search on rank, using subtree min/max finish key queries in all-start tree (O(log² N), no scans). Seam gap x=n separately valid iff global max end < global min end shifted by C (all preceding base ends before all next-period ends).

Maintain the LINEAR separator list in base start order using the persistent local rope from GENERAL-INTERVAL-ONLINE-DECREMENTAL-MINCUT.md §1. For a subtree, each local gap record stores rank, prefix max finish key and suffix min finish key. Merge children by keeping a prefix of left list whose prefix max<min right, suffix of right list whose suffix min>max left; clamp left suffix-min metadata by right min, right prefix-max by left max; add boundary record if max left<min right; shift right ranks. Monotone ordered metadata and constant-composition lazy clamps give O(log N) split/concat per recomputed outer node; deletion O(log² N). Root rope reports linear separators in any rank range in O((k+1)log N) or O(k+log N) with iterator. Intersect queried rank range with the two periodic prefix/suffix bounds, and test seam independently. Thus report periodic-valid gaps efficiently, without scanning invalid ones.

## 2. Finish R-sum tree and initializing a valid load

Store actual FINISH event order in base period (coordinate reduced modulo C; tie key uses start lift corresponding to this finish). R_j=#base starts preceding finish event j in event order. For periodic j extended, R_{j+n}=R_j+n. Deletion of a start event decrements R on one base-order suffix of finishes that follow it; remove the arc's own finish record too, using lazy range-add/sum tree with order statistics. Update base seam active count d0 by subtracting one iff deleted arc's lifted end >=C (includes end exactly seam before events). This is separate from numeric overlap convention and correct for both event orders.

For any current periodic-valid gap x=1,...,n, let y=#base finish events preceding its gap right after start x. The preceding-start copies' finish set is the periodic prefix through q=x+d0 (companion identity). Active started arcs at the gap have precisely finish events E_{y+1},...,E_q. For each, number of later starts it reaches is R_j-x, nonnegative because finish after this gap. Such pairs are exactly the oriented routes spanning this gap. Therefore

    c(x) = sum_{j=y+1}^{x+d0} R_j - x(x+d0-y).

The sum spans at most one turn (length actual depth <=n); because y>=0 and x+d0<=2n, split into at most two ordinary ranges in base finish tree, adding n per index in shifted period. Query O(log N). No self edge counted: active arc starts <=gap and has length<C, so its own next start is later than its finish. Tied coordinates counted according to event order. This initializes exposed valid gaps exactly without listing all crossing oriented edges.

## 3. Delete from sparse valid-load affine hull, report only exposures

Before removing J, old start rank t in n. Compute its outgoing count, incoming count, double pair count, and the earliest preceding container and latest following contained arc by periodic start rank and finish-key threshold searches (as in companion insertion proof). The containment inversion routes incident to J span up to two circular contiguous gap ranges: from earliest preceding container to predecessor of J, and J to predecessor of latest following contained. Every gap in these ranges is INVALID in old graph. Save these old rank ranges for exposure reporting.

For every currently stored old VALID gap, subtract outgoing and incoming orientation contributions from J exactly reversing insertion. Outgoing ramp on unwrapped t+j, j=0,...,q_out-1, subtract q_out-j. Incoming ramp on unwrapped preceding-turn x in [t-n,t-1], subtract max(0,x+d0-L+1), with OLD d0 and OLD first periodic finish rank L reaching J.start. The provided periodic identity is valid on OLD valid gaps; J excluded from their preceding-start set at those lifts. Split wrapped ranges at seam into constant many affine updates. Update total D subtracting J's incident double pair count.

Remove J's gap and coalesce with predecessor gap:
- old gap t and predecessor old t-1 (or n for t=1) now represent the same new physical/order gap. If either was valid, the new gap is valid; no surviving inversion spans it because otherwise it spanned every old subgap. If both valid, their residual loads agree after subtracting J orientations (no remaining route has endpoint at J). Retain one. If only old-after-J gap valid, copy/move its residual value to the new predecessor rank; if only predecessor valid, retain it. If neither valid, no record yet.
- all other old gap ranks <t unchanged, >t shift -1. The predecessor's new rank is t-1 if t>1, or n-1 when t=1. Empty/singleton use trivial bookkeeping.
Do not merge two points with same rank before removing one duplicate. Constant many sparse implicit affine hull operations, O(log² N).

### Where can validity newly appear?

Removing an interval deletes only its containment inversions; no relation between two surviving lifted arcs changes. Old gaps outside the two old saved incident-containment ranges keep their status (up to coalescence). If the newly coalesced gap is valid but had no valid old piece, its old invalidity must have been caused by an inversion incident to J: any inversion of surviving endpoints would either span both old pieces or neither, and would persist. Thus every new valid gap lies in the image of the saved old invalid ranges under rank mapping:
- old x<t maps x;
- old x>t maps x-1;
- old x=t maps predecessor new t-1 (or n-1 at seam).
This mapping splits the two circular ranges into constant many ordinary rank intervals. In current sequence, report periodic-valid gaps in these image ranges by §1. For each not already present in sparse capacity hull, compute c(x) by §2 and insert point. If both image ranges report coalesced gap, skip duplicate by point lookup; this is constant overhead. Other reported valid ranks were invalid before (their old unique preimage in saved ranges), so genuine exposures.

### Amortization of exposures

Identify a circular gap by its consecutive pair of live start-order IDs. As long as both endpoints survive, the gap cannot become invalid on deletion: containment inversions can only disappear, and any surviving edge route spans the corresponding physical gap iff it did before. Each pair becomes valid at most once in deletion-only sequence. Initially N circular adjacent pairs; each deletion creates at most one new adjacent pair when predecessor and successor meet (ignore final degenerate cases). Thus O(N) distinct pairs ever, and total O(N) genuine new valid-gap reports. Non-genuine coalescence checks O(1) per deletion. Each initialization/insertion O(log² N), so O(N log² N) total. A single deletion can expose many gaps; no claim of worst-case polylog.

## 4. Degree minima and double counts under online deletion

All active interval keys belong to known initial universe. Maintain 2D range-count tree of (base start-order key,lifted numeric finish) with active multiplicities: fixed primary start segment tree, secondary finish count trees at canonical primary nodes. Point insertion/deletion O(log² N), rectangle count O(log² N), O(N log N) coordinate/node space with ordinary Fenwick/segment trees per primary node. Deleting J, compute number of its doubly oriented neighbors among following starts inside its clockwise arc whose lifted end reaches J.start+C (strict half-open), at most two base-rank ranges and shifted end threshold. This is q_both; subtract from D and remove point. Degree of any live vertex can be obtained analogously as outgoing count + incoming count − double count, with incoming count equal active depth immediately before its start event and outgoing via cyclic start rank, all O(log² N).

Maintain one representative of each geometric containment-minimal arc class. They form a proper circular model with common lifted start/finish orders, so overlap set with arbitrary J is union of contiguous cyclic outgoing-start and incoming-reaching ranges; update surviving representatives' degree by -1 exactly once. Remove J from all active endpoint and range structures; if it is a rep, remove that rep before decrementing surviving overlaps. Existing identical representative gets decremented when a non-rep identical copy deleted. Three cases:

(i) J not a geometric minimal representative: no newly minimal class, unless identical representative is itself removed (handled next). A nonminimal arc had a smaller witness that remains; deleting it cannot expose any of its containers.

(ii) J representative with identical copy remaining: replace by an active identical ID, compute its new degree exactly from current all-arc endpoint and rectangle queries, no class exposure. Existing other reps already decremented if overlapping.

(iii) J last copy of a minimal class: potentially expose its containers. Need efficient enumeration.

If some other minimal representative survives, let P,Q be previous/next old minimal reps of J in cyclic start order, lifted relative to J (if only one other rep, they may be the same actual arc in two different period copies). Distinct minimal classes proper, so s_P<s_J<s_Q and e_P<e_J<e_Q in these lifts. A newly minimal arc must contain old J, hence has a unique preceding lift with start<=s_J and end>=e_J. If its start<=s_P, it contains P; if its end>=e_Q, it contains Q. Thus candidates are among preceding lifts with starts in (s_P,s_J] and ends<e_Q.

Enumerate all newly minimal classes as successive record-low ends scanning this start rank range RIGHT TO LEFT, initial threshold e_Q. Use all-start tree augmented min lifted finish to find rightmost remaining interval with finish strictly below threshold, in O(log N); query across seam as at most two lifted base ranges and process correct order. Report its class and set threshold to its finish, continue earlier. Equal-start tie order longest first ensures shortest geometry encountered first in reverse, strict threshold skips duplicates and containers. Any active interval in that range/end bound must have contained old J before deletion: it contained some old minimal class; earlier minimal starts are before it, later minimal finishes at/after e_Q (including proper cyclic lift copies) outside it. No remaining old minimal witness inside candidates. The newly minimal among candidates are exactly reverse-scan record-low classes, proving enumeration complete. Insert each new representative with its exact current degree via endpoint and rectangle counts.

If J was the ONLY old minimal geometric class and last copy removed, all old arcs contained J as a subset (every interval contains a descendant minimal class). Each surviving arc therefore has a unique preceding lift starting in (s_J-C,s_J] and reaching e_J. All these lifted intervals contain a common interior point of old J; circular containment of any two survivors corresponds exactly to containment among these consistent lifts. Enumerate the new minima by reverse start scan over this entire one-period preceding rank range with initial threshold +infinity, successive strict record-low ends as above. No external neighboring minimal bounds needed. If no survivors, trivial.

Each minimal class once exposed stays minimal until it disappears, as deletion cannot create a new contained witness. At most N class exposures total; identical rep replacements at most N. Enumeration cost O(N log N) plus O(N log² N) exact new degrees/insertions, amortized. All other degree tree operations O(log N) per deletion. Thus overall O(N log² N) including double counting and exposed loads/separators. Cache min degree or min two distinct valid loads minus D exactly as in general circular theorem.

## 5. Initialization and limits

From a supplied initial family build endpoint/range structures, compute valid list via root separator rope and prefix/suffix periodic rank limits, load each valid gap by §2, and compute minimal reps/degrees by containment scan/queries or apply online incremental theorem N times. O(N log² N) initialization sufficient. Persistent local separator rope storage as in arbitrary-line decremental proof O(N log N) live, reference reclamation amortized by total created nodes. All other current trees linear or O(N log N) counting space.

Mixed online updates invalidate exposure amortization: identical adjacent pairs can repeatedly become valid/invalid and minimal classes demoted/reexposed. No arbitrary online mixed polylog claim. Proper circular family still has direct O(log²) online mixed and all-pair formula in separate notes.
