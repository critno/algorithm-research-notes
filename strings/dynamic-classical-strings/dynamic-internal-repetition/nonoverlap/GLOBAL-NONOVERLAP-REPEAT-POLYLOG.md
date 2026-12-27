# Deterministic fully dynamic longest nonoverlapping repeated substring

## Theorem

A single text S of current length n<=N over ordered word-sized integer keys supports arbitrary one-character insertion, deletion, or substitution. Maintain the largest length L of two equal contiguous substrings with disjoint character intervals, together with their start positions. There is a deterministic data structure with N polylog N space and preprocessing, log^{O(1)} N amortized time per edit, O(1) length query and polylogarithmic witness query (the edit can report a witness within its update bound). The fixed-capacity word and exact deterministic PILLAR model are those of the prior canonical substring-descriptor theorem. No hashing of text or context content. This is a global query over one text, not two arbitrary internal intervals.

The older dynamic longest repeat problem allows overlap: Amir et al., *Dynamic and Internal Longest Common Substring*, Algorithmica 2020, Section 6, https://doi.org/10.1007/s00453-020-00744-0, and CGP, *Dynamic Longest Common Substring in Polylogarithmic Time*, ICALP 2020, updated https://arxiv.org/html/2006.02408v2. The latter's colored-context maximization and the project's deterministic LCS variant alone do not enforce physical distance (and their generic anchor lemma permits shifting occurrences inside runs). Compressed static nonoverlapping-repeat algorithms exist, e.g. https://www.stringology.org/cgi-bin/getfile.cgi?c=-&n=05&t=pdf&y=2009. A focused primary search did not locate a dynamic exact nonoverlap result; this is not a priority claim.

## 1. Existing intrinsic A/B/C descriptors: exact and locally sparse

Use the project's proved canonical shape in
- strings/dynamic-classical-strings/dynamic-distinct-substrings/proofs/ALL-DISTINCT-DYNAMIC-SUBSTRINGS.md, Sections 2, 3, 5, 6 (especially actual maintained local descriptor density/enumeration in Section 6);
- strings/dynamic-classical-strings/dynamic-internal-repetition/proofs/DYNAMIC-INTERNAL-LONGEST-REPEAT.md, Sections 1, 3, 4, for heavy-chain rectangles, compatible biclique grouping, and ordinary repeat scores.

The underlying exact deterministic primitives come from Kempa--Kociumaka, STOC 2022, https://arxiv.org/abs/2201.01285, especially the nonadaptive locally sparse synchronization set (Lemma 9.3, Observation 9.4, Corollary 9.5, Proposition 9.7). The heavy-chain maintenance is related to the deterministic tree/point part of CGP 2020.

At each dyadic band ell<=length<=2ell-1, ell>=4:
- class A/B: each live physical anchor at a character cut a has two immutable context words (reverse-left and right). Its words are exactly the prefix pairs of these contexts with lengths x,y respecting the fixed intrinsic mask x>=Xmin,y>=Ymin, ell<=x+y<=2ell-1 and their context caps. Class A uses a first synchronizing anchor and class B the intrinsic break of a periodic prefix. Equal words in the same band/class have the SAME intrinsic x,y and context content, so their occurrence starts are a-x and b-x.
- class C: least period P<=ell/9, exact canonical necklace, one record per actual maximal P-periodic run of length R>=ell, start s, end e=s+R, and phase a at s (phase increments mod P with each character). Equal words have same necklace, period, phase at start and length. Conversely all phase/length words that fit a run and band are valid.
- short lengths 1,2,3: direct occurrence positions and exact word keys.

The three classes are intrinsic/disjoint, so comparisons between distinct classes never needed for equal words of a fixed length. The prior interface maintains the ACTUAL global descriptors (not query-generated local copies). A single character edit withdraws/recreates polylogarithmically many raw records across all bands, including the boundary runs affected by edits. A/B density: every current window of length O(ell) contains O(log* N) A-anchor and O(1) B-anchor records (prior Section 6). This is a statement about the exact maintained synchronization/break sets, not merely about the number of certificates generated for a query.

C density also follows directly. For two distinct true maximal runs with p,q<=ell/9 and length>=ell, if their start distance were at most ell-(p+q), their overlap would have length >=p+q. Fine--Wilf gives gcd(p,q) as an overlap period. Since gcd divides each base period and overlap contains a complete period block of each run, its periodicity extends across each entire run (repeat the corresponding full period block), so minimality implies p=q=gcd. Their union is then p-periodic because they overlap in at least p chars, contradicting distinct maximality. Thus consecutive starts of these class-C runs are separated by >7ell/9 (weakening constants harmless). In particular every O(ell)-length window has O(1) C records. For all classes use a conservative uniform bound D0=log^{O(1)} N records in such a window, including constants for multiple descriptors/coordinate identities.

Store live descriptor handles in per-band balanced ordered lists of their physical positions (A/B cuts, C starts). Actual char order/rank is by a dynamic order-statistic sequence, with stable handles to live physical chars/cuts. Current ranks are available in O(log N). An insertion/deletion shifts ranks implicitly, never modifies all future records.

## 2. Near/far split

At band ell set separation threshold T=4ell. A descriptor pair is FAR iff its physical anchor/start distance is >=T; otherwise NEAR. Same physical ID is never far. The constant 4 is larger than any band word length plus any phase offset. We handle all near descriptor pairs explicitly and optimize far pairs by small candidate sets in abstract compatible bicliques. For short lengths use T=4L separately.

A/B: matching x,y split implies start-distance exactly anchor-distance, so a pair's feasible maximum length is

    min(2ell-1, u+v, |a-b|),

where u=LCP of two reverse-left contexts (capped by their recorded caps), v=LCP of right contexts, and both are at least the respective intrinsic lower bounds. This candidate is retained iff it is >=max(ell,Xmin+Ymin). Choose x=max(Xmin,L-v), y=L-x; the inequalities ensure both fit. Starts a-x,b-x differ by anchor distance >=L, so witness disjoint. Far case removes distance cap. This holds independently of whether two actual occurrences overlap before truncation.

A/B near pairs can use raw descriptor LCP directly (no heavy-chain group), and require same scale/class. The actual longest common contexts cannot overcount because masks enforce the canonical key.

## 3. C class: exact nonoverlap between runs, including overlap edge cases

### 3.1 One run

For any L in band, two equal length-L words of same phase inside a run have start distance a positive multiple of P. Nonoverlap iff distance>=L. Thus feasible iff

    L + ceil(L/P)*P <= R.

Necessity follows from earliest possible first start, sufficiency by starting at s and s+ceil(L/P)*P. This predicate is monotone nonincreasing with L; binary search largest feasible L in band. All length>=ell words in this run have least period P (primitive period and length>=9P), so every candidate belongs to class C; shortening within band preserves this. Return zero if no feasible band length.

### 3.2 Two distinct runs, fixed common phase

Compare only records of equal exact necklace and period P. Fix a test length L in band. Write first run i as (s_i,e_i,R_i,a_i), second run j similarly. To realize earlier occurrence in i followed by later occurrence in j, it suffices to use earliest occurrence of phase x in i and latest occurrence of phase x in j. For x in integer [0,P-1] set

    q_i(x)=(x-a_i) mod P,
    r_j(x)=(a_j+R_j-L-x) mod P.

Earliest first start is s_i+q_i; latest second start is e_j-L-r_j. These starts exist inside their respective intervals iff

    q_i <= R_i-L,   r_j <= R_j-L.

Their distance is >=L iff

    q_i+r_j <= e_j-s_i-2L.

Both q_i and r_j are piecewise affine on the phase index x, with at most two ordinary integer interval pieces each, slopes +1 and -1 respectively. Intersect the <=4 pairs of piece domains. Within each intersection shrink by the two individual bounds (one interval each); their sum is constant, so one comparison tests the last inequality. If feasible take any integer x in surviving interval. This is O(1) arithmetic independent of P. If either R_i or R_j<L, return false directly. Test both orientations (earlier from i or earlier from j), so no assumption on physical ordering of runs is needed. The formula counts genuine equality at same intrinsic phase, not arbitrary cyclic shifts, and handles P=1.

Feasibility is downward monotone for lengths in this band: truncate the same nonoverlapping occurrences at their ends and retain their starts and phase, hence they still fit and are disjoint. Their least period remains P since all tested lengths>=ell>=9P. Binary search largest feasible L in O(log N) arithmetic per near pair. This also proves correct witness selection in all endpoint/tie cases.

### 3.3 Cap long C records at 10ell, preserving every band's optimal score

Useful also for future internal interval queries. Replace R by min(R,10ell) in the per-band descriptor's score calculations (never change identity of true maximal run). Same-run score unaffected: smallest witness uses at most 2L+P<5ell characters.

For a far pair, any common band word fits in each run iff it fits at the earliest phase occurrence (offset<P). Such occurrences end within 3ell chars from their starts and their distance at least T-(P-1)>2ell, so nonoverlap automatically. This holds without looking near run ends.

For a near pair, any feasible orientation of length L can replace first occurrence by earliest start of its phase, making separation only easier. Then take in second run the first occurrence of that phase at or after max(s_j, start_i+L). This exists if the original pair existed. Since |s_i-s_j|<4ell, the new start_j is before s_j+4ell+2P+L. Its end is before s_j+4ell+2P+2L<s_j+10ell. First occurrence ends before s_i+P+L<s_i+3ell. Therefore truncating both runs at 10ell cannot destroy feasibility of any band length, including both orientations. The reverse implication immediate by containment.

Use capped lengths for all subsequent direct and grouped scores. C near pair evaluation is exactly Section 3.2; C same run record is Section 3.1. C far pair uses ordinary shared-phase length score, but earliest phase witnesses are now certified nonoverlapping.

## 4. Far pairs: existing orthogonal-compatible complete bipartite groups

Use the exact grouping from Sections 3--4 of DYNAMIC-INTERNAL-LONGEST-REPEAT.md, not its light/heavy range-query algorithm. Here only global query is needed, and positional compatibility is imposed by our far threshold.

A/B context trie paths are decomposed into anchored heavy-chain rectangles. For a fixed two-chain group with lower caps x0,y0 and rectangles (u_i,v_i), common length without nonoverlap is min(u_i,u_j)+min(v_i,v_j), clipped to band and lower mask. Orient u_i<=u_j:
- v_i<=v_j: target box u_j>=u_i,v_j>=v_i; additive weights (u_i+v_i) and 0.
- v_j<=v_i: target box u_j>=u_i,v_j<=v_i; weights u_i and v_j.
Canonical dyadic range boxes in fixed integer coordinates create log^{O(1)} complete compatible bipartite groups per record. Cap/lower mask shared within group; take max additive score then clip/test. Each compatible pair appears in at least one group, each group cross pair is compatible. Historical HLD chain changes re-register only the prior amortized polylogarithmic number of memberships per raw descriptor edit; do not charge a new original string insertion for a rectangle rebase.

C: each run's earliest-phase length cap is R-((x-a) mod P), two affine pieces A-x over disjoint phase intervals [a0,b0], where A is R+a or R+a-P. Compare pieces of same necklace. Orient A_i<=A_j:
- a_i>=a_j and a_i<=b_j: target box A_j>=A_i,a_j<=a_i,b_j>=a_i; weights A_i-a_i,0.
- a_i<=a_j<=b_i: target box A_j>=A_i,a_j in [a_i,b_i]; weights A_i,-a_j.
Canonical orthogonal boxes again produce additive complete compatible bipartite groups with constant dimension, O(polylog N) memberships per actual descriptor. Choose phase max(a_i,a_j) for the shared length cap, then earliest occurrences in both runs; for far starts distance certified in Section 3.3. Same run cannot be far. Empty pieces omitted. Ties use fixed IDs; duplicate representation harmless max.

For short lengths, group by exact length-L word, with score L. All membership coordinates (contexts, caps, phases, group IDs, additive weights) independent of physical ranks until that descriptor changes. Positional filtering is only the far condition.

## 5. Top-candidate lemma for global far maximum

Take a complete compatible bipartite group with source/target records of real/integer additive weights and physical positions. Retain ordered lists by (weight,recordID) per side. A source has at most D forbidden target memberships with anchor distance<T, and conversely, where D=log^{O(1)} N is a fixed upper bound. Indeed near window is O(ell) chars, contains D0 ACTUAL raw descriptors by Section 1; each expands to log^{O(1)} memberships even accounting for all rectangle/box cases. Thus choose D a conservative bound on all memberships in that window, not just distinct anchors. The same applies to short words and temporary ties.

It suffices to test top D+1 records of each side (or all if smaller). For any optimal far pair (a,b), if a outside the top list there is at least one far source among the top D+1 relative to b, since at most D forbidden. Replace a by that source, weakly raising weight. Now replace b similarly. Both replacements preserve geometric compatibility because they stay in the complete group. Hence some optimum among top lists. If no far pair exists, enumeration finds none. This works with negative weights and score clipping/lower mask shared per group: maximizing the raw sum still suffices.

Compute current ranks once per top candidate, test O(D^2) pairs, store best legal score and witness in group heap entry. Inserting/deleting a membership, or changing far feasibility of an existing pair in this group, marks group dirty. Recompute dirty groups at end of edit. Max heap/augmented tree across groups returns global best far score. No explicit quadratic group edges.

## 6. Dynamic bookkeeping of distance changes: actual ranks, not snapshots

Keep per-band near-pair entries for every pair of raw descriptors of compatible class/necklace/scale whose current start/anchor distance<T, excluding identical actual ID, with score from Sections 2--3 (omit invalid score). There are O(D0) near neighbors per raw descriptor, and O(N polylog N) entries over all bands (indeed descriptor count is O((N/ell+1)polylog)). Store them by unordered pair IDs and their maximum in a heap/augmented tree. Same-run C entries independent. On raw descriptor deletion remove its incident near entries (enumerate by ordered position or adjacency list); on insertion query near window in position order and create incident entries. Raw near scores depend on capped run lengths or context content and anchor distance only; if neither descriptor nor distance changes, score unchanged.

One substitution leaves all ranks. One insertion/deletion at cut d changes distance of a surviving descriptor pair only if their anchors are on opposite sides of the edited cut, and the distance changes by exactly one. To have been near before OR become near after this edit, both endpoints must lie in the O(T+1) old/new windows around d. In these windows there are only O(D0) actual records. Thus all surviving pairs whose near score may change or whose near/far status may change belong to O(D0^2) candidate pairs of records collected from the old and new local windows. This is the crucial amortization: no need to enumerate all crossing pairs that remain far, since their far score is independent of distance beyond the threshold.

Perform raw record changes and position order edits through the existing local descriptor theorem; long C runs affected despite far away starts are handled by their actual raw record removal/insertion, not by the rank-window rule. The stable position handles of surviving raw records remain live; changed/deleted cut handles are refreshed by the raw descriptor engine. Collect old/new live windows (use radius T+2 to cover endpoint conventions), remove stale near entries for pairs there, recompute their near scores in final ranks if both still live and near. Raw additions/deletions outside this rank window separately maintain incident near entries as above. All operations polynomial-log per band.

For each old/new local pair that could have changed far feasibility, find all shared complete bipartite groups in which it participates on opposite sides by intersecting the two raw descriptors' current membership lists (each of polynomial-log size). Mark these groups dirty. Membership additions/deletions and HLD rebases ALSO mark affected groups dirty (even if actual positions unchanged). Every group score whose feasibility or candidate membership changes is accounted for. Groups not dirty retain valid top sets, membership scores, and all old far/near decisions for their pairs. Even if absolute ranks of all their witness positions have shifted, their stable handles return current ranks on demand and remain nonoverlapping.

The total number of dirty groups is polynomial-log amortized per edit: prior HLD membership update accounting, plus O(D0^2) local pairs per band times polylog memberships. Recompute each in polynomial-log time by Section 5. No intermediate heap state is queried; all final score entries valid. All same-run records refreshed only on raw record length/phase changes. Short lengths can use exactly the same near/far bookkeeping with constant-size physical windows.

## 7. Initialization, history, complexity and witness

Initialize canonical descriptors by prior deterministic preprocessing, their actual ordered lists and trie/group memberships. Enumerate only near neighbors per record, construct same-run entries and far groups via top lists. Number of records/pairs polynomial-log times N. One edit triggers polynomial-log raw descriptors and amortized HLD memberships; Sections 5--6 give additional polynomial-log factors. All structures deterministic balanced ordered structures (group and pair dictionaries keyed by integer IDs; necklace equality via exact prior backend), no probabilistic failure.

Use the prior phase/epoch reclamation for immutable strings, historical trie keys, and HLD charges. History of only polynomial-log events per edit amortized implies capacity N polylog N within a suitable phase; retain live pair/group state and discard stale heap entries (or use indexed heap deletes), rebuild as prior. Initialization/rebuild N polylog N, charged as in prior; all added bookkeeping has bounded multiplicative polylog overhead. Rank-window collection visits only actual live short-window records. Total space N polylog N and amortized time log^{O(1)} N per edit.

Store best candidate from all bands, near/far/same-run/short in a max aggregate, O(1) length answer. Witness uses stable actual cut/run handles and stored common lengths/phase arithmetic. No text copy is output: return start positions and length. Score 0 means no nonempty repeat. For any true optimal nonoverlapping word, its intrinsic descriptor class/band provides two actual occurrences. If A/B pair far, group captures maximum score >=word length; if near, direct clipped score >=length. If C, same-run/near/far case is covered by Section 3. Thus optimal length attained. Conversely each stored candidate has explicitly validated disjoint equal witnesses, so max cannot exceed genuine optimum. This also shows exactness after arbitrary substitutions/insertion/deletion.

## 8. Main novelty and scope

The nonoverlap constraint needs physical distance, which ordinary colored context LCP maximization cannot supply. The new ingredient is to exploit sparse ACTUAL anchors per length scale to isolate all potentially distance-sensitive pairs. For the large number of far pairs in each geometric compatibility group, the small forbidden-neighbor bound allows top-D+1 per-side optimization, giving global exact polylog updates rather than enumerate edges. Periodic C words need the explicit modular phase-pair check and do not use the shift-based ordinary LCS anchor argument.

The proof uses the prior canonical descriptor source, not a new proof of its synchronization/HLD primitives. Internal interval queries require separately restricting candidate groups to the requested range; the global top lists do not solve that. Existing internal ordinary-repeat OMv reduction also yields a matching cube-root conditional lower bound for exact INTERNAL nonoverlap (all its affirmative long witnesses are in two separated gadgets; a negative ordinary instance cannot have nonoverlap). Do not conflate it with this global theorem.
