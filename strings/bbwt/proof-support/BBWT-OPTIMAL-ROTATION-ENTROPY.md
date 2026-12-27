# All-rotation bijective Burrows–Wheeler run counts in deterministic Õ(n^{5/3}) time

## Problem and result

Given a string w of length n over an ordered alphabet, compute the number r_B of maximal equal-symbol runs in the bijective Burrows–Wheeler transform (BBWT) of every cyclic rotation of w, and hence an optimal rotation minimizing r_B.

**Theorem.** This can be done deterministically in O(n^{5/3} log²(n+2)) time and O(n) working words (with standard linear-space suffix-array/LCE preprocessing), after ranking the alphabet. In fact if d is the primitive-root length, the time after reading/ranking the input is Õ(d^{5/3}), with the values for periodic rotations repeated as appropriate. The algorithm gives all counts, not just the minimum.

Prior art: Badkobeh, Bannai, Tomohiro I, Köppl, *Bijective BWT Based Compression Schemes*, Theory of Computing Systems 2026, DOI 10.1007/s00224-025-10235-w, https://link.springer.com/article/10.1007/s00224-025-10235-w. Their Theorem 3 gives the all-rotation Lyndon factorization-size structure, and Theorem 4 gives Õ(nh) optimal rotation with h the maximum left/right Lyndon-tree height, which can be Θ(n). They explicitly leave the worst-case o(n²) algorithm open. This result uses their factorization decomposition but avoids processing each factor's full set of rotations at every activation. The main new ideas are stationary conditional entropy, counting runs using only minority predecessor colors within long-prefix contexts, and batched monotone cyclic-key gap queries over arithmetic-progression occurrences.

## 1. Definitions and constant-time comparisons

For a Lyndon factor f=w[l..r) (half-open notation), every position i in its interval contributes the infinite key K_f(i)=(w[i..r)w[l..i))^∞. Its color c_f(i) is the symbol immediately before i in the cycle f: w[i−1] for i>l and w[r−1] for i=l. Sort all keys over all factors of the Chen–Fox–Lyndon (CFL) factorization by lexicographic order of infinite repetitions. Their color sequence is the BBWT. Equal keys have equal color: each Lyndon factor is primitive, and equal infinite periodic words have the same primitive period/rotation, whose last character equals the preceding symbol. Multiple copies of the same factor merely insert duplicate identical-color equal keys, and do not change the run count.

Given two finite rotation words a,b, comparison of a^∞ and b^∞ equals lex comparison of ab and ba, and their first mismatch (if any) occurs at the same index. To see the last point directly, before the first infinite-word mismatch, the two infinite periodic words agree. At an index j≥|a| in ab, its character is b[j−|a|]=a^∞[j−|a|]=a^∞[j], using agreement at the earlier index and a's period; similarly for ba. Until index |a|+|b|, this proves equality of first mismatch. If ab=ba, the two words commute (equivalently Fine–Wilf), so their infinite repetitions agree. Every rotation word is concatenation of at most two fragments of the fixed input primitive root, hence each of ab,ba is at most four fragments. Static longest common extension (LCE) queries on the input, capped at fragment lengths, compare these concatenations using O(1) queries: each equal LCE exhausts at least one remaining fragment. This yields full key comparison and comparison truncated to first K characters in O(1) time, for any chosen integer K≥1. When infinite keys tie, a unique occurrence ID can break ties for balanced-tree storage; it never changes the color sequence's runs. Strict comparisons below mean primary infinite-key comparisons, ignoring tie breakers.

We use standard deterministic suffix-array/LCE preprocessing (linear space and O(n polylog n) time suffices, O(1) LCE using RMQ). The primary 2026 BBWT paper uses exactly this style of O(1) ω-order comparison.

## 2. Only O(n) factor activation/deactivation events

First assume w is primitive; rotate it to its lexicographically least rotation x, a Lyndon word of length d=n. The result for x's cuts is translated back to the original offsets.

For cut i (0<i<d), the CFL factorization of x[i..d)x[0..i) consists of the CFL of the suffix followed by the CFL of the prefix. Indeed the suffix's last factor is a proper Lyndon suffix of x and is lexicographically greater than x; all its factors are consequently greater. The prefix's first factor is a proper prefix of x and smaller than x; all its factors are smaller. Their concatenation is nonincreasing, and is therefore the unique CFL factorization. Cut 0 consists of x alone.

Use the right and left Lyndon standard factorization trees of x, constructed as in Theorem 3 of the cited paper. Its characterization says that the suffix CFL factors correspond to maximal complete right-tree subtrees contained in [i,d), and the prefix factors to maximal complete left-tree subtrees contained in [0,i). These maximal subtrees necessarily are right children for nontrivial suffixes and left children for nontrivial prefixes. For clarity, their exact lifetimes follow directly: write a node v's interval [l_v,r_v) and its parent's [l_p,r_p). A right-child v is maximal contained in the suffix iff l_p<i≤l_v, since v is contained and its parent is not; a left-child v is maximal contained in the prefix iff r_v≤i<r_p. These are single contiguous integer intervals of cuts. The full root is used only at the endpoint. Every node consequently enters and leaves at most once. There are O(d) nodes and O(d) factor insertions/deletions over all cuts. Scheduling events in arrays is linear time/space. This is the known all-factorization structure, not a new contribution.

For a nonprimitive original string, compute a primitive root of length d and rotate it to Lyndon x. Then w is a rotation of x^k, k≥2. Cut offsets only matter modulo d. For nonzero cut i the corresponding rotation is x[i..d) x^{k−1} x[0..i). The same strict inequalities of suffix/prefix factors versus x show that its CFL factorization is the suffix factors, k−1 copies of x, then the prefix factors. Repeated identical copies do not affect run count, so retain one fixed extra copy of factor x throughout nonzero cuts. The effective collection consists of at most 2d positions: d positions in suffix/prefix factors plus d in the fixed copy. Cut 0 is simply copies of x and can be treated separately by one BBWT of x. This reduces the whole algorithm to d cuts and O(d) dynamic factor events. From now on write N≤2d for the effective number of cyclic positions (N=d in primitive case), and use a fixed coordinate copy for each of the two position sets if applicable. All asymptotic estimates may use d or N interchangeably.

## 3. Static long contexts and dynamic explicit overrides

Choose integer 1≤K≤d. At each original position p of x, define its base context C_p as the first K characters of the cyclic x starting at p, and base color a_p as its cyclic predecessor. Precompute context equivalence/order and, for each base context C, sorted occurrence list of positions p∈[0,d) with C_p=C. We need only one such list for x (for the fixed copy reuse coordinates). Sorting d cyclic keys truncated to K uses O(d log d) time and O(d) space by Section 1.

For an active factor [l,r), classify:
- if length <K, all its keys are explicit;
- if length ≥K, its first position l and its last K−1 positions are explicit (duplicate position, if any, counted once);
- remaining positions i satisfy i>l and i+K≤r, and are called stable.

At a stable position its actual K-prefix context equals C_i (all K characters lie inside the factor, so no wrap), and actual color equals a_i (same preceding symbol). Its full infinite order key can still change when the containing factor changes, and we do NOT pretend otherwise. Explicit keys have their actual context and color computed from the factor rotation. Each factor activation/deactivation changes O(K) explicit records; over O(d) factor events this costs O(dK) record updates. Maintain all positions as stable by default, and explicit records override their base context/color. This avoids touching the interiors of long factors under activation or deletion. Between adjacent cuts remove departing explicit records and restore their stable bases, then activate incoming explicit records; temporary overlaps or absent factors during the transition need no queries. At final cut state every position belongs to exactly one factor, and exactly one of stable/explicit classifications.

Maintain the active factor interval partition (balanced predecessor structure on starts), and an active long-factor list, each in O(log d) time per factor event. Then a stable position can find its exact active factor in O(log d) time and use Section 1 to evaluate its full key.

Context data structures are standard balanced dictionaries/ordered trees, details to justify linear space and runtime:
1. One object for every base context (even if temporarily empty), and a dynamic ordered dictionary of active contexts, with keys K-prefixes compared by Section 1. For explicit contexts not matching any base context, create an object while nonempty. Static binary search among base contexts tests whether an explicit context has any underlying occurrence list. Retain a representative rotation descriptor for every live context, even if the individual entry used as its representative is later deleted; descriptors refer to immutable input fragments, so this is valid until object removal. Total object count O(N).
2. For each context store active position lists grouped by color, separately stable and explicit. Store count per color and choose any maximum-count color as that context's majority (ties arbitrary, e.g. smallest symbol). Counts and maxima can be maintained with balanced maps/heaps in O(log N) per update. Maintain total minority count and a global set of contexts with at least two colors.
3. For each explicit context-color bucket maintain balanced search tree of its explicit records ordered by full key with occurrence-ID tie breaks. This supports existence of a key strictly between given infinite-key endpoints in O(log N), simply successor search, ignoring ties in comparisons. Stable positions need only lists/buckets, not full-key ordering.
4. Maintain the sequence of majority colors of nonempty contexts in lex context order, with its number of runs R_0. Insert/remove/change a context majority affects only adjacent boundaries, so balanced-tree updates take O(log N). Predecessor/successor of a context available similarly.

All structures contain O(N) positions and O(N) context-color buckets. No list of all historical explicit records of size O(dK) is needed: generate a factor's O(K) explicit entries when its activation event occurs, and identify the same entries for deletion by (factor occurrence ID,position). At any instant only O(N) live records. This part takes Õ(dK) total time and O(N) working words, excluding the per-cut run evaluation described next.

## 4. Stationary entropy bounds actual minority count at every cut

Fix a cut and its full effective CFL factor multiset (including all repeated factor copies actually retained; they may have unequal lengths and repeated positions). Pick a uniform random cyclic POSITION among the N positions of all those factors. Let Z_j be the symbol at offset j in that factor's cycle, where offsets may wrap arbitrary times, positive or negative. Advancing one step permutes the N positions, hence the bi-infinite process (Z_j) is stationary. In particular

 H(Z_{−1} | Z_0,...,Z_{K−1}) ≤ H(Z_j | Z_{j+1},...,Z_{K−1})

for every j=0,...,K−1: stationarity makes the latter conditional entropy the entropy of a symbol given 0 to K−1 following symbols, and conditioning on more symbols cannot increase it. Sum over j and use the entropy chain rule in reverse order:

 K H(Z_{−1} | Z_0,...,Z_{K−1}) ≤ H(Z_0,...,Z_{K−1}) ≤ log_2 N.

The last inequality is because the K-context is determined by one of N possible initial cyclic positions. No assumption on factor lengths or absence of repetitions is used.

Within any context C, let p_A be the fraction of positions of its most frequent predecessor color A. Its conditional minority probability is 1−p_A≤−log_2 p_A≤H(color | C). Therefore total number M of minority POSITIONS (not only distinct keys) over all contexts satisfies

  M ≤ N log_2 N / K.

Every nonmonochromatic context has at least one minority position, so there are at most M such contexts. With the bucket data structure, enumerate all actual minorities in O(M + #contexts·polylog N) time (iterate every nonmajority-color bucket, each nonempty; avoid scanning the single majority bucket). For stable minorities obtain their exact full ω keys from the active factor interval partition. Sort their keys by context and within each context in O(M log N) time (or separately). This proof is applied anew to every cut; it does not require the actual majority label to agree with the base majority in x, and counts explicit short/wrapped keys and stable keys uniformly.

## 5. Run count from minority keys and majority gaps

Fix a nonmonochromatic context C (common first K characters of the infinite keys), majority color A, and its sorted list of minority positions (keys K_1≤...≤K_m, colors all≠A). All keys of context C form one contiguous range in the complete BBWT order.

In that sequence the only missing positions between minority entries are majority-color A keys. Thus its run count and first/last colors can be determined from the minority list and m+1 booleans: whether a majority key lies before K_1, strictly between each consecutive K_i,K_{i+1}, or after K_m, while sharing context C. Replace every nonempty such gap by one A symbol and scan this O(m) sequence. Gaps between identical infinite keys are empty (equal keys have equal color, cannot include A); any order among duplicate minority occurrences of same key is harmless. Before/after endpoints use −∞/+∞. Every majority gap test is queried with strict full-key endpoint comparisons. Monochromatic contexts require only their one majority color, no gap tests.

Explicit majority gap presence is one ordered-bucket successor query. It remains to handle stable majority keys.

## 6. Stable-majority gap test in Õ(d/K) time

If C is not a base context, there are no stable keys in this group, so return false. Otherwise use its precomputed occurrence list in cyclic x; its stable occurrences inside any active long factor [l,r) are precisely the positions i∈[l+1,r−K] with C_i=C (half-open factor, inclusive start range). In this range no actual key wrap in the first K characters, so all occurrences of C are occurrences as an ordinary length-K substring of the factor.

Iterate all active long factors. Divide each stable start range into consecutive blocks of at most max(1,floor(K/2)) possible starts. The total number of blocks across all factors is O(N/K), since long factors are disjoint and have length≥K, so both their count and sum of lengths/K obey the bound. For the fixed duplicate copy, reuse x coordinates and add its one factor to the list. In each block, retrieve the subarray of positions from C's sorted occurrence list by two binary searches in O(log d) time. This set of positions is a single arithmetic progression (AP), possibly empty/singleton. One can invoke standard deterministic internal pattern matching (Kociumaka, Radoszewski, Rytter, Waleń, *Internal Pattern Matching Queries in a Text and Applications*, SIAM J. Comput. 2024, DOI 10.1137/23M1567618, https://epubs.siam.org/doi/10.1137/23M1567618), as the enclosing text fragment has length <2K. But the fixed-K occurrence list also gives a self-contained AP representation using the elementary Fine–Wilf lemma, as follows.

If at least two occurrences in a block, every consecutive gap is ≤K/2 and is a period of C (copies overlap). Let p be the minimum gap. For any other consecutive gap q, Fine–Wilf gives period g=gcd(p,q), since p+q≤K. If g<p, the pair of occurrences at gap p are aligned modulo g and their overlapping union is g-periodic, so an occurrence at the intermediate start g exists within the block, contradicting minimality/consecutivity of the p gap. Thus p divides every gap. Consecutive copies aligned modulo p overlap and their union is p-periodic; hence every intermediate position at step p between successive occurrence starts is an occurrence. There are no larger gaps. The entire subarray is therefore evenly spaced. The binary searches give first/last and count, and the first two entries give p; no explicit traversal needed. For K=1 the block has one start, handled separately; empty and singleton cases immediate.

We prove two structural properties of a block's AP of valid starts a,a+p,...,a+qp, q≥1, inside the same factor f.

(1) All positions except possibly the first have the same *actual predecessor color*: at a+jp−1 for j≥1, the character is the p-th character of the common length-K pattern C, obtained from the occurrence at a+(j−1)p (p<K). Each start is stable, so actual predecessor is the preceding symbol inside f. The first is checked separately. Thus majority-color positions in the AP consist of zero/one first element plus either the whole remaining AP or nothing.

(2) Their full infinite rotation keys are monotone along the AP (nondecreasing or nonincreasing). Let z be the common p-character prefix of C. Successive AP starts differ by p and never cross f's linear endpoint between starts. If Y is the key at rightmost AP start a+qp, then the key at a+jp is exactly the infinite word z^{q−j} Y, by partitioning the segment between starts into p-character copies of z (each starts at an occurrence) and continuing around the same factor cycle. This identity remains true when Y itself wraps the factor many times; it is an identity of infinite words, not a finite suffix comparison. If Y=z^∞, all keys equal. Otherwise let the first mismatch of Y to z^∞ have sign. Prepending z moves that mismatch later by p, always in the same sign direction relative to z^∞. In particular comparing zY with Y, at Y's first mismatch the former still equals z^∞, so zY>Y if Y<z^∞ and zY<Y if Y>z^∞. Repeating gives monotonicity. Equivalently determine direction by comparing endpoint keys with Section 1; if equal all keys equal. Excluding the first element preserves monotonicity.

Check the first AP key individually if majority, then the remaining majority AP (if nonempty) by binary search on this monotone key sequence. In nondecreasing direction find first key strictly greater than lower gap endpoint and test whether it is strictly smaller than upper endpoint; reverse index order for nonincreasing keys. All comparisons O(1) LCE. For unbounded endpoint adapt naturally. A singleton check or O(log d) comparisons per block suffice. We never count positions with different label or wrong context, and test every block of possible stable starts. Hence the existence test is exact, cost O((N/K)log d), using O(1) additional words per block besides static occurrence lists and active factor data.

This is the central algorithmic saving: no need to materialize/sort a long factor's interior keys, despite changes of their full ω order under factor updates.

## 7. Completing a cut and total complexity

Start from R_0, the run count of the sequence of majority labels with one entry per nonempty context, maintained dynamically. For each nonmonochromatic context C, the procedure above obtains its true within-context run count r_C and first/last colors A_first(C), A_last(C); a monochromatic context has r_C=1 and both endpoints equal to its majority.

The complete BBWT run count is

  r_B = R_0 + Σ_{nonmonochromatic C}(r_C−1)
        + Σ_{adjacent nonempty (C,D) with a nonmonochromatic endpoint}
            ( [A_last(C)≠A_first(D)] − [majority(C)≠majority(D)] ).

Indeed groups are contiguous and the run count of their concatenation is 1 + Σ internal transitions + Σ boundary transitions. There are O(M) affected adjacent pairs; count each once, e.g. process outgoing pair for each nonmono context and incoming pair only if predecessor monochromatic. Retrieve the neighbor from context tree. Endpoints for both nonmono contexts already computed. If M=0, answer R_0 directly. Empty group never contributes. This correction avoids scanning all (possibly Θ(N)) monochromatic contexts.

For each cut, minority enumeration/sort costs Õ(M). There are at most M+#nonmono≤2M majority gap tests, each costing O(log N) explicit lookup plus Õ(N/K) stable query. Thus total per cut Õ(M(1+N/K)) = Õ(N²/K² + N/K). There are d cuts. Together with all O(dK) explicit override updates,

  T = Õ(dK + d³/K²).

More explicitly, with constant-time key comparisons and logarithmic balanced-tree and occurrence-list operations, T=O(dK log(d+2)+d³ log²(d+2)/K²+d² log²(d+2)/K). Set K=max(1,ceil(d^{2/3})), clipped at d. This gives deterministic O(d^{5/3} log²(d+2)) time. Input reading/ranking and static preprocessing fit within Õ(n+d^{5/3}); for a comparison alphabet sort initially O(n log n), not a problem. O(n) working words suffices including input/output all counts. Dynamic working structures hold only O(N) active records, factor nodes/events, contexts/buckets, base occurrence lists and minority arrays. The O(dK) historical explicit events are generated on activation/deactivation rather than stored. The optimal cut is the minimum of obtained counts; if needed its BBWT can be constructed once by known linear or n log n transform or our sorted full keys.

No randomness is used. The AP property may alternatively be supplied by deterministic SICOMP 2024 IPM but direct occurrence lists and Fine–Wilf are sufficient.

## 8. Independent small-case experiments

A separate test implemented direct Duval/CFL factorization and full cyclic-key sorting, then reconstructed each run count using the exact minority classification and arithmetic-progression gap test. It checked 50,962 cases (all binary words through length 11 with every K, plus 10,000 random words over up to four symbols). Each AP's even spacing, constant colors beyond first, monotonic ω order, reconstructed run count and entropy minority bound passed. A separate enumeration of binary Lyndon words through length 14 verified 29,938 nontrivial cut decompositions from left/right tree event intervals against direct factorization; 89,814 tests for powers k=2,3,4 verified the duplicate-middle-factor reduction in exact BBWT run counts. These tests illustrate coverage of edge cases; the mathematical result rests on the preceding proof.
