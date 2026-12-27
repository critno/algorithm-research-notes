# Output-sensitive suffix-array, RLE-BWT and suffixient-set queries on fragmented texts

Research note, 27 December 2026.

## 1. Statement

Preprocess a fixed text T of length n. A query gives an ordered list of s nonempty substrings of T, with each specified by its endpoints, and optionally explicitly supplied singleton characters. They define their concatenation X. Substrings may overlap, repeat, and appear in any order; they are not required to be disjoint or cover T. Let M=|X| (thus M≤sn if n≥1) and N=n+M+2. An output position in X is represented by the piece number and an offset, or a global coordinate.

We give a deterministic word-RAM index with:

* O(n polylog N) preprocessing time and words, apart from the shared word-length-dependent tables of the standard string primitives.
* O(s polylog N) time per suffix selection or suffix ranking query on X, including a unique final sentinel. An arbitrary comparison key may be another O(s)-piece string, or a suffix of X preceded by one character.
* O(s (r(X\$)+1) polylog N) query time to construct the run-length encoding of the exact BWT of X with an appended sentinel, where r denotes its number of runs.
* O(s (chi(X)+1) polylog N) query time to construct an exact smallest suffixient set of X\$ and the complete list of supermaximal right extensions, represented by their occurrence intervals rather than fully written strings.

These bounds do not involve the expanded text length M except logarithmically and through the output parameters. When avoiding the persistent string primitives entirely, a direct implementation with ordinary static LCE instead gives the same guarantees with s^2 in place of s. The query-specific workspace is bounded by its query time; the persistent base index is not changed. A temporary query arena can be discarded after each query. Word size is sufficient to hold a position in X and an alphabet symbol, and logarithms refer to N, not merely n (M can exceed n). The base index can be built for an announced maximum word size / query length parameter. For arbitrary comparison alphabets use the direct variant; for the faster variant use the usual integer alphabet contained in a polynomial-size universe of N.

An internal single-fragment BWT query was already solved by Babenko, Gawrychowski, Kociumaka and Starikovskaya (SODA 2015, Theorem 3.8), with a sharper O(r log M) bound, using wavelet suffix trees. Kociumaka's 2018 thesis §8.4 has the same single-fragment rank/select/RLE-BWT query, and Chapter 9 studies generalized *minimal* suffix queries on multiple fragments. Neither of those statements gives suffix rank/selection across arbitrary repeated fragments with different following material. This is a multiple-fragment extension; no novelty is claimed for s=1. Prior-art search focused on substring suffix selection, generalized/fragmented suffix queries and RLE-BWT substring compression; a closer result may exist. The main new elementary mechanism is the sorted dyadic-bucket representation below.

## 2. Static index and comparison primitive

Build the suffix array SA and inverse ranks ISA of T, and a standard LCE structure. Build a range tree on the n points (i,ISA[i]), i=1,...,n. Sorted second-coordinate lists in balanced range-tree nodes give 2D range counting in O(log^2(n+2)) deterministic time and O(n log(n+2)) words. By binary search using counts, find the kth smallest second coordinate for points whose first coordinate is in a given interval, or the kth smallest first coordinate within any rectangle, in O(log^3(n+2)) time. A query with a nonexistent coordinate returns an empty set. There is no assumption of randomized range searching.

Make this index in both orientations T and reverse(T), for the final suffixient-set application. In the direct implementation compare two virtual fragments by walking through their piece boundaries, using static LCE within each pair of base substrings and explicit character comparisons for singleton pieces; each comparison uses O(s+1) LCE operations because every fully matched step advances at least one of the two piece cursors. A virtual substring of a piece string is also described by two endpoints, so truncating a comparison never expands the string.

For the faster implementation use the deterministic persistent PILLAR realization from Kempa--Kociumaka (2022), as explicitly summarized by Charalampopoulos--Kociumaka--Wellnitz (2022, §7.2). This supplies extraction/split, concat, access, and LCP on persistent handles at polylogarithmic overhead, with work proportional to the number of operations times a polylog. Initialize the shared store on T and reverse(T) in soft-linear time. Build a handle for X in O(s polylog N) time by extracting the specified base substrings and concatenating them; repeated fragments merely reuse handles. A virtual prefix/suffix or a comparison key with one character prepended costs polylog N to represent, and arbitrary lexicographic comparison of such handles costs polylog N via LCP, lengths, and access to the first differing symbols. This uses precisely the persistent string interface, not a dynamic suffix array for X. The latter need not support copying a whole substring.

The rest of the proof is identical for either comparison implementation. Write L=log(N) and let C denote the comparison and substring-handle cost (O(s+1) with static LCE, polylog N with PILLAR).

## 3. Dyadic buckets of virtual suffix starts

Append a unique sentinel \$, smaller than all ordinary symbols, to X and denote the resulting string by S. For every non-singleton query piece T[l:r], partition its local suffix starts i into classes in which the remaining piece length d_i=r-i+1 lies in [D,2D), for D a power of two. Split each such consecutive interval into at most two intervals each having index diameter at most D/2. For D=1 the bucket is a singleton. There are O(log(n+2)) buckets per piece and O(s log(n+2)+1)=B buckets overall, treating singleton pieces and the final sentinel separately.

A bucket I has:

1. all starts i∈I at least D characters before the end of their own piece;
2. diameter max I-min I≤D/2;
3. one common continuation Z after the piece (a virtual suffix of the query string).

The virtual suffix for local start i is V_i=T[i:r] Z. Its first D characters equal the first D characters of the *static* suffix T[i:n]. Therefore the global static suffix order on I puts the D-prefix groups in exactly their correct order in the virtual list. Only the order *within* an equal-D-prefix group may change after attaching Z.

### Lemma 1: one equal-prefix group is an arithmetic progression

Fix a D-character word U and let J be all its occurrence starts in I. We only care about nonempty J. If |J|=1 there is nothing to prove. Otherwise let p denote the smallest period of U. Every positive difference v between two starts is at most D/2 and is a period of U by overlap. Hence p≤v≤D/2. Fine--Wilf gives that gcd(p,v) is a period since D≥p+v-gcd(p,v), so p divides v. The extreme copies of U overlap and lie in the identical phase of the p-periodic continuation. Their union is p-periodic. Every position between the extreme starts congruent to them modulo p is therefore also an occurrence of U contained in this union and belongs to I. Consequently J is exactly an arithmetic progression of difference p.

No period-finding query is needed. The sorted suffix-array interval of strings starting with U, intersected with the position interval I, yields precisely J. Range counting gives its cardinality, and positional selection gives its first and last positions. If k=|J|≥2, the difference is (last-first)/(k-1). Thus all AP parameters are obtained with polylogarithmic deterministic cost, including the edge case of only two occurrences.

### Lemma 2: exact virtual suffix order inside an AP group

Let the occurrence starts be i_0<...<i_{k-1} with step p. Consecutive starts have the same intervening p-character word P, because their U copies are identical and overlap. Let Q=T[i_{k-1}:r] Z. The virtual suffixes at these starts are precisely

    P^{k-1} Q, P^{k-2} Q, ..., P Q, Q.

The suffixes are distinct finite strings of different lengths, so Q and P Q are never identical. After stripping an identical initial P-block power, the comparison of consecutive strings P^h Q and P^{h+1}Q is exactly the comparison of Q and P Q. Hence the entire list is sorted in one direction or the other, depending on a single lexicographic comparison. It does not matter how long Z is or what other pieces have been copied into it.

This observation is the essential way to avoid building the suffix array of X. In particular, the naive order of truncated static suffixes is not assumed to remain valid.

## 4. Random access in each sorted virtual bucket

Given bucket I and desired kth virtual suffix, first select the kth *static* suffix rank among starts in I using the range tree. Its D-prefix U identifies the corresponding group because group boundaries have identical ranks in the static and virtual bucket orders.

The contiguous global suffix-array interval [a,b] of U is found by binary search comparing static suffixes with the D-prefix of the selected static suffix. This costs polylogarithmic time using ordinary LCE. Count how many points of I have second coordinate <a; subtract that count from k to get the rank in the equal-prefix group. Obtain the AP of that group by Lemma 1, and determine its direction by comparing the virtual suffixes at the last two AP positions (Lemma 2) if group size is at least two.

The remaining rank selects the corresponding AP position arithmetically. Return the global query suffix coordinate, not an expanded string. This is a deterministic O(polylog N+C) bucket selection operation. Bucket cardinalities and their mapping to X are determined just from the query endpoints. Each singleton bucket handles itself.

For later use we may perform a lower-bound binary search for any virtual key K within one sorted bucket: this takes O(log(n+2)) bucket selections and comparisons. The total rank of K in S is obtained by summing these counts over all B buckets. At this point the suffixes are treated as distinct finite strings, with one terminal sentinel. Prefixes used as comparison keys need not themselves be suffixes; the method does not require that.

## 5. Global suffix selection and ranking

All B bucket lists are individually sorted and every suffix of S belongs to exactly one list, including the final sentinel suffix. To select the global kth item, one may use the following elementary multi-array order statistic.

Maintain an index interval of candidates in each list. While more than one candidate exists, take the midpoint item of each nonempty interval with weight equal to its interval's length. Select a weighted median pivot among these O(B) items (sorting them suffices). By binary searches in the sorted intervals, count the numbers of candidates smaller than and greater than the pivot. Return it if its rank is k; otherwise remove all items on the discarded side, including the pivot, and adjust k if needed.

Why does this finish in logarithmically many iterations? The midpoint of each interval has at least half of that interval's items weakly on each side. The weighted median has at least half of the total interval weight among midpoints weakly on either side. Thus at least a quarter of all current items are weakly ≤pivot and at least a quarter are weakly ≥pivot. Since every suffix is distinct, discarding the appropriate weak side removes at least a quarter in any continuing iteration. There are O(log(M+2)) iterations. Sorting pivots costs O(B log(B+2)) comparisons per iteration and binary searches cost O(B log(n+2)) bucket accesses.

Hence a global selection takes O(B polylog N (1+C)) time. Rank queries, by the bucket sum from §4, take no more. This is soft O(s^2) with static LCE, and soft O(s) with the persistent string representation. It is valid for a query target that is a suffix, a virtual substring, or the concatenation of one character and such a handle. Distinct suffixes are guaranteed even for repeated pieces because they have different lengths. There is no tie ambiguity in selection.

## 6. Run-length encoding the BWT without scanning M positions

Write S=Y\$, with Y=X for the BWT application. The BWT character at suffix rank h is the character preceding the selected suffix in S, cyclically, so it can be accessed using global suffix selection and one text access. Define rank_<(P) as the number of suffixes of S strictly smaller than P. For an ordinary character a and a suffix Q_h of rank h, let F_a(h) be the number of preceding colors a at ranks strictly before h. The LF order-preserving correspondence gives

    F_a(h) = rank_<(a Q_h) - rank_<(a).

Indeed, the suffixes beginning with a correspond bijectively to suffixes whose preceding color is a, by removing the first character. Their internal order is exactly the order of those remaining suffixes. Suffixes not beginning with a either precede a entirely, canceling in the subtraction, or follow all a-prefixed strings, contributing zero. The sentinel color is unique, at the rank of S itself, and can be handled directly. For h=|S|+1 use the total number of a's in X, obtainable by summing the counts in its pieces (store for each base character a sorted list of its occurrence positions), or the value 1 for the sentinel.

Suppose the next unreported BWT position is h. Read its color a. Binary search for the largest j≥h such that

    F_a(j+1)-F_a(h) = j-h+1.

Equality says precisely that every position in [h,j] has color a, and is true on an initial interval of j's. Report (a,j-h+1) and start at j+1. There are exactly r(S) iterations; each uses O(log(M+2)) rank/select/access operations. The suffix ranks and BWT run boundary positions are actual ranks in S, not approximate ranks in the base text.

Together with §5 this gives soft O(s(r(S)+1)) query time (or soft O(s^2(r(S)+1)) without PILLAR). By using the same LF interface one can keep only the runs and, optionally, their suffix start witnesses, so no array of length M is created.

## 7. Outputting the exact smallest suffixient set

Use the same algorithm on Y=reverse(X), by reversing the piece order and replacing each base interval with its mirror in reverse(T). This gives run-length BWT of reverse(X)\$.

For each adjacent pair of BWT runs, select the suffixes bordering that run boundary, let p be their longest common prefix, and let a,b be their two different preceding colors. Generate labels (a,p),(b,p), storing a same-color witnessing suffix start for each. Distinct suffixes cannot match through the unique sentinel, so p contains no sentinel.

For a color a, define K_a to be the finite trie of prefixes occurring in at least one suffix of reverse(X)\$ whose preceding color is a and one suffix of a different preceding color. Every generated label lies in K_a. Every leaf p of K_a is generated: its prefix interval in sorted suffix order contains some color-a entry and some not-a entry, hence some adjacent boundary between them. Both entries match p, and if their LCP were longer than p this would contradict p being a leaf of K_a. Thus their LCP is exactly p, and the candidate for color a is generated.

Sort labels by color and then the lexicographic order of their prefix handles; deduplicate them. For each color, remove a label if its prefix is a proper prefix of the following distinct label of that color. This retains precisely suffix-maximal children in the reverse representation, equivalently the leaves of K_a. To see this, all strings extending any prefix form one contiguous lexicographic interval, so the existence of any longer candidate extending p is detected at its immediate successor. The labels of all actual leaves are in the candidate list, so the remaining candidates are exactly those leaves.

A leaf (a,p) represents the supermaximal right extension reverse(p)a of X\$. This is the colored-context characterization of the smallest suffixient set: a context is right-maximal exactly when it has two distinct following symbols, and suffix-maximal right extensions correspond to prefix-maximal mixed contexts of their following character. The set of all such maximal extensions is necessary and sufficient to cover every right extension. No position can cover two distinct maximal ones, since suffixes ending at one position are comparable and have the same last character. Consequently selecting one witness endpoint for every retained label yields a smallest suffixient set, and the number of labels equals chi(X). For a suffix start i of reverse(X)\$ in one-based indexing, its preceding color corresponds to endpoint e=|X|+2-i in X\$; the interval of reverse(p)a ends there, with length |p|+1. In particular the first suffix start 1 corresponds to the terminal character at |X|+1, and the sentinel suffix start |X|+1 corresponds to endpoint 1. (The empty X instance can be handled directly.)

The candidate handling takes O(r(reverse(X)\$) polylog N) persistent comparison time, or a factor O(s+1) more with direct static LCE. To convert the RLE-BWT bound into suffixient-output time, use Inenaga's recent theorem r(W\$)=O(chi(W) log(|W|+2)) and the proven reversal bound chi(reverse(X))≤2chi(X)+O(1) (Fujimaru et al.). Therefore

    r(reverse(X)\$)=O((chi(X)+1) log(|X|+2)).

Substituting in §6 proves the claimed deterministic soft O(s(chi(X)+1)) construction bound.

This construction uses the Inenaga theorem for its final output complexity, but does not require our edit-sensitivity results. If one prefers to avoid that recent result, the unconditional algorithm still has the explicit r(reverse(X)\$)-parameterized runtime. Suffix-array rank and selection are independent of both string-compression results.

## 8. Scope and priorities

* Unlike a single-substring compression query, reordering or replaying the same base interval hundreds of times is allowed. The larger virtual string is represented by s interval handles, never extracted character-by-character.
* For the direct variant all operations are ordinary suffix ranks, static LCE, range counting, comparisons, and arithmetic. For the faster variant PILLAR is a published deterministic persistent string-processing primitive; this is not a conjectural dynamic suffix array.
* One obtains the exact chi and an actual smallest suffixient set, not merely an upper bound from BWT run boundaries.
* These are query-time algorithms, not a new polylog fully dynamic chi-counting algorithm for arbitrary edits. In particular s may grow with the number of edits, and the output-sensitive bound may be large for incompressible query strings.
* The stored base index is soft-linear space, not compressed in terms of the base chi. Temporary persistent nodes from a query can be charged to its total time, avoiding any unproved claim of substantially smaller workspace.
* The compact virtual suffix representation itself can be reused for other rank/select-based algorithms. It is worthwhile even if no SRE set is requested.

## References

1. M. Babenko, P. Gawrychowski, T. Kociumaka, T. Starikovskaya. *Wavelet Trees Meet Suffix Trees*. SODA 2015. Theorem 3.8 (single-fragment rank/select and RLE-BWT internal queries). https://www.mimuw.edu.pl/~kociumaka/files/soda2015b.pdf
2. T. Kociumaka. *Efficient Data Structures for Internal Queries in Texts*. PhD thesis, 2018. Chapter 8 (wavelet suffix tree), Chapter 9 (generalized minimal suffix and rotation). https://mimuw.edu.pl/~kociumaka/files/phd.pdf
3. D. Kempa, T. Kociumaka. *Dynamic Suffix Array with Polylogarithmic Queries and Updates*. 2022, arXiv:2201.01285. https://arxiv.org/abs/2201.01285
4. P. Charalampopoulos, T. Kociumaka, P. Wellnitz, arXiv:2204.03087, §7.2 (dynamic persistent realization of the PILLAR model). https://arxiv.org/abs/2204.03087
5. H. Fujimaru, G. Navarro, G. Romana, C. Urbina. *Smallest Suffixient Sets: Effectiveness, Resilience, and Calculation*, arXiv:2506.05638v7, 2026 (reversal sensitivity). https://arxiv.org/abs/2506.05638
6. S. Inenaga. Hexagon 2612.06427v1, December 2026 (bound the number of BWT runs by O(chi log n)). https://hexagonmath.org/2612.06427v1
7. The run-boundary candidate characterization is closely related to the known smallest suffixient set construction using BWT/LCP boundaries, e.g. *On Computing the Smallest Suffixient Set*, SPIRE 2024, https://arxiv.org/abs/2407.18753 .
