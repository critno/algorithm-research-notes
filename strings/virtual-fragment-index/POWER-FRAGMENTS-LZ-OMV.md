# Power-fragment queries, LZ77, and conditional tightness of the fragment-count dependence

Supplement to VIRTUAL-FRAGMENT-SUFFIX-QUERIES.md, December 27, 2026. Research note.

We preserve the same fixed-text query model, and strengthen its inputs. The base text T of length n is preprocessed once into the static suffix-array/range-counting index and persistent string store of the main note. A new query specifies

    X = U_1^{e_1} U_2^{e_2} ... U_s^{e_s},

where each U_i is a nonempty base substring or explicit singleton, and each exponent e_i≥1 is encoded in binary (in one word sufficient to represent the virtual length). Neither the repeated substrings nor their expanded copies need to be supplied. Let M=|X| and N=n+M+2; M can be exponentially larger than a small exponent-description length. Complexity is measured on a word RAM with word size sufficient for positions up to N and alphabet symbols. In particular the logarithmic factors contain log N, not just log n.

**Theorem 1 (power fragments).** With deterministic soft-linear base preprocessing, suffix rank and suffix selection queries on X\$ take soft O(s) time, including the query description preprocessing. Its RLE-BWT, exact smallest suffixient set (for the latter reverse the query pieces), and greedy LZ77 parsing can be computed in soft O(s(r(X\$)+1)), soft O(s(chi(X)+1)), and soft O(s(z(X)+1)) time, respectively. Here z is the number of phrases of the self-referential LZ77 variant. Output positions and phrase lengths are represented symbolically. No expanded string of length M is materialized.

**Theorem 2 (conditional query optimality).** Suppose instead a deterministic or randomized exact (or bounded-error for the overall online computation) index for arbitrary ordinary fragment concatenations can be preprocessed on the explicit base text of length n in soft O(n) time, prepares one query of s fragments in soft O(s^{2-epsilon}) time, and then answers its inverse suffix array (ISA) queries in soft O(s^{1-epsilon}) time for some fixed epsilon>0. This would refute the OMv conjecture by giving a truly subcubic algorithm for online Boolean matrix-vector multiplication. The same holds if the index provides SA-select queries instead of ISA queries, together with fast exact lexicographic comparison (which can independently be implemented by the persistent string primitives). Thus the main note's soft-linear per-query-fragment rank/selection cost is conditionally exponent-optimal in this near-linear setup regime. This does not claim an unconditional lower bound, nor a product lower bound for the time to output all BWT runs.

## 1. Build a virtual handle using binary exponents

For each U_i, extract its handle from the base (or introduce its singleton character). Use repeated squaring and concatenation to form its e_i-th power in O(log(e_i+1)) persistent concatenations. Concatenate the resulting s handles and append the sentinel. This requires O(s polylog N) time and new persistent storage using the deterministic persistent PILLAR interface from the main note. It supports comparison and LCE of arbitrary virtual suffixes and prefixes in polylog N time. In particular this does not assume the existence of a dynamic suffix-array operation for copying an arbitrarily long substring.

The base preprocessing can be parameterized by a declared maximum word size/virtual length. An implementation with word size w must have enough bits for the expanded length; the theorem does not imply poly(s,n) bit complexity independent of log M. All exponents and cumulative lengths fit in a word by assumption.

## 2. One power piece is one large sorted list plus its last-copy buckets

Fix a power piece U^e, with length ell=|U|, followed by an arbitrary virtual continuation Z. Every suffix start in its last copy of U is handled exactly by the ordinary dyadic buckets of the main note, with continuation Z. For e=1 this is the entire piece.

For e≥2, call the starts in the preceding e-1 full copies the bulk. A bulk suffix has at least ell+1 characters within the power piece before reaching Z. Its first ell characters are a cyclic rotation of U, determined solely by the start offset modulo ell.

### 2.1 Sort rotations of U by a two-piece query

Construct a temporary virtual reference string UU, consisting of *two* copies of the base interval U. Consider only suffixes starting in its first copy. These suffixes all have at least ell+1 ordinary symbols before the reference sentinel. The ordinary fragmented suffix selection of the main note, restricted to buckets in the first copy, sorts this reference list of ell suffixes in polylog N time per access. Restricting the lists does not change the suffix strings: their continuation is still the full second U and the reference terminator. The first ell characters of the reference suffix at offset j are exactly the rotation of U at offset j.

The reference list is sorted by full suffixes, so its equal-rotation groups are contiguous and the order of groups is the correct rotation order. Internal order of a group is immaterial at this stage. To locate the group containing the reference item of rank t, take that item's length-ell prefix, and binary search the sorted reference list for the first and last item whose length-ell prefix equals it; comparison of two such prefixes is polylogarithmic through persistent LCE. We obtain group size g and number h of reference items in earlier groups, in polylog N time. The reference suffix may include a large common prefix extending beyond the first U; this cannot affect the group ordering.

For an explicit singleton U not in the base, the reference rotation list has only one item and requires no base index.

### 2.2 The same-rotation group is a single AP across the bulk

The offsets in U giving the same cyclic rotation form a congruence class modulo the least positive cyclic period p of U, where p divides ell. Formally the shifts preserving U are a subgroup of the finite cyclic group Z/ellZ; if two rotations agree, their shift difference is in this subgroup. Therefore group size g=ell/p. Given any zero-based offset j of a reference item in the group, all group offsets in U are

    j_0, j_0+p, ..., j_0+(g-1)p,  where j_0=j mod p.

Across e-1 copies, these form the single AP of size (e-1)g with the same difference p, entirely within the bulk.

For a fixed group all consecutive starts have the same length-p intervening block P. Let Q be the actual virtual suffix at the latest bulk start in this group (not the reference suffix!). The corresponding actual suffixes of the complete query are

    Q, P Q, P^2 Q, ..., P^{(e-1)g-1} Q,

in reversed positional order. Consecutive pairs compare in the same direction because removing a common initial power leaves the comparison of Q versus P Q. The strings are finite and distinct by length, so the direction is strict and determined by one actual virtual suffix comparison. Thus order within the group is known without materializing its members. Its direction can differ from reference order, and may depend on the arbitrary continuation Z; we explicitly recompute the direction.

### 2.3 Random access in the sorted bulk list

Every reference item is repeated e-1 times in the *multiset of rotation keys* of the bulk. Thus to locate the group containing the kth sorted bulk suffix choose reference rank

    t = ceil(k/(e-1)).

Obtain its group size g, earlier count h, and one offset j by §2.1. Its actual group has size (e-1)g, and its actual rank within this group is k-(e-1)h. Use §2.2 to compute AP parameters and direction; this directly gives the correct bulk start by arithmetic. Complexity is polylog N per bulk selection, even when e is huge. A group of size one needs no direction comparison.

The entire power piece is therefore represented by one additional sorted bulk list (empty when e=1) and O(log(ell+2)) ordinary sorted lists for the last copy. All B=O(s log(n+2)) lists for all pieces, plus the terminal suffix, are disjoint and collectively contain every actual suffix start of X\$. The multi-array weighted-median selection and binary-search ranking of the main note work unchanged with lengths up to M. Their running times are soft O(s) instead of soft O(s e_max).

## 3. Restricted start intervals, LPF, and LZ77

It is useful to rank/select only suffixes whose starting coordinates belong to an arbitrary specified interval [L,R] of the query text, *without truncating those suffixes at R*. For ordinary fragments this only clips the position interval I of each affected dyadic bucket; all properties of §§3--4 of the main note are preserved. For powers, split the allowed start interval in one piece into its intersection with the last copy and the bulk. The last-copy intersection is handled by clipping buckets. The bulk intersection spans some number q of full copies (possibly zero) and at most two partial copies. For q full copies use §2 with q instead of e-1 and shift the first global AP start by the index of the first included copy. Each such full copy lies before the actual last copy, so all its suffixes really have an ell-character cyclic prefix. For a partial copy, use the ordinary dyadic buckets inside that base U, intersect with the permitted start offsets, and compare the actual suffixes with the unchanged continuation including all later actual copies. There are only O(1) such extra sets of buckets per piece. The bulk AP formula uses the latest included start Q with *its actual suffix*, so removing starts from the end of the candidate list does not modify the string of that start.

Hence one may rank/select restricted suffix starts in soft O(s) time as well; a restriction with no starts is handled as an empty list. This gives an exact longest previous factor oracle. At current position i, rank the actual suffix X[i..] among suffixes whose starts are in [1,i-1]. In any sorted set of strings, a query string's largest LCP with a set member is attained by its lexicographic predecessor or successor (if present), because every prefix class is contiguous in lexicographic order. Select these up to two neighbors using the restricted selection oracle, compare their LCPs to the actual suffix at i, and use the longer one. The unique sentinel never needs to be included in the emitted factor (cap at M-i+1). If both neighbors have LCP zero, emit one literal. Otherwise emit the longest match and its earlier source start. The source may overlap the factor being produced, which is exactly the self-referential LZ77 convention; it is not required to lie wholly before i.

Advance by the emitted phrase length. The greedy factorization makes precisely z(X) iterations. Exact LPF and a witness take soft O(s) time per phrase, independent of its length, yielding soft O(s(z(X)+1)) total time. This also holds for ordinary fragments. The non-self-referential LZ variant would require a source interval dependent on a candidate length; a straightforward extra binary search over length with a restricted suffix rank query also works, but we do not need that extension here.

The LF run enumeration of the main note works on the resulting virtual SA rank/select interface, with one modification when asking for the total count of a character at the very end: count its occurrences in each base U_i using the base positional list, multiply by e_i, and sum over pieces. All other rank/preceding-color identities are exactly the same. This establishes the RLE-BWT bound of Theorem 1. For the suffixient set reverse the order of the power pieces and replace each U_i by its mirror in the reverse base; exponents are unchanged. The exact run-boundary candidate proof and the known bound r(reverse(X)\$)=soft O(chi(X)+1) from the main note finish Theorem 1.

## 4. Prior art and a randomized conversion alternative

The fixed-base query interfaces here extend the classical single-substring BWT/rank/select internal queries from SODA 2015 and the classical single-substring LZ compression queries. The power-fragment query problem is stronger on the input side because a query may repeat arbitrary base substrings exponentially many times in succinct form. On the other hand this is not a general new result for all grammar-compressed index construction.

In particular, Kempa--Kociumaka's FOCS 2020 resolution of the BWT conjecture gives a Las Vegas algorithm to convert an existing LZ77 parse with z phrases into the RLE-BWT in O((z+r)log^6 M) expected time (Theorem V.21 in the conference paper). Combining our LPF oracle with this published conversion gives the alternative randomized construction time soft O(s(z+1)+r) for virtual text RLE-BWT. The conversion itself is not new. The deterministic direct algorithm avoids this randomness and uses r rather than z in the per-fragment multiplicative factor. No global comparison of z and r beyond the published polylog relation is needed.

The known dynamic suffix-array theorem (Kempa--Kociumaka, STOC 2022) supports cut-paste in polylog time but proves an OMv-conditional hardness of general copy-paste with polylog suffix-array queries. Our method instead preprocesses a fixed base text and answers rank/select in time linear in the number of succinct fragments of one query. It is not a polylog-update dynamic suffix array for arbitrary sequences of edits: an arbitrary copy-paste of the current edited string can duplicate an increasing number of distinct fragments. The binary-power case above is special and does not resolve this difficulty.

References for these additional scope distinctions:
- Kempa and Kociumaka, *Resolution of the Burrows-Wheeler Transform Conjecture*, FOCS 2020, https://www3.cs.stonybrook.edu/~kempa/files/FOCS2020.pdf and https://arxiv.org/abs/1910.10631.
- Kempa and Kociumaka, *Dynamic Suffix Array with Polylogarithmic Queries and Updates*, STOC 2022, https://arxiv.org/abs/2201.01285.
- Kociumaka et al., *Internal Pattern Matching Queries in a Text and Applications*, SIAM J. Comput. 2024, https://doi.org/10.1137/23M1567618 (substring LZ compression queries).

## 5. A conditional lower bound on repeated queries for one virtual fragment list

We give the reduction explicitly to distinguish the query model from the unrelated dynamic copy-paste hardness.

Let A be an n×n Boolean matrix. Use a totally ordered alphabet

    \$ < # < c < a_1 < a_2 < ... < a_{n+1}.

The symbol \$ is reserved for the terminal character of the query; it does not appear in the base. Build the base by concatenating, for each column j, a known interval C_j containing precisely the pairs a_i c for which A_{ij}=1, in increasing i order. Empty columns can use the single symbol c instead. Include a separate known one-character dummy interval c if necessary. Finally append a known marker interval

    H = a_1 # a_2 # ... a_{n+1} #.

The base has O(n^2) symbols and is obtained in O(n^2) time. We allow word-sized integer symbols, O(n) distinct symbols. Any static preprocessing in soft O(base length) therefore costs only soft O(n^2) once. If desired, a single filler block makes the base length Theta(n^2); no query need refer to the filler.

Given one online Boolean vector v, construct a virtual text X_v by concatenating n base intervals, choosing C_j if v_j=1 and the c dummy if v_j=0, followed by H. Thus s=n+1 even for sparse vectors, repeated dummy copies are allowed, and the expanded length is O(n^2). From the precomputed column lengths and v we know X_v's total prefix length before H and hence all n+1 coordinates of the marker characters a_i in O(n) time. Only the query-description intervals, not their contents, are supplied. All vectors use the *same* base index. The marker interval is copied exactly once. Append a unique terminal \$ to X_v as the suffix array convention.

Consider the actual suffix starting at the marker a_i in H. It begins with a_i #. Every other occurrence of a_i in X_v is from a selected column and begins with a_i c. Since #<c, the marker suffix is lexicographically first among all suffixes starting with a_i. There are no other alphabet symbols strictly between a_i and a_{i+1}, and all non-row symbols are smaller than a_1. Let rho_i denote the one-based suffix array rank of the marker suffix. Then

    rho_{i+1} - rho_i - 1 = sum_j A_{ij} v_j,

where the sum on the right is over integers. The subtraction of 1 accounts for the marker itself. This formula also holds for the last row i=n because a_{n+1} is the extra, always-present dummy marker with no column occurrences. Suffix tails beyond the two distinguishing leading symbols cannot affect the argument, including for the final marker. The terminal suffix and the # and c suffixes all rank before these marker groups and cancel in the differences.

Therefore n+1 inverse suffix array queries on the prepared virtual fragment list recover the exact count in every row and, by testing whether it is positive, the Boolean product Av. The online vector's query description and marker coordinates take only O(n) additional time. One must answer the current product before receiving the next vector.

Now assume the proposed improved index of Theorem 2: the once-only base preprocessing is soft O(n^2); for each vector the s=n+1-fragment preparation costs soft O(n^{2-epsilon}); n+1 ISA queries cost soft O(n^{2-epsilon}) too. For a sequence of n vectors the total is soft O(n^{3-epsilon}+n^2), truly subcubic for any fixed epsilon>0 (polylog factors can be absorbed in epsilon/2). This contradicts the standard Online Boolean Matrix-Vector Multiplication conjecture (Henzinger et al., STOC 2015). The argument also works with different fixed positive exponent savings in preparation and query, taking their minimum. See the primary OMv source: Henzinger, Krinninger, Nanongkai and Saranurak, STOC 2015, https://arxiv.org/abs/1511.06773. It assumes all preprocessing is accounted for; it says nothing if one spends arbitrary supercubic preprocessing on the explicit base or quadratic time preparing each fragment list.

If only SA selection is supplied, independently prepare the virtual string handle using the deterministic PILLAR comparisons in soft O(s) time, and binary search the global suffix array for the rank of each known marker suffix. Every selection query identifies an actual suffix coordinate, and exact lexicographic comparison with the marker takes polylog N time. There are O(log N) selection queries per rank. Thus the same contradiction follows. If one hypothesizes a bounded-error selection data structure, the error guarantee of the reduction requires the entire online sequence to be correct with bounded probability; independent copies and majority amplification by O(log n) suffice when each invocation is independently correct with constant probability. For deterministic and Las Vegas exact structures this qualification is unnecessary.

This proves Theorem 2. It complements, rather than improves, the known OMv hardness for fully dynamic suffix arrays with unrestricted copy-paste. It specifically explains why the repeated-query time's linear-in-s dependence in the main note is reasonable: even when the virtual string description is just a list of base intervals, one cannot make both the preparation strongly subquadratic in s and the per-rank query strongly sublinear in s on a nearlinearly preprocessed base, unless the stated conjecture fails.

### 5.1 The lower bound already holds for a binary base alphabet

The large alphabet above is only a convenience. Let L=ceil(log_2(n+1)) and encode row i-1 as an L-bit binary number. Encode each code bit 0 as 101 and each code bit 1 as 111, preserving lexicographic order of fixed-length codes. Replace every normal row pair (a_i,c) by the binary token consisting of 00, the 3L-bit row code, and final tag 111. Replace every marker pair (a_i,#) by the same token with final tag 101 instead. Replace dummy c by 1. Tokens have equal length, begin with 00 and end with 1. Within a token after its initial 00, consecutive zeroes never occur. Hence every occurrence of 00 in one of the query concatenations is exactly a token start, even across piece boundaries or dummy characters. Among all suffixes starting 00, comparisons first order the row codes, then marker tag 101 before normal tag 111; the actual tails are irrelevant. All other suffixes lie outside this initial-prefix class. Thus the marker rank-difference identity is unchanged. The marker start coordinates are obtained by multiplying pair counts by the common token length and adding dummy lengths. Alphabet is binary apart from the final unique sentinel, and base length rises only by O(log n); soft-linear base preprocessing still takes soft O(n^2). This proves the same conditional bound even in the binary-text model.
