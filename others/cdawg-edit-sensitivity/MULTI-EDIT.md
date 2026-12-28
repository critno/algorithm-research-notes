# Quadratic multi-edit sensitivity of CDAWGs

**Theorem.** Let T and T' end in the same unique immutable terminating character. If their ordinary contents have edit distance at most k, where k>=1, then the numbers of CDAWG edges satisfy

    e(T') = O(k^2 e(T)).

The constant is absolute, independent of alphabet, lengths, or edit types. In particular this replaces the exponential bound obtained by iterating the single-edit constant. Both substitutions alone and arbitrary insertions/deletions/substitutions are covered. For unterminated texts the same bound is O(k^2 (e(T)+1)) (usual trivial empty-string convention). The matching quadratic lower bound is proved in the second part of this document.

Use Hamai–Fujimaru–Inenaga, CPM2026, DOI 10.4230/LIPIcs.CPM.2026.8, for the elementary crossing-extreme periodicity property. The multi-edit ordered-anchor argument below is independent of its single-edit charging. Our preceding tight factor-four single-edit theorem is not used in this proof.

## 1. Alignment and marked sites

Take any edit alignment of cost <=k (or a sequence of substitutions at k distinct positions, the special simpler case), preserving the terminal. In T' use zero-based positions and half-open substring intervals. For each inserted or replaced letter at index p, mark its unit cell [p,p+1], with center p+1/2. For each gap p where one or more old characters were deleted, mark that point p, with center p; multiple deletions at the same gap give just one point. There are at most k sites. For a site i use l_i,r_i for its integer boundaries (equal for point) and z_i for its center. Each positive-length open gap between adjacent sites consists entirely of unchanged letters with contiguous occurrence in the original T. At the boundary immediately after a fixed site the corresponding unchanged part on the right has a fixed original starting coordinate; the analogous unchanged part on the left has a fixed original ending coordinate.

An occurrence [a,b) **crosses** a site if its closed interval [a,b] intersects that cell/point. Thus both touches count. For cells this is exactly the single-substitution/insertion crossing convention, and for points the deletion convention. A completely noncrossing occurrence maps into T together with its preceding/following contexts (including text boundaries, whose unaltered neighborhoods map too). For any one site, among all crossing occurrences of a word there are at most two left and two right context symbols: the extreme-occurrence periodicity observation of CPM26 §3 applies directly on T', even in the presence of other marked sites. It follows for any x that

    d_T'(x) <= d_T^{ctx}(x) + 2k,                                   (1)

where d_T^{ctx}(x) counts all old right contexts if x occurs in T, or is zero otherwise; any context absent from the old set must come from a crossing. The terminal $ is an ordinary right-extension symbol; the start boundary is treated as a left context. Every nonempty maximal repeat omits $ and has at least two right extensions. Let d_T(w) be the edge outdegree of an old maximal node, and M(T) the old maximal repeats with the empty source included but not the full-text sink. Then |M(T)|=O(e(T)) (each non-source repeat has degree >=2; source at least one).

## 2. Old maximal extensions and uniqueness

For every old substring v, its forced left or right extension, lexp(v) or rexp(v), extends every occurrence in lockstep until the corresponding context becomes maximal. For a repeated J, its combined maximal extension

    K(J) = lexp_T(rexp_T(J)) = rexp_T(lexp_T(J))

is an old maximal repeat. The two extension orders agree because forced extensions preserve all occurrence alignments. For the empty word use the source. The following elementary property will be used repeatedly.

* If w=lexp(v), the only occurrence of v inside w ends at w's end. An earlier-ending occurrence in all copies of w would require a fixed extra preceding symbol before w, contradicting left maximality. Analogously, if w=rexp(v), any occurrence inside w starts at w's start.
* If w=K(J), J occurs only at its designated alignment position inside w. An earlier occurrence would force the common left context of w, a later occurrence the common right context, because J extends to w with fixed offsets at every occurrence.
* In particular, distinct nonempty words that are prefixes of one fixed string have distinct left-maximal representations (if they also occur as suffixes of those representations). The analogous suffix/right statement holds. If J1 is both a proper prefix and proper suffix of J2, then K(J1)!=K(J2), since otherwise J1 occurs twice inside its own maximal representation.

The old right contexts of a right-maximal substring equal the right contexts of its left extension. The symmetric left statement holds.

## 3. Existing nodes and new one-sided maximal repeats

Old maximal repeats surviving in T' are charged by (1):

    sum_{x in Q} d_T'(x) <= e(T)+2k |M(T)| = O(k e(T)).

The source outdegree separately grows by at most k, from inserted/replaced letters not previously present.

Let N1 be new repeats which were old right-maximal but not old left-maximal. For each such x choose an occurrence whose preceding context is novel (not its unique old preceding character). It necessarily crosses at least one site. Choose the last crossed site i (ordered by centers), and define S as the suffix of this occurrence after r_i, empty if its end b<=r_i. If nonempty, S is unchanged and is an old right-maximal substring, since it is a suffix of the old right-maximal x. Thus U=lexp_T(S) is an old maximal repeat. If empty, use the source instead.

For a fixed i, chosen right endpoints b are distinct: if two old-present words x,y with |x|<|y| end at the same endpoint, then that occurrence of y contains the novel predecessor of x followed by x. Since y occurs in old T, this contradicts novelty. Nonempty S for fixed i are nested prefixes of a fixed unchanged old right text, so their U images are injective by §2. There are at most two possible endpoints yielding empty S for a cell site (b=p or p+1), at most one for a point site. More explicitly, if there is a later marked site inside or touching the occurrence then i would not have been last; consequently every nonempty S between r_i and b maps contiguously to the old suffix beginning just after that site. The endpoint injectivity bounds the number charged even if the site lies at the beginning/end of a text.

Therefore for each i the sum of d_T(U) over nonempty S is <=e(T), and there are O(e(T)) such x (empty cases add constant). Also d_T^{ctx}(x)<=d_T(U) when S nonempty, since S is its suffix. For the empty cases use d_T'(x)<=d_T(source)+k. By (1), summing over k anchors gives

    sum_{x in N1} d_T'(x) = O(k^2 e(T)).

Let N2 be new repeats which were old left-maximal but not old right-maximal. Symmetrically pick an occurrence with novel right context, its first touched site i, and unchanged prefix P before l_i (possibly empty). It is old left-maximal as prefix of x, hence H=rexp_T(P) old maximal. Selected starts per anchor are distinct: a longer old-present word with same start would contain x followed by its novel context, contradiction. The nonempty prefixes are nested suffixes of a fixed old left text, so H injective. At most two empty cases per site. This bounds |N2|=O(k e(T)); old right contexts of each x number at most one. By (1):

    sum_{x in N2} d_T'(x) = O(k^2 e(T)).

The remaining set N3 consists of new repeats neither old left-maximal nor old right-maximal, including words absent from T.

## 4. For each N3 edge choose a two-context witness

We need to charge outgoing **edges**, not merely words; this removes an unnecessary factor k. Fix x in N3 and one new right-extension character c. There are two occurrences of x differing in both left and right contexts, one of them having right context c. To prove: if occurrences with right context c have at least two distinct left contexts, choose any occurrence with another right context, then pick one of the c-occurrences with different preceding char. Otherwise the c-occurrences have one left context; x is left-maximal, so choose any occurrence with different left context, which necessarily has right context other than c. This also works when a left context is the start boundary or a right context is the terminal symbol.

Fix such a pair of occurrences as witness for the edge (x,c), and order by starting position a<b, shift d=b-a>0. They are exactly a maximal equality interval along this diagonal: T'[a:a+|x|]=T'[b:b+|x|], while comparison immediately before or after fails (or reaches a text boundary), because both contexts differ. Denote its length by L. For fixed positive shift, maximal equality intervals are the maximal consecutive runs of equality in the sequence comparing T'[z] with T'[z+d] over all positions for which both exist. Thus:
- a specified nonempty stretch of equality positions identifies at most one such interval;
- a specified coordinate between equality positions is in the closure of at most two maximal equality intervals;
- specified letter-coordinate (either inside or adjacent) can identify at most three such intervals by allowing the letter itself or either neighboring run. In the particular touching/inside cases below two are enough, but a universal constant three is ample.
Once interval and shift known, at most two witnessed right extension edges are possible (right contexts at its two occurrences). This is the key counting improvement.

## 5. N3 witness with exactly one crossing occurrence

Both occurrences cannot be noncrossing: they would witness old maximality of x. If only one crosses a site, the other maps to an old occurrence with both original contexts, and x is old-present. As x was neither old left nor old right-maximal, these are its unique old left and right contexts. Thus the crossing occurrence has **both** a novel left and novel right context.

Select its last crossed site i, and S after r_i as in N1. For nonempty S, the following new char is in the unchanged old right text: any site at the following boundary/character would be later than i, forcing empty S. It differs from the original context inherited from the old occurrence of x (S suffix x). Hence S is old right-maximal and U=lexp_T(S) old maximal. Empty S maps source. Same novel-left endpoint argument as N1 implies injectivity per i for distinct x and endpoints; even repeated assignments of the same x to different endpoints produce distinct signatures or at most two empty cases.

For one fixed x and selected crossing endpoint there are at most two witnessed right-extension edges: the original right context (of the noncrossing occurrence), and the crossing occurrence's following char at that endpoint. Thus all such single-crossing witnessed edges charge O(k e(T)) signatures, not O(k^2 e(T)).

## 6. N3 witness with two crossing occurrences

Each occurrence crosses at least one site. For each, form the list of centers of its crossed sites **relative to its own start** (subtract a for left, b for right). These positions lie between -1/2 and L+1/2 (cell touches flush at either side), point centers between 0 and L. Take their sorted union, recording whether each element belongs to left/right copy.

### Common relative center

If both copies have a site at the same relative center, choose those two sites i,j (left and right respectively). Then d=z_j-z_i, necessarily a positive integer. The position z_i on the left identifies the equality interval uniquely if strictly internal; if site is on/touching a boundary, there are at most a constant two adjacent runs (safe bound three). For half-integer centers this is a specified comparison letter index, and for integer centers a specified comparison cut. If the site is at a touch, the required MEM lies immediately on one side of that letter/cut. There are O(k^2) choices of ordered sites, O(1) equality intervals and two possible witnessed edges per choice.

### No common relative center

Lists are nonempty and disjoint. Scan the sorted union and choose any consecutive two elements coming from different copies (such a switch exists). Let site i provide the earlier relative center and site j the later, and record orientation (which of the two copies contains the earlier). The gap J is the common word between the **right boundary of earlier site** and the **left boundary of later site**, in relative coordinates; if length zero use epsilon. Since centers of marks are integer or half-integer and cells/points of the indicated unit widths, distinct centers ordered this way have nonnegative gap length. If cells touch, or a point lies at a cell endpoint, that gap is empty. By adjacency in the union, the aligned gap contains no marked position/cell in either copy. Positive length J is inside the MEM x; if the earlier site is a cell touching the left side of an occurrence it ends at its start, and if the later site touches the right side it begins at its end. A deletion point at either side is likewise harmless. In positive gap case no edit breaks old contiguity between its endpoints, since every such deleted gap/edited char was marked.

One physical copy of J is immediately after site i (in whichever occurrence supplied the earlier relative center); the other physical copy is immediately before site j (opposite occurrence). They are unchanged copies of the same word in T, and distinct original occurrences when nonempty: in T' they are at distinct start positions shifted by d, and unchanged alignments of distinct surviving positions in T are injective. Therefore J repeats in T and K(J) is its old maximal extension. The zero-length case maps to source.

For fixed ordered anchor sites (i,j) and orientation consider two candidate gaps of different positive lengths. The earlier-anchor side always begins at r_i in T', hence at the same old coordinate just after that edit; the later-anchor side always ends at l_j, hence at the same old coordinate just before that edit. Thus the shorter J is both a proper prefix and proper suffix of the longer J. By §2 they have distinct K images. Empty J alone maps source. This proves injection from **distinct gap lengths/words** to M(T), separately for every fixed ordered anchor choice and orientation. Notice no claim of distinct K for different anchors is needed.

More importantly, a fixed anchor signature (i,j,orientation,K(J)) determines the gap length uniquely, hence the shift. Write L_J=|J|. If earlier mark belongs to left copy, then in relative coordinates

    L_J = (l_j-b) - (r_i-a) = l_j-r_i-d,
    d = l_j-r_i-L_J.

If earlier mark belongs to right copy, then

    L_J = (l_j-a) - (r_i-b) = l_j-r_i+d,
    d = L_J-(l_j-r_i).

Only positive d corresponds to our ordered pair of occurrences. If gap positive, its physical aligned stretch on the left occurrence is fixed by the anchors and d, so belongs to the unique maximal equality interval at that shift. If gap empty, the common boundary coordinate of that aligned gap is also fixed; its closure can touch at most two maximal equality intervals. This covers adjacency of edited letters, touching-only occurrences, and both edits at the same physical coordinate but different relative offsets in overlapping occurrences. There is no overcounting issue if multiple different witnesses choose the same signature: that signature specifies at most two MEM intervals, and each interval specifies at most two right contexts from its occurrence pair.

It follows that all dual-crossing witnessed N3 edges are at most

    O(k^2 |M(T)|) = O(k^2 e(T)).

This is an edge count directly. A single x may admit many anchor choices; selecting an arbitrary valid witness per outgoing edge and charging signatures as above suffices.

## 7. Conclusion and boundaries

Add Q, N1, N2, and both N3 witness cases, plus the source. Each non-source contribution is bounded by O(k^2 e(T)), and source adds O(k)<=O(k^2 e(T)). Thus the terminated theorem follows. All charges count real terminal transitions correctly; the sink contributes zero. If old text consists only of the terminator, its edge count is 1 and T' length at most k+1, giving trivial O(k) edge count for this case. k=0 gives equality; one may write O((k+1)^2 e(T)) uniformly if desired.

For raw texts append the same preserved unique terminator. Maximal repeats remain exactly the same (a raw suffix-maximality boundary becomes its extra terminal transition). Every nonempty raw maximal repeat has at least one real right extension since it occurs twice; number of extra terminal extensions is therefore <=e_raw(T)+1 including source. Then e_raw(T')<=e(T'$)=O(k^2 e(T$))=O(k^2(e_raw(T)+1)). If e_raw(T)=0, T empty and |T'|<=k.

The bound is symmetric for reversing the edit script but not for reversing the text. It does not assert a matching lower bound in k. The single-edit sharp asymptotic coefficient four proved separately is consistent with this polynomial generalization.



---

# Tight quadratic CDAWG sensitivity under multiple edits

**Theorem.** The worst-case multiplicative sensitivity of CDAWG edge count after k ordinary character edits is Θ(k²), both with a preserved unique terminal and without one (ignoring trivial empty-word division by zero). The upper bound holds for arbitrary edits and alphabet; the matching lower bound already holds for k substitutions in binary words. This closes the multi-edit dependence, not just its exponent.

The upper proof is the ordered-edit-anchor and maximal gap representation argument in the first part of this document. This note gives an independent matching lower bound. No complexity assumptions.

## 1. Classical properties used

Let F_0=0, F_1=01, F_j=F_{j-1}F_{j-2}. The finite words are prefixes of the infinite binary Fibonacci word F. We use three known facts.

1. Factor complexity of the infinite Fibonacci word is exactly ℓ+1 for length ℓ (it is Sturmian). Thus any finite prefix has at most ℓ+1 distinct length-ℓ factors. See Lothaire, *Algebraic Combinatorics on Words*, Chapter 2 (Sturmian words), or Allouche–Shallit, *Automatic Sequences*, §10.5. A primary paper explicitly noting Fibonacci is Sturmian: RAIRO ITA 38(2), 163–185 (2004), https://www.numdam.org/item/ITA_2004__38_2_163_0.pdf .
2. F contains no fourth power of any nonempty word. This follows from the critical exponent theorem of F. Mignosi and G. Pirillo, *Repetitions in the Fibonacci infinite word*, RAIRO ITA 26(3):199–204 (1992), https://www.numdam.org/article/ITA_1992__26_3_199_0.pdf : the supremum repetition exponent is 2+(1+sqrt5)/2 <4. In particular, if equal length-ℓ factors start at distance d<=ℓ/4, their overlap makes the earlier factor d-periodic, containing its first d letters repeated four times, contradiction. Therefore occurrence starts of any fixed length-ℓ word have spacing >ℓ/4.
3. The CDAWG of F_N has O(log |F_N|)=O(N) **edges**, not just vertices. See W. Rytter, *The structure of subword graphs and suffix trees of Fibonacci words*, TCS 363:211–223 (2006), DOI 10.1016/j.tcs.2006.07.025. Explicit modern edge-count statement: Shibata and Köppl, *LZ78 Substring Compression with CDAWGs*, SPIRE 2024, §2 defines e as edge count and §4.2 p.12 states that every length-n prefix of the infinite Fibonacci word has e=O(log n), citing Rytter. PDF https://koeppl.github.io/bin/paper/spire24lz78.m.pdf . This is exactly our measure, and not a claim about a different compressed automaton. If this statement is in raw convention, appending a unique $ changes only the extra suffix context of maximal repeats. Every old maximal repeat has at least one genuine right extension, so there are at most e(F_N)+1 extra transitions, giving e(F_N$)<=2e(F_N)+1=O(N). The terminated and raw variants are therefore both covered.

## 2. Old text and many disjoint copies

Fix k>=2. Set an absolute constant C0=5000, and choose m minimal with M=|F_m|>=2^20 k^3. Then M=Theta(k^3), m=Theta(log k). Let h=2 ceil(log_2(k+1)), N=m+h. Recursively decompose F_N into blocks F_m and F_{m-1}: the number A_h of F_m blocks satisfies A_0=A_1=1 and A_h=A_{h-1}+A_{h-2}, thus A_h>=2^{floor(h/2)}>=k+1. The blocks are disjoint in the actual text. Take T=F_N (or F_N$), select k+1 such copies of W=F_m, and keep one copy entirely clean. We will flip one bit in each of the other k copies. N=Theta(log k) and |T|<=2^h M=O(k^5), so by fact 3,

    e(T)=O(log(k+2)).

Split the k edited copies into two groups A and B of sizes a=floor(k/2), b=k-a. Both groups are nonempty and ab>=k²/5 for k>=2. In each edited copy independently sample a local edit offset uniformly from the integer interval

    I = {ceil(M/4), ..., floor(3M/4)-1}.

Write q=|I|=Theta(M). Flip that copy's bit at its sampled position. The edited copies are disjoint, so exactly k distinct physical positions change, regardless of duplicate local offsets. No other positions change.

For any integer length ℓ with C0 k<=ℓ<=floor(M/8), let P_i(ℓ) be the unaltered word of length ℓ **immediately after** the sampled edited offset in A-copy i, and Q_j(ℓ) the unaltered word of length ℓ **immediately before** the sampled edit in B-copy j. All these local positions, and their preceding/following contexts, are strictly inside W: starting positions lie between roughly M/8 and 3M/4, ending positions below 7M/8. In the A copy the only changed bit lies immediately before P_i; in the B copy the only changed bit lies immediately after Q_j. It follows the two words themselves remain the corresponding original W factors, with no substitutions inside them.

**Every common word U=P_i(ℓ)=Q_j(ℓ) is a maximal repeat of T'.** In the A-copy, one occurrence now has the flipped preceding bit; in the untouched copy of W at the same local offset, an identical U has the original preceding bit. Thus U has two distinct real left contexts. In the B-copy, an occurrence has the flipped following bit; in the untouched W at that B-offset, U has the original following bit. Thus U has two distinct real right contexts. All four witnesses are wholly inside their copies; no edit occurs within U. These are genuine left/right diversities over the ordinary binary alphabet (no boundary sentinel needed), so U is a maximal repeat and contributes at least two CDAWG edges in T', raw or terminated. The clean copy may provide the two original contexts at different occurrences, which is enough: left and right maximality are independent context-set properties.

It remains to count distinct common words across all lengths, not just matches between copy pairs.

## 3. Matching probability for one pair at one length

Fix ℓ in the above range. The random starting coordinate of a P word is uniform over I+1; that of a Q word is uniform over I-ℓ. Let p_u and q_u be their respective probabilities of yielding length-ℓ word u. (The symbol q_u is only a distribution; q still means |I|.)

These two length-q windows overlap in an integer interval of length q-(ℓ+1)>=q/2, since ℓ<=M/8 and M is large. If c_u counts occurrences of u starting in this intersection, both p_u,q_u are at least c_u/q. Use at most ℓ+1 distinct factors (fact 1) and Cauchy–Schwarz:

    sum_u p_u q_u
       >= sum_u (c_u/q)^2
       >= (sum_u c_u)^2 / (q²(ℓ+1))
       >= 1/[4(ℓ+1)] >= 1/(8ℓ).                       (A)

No assumption about equidistribution of Fibonacci factors is needed; the two overlapping coordinate windows suffice for this lower bound.

For the upper bound on any individual word probability, fact 2 gives at most 1+4(q-1)/ℓ occurrence starts of a fixed length-ℓ word in a window of q coordinates. Since q>=ℓ,

    max_u p_u <=5/ℓ,  max_u q_u<=5/ℓ.                  (B)

To verify fact 2's spacing implication directly, equal length-ℓ factors at starts x<x+d with d<=ℓ/4 imply T[x+t]=T[x+d+t] for 0<=t<ℓ-d. Hence the length-ℓ factor has period d and contains (T[x:x+d])^4, contradicting the no-fourth-power property. The upper frequency estimate is purely positional, not asymptotic ergodic frequency.

## 4. Collision calculation: distinct words rather than matching pairs

Let

    X_ℓ = sum_{i in A,j in B} 1_{P_i(ℓ)=Q_j(ℓ)},
    Y_ℓ = number of distinct length-ℓ words that match in at least one such pair.

The random edit offsets in different selected copies are independent. Thus (A), with ab>=k²/5, gives

    E[X_ℓ] >= ab/(8ℓ) >= k²/(40ℓ).                     (C)

For a given word u with d_u matching pairs, max(d_u-1,0)<=binom(d_u,2). Therefore X_ℓ-Y_ℓ is at most the number of unordered pairs of DISTINCT matching pairs giving the SAME word. Split these into two cases.

**Shared endpoint.** For distinct matching pairs (i,j),(i,j') with j!=j', all three random words must equal. By independence and (B),

    Pr[P_i=Q_j=Q_j'] = sum_u p_u q_u² <=25/ℓ².

For shared j the symmetric formula sum_u p_u² q_u has the same bound. The number of pair-of-pairs with exactly one shared index is

    a binom(b,2)+b binom(a,2) <= k³.

The two groups are disjoint, so no unaccounted cross-role shared index exists. Sharing both endpoints would make the two pairs identical and has been excluded.

**Four distinct endpoints.** For (i,j),(i',j') with i!=i', j!=j' we have four independent random words. To duplicate a matched word, all four must equal, probability

    sum_u p_u² q_u² <= (max p_u)(max q_u)² sum_u p_u
                     <=125/ℓ³.

There are at most k⁴ pair-of-pairs of this type. Therefore

    E[X_ℓ-Y_ℓ] <= 25 k³/ℓ² +125 k⁴/ℓ³.                (D)

For ℓ>=C0 k with C0=5000, divide (D) by k²/ℓ: the excess is at most 25/5000+125/5000²<1/80. Combining (C),(D) yields

    E[Y_ℓ] >= k²/(80ℓ).                                (E)

Different lengths always give different words. We can sum (E) over all integer lengths ℓ in [C0 k, floor(M/8)], with no independence required across lengths. Thus the expected number of distinct maximal repeats witnessed in §2 is at least

    (k²/80) * sum_{ℓ=ceil(C0 k)}^{floor(M/8)} 1/ℓ
       = Omega(k² log(k+2)),

because M=Theta(k³) and its large absolute minimum makes the range valid even for k=2. All witnessed repeats have at least two real right extensions, so some deterministic choice of the independent edit offsets satisfies

    e(T') = Omega(k² log(k+2)).

Combined with e(T)=O(log(k+2)), this proves e(T')/e(T)=Omega(k²). The probabilistic method is purely existence; no randomness assumptions enter the worst-case sensitivity statement. If desired, enumerate all k offsets to realize a maximizing deterministic instance; polynomial construction time is not claimed or needed for this combinatorial lower bound.

## 5. Combined result

The upper bound in the companion proof covers arbitrary Levenshtein edits, with a fixed alignment and at most k edited unit cells/deletion-gap sites; old-present one-sided maximal repeats map by one anchor, and new-neither edges with two crossing witnesses map injectively into a pair of edit anchors and an old maximal gap representation, up to a constant number of equality-interval endpoints. This gives O(k²e(T)), independent of alphabet and text length. The matching lower bound above uses only binary substitutions and words of length polynomial in k. Therefore the sharp worst-case growth as a function of k is Θ(k²). For k=1 the companion single-edit theorem gives the stronger exact leading factor four in the terminated model and the lower family approaching four; the Θ(k²) statement concerns dependence on a growing number of edits.

This is the final improvement over the earlier near-quadratic Sidon-offset lower bound, which only charged one word per pair and consequently lost log k. The key here is to count Ω(k²/ℓ) distinct matching words at EACH length ℓ and sum over a harmonic range of polynomially many lengths; distinct lengths guarantee distinct CDAWG maximal-repeat nodes.

