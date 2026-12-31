# A conditional sharp update barrier for the dynamic distinct-substring length and frequency spectra

## Main result (actual strings, not a geometric surrogate)

For a binary text T of fixed length n, allow only single-character substitutions. Given a positive length l, query the number of distinct length-l substring words occurring at least q times, or the number occurring exactly q times, for any **fixed** positive integer q. Occurrences may overlap. In particular q=1 in the first variant is the ordinary distinct-substring length spectrum.

Assuming the standard OMv conjecture of Henzinger–Krinninger–Nanongkai–Saranurak (HKNS, STOC 2015), there is no data structure with polynomial preprocessing and update O(n^alpha polylog n), query O(n^beta polylog n) whenever alpha,beta>=0 and

    2 alpha + beta < 1.

The contradiction holds even for amortized online operation bounds (and hence for worst-case bounds). In particular any O(n^{1/2-epsilon}) update and polylogarithmic query for fixed epsilon>0 is excluded, even on binary strings with substitutions only. This makes the existing deterministic worst-case soft-sqrt update and polylog query exponent-optimal under OMv. The theorem does not imply an unconditional lower bound, does not exclude subpolynomial/log improvements of sqrt, and does not apply to the lone total distinct-substring count summed over lengths. For q fixed, the same statement holds for exactly-q frequency rather than at-least-q. The reduction remains the same size for q<=number of rows, though the theorem only needs fixed q.

Crucially this uses **rectangular** gamma-OMv, not just balanced square matrix multiplication. The direct balanced gadget gives only n^{1/3} update lower bound with fast queries; the exact same text gadget on sufficiently unbalanced rectangular matrices gives the sharper result. The text is genuine binary, not an arbitrary family of anchored rectangles. An independent lower bound for the abstract anchored-rectangle aggregate is provided later for comparison.

Prior context: our [dynamic substring profiles](https://github.com/critno/algorithm-research-notes/tree/main/strings/dynamic-substring-profiles) already maintain exact length/threshold spectra in soft-sqrt time via colored suffix-run statistics and the periodic endpoint cover. The earlier [dynamic distinct-substring count](https://github.com/critno/algorithm-research-notes/tree/main/strings/dynamic-classical-strings/dynamic-distinct-substrings) concerns a scalar total, not arbitrary lengths. Static PLCP profile computation (arXiv:2610.39482) is separate. The conditional OMv bounds for block reversal in the latter work do not give this point-edit lower bound. Targeted searches did not locate a prior point-substitution sqrt barrier for exact length/frequency counts. This note proves it by explicit construction.

## 1. Rectangular OMv hypothesis with polynomial preprocessing

Use HKNS, *Unifying and Strengthening Hardness for Dynamic Problems via the Online Matrix-Vector Multiplication Conjecture*, https://arxiv.org/pdf/1511.06773 , Theorem 2.2 (p. 11 of the PDF). For every constant gamma>0, set number of rows r and number of columns c with r=c^gamma (rounding/padding harmless). Given an r-by-c Boolean matrix M, receive t Boolean c-vectors online, output each Boolean matrix-vector product before seeing the next vector. The OMv conjecture rules out polynomial preprocessing followed by truly sub-rct computation time (the theorem's tilde-tilde little-o notation for a polynomial factor saving in at least one dimension), with the stated bounded error. We only need the deterministic exact implication. All dimensions used below are polynomially related (one can take t=max(r,c)), so a polynomial factor saving in r is a truly sub-rct time.

We will actually recover the integer row dot products, and output whether each is positive. Preprocessing can build the text and run any polynomial-time reference baseline computation; it depends only on M, not any online vector.

## 2. A clean alphabet-level staircase construction

Use row index i=0,...,r-1 and column j=0,...,c-1. Choose integer C=8r+10, B=C+5. Set length

    l_i = C-3i+1,

and reference coordinates

    X_i=i+1,
    F_{ij}=C-4i-2+2M_{ij}.

These F are positive and strictly decreasing in i even with arbitrary bits (successive difference at least 2). Their upper diagonal value is

    X_i+F_{ij}=C-3i-1+2M_{ij}.

Thus both k=l_i-1=C-3i and k=l_i=C-3i+1 lie strictly above that upper value if M_ij=0 and at/below it if M_ij=1. All earlier row upper values are above both queried k's; all later ones are strictly below both. Consequently the number of x in [1,r] satisfying x+F_{x-1,j}>=k is **i+M_ij** for either diagonal k=l_i-1 or k=l_i. We reserved x=0 to handle a binary boundary issue later.

For every column j use three private ordinary symbols a_j,b_j,c_j, all distinct across all columns, plus one shared separator # distinct from every ordinary symbol. Make a fixed reference region from separated strings of the following types:
- for every row i, two copies of a_j^{X_i} b_j a_j^{F_ij};
- at least max(2,q+1) copies each of b_j a_j^B, a_j^B b_j, and a_j^{2B};
- if q>=2, exactly q-1 fixed copies of a_j^B b_j a_j^B (these are a different type from the one-sided long references).

Each reference is separated from every other reference or switch by a symbol #, including the outside ends. Put one switch block a_j^B z_j a_j^B for column j, where z_j=c_j for vector bit 0 and z_j=b_j for vector bit 1. Start with every switch inactive (z_j=c_j). Only these centers will be modified, one symbol substitution per changed vector bit. The total ordinary symbol length is Theta(c r^2) for fixed q; even q=O(r) has this order. The two copies of staircase refs and multiplicity of fixed-side refs are used to make exactly-q and at-least-q proofs work simultaneously, not needed for mere q=1 distinctness.

### 2.1 A centered occurrence dictionary

For length l_i, every window intersecting a switch center lies entirely inside its switch block because each flank has B>=l_i-1 ordinary a symbols. There are exactly l_i such windows, each word of the form a_j^x z_j a_j^y, x+y=l_i-1, x,y>=0. They are pairwise distinct by the position of z_j. All length-l_i occurrences not containing a changed center are untouched; in particular potential substrings crossing separators do not change. Since alphabets are disjoint, centered words from different columns cannot equal each other.

An active b_j-centered word occurs in staircase references exactly when some X_t>=x and F_tj>=y. Because F decreases strictly as X increases and all X=1,...,r occur, for 1<=x<=r this is equivalent to F_{x-1,j}>=y. For x>r impossible. The number of such matched words on either queried diagonal x+y=k (k=l_i-1 or l_i) with x,y>=1 is exactly i+M_ij by Section 2. The long right reference with zero left a's covers only the x=0 endpoint; the long left reference with zero right a's covers only y=0. Neither affects the other interior columns. Since k>r, these endpoints are distinct and outside the matching interior staircase words. The pure run has no b_j and does not affect full-centered b words.

For the ordinary symbol-alphabet query (k=l_i-1), the number of b-centered windows matched by the staircase or one-sided long refs is therefore

    D_ij = i + M_ij + 2.

This counts **distinct** matched words, not reference occurrences. The q-1 complete b-switch copies contain every b-centered word exactly once per copy and are not included in D_ij. All reference copies have exact stated flanks: the adjacent symbol # is not a_j, so no word a_j^x b_j a_j^y containing actual full letters extends beyond a reference via a separator.

Inactive c_j-centered words have exactly one occurrence, their own switch; c_j occurs nowhere else. For q=1 (at-least/ exactly), activating a switch loses all l_i such new words, and creates exactly l_i-D_ij previously absent b-centered words, each of frequency one. The duplicated b reference words have baseline frequency at least two, so never belong to exactly-one; they already qualify for at-least-one. Both spectra change by -D_ij.

For q>=2, inactive c-centered words never qualify either spectrum. Every b-centered word has q-1 baseline occurrences from the complete fixed b-switch copies. If not matched by the staircase/one-sided refs it has exactly q-1; activation takes it to q. Matched words have at least two additional fixed reference occurrences, so baseline already at least q+1. Neither the at-least-q nor the exactly-q predicate changes for a matched word. Hence both spectra change by l_i-D_ij. The extra reference copies were deliberately duplicated to avoid a spurious exactly-q decrement when an already frequency-q word grows to q+1.

Let d_i(0) be either baseline frequency-spectrum value at length l_i. For online vector v, independence across disjoint column alphabets gives

 q=1:       d_i(v)-d_i(0) = -(i+2)|v|_1 - sum_j M_ij v_j;
 q>=2:      d_i(v)-d_i(0) = (l_i-i-2)|v|_1 - sum_j M_ij v_j.

Thus either dynamic query returns the exact integer row dot product after subtracting known quantities. Baselines are computed in preprocessing.

This already proves the final exponent bound on a polynomial-size alphabet; the rest of the text construction reduces it to binary while keeping the same exponent.

## 3. Binary encoding, including misaligned substrings

A bare alphabet reduction that simply replaces letters by binary codewords is not enough for a length-spectrum proof, since misaligned windows and partial marker codewords also contribute to counts. The following synchronization and reserved endpoint references handle those contributions exactly.

For every alphabet symbol choose a distinct payload of r0=ceil(log_2(3c+1)) bits. Encode each bit as 01 (zero) or 11 (one). Define a codeword of common length L=11+2r0 by

    A 1 000000 1 payload-pairs 1 B,

where A=B=1 for every ordinary symbol and A=B=0 for #. Here the use of B as a boundary bit is just a codeword letter, not the earlier flank-length parameter (both are completely specified). The marker 000000 occurs exactly once inside each codeword and at the same offset 2, because it is guarded by 1's, payload pairs never contain two consecutive zeros, and a boundary between two codewords has at most two consecutive zeros. The codewords are distinct. Thus any equal binary substrings of length at least 2L have the same phase (offset modulo L in the codeword concatenation): such a substring contains a complete marker, whose relative position reveals that phase. Also every **nonempty prefix** of the separator code differs from the corresponding prefix of an ordinary code at its first bit, and every **nonempty suffix** differs at its last bit.

Encode the complete ordinary text. Query the binary length

    K_i = L*l_i,

and toggle a switch by changing the bits of its center codeword from code(c_j) to code(b_j) or vice versa, using at most L point substitutions. Queries are made after the entire vector's codeword changes, not midway through one codeword's modification. Intermediate binary strings need not be valid encodings; a general binary dynamic-string algorithm must still handle these single substitutions.

Every binary window that intersects the center codeword of a switch at this length remains wholly inside the switch's two long a_j flanks and center; no separator is crossed. Its length is much larger than L, so it contains many complete codewords a_j (apart from any center codeword). By phase synchronization, any equal long substring contains the same complete a_j codeword at the same encoded position inside it, which distinguishes all other columns. Within one column, occurrences of a full marker codeword can be located uniquely at its symbol-aligned position in the reference or switch code. Words from different phases are always distinct. We may classify all center-intersecting windows into those containing the **whole center codeword** and those containing only a proper prefix or suffix of it. All other occurrences are physically unchanged when a switch is toggled. The distinction is semantic at equal phase: partial-center windows contain only full a_j symbols; full-center windows contain a full b_j or c_j symbol distinct from a_j. Thus they never coincide.

### 3.1 Windows containing the full center codeword

There are K_i-L+1 such windows in a switch, counting every possible binary start whose window contains the whole codeword. They are distinct words: phase equality is necessary for word equality, and for a fixed phase the relative position of the complete non-a_j marker identifies the window's start. For inactive c_j they appear nowhere else. An active b_j window can match fixed b_j references exactly if their a_j flanks supply all touched full/partial a_j codewords, as now quantified.

Aligned phase (start offset 0 modulo L): the window has l_i complete codewords, x a_j's before marker, y after marker, x+y=l_i-1 with endpoints x=0 or y=0 allowed. These are precisely the ordinary-symbol words of Section 2. The number matched by staircase/one-sided references (excluding the q-1 complete b-switch copies) is i+M_ij+2.

Any nonzero fixed phase s (1<=s<=L-1): the window touches l_i+1 codewords, with nonempty initial suffix and final prefix of a codeword, and l_i-1 complete interior codewords. Since the marker is complete, its surrounding a_j codeword counts x,y satisfy x>=1,y>=1 and x+y=l_i. Here x counts the left partial codeword as one, y counts the right partial codeword as one. In a reference a_j^A b_j a_j^D, exact matching requires A>=x and D>=y, not merely enough complete a_j codewords: if one side lacks even the partial a_j codeword, its replacement would be a nonempty partial separator codeword, which differs at the first/last bit as just proved. If more than one codeword lacking, the full codes or separation also mismatch. Conversely adequate flank lengths plainly suffice. Thus the count of matched windows at this phase is exactly i+M_ij from the interior staircase diagonal k=l_i. One-sided references x=0/y=0 do not qualify here.

The total number of full-marker words covered by staircase/one-sided references is therefore

    D^bin_ij = L(i+M_ij)+2.

This is an exact count, not an approximation: the two adjacent diagonals encode the same bit and fixed offset by design. All matched words have at least two fixed reference copies (indeed more for boundary endpoints), and any other occurrence of a full b_j codeword is either one of these references, one of the q-1 complete fixed b-switch copies, or the active switch. Each complete fixed copy contains each full-marker word at exactly one start. Hence an unmatched-by-staircase/one-sided full b word has baseline exactly q-1 reference occurrences (zero if q=1), and a matched one at least q+1 (at least two if q=1).

### 3.2 Windows containing a partial center codeword

The only other affected windows start strictly inside the center codeword and end in a's, or end strictly inside the center codeword and begin in a's. Their partial center has length 1,...,L-1. They have no complete center codeword; all their complete interior codewords are a_j. For state b_j every one of these words appears in the fixed long matching one-sided reference (right-long or left-long), in at least max(2,q+1) copies. If the partial fragment agrees with a_j itself it also appears in the fixed pure long run, but this does not affect the argument.

For inactive c_j, a window starting inside its center codeword has an initial proper suffix of code(c_j) of a certain length z, followed by full a_j's and the appropriate partial a_j at the far end. Equal words must have the same phase and same complete a_j region. Outside the inactive switch, the only possible symbol whose partial suffix can directly adjoin this long a_j region in this column is a_j, b_j or #, by the explicitly separated gadget construction. These three possibilities are all realized with sufficiently long following a_j's in the fixed references (pure long run or right-long b reference, and pure run immediately following #). If the partial suffix of code(c_j) equals any of the corresponding suffixes of those three codes, the word already occurs in at least max(2,q+1) copies of these references; otherwise it occurs nowhere outside its own start. The symmetric statement for windows ending inside the center uses proper prefixes of the three codes and left-long/fixed pure references. This classification is independent of row i and all matrix bits, because the fixed long references have B greater than every queried l_i, and no other neighboring group symbols can occur adjacent to the required long a_j region without a separator.

A partial-c word classified as unique cannot coincide with a different phase word, and cannot coincide with the other edge type at the same phase: if its distinguishing fragment is at the initial edge, it differs from the a_j suffix there, while the window ending within c_j has the corresponding partial a_j at its initial edge; the symmetric argument works for the final edge. It cannot coincide with a whole-center word due to the complete-codeword distinction above. Therefore the number of unique partial-c words is exactly the constant

    e_j = # { z in [1,L-1] : suf_z(code(c_j)) differs from the suf_z of a_j,b_j,# }
        + # { z in [1,L-1] : pre_z(code(c_j)) differs from the pre_z of a_j,b_j,# }.

These constants are directly computable from the codes, 0<=e_j<=2(L-1), and independent of i. The two side-reference and pure-run families ensure all other partial words have large baseline frequency; their contribution cannot cross the relevant threshold. Distinct columns cannot share any of these binary words because equal phase would force a shared complete a_j codeword, and the gadget alphabets are private. This proves that partial-marker effects are controlled exactly, not an ignored O(L) error.

### 3.3 Exact binary spectrum delta

There are K_i-L+1 distinct full-marker candidates per switch. For q=1, inactive c contributes all those unique full words and e_j unique partial words (other partial words already have >=2 reference occurrences). Active b contributes all full words not in the D^bin set, and no new partial words. Matched full b words have baseline >=2, so exactly-one and at-least-one changes are both
    -D^bin_ij - e_j = -L(i+M_ij)-2-e_j.

For q>=2, unique inactive full/partial c words have frequency one, not counted; already-matched partial words have >=q+1 fixed reference occurrences, so neither predicate changes on deactivation. Active b full words not in D^bin have q-1 fixed baseline copies and become q; matched full words already have >=q+1. All partial b words already have >=q+1 fixed references. Thus both exact-q and at-least-q deltas are

    (K_i-L+1)-D^bin_ij = K_i-L+1-L(i+M_ij)-2.

Again, words not intersecting the switch codeword are unchanged, and interactions across columns are excluded by complete a_j code identity. Baseline copies in the fixed reference regions contribute to counts but do not change.

Let D_i(0) denote the baseline binary length-frequency count with all switches inactive. Online vector v gives:
 q=1:
    D_i(v)-D_i(0) = -(Li+2)|v|_1 - sum_{j:v_j=1}e_j - L sum_j M_ij v_j.
 q>=2:
    D_i(v)-D_i(0) = (K_i-L+1-Li-2)|v|_1 - L sum_j M_ij v_j.

Known v-weight and e_j-weight are computed once per vector in O(c); exact integer arithmetic recovers every row product by division by L. This works for all binary vectors, no subtraction of unknown or approximate error. It works equally for exact-q and at-least-q queries and uses only point substitutions. Symbol-code first/last bits and marker synchronization are the reason unaligned binary windows do not invalidate the reduction.

## 4. From the gadget to the sharp exponent tradeoff

For fixed q the binary text has n=Theta(c r^2 L) with L=Theta(log(c+2)). The symbol version has n=Theta(c r^2). One online vector changes at most c switches, so at most c L bit substitutions (or c symbol substitutions), and asks r length-frequency queries. Compute row Boolean outputs from recovered integer sums. Baseline values, reference text, symbol codes, position offsets and e_j are all polynomial-time preprocessing independent of vectors. Thus t online vectors cost

    O(t [c L U(n) + r Q(n) + c L + r])

where U,Q denote amortized or worst-case DS operation times. The text length remains fixed; no insertion/deletion operations are needed.

Assume U(n)=O(n^alpha polylog n), Q(n)=O(n^beta polylog n) with 2alpha+beta<1. Choose a positive rational constant delta such that
    alpha(2+delta)<1,
    beta(2+delta)<delta.
Such delta exists: for alpha>0 require delta<1/alpha-2; for beta<1 require delta>2beta/(1-beta); the interval is nonempty exactly when 2alpha+beta<1. If alpha=0 the upper restriction vanishes; beta=0 allows any positive sufficiently small delta. Set c=r^delta by rounding/padding, equivalently gamma=1/delta in rectangular OMv. Then n=r^{2+delta} polylog r, so for some constant epsilon'>0,
    U(n)=O(r^{1-epsilon'}), Q(n)=O(c/r^{epsilon'})
after absorbing polylogarithmic factors (decrease epsilon' if needed). The cL U and r Q terms are each O(cr/r^{epsilon''}) for a fixed epsilon''>0. The overhead cL+r is also polynomially below cr since r and c are polynomially related with positive fixed exponents. Taking t=max(r,c) or the parameters of HKNS Theorem 2.2 gives polynomial preprocessing and truly sub-rct online computation, a contradiction.

For the highlighted polylog-query case beta=0 and alpha=1/2-epsilon, choose delta small enough that (2+delta)(1/2-epsilon)<1. This proves the actual sqrt exponent barrier, **not merely a cube-root bound**. If one insists on balanced r=c the same reduction indeed only yields alpha<1/3 (plus fast query); using the published rectangular OMv implication is essential to sharpen it. The construction size need not be compressed below Theta(c r²) to prove sharpness. The argument is valid for fixed q or prescribed q<=r with the corresponding O(qcr) extra copies, but does not claim a lower bound for all q that grow arbitrarily with n.

Polynomial preprocessing is allowed by the cited rectangular OMv theorem. The dynamic algorithm's amortized bound over the full operation stream suffices; no reset between vectors is performed. The proof yields exact deterministic recovery of Mv, so there are no extra errors beyond any hypothetical randomized DS; the claimed exclusion is already sufficient for the deterministic research target.

## 5. Independent generic anchored-rectangle backend obstacle (different model)

For comparison, the same staircase logic gives a lower exponent tradeoff **alpha+beta>=1** in the abstract data structure following the union-count interface of the previous distinct-count proof: multiple independent groups of anchored rectangles, query the total number of covered cells with an arbitrary diagonal sum k. This is not itself a string lower bound because the rectangle coordinates are freely chosen, without requiring occurrence descriptors coming from an actual text.

For each column j of an r-by-c Boolean matrix, take one group with rectangles
    [0,x]×[0,C-3x+M_xj], x=0,...,r-1.
Strictly decreasing heights give one skyline column endpoint per x. Query k_i=C-2i+1 lying above every lower x endpoint; the group contributes exactly i+M_ij. Insert one dominating rectangle [0,r-1]×[0,C+2] to turn off the column, obtaining a constant diagonal count r; remove it to turn on. Initial all-off baseline cr is known. Then sum query minus inactive constants and active i-offset recovers each row integer dot product. All rectangle coordinates can lie within one dyadic masked length bucket of the class-A union construction: take a dyadic ell>=4r and C=ell+2r, use k_i∈[ell,2ell), x≤r-1<=floor(ell/3)-1 and heights<=2ell-1. The count is on integer cells, and the length mask does not alter it. All rectangles have same origin per group (indeed origin 0 globally) and nonnegative endpoints.

There are N_rect=Theta(cr) rectangles and each vector uses c insert/delete toggles and r queries. Applying rectangular OMv exactly as above, with N_rect≈r^{1+delta}, contradicts the conjecture whenever alpha(1+delta)<1 and beta(1+delta)<delta, equivalent to alpha+beta<1. In particular this generic interface cannot have subpolynomial updates with substantially sublinear query, and cannot simultaneously have polynomially sub-sqrt updates and queries. This explains why maintaining the total masked-area sum by persistent clamped profiles does not automatically maintain all diagonal counts with the same time complexity.

Unlike the abstract backend obstacle, Sections 2–4 give a genuine text reduction; their exponent tradeoff is 2alpha+beta>=1, not alpha+beta>=1. The abstract skyline instance need not come from actual dynamic synchronizing-set descriptors. No claim is made that a specific primitive PILLAR step or particular dynamic string backend is necessary for the actual lower.

## 6. Verification scope

The companion Python scripts explicitly build reference and switch texts over both the symbol alphabet and the exact binary synchronization code. They verify the marker occurs exactly once per codeword at the specified phase, compute brute counters of all length-k substring words for q=1,2,3, and compare the exact-at-threshold and at-least-threshold values across many matrices and vector assignments to both derived formulas, including misaligned binary windows and frequency duplicates. Rectangular matrices are tested separately. These are exact finite checks of the gadget, not an empirical demonstration of OMv hardness; the lower bound follows from the explicit reduction and the cited conditional theorem.

Actual completed checks at sealing:
- 54 exhaustive matrix/threshold cases (all binary matrices of orders 1 and 2 and all online vector states, q=1,2,3), 396 queries checked for both symbol and binary texts, both exact and at-least thresholds;
- total after additional random square cases: 108 matrix/threshold cases, 1,260 such queries, PASS;
- independent rectangular (5 rows, 2 columns) binary and symbol check with q=1,2,3: 15 further queries, PASS.

See length-spectrum-omv-test.py / .log, length-spectrum-omv-rect-test.py, and length-spectrum-omv-rect-quick.py / .log. The larger rectangular sweep has not been counted in these numbers at this sealing point.
