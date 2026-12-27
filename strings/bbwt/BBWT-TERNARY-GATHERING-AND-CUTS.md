# Middle-Letter Gathering and Marker-Cut Structure for Ternary BBWT Reachability

## Abstract

The reachability conjecture for the bijective Burrows–Wheeler transform (BBWT), proposed by Badkobeh, Bannai, I, and Köppl, states that words of the same Parikh vector can be connected by BBWT and cyclic rotations. We prove that every ternary orbit contains a representative with the middle letter in one cyclic run, without restriction on multiplicities. A local LF-chain extension and two residual cases yield the gathering theorem. Such a run then serves as a marker separating a binary tail. Three possible alignments of that run in the LF permutation preserve its contiguity and induce exact transitions on the binary tail. We also prove a cut-connectivity lemma for a graph of single-marker insertions at adjacent ranks, using a monotone maximum argument on rotations of Lyndon-factor multisets. This graph is an abstract structural tool, not yet an orbit-preserving graph: its three fixed-column insertions arise from three different binary-tail orientations. Closing that orientation gap is the remaining step of this approach to general ternary reachability.

This note gives complete proofs of gathering, the exact tail transitions, and the abstract cut lemma. The finite experiments mentioned at the end are supplementary. We do not claim the full ternary conjecture yet.

## 1. Definitions

Let F be the bijective BWT and I=F^{-1}. A word rotation changes its cut on the cyclic word. Write x~y when a sequence of rotations, F and I transforms x into y. These generate exactly the reachability relation in the original conjecture, because rotations and F are permutations of each finite Parikh class and therefore their inverses are positive powers.

Use zero-based row positions. For a predecessor column L, its stable-rank LF permutation P sends index i to the rank of the occurrence L[i] in the stably sorted characters. LF cycles encode the primitive necklaces whose Lyndon rotations constitute the Chen–Fox–Lyndon factorization of I(L). Along each cycle, read the labels L[i] in reverse traversal order from its minimum row to obtain the Lyndon factor. Arrange factors in nonincreasing lexicographic order (equivalently, decreasing order of their minimum row ranks). The forward-symbol label of a vertex of rank i is the i-th symbol of the sorted first column, so P is the predecessor map on these text vertices.

These are standard BBWT/LF properties. Equal ω-rotation keys arise only from corresponding positions in identical primitive Lyndon factors. Stable rank LF sends equal-key copies to their predecessor equal-key copies in the same relative rank order. Thus among tied rows their greatest row rank corresponds to the earliest copy in the inverse word: the factors are written in decreasing minimum-row-rank order. We use this tie convention, which does not alter last-column characters, throughout.

Reference: Golnaz Badkobeh, Hideo Bannai, Tomohiro I, and Dominik Köppl, *Bijective BWT Based Compression Schemes*, Theory of Computing Systems 70, article 42 (2026), DOI 10.1007/s00224-025-10235-w, https://link.springer.com/article/10.1007/s00224-025-10235-w. Their Conjecture 1 asks for reachability for all alphabets; their Theorem 5 proves it for binary alphabets and permutations. Our proof uses the binary theorem as its only nontrivial prior reachability result.

## 2. Gathering the middle letter

Let the ternary alphabet be a<b<c, and its frequencies A,B,C. We assume all three frequencies are positive; otherwise the prior binary theorem applies.

**Lemma 1 (run extension by LF).** In a cyclic word, let a symbol d have L lower-letter occurrences, H higher-letter occurrences, and a particular d-run of length p less than its total frequency. Let `g_-` and `g_+` be the numbers of non-d letters separating that run from its preceding and following d-runs, respectively. If g_-≤L−1 or g_+≤H−1, the orbit contains a word with a d-run of length at least p+1.

*Proof.* Suppose g_-≤L−1. Choose a rotation with exactly L−1 non-d symbols before the designated run and with at least one preceding d in the rotated word. Such a cut is obtained by moving backward from the run through its preceding non-d gap and previous d, then until exactly L−1 non-d symbols are included. It cannot encompass the whole cyclic word, since the total non-d count is L+H and L−1 is smaller.

If r is the first row index of the designated run in this predecessor column, the first d of that run has stable rank r+1: its rank is L plus the number of preceding d symbols, whereas r additionally counts exactly L−1 preceding non-d symbols. Hence P(r+j)=r+j+1 for j=0,...,p−1. The last preceding d maps to rank r. This extends the chain to p+1 consecutive d-labeled vertices along LF. Inverse BBWT therefore has p+1 consecutive d's in a cyclic factor. Such a run can be read in the linear Lyndon word: a factor with a lower minimum starts with a different letter, so its d-run does not wrap at that start; a nontrivial Lyndon factor with minimum d cannot end in d; a d-only primitive factor is singleton. Rotate the inverse word if needed.

The other case is symmetric in indices, not alphabet order. Choose a cut with exactly L+1 non-d before the designated run (equivalently H−1 non-d after) and at least one subsequent d. Then the LF map is r+j→r+j−1 on the run, and the first subsequent d maps to r+p−1, extending it by one. ∎

**Corollary 2.** Let p be the maximum cyclic d-run length attained anywhere in an orbit. If p is less than the d frequency and L,H>0, then every representative achieving p has exactly two d-runs. In the cyclic order, the gap preceding the designated maximum run has length L and the gap following it has length H.

*Proof.* Both adjacent gaps have lengths at least L and H by Lemma 1. Their sum is at least the total non-d count L+H. Since d is not gathered, the two gaps are distinct. Their sum can equal the total only if no third run/gap exists and both inequalities are equalities. ∎

We now specialize to d=b.

**Lemma 3.** If A+C≥3 and a maximum b-run p in the orbit has p<B, then B−p≤2.

*Proof.* Put q=B−p>0. By Corollary 2 the cyclic word is of form b^p U b^q V with |V|=A, |U|=C, and U,V contain only a,c. Suppose q≥3. Choose 1≤j≤q−1 so min(j,A)+min(q−j,C)≥3, possible since max(A,C)≥2. Rotate to
\[
L=b^j V b^p U b^{q-j}.
\]
The p-block is fixed pointwise under LF because its first position and first stable b rank are both A+j. It contributes p singleton b factors to I(L).

On the remaining b-run pieces, LF shifts the first j positions forward by A and the last q−j positions backward by C, respectively. The first group's target interval ends just before the fixed p-block; the last group's target interval starts just after it. Exactly min(j,A)+min(q−j,C) edges leave the set of these q b positions to non-b positions. They cannot enter the fixed p-block. Thus the q residual b's form at least three separate runs in their LF cycles. They include no singleton factors (all their LF shifts are nonzero).

In the inverse's linear CFL concatenation, two such residual runs cannot merge across an ordinary boundary: a nontrivial Lyndon factor ending b has smaller first letter, and hence cannot precede a factor beginning b in decreasing order. A merge with the p singleton block would exceed the orbit maximum p, so is also excluded. At most one merge can occur across the cyclic wrap. Thus at least two residual runs remain, in addition to the p singleton block, giving at least three cyclic b-runs in a representative still attaining p. This contradicts Corollary 2. ∎

**Lemma 4.** The maximum b-run cannot leave exactly one b elsewhere.

*Proof.* Suppose otherwise, so q=1 and every p-block representative has the cyclic form
\[
b^p U b V,\qquad |V|=A,\quad |U|=C .
\]
Write u=VU. Two useful rotations of this full word are
\[
b V b^p U,\qquad V b^p U b.
\]
In each, LF fixes the p-block pointwise (its row indices equal its stable b ranks). Delete these p fixed vertices temporarily. The resulting LF permutations are exactly those of the lower words b u and u b: stable ranks of other vertices are merely renumbered after deleting the same p positions and ranks. Hence the inverse of the full word is obtained from I(bu) or I(ub) by adding p singleton b factors at their decreasing CFL position.

For the inverse I(bu), the input row0 emits b, so the cycle containing rank0 (a row) ends with predecessor b. Its canonical Lyndon factor is last in the inverse, ending in b. All factors before the inserted p singleton b's are pure c singletons, since no other non-a letter besides c remains outside that marked factor. The number of c singleton factors is exactly the trailing c-run length of bu, i.e. of u: a c rank is fixed in LF exactly when no smaller symbol follows its position. Thus the gap from the active b at the end of the full inverse to the p-block, measured cyclically, is the trailing c-run length of u. By Corollary 2 this length must equal A. In particular C≥A.

This necessary condition holds for every such p-block representative. If C=A, it forces u=a^A c^C. But then I(bu)=c^C a^A b (the c's are singleton factors; the remaining cycle spells a^A b). After inserting the p-block, rotating to the active b and deleting the p-block gives tail c^C a^A. That tail does not end with c^A, contrary to the same necessary condition applied to this new representative.

If C>A, instead use I(ub). The last A c occurrences immediately before the input's final b have LF shift +1. Because an earlier c exists, it feeds this chain by stable rank. Consequently the marked LF cycle contains b c^{A+1} in forward text order. No c singleton factors exist (the input ends b). If the marker factor begins b, the p singleton b's follow that factor, so the gap after the active b to the p-block is at least A+1. If the marker factor begins a, the p-block precedes all a-start factors; its cyclic preceding gap includes the b's subsequent c^{A+1} (which does not wrap over an a-start canonical boundary). Again that gap is at least A+1. Either violates the required length A. ∎

**Lemma 5.** The maximum b-run cannot leave exactly two b's elsewhere.

*Proof.* Again suppose the contrary, so every p-block representative is cyclically b^p U b² V with |V|=A,|U|=C. Rotate to b V b^p U b and invert. LF fixes the p-block. Suppressing those vertices gives the lower word W=b VU b with two b's at its first and last positions.

The two residual b outputs in W both map to non-b-labeled row positions: their targets are ranks A,A+1, both strictly between the first and last positions since A,C>0. Hence their b runs in the inverse factors are separate, each length one. Upon reinsertion of p singleton b factors, if these residual runs remain separate cyclically we get at least three b-runs, contrary to Corollary 2. They cannot merge across an ordinary non-singleton Lyndon-factor boundary, or with the p block (the latter would exceed p). Thus they must merge across the wrap from end to beginning of the full inverse.

The first inverse factor therefore begins with b and is nontrivial, with exactly one b. It is b c^r for r≥1. There is another lower factor ending b (the last factor), and all remaining factors apart from the p singleton b's start a. No singleton c appears, since the full inverse begins b (also the input W ends b). The gap before the p block from the merged residual run consists precisely of c^r. By Corollary 2 r=A. Hence
\[
I(W)=b c^A Z b,
\]
where Z starts a (the lower factors, with the final b omitted). The full inverse is cyclically
\[
b^2 c^A b^p Z .
\]

Repeat the split alignment on this new representative. The reduced input is
\[
W'=b c^A Z b .
\]
Its LF sends row0 to rank A, the first b rank, because row0 emits b. Since row0 is an a row, that b lies in an a-containing cycle. The other b rank A+1 has input letter a (the first letter of Z, immediately after the prefix b c^A), so its LF image is an a rank; this b also lies in an a-containing cycle. Thus both residual b's are in factors starting a. Their two runs cannot merge across cyclic wrap (there is no b-start factor), nor across other factor boundaries without involving the p singleton block. This contradicts the two-run consequence of Corollary 2. ∎

**Theorem 6 (middle gathering).** Every ternary orbit has a word with all B copies of b cyclically contiguous, provided A+C≥3.

This follows immediately from Lemmas 3–5. Moreover gathering is constructive in O(B) BBWT/inverse calls: start with the longest currently visible b-run p; if an adjacent gap allows Lemma 1, increase it. Otherwise the same two-run reduction applies. In each q≥3, q=1 or q=2 argument, at each intermediate word either the p singleton block has merged (progress), or it remains and the proved contradiction is a wrong adjacent gap or presence of ≥3 runs. Then Lemma 1 explicitly grows p. There are O(1) inverse/rotation calls per increase, including any backtracking to the alternate q=1 input, and at most B−p increases. The A=C=1 case is already covered by the direct unique-minimum theorem.

## 3. Binary-tail transformations that preserve a gathered b-block

Fix a full word with its b letters in a single block. Its b-front cyclic form is
\[
b^B u,
\]
where u is a binary word over a,c with A a's and C c's, m=|u|=A+C. A **tail cut** means a rotation of u; it need not yet be freely mutable within the full orbit.

For j∈{A−1,A,A+1}, split u=XY with |Y|=j. Rotate the full word to
\[
L_j=Y b^B X .
\]
Apply I, and rotate the result to b-front.

**Lemma 7.** This preserves a single cyclic b-block. The resulting binary tail, after deleting B−1 copies of b, is exactly the tail of the single-marker transformation I(Y b X), rotated to its marker b.

*Proof.* The b-block in L_j occupies positions j,...,j+B−1 and maps stably to ranks A,...,A+B−1. For j=A these positions are fixed (B singleton b factors). For j=A−1 they map i→i+1, and for j=A+1 they map i→i−1, so all B b outputs belong to one LF chain and to consecutive b positions in a Lyndon factor. Such a run does not split across a smaller canonical start; in the factor with minimum b, it starts at that minimum run, not at the end. It is cyclically contiguous.

Suppress B−1 chain vertices for the latter two cases. When j=A−1, keep the first b output position j and delete indices A,...,A+B−2, which are the internal chain vertices; the kept b's outgoing LF link bypasses them to rank A+B−1, renamed A. When j=A+1, keep the last b output position j+B−1 and delete A+1,...,A+B−1; its LF link bypasses them to rank A. The remaining stable rank mapping, after renumbering, is exactly LF of Y b X, since non-b rank blocks are retained with the corresponding offsets and their edges do not target internal chain vertices. Canonical minimum rows of retained factors keep their relative order. In the forward-shift case the marked factor contains an a row; in the backward-shift case its minimum b rank A survives if it contains no a. Thus suppressing the run also preserves the inverse's factor arrangement after deleting B−1 b copies. In the fixed singleton case the statement is immediate. ∎

We call the resulting three operations on u the **middle-marker moves**. They are full-orbit moves for any B≥1. Since all transformations are invertible at the full-word level, every edge they induce among b-contiguous words can be used in either direction.

It is convenient to describe them in reverse, starting from an arbitrary binary word w. Let W=F(w), now over binary alphabet (no b). Write W=Y X with |Y|=A. The tail u=X Y admits all three insertions of b at indices A−1,A,A+1 of W by Lemma 7. Their inverse outputs, rotated to marker-front, are useful for an abstract cut graph. **Important:** to insert b at the three positions A−1,A,A+1 of the same W, the corresponding input tails are respectively R^{A−1}(W), R^A(W), R^{A+1}(W); these three orientations are not known to be mutually reachable. For one fixed input tail u, the three alignments produce three different rotations of W. Therefore the following cut-graph edges are not claimed as full-orbit moves.

**Lemma 8 (adjacent marker insertion).** These three outputs have the same underlying cyclic binary necklace w. More precisely:

- Inserting b at index A produces inverse w with one singleton b factor inserted between its leading singleton c factors and its a-start factors. Its marker-front tail therefore begins at the first a of w, after any leading c's.
- Inserting b at A−1 instead attaches the marker at the vertex corresponding to the largest a row of F(w). If this position is internal (not the canonical first position) in its Lyndon factor, erasing b after rotating to marker-front gives exactly the cyclic cut at that position in w. If the selected position is the canonical first position, it is a factor with only one a, and the resulting cut is immediately after that entire factor.
- Inserting b at A+1 instead attaches the marker at the smallest c row. If that selected position belongs to a nontrivial Lyndon factor containing a, the resulting cut is exactly at that position in w. If it belongs to a singleton c factor, all c factors are singleton, and the resulting binary word is still a cyclic rotation of the original.

*Proof.* For the middle insertion, LF of W is enlarged with a new fixed point A (the marker), and old ranks are shifted by one above it. Swapping the two adjacent output symbols at A−1,A composes this stable LF on the right with the index transposition. This joins the marker cycle to the old cycle of row A−1, inserting b immediately before that text vertex in the cyclic factor. All other LF cycles unchanged. The new marked factor contains a, so its minimum row is unchanged, and so is its relative order against other factors. This last claim is exact even with equal old factors: the enlarged stable LF order is the row rank order, and the minimum rows of cycles have not changed. Largest tied a-row uses greatest row rank among identical rotations, which belongs to the earliest factor copy in the original decreasing CFL arrangement (the stable copy convention in Section 1). Thus only a marker position is added to the original arrangement. If inserted before canonical start, the factor still starts at that minimum row and marker is appended after its last symbol. Its first a was the largest a row among all, so since a canonical row is lex minimum within its primitive necklace, the factor cannot contain two distinct a positions. It has form a c^r. The same adjacency-transposition argument applies at A,A+1, joining the smallest c row. If its factor starts a, canonical start and factor ordering again unchanged. If its factor is singleton c, every c row is singleton (nontrivial c-start omega keys containing a are <c∞). Joining b and c gives bc, located after the remaining c singletons and before a singleton factors; erasing marker from marker-front yields a rotation of c^C a^A. ∎

The following is the main connectivity argument.

## 4. All binary-tail cyclic cuts are connected

**Theorem 9 (abstract cut connectivity).** For a fixed binary necklace w, create an abstract graph on its cyclic cuts. For every rotation w' of w, insert a single b at A−1,A,A+1 in F(w'), invert, rotate marker-front, and erase b; by Lemma 8 the three outputs are cuts of w. Join them by abstract graph edges. This graph is connected. Its edges are structural relations between the three insertion outputs, not automatically reachability moves in the expanded b-block class.

First consider any cyclic cut at a letter c. Choose the linear representative w whose first position is immediately after this c, so w ends with c. Its last Lyndon factor is nontrivial and contains a: otherwise a singleton c factor at the end would contradict decreasing factor order and the presence of a. The last c of that last factor is the smallest c-start row in its entire factor multiset. Indeed a c-row followed by a is smaller than any c-row followed by c. Among c→a rows, order is decided by their successor a-rows' omega keys. The canonical a-start of the least factor is the smallest a-row, and its predecessor is this last c. In case of identical factors, the smallest row rank corresponds to the last physical copy, so the selected position is exactly the last letter of w. By Lemma 8, the A+1 insertion gives the cut at that last c; the A insertion gives the cut at the first a of w, after any leading singleton c's. Thus every c cut connects to an a cut (specifically, the next a after it cyclically).

It remains to connect all a cuts. Encode the fixed binary necklace into a circular sequence q of A integer tokens, one token at each a position, recording how many c's follow that a before the next a. The code φ(r)=a c^r maps any linear token rotation to the binary rotation starting at its corresponding a. Token values may be zero. The CFL factors correspond exactly under φ: compare two finite or periodic token sequences at their first different value; the shorter c-run gives the smaller binary key. Prefix relations are also preserved. Primitive Lyndon factors are preserved, since all a-start rotations correspond to token rotations and all c-start rotations are larger; any period of the encoded factor would decode to a token period.

For a cut t at a token (thus at an a), let K_i(t) be the periodic token-key of position i in the CFL factorization of that token rotation. Its largest key corresponds to the largest a-row of the binary factorization. To break ties, prioritize the earliest physical occurrence after the cut. Equivalently, assign score
\[
\mathcal K_i(t)=(K_i(t),-\operatorname{dist}_t(i)),
\]
ordered lexicographically, where dist is the forward cyclic distance in tokens from cut t to position i. Scores at one cut are distinct. The largest score is exactly the largest a-row selection of Lemma 8: equal omega keys occur at corresponding offsets of identical factor copies and their greatest LF row rank belongs to the earliest physical copy.

We need two elementary lemmas about these scores.

**Lemma 10 (retained-key monotonicity).** In any word, deleting its first letter cannot decrease the omega-key of any retained position in its CFL decomposition. Appending a letter likewise cannot decrease any old position's omega-key. Consequently, when the cyclic cut advances one token, all scores except the score of the moved token are nondecreasing.

*Proof.* Deletion affects only the first Lyndon factor f. If f is singleton, no retained position changes. Otherwise its proper suffix has decreasing Lyndon factors g₁,...,g_s, each greater than f (the smallest proper suffix of f is greater than f; the smallest CFL factor of its suffix is such a suffix). All other old factors stay unchanged.

For a retained position in g_j, its old key, after the initial suffix shared by old and new keys, continues with g_{j+1}...g_s f^ω. Its new key continues with g_j^ω. All g_{j+1},...,g_s and f have omega keys ≤g_j^ω, since finite and omega order agree for Lyndon words. For any finite nonempty token word h and infinite key T, h^ω≤T implies hT≤T: if distinct, compare T with h^ω at their first differing symbol (equivalently shift by one copy of h and compare again). Thus by repeatedly prepending factors, g_{j+1}...g_s f^ω≤g_j^ω. Deletion cannot decrease that key.

On appending one token, standard CFL updating merges a suffix of old Lyndon factors f_i,...,f_k with the appended token into a new Lyndon factor g, leaving the others unchanged. If no old factor merges, the result is immediate. Otherwise g strictly extends f_i, so as a finite Lyndon word g>f_i≥f_j for each merged old factor; hence g^ω>f_j^ω. For an old position lying in merged f_j, the continuation of its new key after the common suffix of f_j is a cyclic rotation of g^ω (at the next factor boundary), so it is ≥g^ω, whereas its old continuation is f_j^ω. Thus its key increases.

A cyclic cut advance deletes its first token and appends it. Every retained position benefits from these two monotonicity statements, and its negative cyclic distance also increases by one. ∎

**Lemma 11 (cyclic maximum graph).** Suppose N positions occur on a circle, and for each cut t every position i has a score in a common totally ordered set, distinct at a given cut. When the cut advances, scores of all retained positions (all except the moved position t) are nondecreasing. Let i(t) select the maximum at cut t. Form an undirected graph with edge t~i(t) if i(t)≠t, and edge t~t+1 otherwise. This graph is connected.

*Proof.* If not, find among all cuts t at a boundary between distinct connected components of successive positions t,t+1 one at which the selected score is greatest. Its selected position i belongs to the current component and is not t, since a self-selection joins t to t+1. Let t₂ be the last cut of the following monochromatic component interval (the component of t+1), before another boundary. Position i belongs to the preceding component, so it cannot reset during any advance from t to t₂. Its score at t₂ is at least its score at t. The selected position at t₂ belongs to the following component, hence is distinct from i and strictly beats i's score there. This makes the boundary t₂ have strictly larger selected score than t, contradiction. ∎

We now show that all Lemma 11 edges occur in the abstract cut graph. At a cut t use W=F(w), where w is the associated binary rotation starting a. Lemma 8's middle insertion returns exactly cut t (no leading singleton c's). The A−1 insertion at the largest a-row selects i(t). If the selected a position is internal in its factor, it yields the edge t~i(t).

Otherwise the selected position is the canonical start of its factor; by Lemma 8 it is a singleton macro factor. Let Q be the globally largest token value in the circular macro word. Since its omega-key is the largest key over all factor rotations, the singleton token must have value Q. Its key is Q∞, the greatest possible key. For every token position j with value Q, cutting at j gives a first singleton factor Q: a Lyndon word beginning a globally maximal token must be singleton, as no lexicographically larger continuation can compensate for a smaller token and a word of all Q's is primitive only when singleton. The first position j also attains the largest score (Q∞ and earliest distance). Thus the A−1 insertion from cut j yields precisely cut j+1. In particular, for the selected singleton i(t), the A−1 insertion yields i(t)+1, and we already have i(t)~i(t)+1. This gives the desired t~i(t), or directly t~t+1 when i(t)=t. The hypotheses of Lemma 11 hold by Lemma 10, so all a cuts are connected, and all c cuts connect to them as shown at the beginning. This proves Theorem 9. ∎

## 5. Exact residual problem

Theorem 6 and Lemma 7 reduce full ternary reachability (for A,C>0) to connectivity of a graph on binary tails, with vertices u in the fixed binary Parikh class and three undirected edges from u to
\[
\operatorname{tail}\bigl(I(u[m-j:]\,b\,u[:m-j])\bigr),\qquad j\in\{A-1,A,A+1\},
\]
where tail means rotate the unique marker b to front, then erase it. If this graph is connected, all full ternary orbits meet a gathered middle block, all such block states connect, and in particular all contain the sorted full word.

We checked connectivity of this exact graph for all binary tail counts through length 23 (the j=A and A+1 moves alone suffice in these experiments). Thus, combined with the gathering theorem, every ternary Parikh class with A+C≤23 is certified by this finite exhaustive calculation for arbitrary B; in particular every ternary word of total length at most 24. The largest check had 8,388,608 states. A direct reference agreed with the bitwise LF implementation on 20,000 random cases. This is strong finite evidence, but no general proof is supplied here.

The abstract cut lemma of Section 4 does not by itself prove this connectivity. It guarantees that all cyclic cuts of a fixed binary necklace are connected *if the outputs of the three adjacent insertions into each fixed W are joined*. Lemma 7 provides those insertions from R^{A−1}(W),R^A(W),R^{A+1}(W), distinct input orientations whose reachability is precisely what remains to be established. Treating them as the same input would be circular. This alignment distinction is the principal unresolved point.


**Theorem 12 (two smallest-letter occurrences).** Every ternary Parikh class with A=2 is reachable, for all B,C. (This theorem uses the actual aligned graph of Lemma 7, so it does not require the missing fixed-W alignment.)

Proof. If C=1 the separate direct theorem applies. Otherwise C≥2. By middle gathering, it suffices to connect b-front binary tails with exactly two a's. The j=A=2 middle-marker move T0 rotates the tail two positions right, applies binary inverse BBWT, and moves its leading c singleton factors to the end of the tail (the newly added singleton b block sits between those c factors and all a-containing factors). Every resulting tail starts a. Such tails have form u=a c^j a c^k, j+k=C. If k≥2, its two-position right rotation is c² a c^j a c^{k−2}. The LF permutation fixes the last k−2 c rows, and on the remaining rows it has cycle 0→2→0 (factor ac) and cycle 1→3→4→...→j+3→1 (factor ac^{j+1}). Thus inverse is c^{k−2} a c^{j+1} a c, and T0 yields a c^{j+1} a c^{k−1}. If k=1, the inverse of a c a c^{C−1} is c^{C−1} a c a, and T0 returns a c a c^{C−1}. If k=0, the inverse of c a a c^{C−1} is c^{C−1} a² c, yielding sorted a² c^C. Therefore all a-start tails lie in one component: j=1,...,C−1 form a single cycle, j=0 enters it, j=C enters j=0. (When C=2 the cycle has one vertex.) All other orientations map to an a-start tail. Binary tail connectivity via actual T0 is proved for A=2, so the gathered b-block states all connect to b^B c^C a², completing reachability. ∎


**Theorem 13 (two largest-letter occurrences).** Every ternary Parikh class with C=2 is reachable, for all A,B.

Proof. A=1 already follows from the unique-minimum theorem; suppose A≥2. Use the actual aligned middle-marker moves from Lemma 7. As before T0 maps every orientation to an a-start tail, now of the form u=a^p c a^q c a^r with p≥1, q,r≥0, p+q+r=A. Define K(u) as F(u) rotated two positions right. Since u begins a and a-start inverse factorization has no leading c singleton factors, T0(K(u))=u. Thus u~K(u) via an actual T0 edge.

For q≥1, the explicit binary transform is
\[
F(u)=a^r c a^g c a^h,\quad
(g,h)=\begin{cases}
(p-q-1,2q+1)&p>q,\\
(q-p,2p)&p\le q .
\end{cases}
\]
If p>q the core a^p c a^q c is Lyndon; a rows rank by remaining initial a-run length, and equal lengths in the two runs favor the shorter subsequent c-to-a gap continuation (the trailing run's rows sort first for equal length). This gives the two c predecessors with p−q−1 a's in between; the remaining outputs are a's. If p≤q, the two factors a^p c and a^q c are in decreasing order, and the same row count gives q−p a's in between the c predecessors. Trailing a^r are singleton factors, emitting the initial a^r. For q=0, the single core a^p c² gives F(u)=a^r c a^{p−1} c a.

Consider q≥1. Since h≥2,
\[
K(u)=a^{r+2} c a^g c a^{h-2}.
\]
For the actual j=A+1 middle-marker move T_+, rotate K(u) left by one (tail length A+2), insert b just before its last symbol, and invert the resulting unique-marker column
\[
a^{r+1} c a^g c a^{h-2} b a .
\]
Strip initial fixed a^{r+1} rows. The remaining predecessor column Z=c a^g c a^{h−2} b a has positions 0,...,g+h+1. Its LF maps:
0→g+h; i→i−1 for 1≤i≤g; g+1→g+h+1; i→i−2 for g+2≤i≤g+h−1; g+h→g+h−1; g+h+1→g+h−2.
If p>q, h=2q+1 is odd. The cycle from row0 through b and the even-offset second a-group and first a-group gives factor a^{q+g} b c, and the other cycle gives a^q c. In decreasing order they are a^q c, a^{q+g} b c (the latter is smaller since g≥0 and b<c). Since q+g=p−1, appending the stripped singleton factors and rotating to marker-front yields tail c a^{r+q+1} c a^{p−1}.
If p≤q, h=2p is even. Both c rows and both a groups belong to one cycle, yielding the Lyndon word a^{p+g} c a^{p−1} b c = a^q c a^{p−1} b c. Rotating the full inverse with its trailing a^{r+1} singleton factors gives the same tail.

When q=0, K(u)=c a^{r+1} c a^{p−1}. The j=A+1 inverse column is a^{r+1} c a^{p−1} b c; after a^{r+1} fixed rows, its LF yields c singleton and factor a^{p−1} b c. Hence in this case too the tail is c a^{r+q+1} c a^{p−1}. The formula also covers p=1 (factor starts b, with the a exponent zero).

Therefore every a-start u with a given p connects to **the same** c-start state c a^{A-p+1} c a^{p−1}, regardless of q and r. All states with p fixed belong to one component. Taking p=1 and letting q range over 1,...,A−1 (r=A−1−q), the transform K(u) has leading a-run r+2=A−q+1, covering each p'=2,...,A. Since these K(u) are also a-start states, all p classes connect to p=1. This connects every a-start tail, and T0 connects every other orientation to an a-start tail. The full gathered-b representation consequently reaches the sorted ternary word. ∎

## 6. Scope

The middle gathering theorem applies to A,C>0 with A+C≥3. The omitted A=C=1 case is already covered by the direct unique-minimum theorem in the separate manuscript (or the one-c proof), so middle gathering in fact holds throughout ternary alphabets. Other established reachability regimes (unique minimum, unique maximum, at most two middle symbols, and minimum/maximum modular padding lifts) are in the companion manuscript.

The finite tests of the cut-only graph agree with Lemmas 8–11 on all binary necklaces through length 14, and exact largest-row cut selection with the stated stable tie convention on 131,054 binary words through length 17. No exhaustive tests are used as proofs of the gathering or abstract-cut theorems.

## Appendix: reproducible checker for the actual aligned graph

This checks the actual T_A,T_{A+1} graph, not the fixed-W abstract graph. Tail bits low to high represent a/c positions; LF cycles are decoded in decreasing minimum-row order, then the unique b position is moved to front and erased. The output excess count vanishes iff there is exactly one component per tail Parikh class. For n=18,19,20,21,22,23 excess count zero, measured times 1.7s,3.5s,7.3s,14.2s,30.7s,63.3s. No use of the large-B full words is required because the lift is exact.

```js
function check(n){let N=1<<n,W=n+1,lim=N-1,P=new Int32Array(N);for(let i=0;i<N;i++)P[i]=i;function f(x){while(P[x]!=x)x=P[x]=P[P[x]];return x}let lf=new Uint8Array(W),lab=new Uint8Array(W),start=Date.now();for(let mask=0;mask<N;mask++){let C=0,y=mask;while(y){y&=y-1;C++}let A=n-C;for(let j=A;j<=Math.min(A+1,n);j++){let raw=((mask<<j)|(mask>>>(n-j)))&lim,r0=0,r2=A+1;for(let i=0;i<W;i++){if(i==j){lab[i]=1;lf[i]=A}else{let b=raw&1;raw>>>=1;lab[i]=b*2;lf[i]=b?r2++:r0++}}let vis=0,ans=0,mark=-1;for(let i=0;i<W;i++){if((vis>>i)&1)continue;let p=i,g=0,len=0,lm=-1;do{vis|=1<<p;if(lab[p]==1)lm=len;else{g=(g<<1)|(lab[p]>>>1);len++}p=lf[p]}while(p!=i);ans=(ans<<len)|g;if(lm>=0)mark=len-lm;else if(mark>=0)mark+=len}let z=((ans>>>mark)|(ans<<(n-mark)))&lim;P[f(mask)]=f(z)}}let count=0;for(let i=0;i<N;i++)if(P[i]==i)count++;return [n,count-(n+1),Date.now()-start]}
for (let n=1;n<=23;n++) console.log(check(n));
```

## Appendix: arbitrary-alphabet gathering extension

The run-extension and maximal-run reduction (Lemmas 1–2) hold over any ordered alphabet. The proof of Lemma 3 uses only the counts of letters below and above d, so if L,H>0 and L+H≥3 it gives at most two residual copies. The q=2 elimination also generalizes verbatim: after splitting the two residual copies, their inverse runs must merge across wrap, forcing a first factor dV with |V|=L all letters >d and a last factor ending d. All other factors start lower, so I(dVU d)=d V Z d with Z beginning a lower letter. In the next reduced input d V Z d, row0 emits d and row L+1 emits a lower letter. The first d-rank L is in the row0 lower cycle, and the other d-rank L+1 itself maps to a lower rank. Both residual d's thus belong to lower-start factors, precluding wrap merge. Hence every intermediate symbol can be gathered up to at most one residual copy (the L+H=2 case is already the ternary two-unique-extremes case).

For q=1 with arbitrary alphabet, write d^p U d V and u=VU as before. In I(d u), active d ends the least factor, so every factor before the p singleton block consists solely of higher letters. The sum of lengths of these pure-higher factors (the vertices in pure-higher LF cycles of d u) must equal L. This is impossible when H<L. After rotating the active d to front and erasing the p frame, the new tail begins with exactly L higher letters (the pure-higher factor prefix). In its new input d u', those L higher-labeled positions have row indices 1,...,L, which are lower/d ranks and cannot belong to purely higher cycles. At most H−L higher positions remain eligible for such cycles. Applying the same invariant yields H−L≥L. Thus a residual-copy obstruction requires H≥2L; if H<2L, the symbol gathers completely. The stronger ternary q=1 proof eliminates all H because pure-higher cycles are then singleton maximum letters. For an arbitrary higher alphabet, multiple pure-higher factors can be nontrivial; the final argument does not yet extend.

These are structural gathering results, not arbitrary-alphabet reachability.
