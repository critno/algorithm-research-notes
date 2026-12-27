# Reachability under the Bijective Burrows–Wheeler Transform with a Unique Minimum Letter

## Abstract

Badkobeh, Bannai, I, and Köppl conjecture that every two words with the same Parikh vector are connected by cyclic rotations and the bijective Burrows–Wheeler transform (BBWT). Their conjecture is known for binary alphabets and for words with all symbols distinct. We prove it for all ternary Parikh vectors in which the smallest letter occurs exactly once. Our proof is constructive: every word of this type can be transformed to its sorted rearrangement by a number of rotations and BBWT/inverse-BBWT calls linear in the word length. The key operation rotates a BWT predecessor column through a block of repeated letters and then inverts it. A stable-rank permutation calculation keeps a sorted prefix intact while ruling out singleton factors that could otherwise obstruct prefix extension. More generally, when the minimum letter is unique, an orbit minimum over any alphabet contains the entire second-smallest letter class immediately after it. We also prove modular multiplicity-lifting identities for both extreme letters; these transfer any established Parikh-class reachability to infinitely many classes. Additional exact ternary cases with two middle letters or one maximum letter follow.

## 1. Notation and prior result

Let F denote BBWT and I its inverse. A rotation moves a prefix to the end, including the empty prefix. We write x~y when they lie in the same orbit under F, I and rotations. Since all these operations are permutations of each finite Parikh class, this is equivalent to using only F and forward rotations, although counting inverse calls is a more informative algorithmic model than replacing each by an unknown number of forward calls.

The lexicographically least word of a Parikh class is its sorted rearrangement. An orbit minimum is the least word in its orbit; hence it is also the least cyclic rotation of itself.

The Chen–Fox–Lyndon factorization writes a word as a nonincreasing sequence of Lyndon factors. BBWT is the last-column transform of the multiset of their cyclic rotations, sorted by lexicographic order of their infinite periodic repetitions (ω-order). For a column L, its LF permutation P sends each zero-based position i to the stable rank of the occurrence L[i] among all characters of L. LF cycles correspond to the Lyndon factors of I(L). Starting each cycle at its smallest row rank and following P reads its Lyndon factor backwards; placing these factors in decreasing Lyndon order gives I(L).

Reference: Golnaz Badkobeh, Hideo Bannai, Tomohiro I, and Dominik Köppl, *Bijective BWT Based Compression Schemes*, Theory of Computing Systems 70, article 42 (2026), DOI 10.1007/s00224-025-10235-w, https://link.springer.com/article/10.1007/s00224-025-10235-w. See Conjecture 1, Lemma 4, and Theorem 5.

We use the prefix-chain argument in that paper's Lemma 4 in the following form. Suppose x is a least cyclic rotation and its sorted prefix has length j. Let y be its sorted rearrangement. If x is nonsorted and the last symbol of x is greater than x[j] (one-based indexing), rotate x one position right and invert. On the predecessor column thus obtained, the first j symbols after the moved last symbol are the sorted-prefix symbols, and LF maps positions 1 through j to their predecessor indices 0 through j−1 (zero-based). The next inverse-LF position has predecessor label y[j+1]. Thus the resulting cyclic factor contains x[1..j] followed by y[j+1]; this is an improved sorted prefix. A rotation makes the full word start with that prefix whenever its smallest symbol is present in it. In particular, an orbit minimum contains all copies of the global minimum letter in its initial block: otherwise its sorted prefix ends in that letter, and its last symbol differs from, hence is greater than, the minimum.

For a ternary alphabet a<b<c, an unsorted orbit minimum therefore has initial block a^A b^p with 1≤p<B (where A and B are the respective frequencies), and must end in b. Indeed if p=0 or the last symbol is c, the prefix-chain operation improves it; if p=B and the prefix cannot increase by a further c, the word is already sorted.

## 2. A unique smallest letter

**Theorem 1.** If a ternary Parikh vector has A=1, its reachability graph is connected. More generally, for any alphabet with a unique minimum letter a, if b is the second-smallest letter, every orbit minimum has prefix a b^B, containing all b occurrences.

*Proof.* Let x=a u start with a b^p and end with b^q, with p,q≥1 and p<B. These are the only conditions that can obstruct direct extension of a b^p by the prefix-chain operation. There is at least one letter greater than b. Put N=|x|, and let H=N−1−B count these higher letters.

Since a is unique, x has exactly one Lyndon factor. Write L=F(x), and let P be its LF permutation, a single cycle. We label original text vertices by their corresponding row indices.

Original rank0 is the unique a; ranks1 through B are b vertices; the remaining ranks are higher-letter vertices. The trailing b-run of length q provides precisely the q least b-start rotations (ranks1 through q): each reaches a before any competing b-start rotation, and among these suffixes a shorter remaining b-run comes first. Consequently L starts with q b's: the a-row and all but the last of these q rows have predecessor b.

Set k=min(q,H). Rotate L left by k, obtaining L'. Every moved entry is b. Let σ be cyclic increment on the N indices, and C_b the cyclic increment restricted to [1,B]. The new LF permutation is
\[
P'=C_b^{-k}P\sigma^k.
\]
Indeed rotation left by k maps new positions to old positions by σ^k, and the stable rank numbering of b occurrences rotates backward k steps inside the b block, while all other rank blocks retain their numbering.

Conjugating P' by σ^k yields MP, with M=σ^k C_b^{-k}. Under this change of coordinates, the new marker a is old vertex k. The new b vertices are precisely old indices k+1 through B+k (no wrap, since k≤H). The old b vertices k+1 through B are M-fixed; the others were higher-letter vertices B+1 through B+k, and M^{-1}(B+j)=j for 1≤j≤k. Also M(0)=k.

View P as the old predecessor mapping on text vertices. Under MP the new successor of M(i) is the old successor of i, because (MP)^{-1}=P^{-1}M^{-1}. In particular the new marker's successor is the old successor of the old marker rank0. The p initial b vertices of x all have ranks greater than q (they are not in the trailing run). Hence they are M-fixed, remain b vertices, and follow the new marker in their original order. The marked cycle of L' therefore begins with a b^p. If the next vertex of x has rank at most B+k, it is now a b vertex too, and its prefix already extends to a b^{p+1}. This always occurs when k=H.

Otherwise k<H; in particular k=q. We claim that I(L') has no singleton b factor. Such a factor would be a fixed point of MP on the new b ranks. For an old b rank i>k, since M fixes i, this would imply P(i)=i, contrary to the original single cycle. For a new b rank B+j, 1≤j≤k, it would imply P(B+j)=j. The latter says that a trailing b-run vertex preceded a higher-letter vertex in the original text, impossible since every such b precedes either another b or the marker a.

If the marked cycle is the only cycle in L', its last letter is greater than b. Indeed its predecessor of the marker is P'(0) in new coordinates, or M P(k) in old coordinates. The predecessor of rank k=q in the original word is the higher symbol immediately before the trailing b-run; its rank is outside the b block, hence D(C_b) corrections do not touch it. After the coordinate shift back, its rank is still that higher-letter rank. If there are other cycles, every nonmarker Lyndon factor ends in a letter greater than b: a non-singleton Lyndon factor over letters ≥b that contains b must end strictly above b, and singleton b factors are absent. Factors containing no b consist only of greater letters. Therefore rotating I(L') to marker-front gives y beginning a b^{p'} with p'≥p; if p'=p, it ends with a letter greater than b.

If p'>p, we have already found an improvement over x. Otherwise right-rotate y and invert once. The sorted prefix a b^p maps along the LF chain to its preceding ranks, and the next inverse-LF character is b, since p<B. Rotating the resulting word to marker-front gives prefix a b^{p+1}, strictly smaller than x. Contradiction.

Thus any orbit minimum with unique a contains the entire b class in its prefix. In the ternary case the remaining letters are all c, so this minimum is the sorted word. ∎

The constructive argument does not require choosing a lex-min in advance. Rotate the unique a to front. Whenever the b prefix is incomplete, apply the direct predecessor-chain operation if the last symbol is higher than the prefix end (including the case of zero leading b's); otherwise apply the above three-call recipe. Each stage increases the leading b count. Thus the total number of BBWT or inverse calls is O(B), plus O(B) arbitrary cyclic rotations. Using any standard exact BBWT construction/inversion implementation gives a polynomial-time constructive reachability algorithm in this regime.

## 3. Modular lifts for extreme letters

**Theorem 2.** Let a be the smallest letter and let w contain m non-a letters, with any number of a's. For k≥0 define ψ_k(a)=a and ψ_k(x)=a^k x for x≠a. Then
\[
F(\psi_k(w))=F(w)a^{km}.
\]
Symmetrically, with largest letter c and m non-c occurrences, define χ_k(c)=c and χ_k(x)=x c^k for x≠c. Then
\[
F(\chi_k(w))=c^{km}F(w).
\]

*Proof.* For ψ_k, every nontrivial Lyndon factor ends in a non-a letter. Its a-runs preceding non-a letters each extend by k; singleton a factors remain. Map every original rotation row to the encoded row at the start of its corresponding letter image. A remaining a-run of length r becomes r+k, so key comparisons are preserved; ties are resolved by the same next non-a letter and subsequent continuation. Rows of singleton a factors remain a∞ and sort first. A non-singleton encoded factor cannot have a proper period, since any such period permutes non-a positions and decodes, upon deleting k a's before each non-a, to a proper period of the original factor. Thus the encoding preserves Lyndon canonical orientation and decreasing factor order; the transformed factors are exactly the new CFL factorization. All mapped non-singleton rows start with at least k a's and emit their original predecessor. Other rows (a residual run length<k or a non-a start) come later and all emit a. There are exactly km of them.

For χ_k, every cyclic c-run between non-c letters extends by k. Map an original non-c-start row to the c-start row of remaining c-run exactly k immediately before its original letter position. Map an original c-start row of remaining length r>0 to length k+r. The mapped rows are sorted in their original order: remaining c-run comparisons are increasing because the next symbol is smaller than c; after subtracting k, equal-run comparisons are unchanged. The predecessor outputs are preserved. The m actual non-c-start rows emit c and come before the c-start rows; c-start rows of remaining length<k emit c and precede the mapped rows. These give exactly km additional c's. Pure c singleton factors remain, and preservation of primitive Lyndon factors/order follows by the same decode-and-compare argument. ∎

**Corollary.** If a Parikh class with extreme letter multiplicity E' is reachable, then the class obtained by increasing that multiplicity to E'+km, with all other frequencies fixed and m their sum, is reachable.

*Proof.* Let S(w)=a^{km}w up to cyclic rotation in the minimum case. Ordinary BBWT moves lift to S because the extra letters can be appended as singleton factors: F(w a^{km})=a^{km}F(w). By Theorem 2, S(F(w)) is cyclically equivalent to F(ψ_k(w)). Since ψ_k is a morphism, rotating w gives an encoded cyclic rotation, so S(F(w))~S(F(R^i w)). Combining with the ordinary F/inverse lifts gives S(w)~S(R^i w) for any rotation. Thus all lower-class paths lift. Any orbit minimum in the larger class gathers all a's into a single prefix by the prior lemma, hence has the form S(w) and lies in the lift of the reachable class.
For maximum padding, the extra c's are prepended as singleton factors (largest letters) and the same argument applies to the frame c^{km}w. Every orbit contains a word with its maximum copies contiguous by the following dual gathering argument. Choose a maximal cyclic c-run c^p in the orbit. If p<C, rotate the word to start c^p z (z<c), then rotate this prefix of length p+1 to the end. The last p c occurrences in the predecessor column map along LF one position to the right; an earlier c occurrence maps to the first chain position, since p is not the total c count. Inverting gives a run c^{p+1}, a contradiction. Thus the frame covers at least one state of every larger-class orbit and the maximum corollary holds as well. ∎

For the minimum case, Theorem 1 gives full reachability for A congruent 1 modulo B+C, and the known binary theorem gives the case A divisible by B+C. The unique-max and B=2 results below furnish additional base classes.

## 4. Two direct ternary base classes

**Theorem 3.** Every ternary Parikh class with B≤2 is reachable, with arbitrary A,C. Also every such class with C=1 is reachable, irrespective of A,B.

When B=2 a bad orbit minimum must equal x=a^A b c^C b. If C=2h+1 odd, F(x)=b a^{A−1} c a c^{2h} b. Rotate once left and invert; initial a^{A−1} are singleton cycles, and remaining L=c a c^{2h} b b has LF cycle
0→3→5→...→2h+3→2→4→...→2h+2→1→0.
Reading backwards yields a b c^h b c^{h+1}; gather marker copies by rotation, obtaining a smaller word. If C=2h even, first rotate x left once, invert a^{A−1} b c^{2h} b a, and strip singleton a cycles. Remaining LF has cycle 0→1→3→...→2h+1→2→4→...→2h+2→0, yielding a c^h b c^h b. The full inverse is a c^h b c^h b a^{A−1}. Rotate left once then F; CFL factors c^h,bc^h,b,a^A give a^A b c^h b c^h, smaller. B=1 follows from the prior lemma.

When C=1, a bad orbit minimum is x=a^A b^p c b^q with p,q≥1. Its transform is b a^{A−1} b^{q−1} c a b^p. The trailing b-run rows precede leading ones, since they eventually reach a instead of c. Rotating once left and inverting leaves A−1 singleton a's and one LF cycle on b^{q−1} c a b^{p+1}, namely q→0→1→...→q−1→B+1→B→...→q+1→q. This yields a b^{p+1} c b^{q−1}. After gathering a's, this is smaller than x. ∎

## 5. Computational marker reduction

For any v containing a unique smallest marker a, define S_A(v)=a^{A−1}v. The following graph on such v lifts for every A:
(i) v~F(v);
(ii) v~R(v) if v begins a;
(iii) v~R(v) if I(v) begins a.
For (iii), write v=F(a u)=zB. Increasing the unique initial a-run of a u to A inserts a^{A−1} after the first predecessor z, so F(a^A u)=z a^{A−1} B. This is cyclically S_A(R(v)). Meanwhile F(a u a^{A−1})=S_A(v), and the inputs are cyclic shifts. The other two moves are immediate.

Exhaustive verification using stable LF cycles and union-find found that, for every binary tail count with total length m≤20, all graph states starting a belong to one component. This certifies the original ternary conjecture for any minimum multiplicity A in these fixed tail classes, including every ternary word of length≤21. At m=20 the graph check has 22,020,096 vertices. This is a finite computational extension, not the general theorem. The restricted graph may contain disconnected components having no marker-front states, so connectivity should not be asserted for all its vertices.

## 6. Limitations and next problem

The general ternary case with all multiplicities unrestricted is open in this work. In the unique-minimum argument, rotating the BWT column can split off nonmarker Lyndon factors. With a unique marker, rotating the inverse back to marker-front keeps its improved prefix and attaches all other factors harmlessly; when the minimum has many copies, extra singleton marker copies may no longer be adjacent to the distinguished factor. A uniform method to overcome this splice/attachment obstruction would extend the theorem to arbitrary minimum multiplicity. Alternatively, a general proof that all marker-front states are connected in the restricted graph of Section 5 would solve this case directly.
