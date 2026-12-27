# Tight additive edit sensitivity of smallest suffixient sets

Research manuscript, Dec 27, 2026. This resolves the additive-sensitivity conjecture explicitly stated by Fujimaru–Navarro–Romana–Urbina (arXiv:2506.05638v7, §8). The endpoint-cover periodicity argument is a transfer of the technique in Inenaga, *Tight bounds for the sensitivity of BWT runs under a single edit*, Hexagon 2612.04353v1, §5.1 and Lemma 20; our new interface controls mixed-color longest common prefixes rather than visible inversions, and connects them to the exact suffixient measure. It does not resolve the multiplicative conjecture.

## 1. Result

For a finite string T over any ordered or unordered alphabet, define E(T) as the set of words ua such that u occurs followed by two distinct characters and ua occurs in T; the empty u is allowed. Let sre(T) count the suffix-maximal words in E(T). Let χ(T)=sre(T$), where $ is a unique new final symbol, as in the source paper (equivalently, the cardinality of the smallest suffixient set of T$). Their Corollary 1 gives sre(T)+1≤χ(T)≤sre(T)+2 for nonempty T, so an absolute bound for either measure transfers to the other up to an additive constant.

**Theorem 1.** For a single insertion, deletion, substitution, or cyclic rotation transforming T into T', with n=max(|T|,|T'|), one has
\[
|\chi(T')-\chi(T)|=O(\sqrt{n+1}).
\]
All constants are absolute, independent of alphabet. The same holds for sre. Combined with the source paper's Ω(√n) example families (Theorem 1, Lemmas 6–7), this yields tight asymptotic additive sensitivity Θ(√n) in each of these four operation classes in the original worst-case sense (the lower families are binary). No probabilistic or algorithmic assumptions appear.

## 2. Colored context interface

A colored family consists of finitely many indexed strings q_i, each finite or infinite, with a color c_i. Assume LCP(q_i,q_j) is finite whenever c_i≠c_j. Define a prefix-tree measure:
for each color a, K_a is the set of finite prefixes p that occur in at least one string of color a and at least one string of a different color. It forms a finite prefix-closed tree, or is empty. Let M count the sum of its leaf counts, treating the empty tree as zero and the root as one leaf if it is the only node.

For a finite (linear) T, take the indexed reversed contexts q_e=reverse(T[1..e−1]) colored by c_e=T[e], over e=1,...,|T|. Then p∈K_a iff reverse(p)a is a right extension of a right-maximal word; extending p corresponds to prepending to that extension. Consequently M=sre(T).

There are two key facts for arbitrary colored families:

**Lemma 2 (one path changes at most two leaves).** Inserting one indexed context with its color changes M by a value in [0,2]. Deletion is the inverse operation.

Proof. Let a be its color and q its context. For K_a, added nodes are prefixes along the one path q, and together with the old intersection they extend an existing prefix or start at the root. At most one new leaf can be created (if it merely extends an old leaf the net change is zero). All old nodes remain, so leaf count cannot decrease.

For any b≠a, newly mixed prefixes in K_b must have been supported by color b and by no other color before insertion. Along prefixes of one path, supporting old context sets are nested by inclusion. Once such a set is monochromatic, its descendants, if nonempty, are monochromatic in the very same color. Thus only one old color b can gain nodes, and all of its new nodes lie on the path q, creating at most one new leaf. All other intersections stay unchanged. The argument also covers an empty old family or no mixed roots. ∎

**Lemma 3 (cross-color LCP matrix suffices).** Suppose two families indexed by the same set have the same colors and all pairwise LCP lengths for pairs of distinct colors. Then their measures M are equal.

Proof. At integer depth d≥0, put an edge ij if c_i≠c_j and LCP(q_i,q_j)≥d. A non-isolated connected component is exactly the set of contexts sharing one length-d prefix with at least two colors. Any edge implies this equal-prefix relation, and each mixed equal-prefix group induces a connected complete multipartite graph. Thus the mixed prefixes at each depth are determined as disjoint sets of indices, including their sets of colors. Going from depth d+1 to d, every mixed component is contained in a unique mixed parent. For each color a, retain precisely nodes whose component contains color a. This is K_a with its tree parent relation (any mixed child containing a has a corresponding mixed parent containing a). All leaves and hence M are determined. The maximum distinct-color LCP is finite, so these trees have finite height. If no such pairs exist both measures are zero. ∎

This is more information than the order of context strings or their color run sequence. The next lemma transfers the periodic cover method of Inenaga's BWT sensitivity result to this stronger invariant.

## 3. Circular contexts and an edit

For a nonempty circular word S, take the infinite forward rows q_i=(S[i..] cyclically repeated) with colors c_i=S[i−1], using cyclic indices. Call M(S) the measure from §2. Distinct-color rows have finite LCP: if two periodic rows were identical then their length-|S| rotations agree and their preceding (last) characters are equal. The measure is invariant under rotating S because the indexed family is unchanged up to relabeling. Empty S has M=0.

If S=reverse(T$), with $ unique, M(S)=χ(T). Indeed, identify each position e of the original T$ with the row reading backwards from its preceding character and colored T$[e]. Its infinite context is exactly the finite reversed prefix before e followed by $ and then the remainder of a cyclic traversal. For two distinct e,e', whichever finite context ends first encounters the unique $ at the next symbol, while the other is still within the original prefix (which has no $). Their LCP therefore equals the LCP of the two finite contexts. (A pair of equal indices is not a cross-color pair.) This also works at e=1, whose finite context is empty, and at the unique sentinel e=|T|+1. Lemma 3 gives equality. The original finite contexts involve no sentinel except as a color; no extra wraparound right extensions are counted.

**Lemma 4 (common-index LCP-change endpoint cover).** Let S and S' be circular strings that differ by one character insertion, deletion, or substitution. With n=max(|S|,|S'|), one can discard O(√(n+1)) indexed rows from each, with a one-to-one correspondence among all retained rows, such that corresponding colors agree and every cross-color LCP is unchanged.

Proof. By independent rotations, let S=Cx and S'=Cy with the same unedited block C of length m and x,y either empty or one character. If m≤2 discard all rows. Otherwise index the common row positions by the length j of the suffix of C starting there; exclude the first position of C (its preceding color might differ) and the edited position if present. The remaining indices satisfy 1≤j<m. Write W=reverse(C) using zero-based half-open substring notation, and the common color of row j as W[j].

For a pair with indices j<j+s, distinct colors, and different LCP values in S and S', the first j characters of the two rows must agree, for otherwise their first mismatch occurs wholly inside C and is identical. Reversing their first j symbols gives
\[
W[0:j]=W[s:s+j],\qquad W[j]\ne W[s+j].
\]
In particular j=ℓ_s, where ℓ_s=LCP(W,W[s:]). Thus every changed cross-color pair has endpoints {ℓ_s,s+ℓ_s}, with 1≤ℓ_s<s+ℓ_s<m. We need cover these pairs, regardless of whether actual LCP changed. There is at most one such pair per offset.

Fix integer L≥1. Discard indices j<L. Every remaining pair satisfies ℓ_s≥L, so W[s:s+L]=W[0:L]. Partition all offsets s in [1,m−1] into consecutive intervals of width at most floor(L/2), where for L=1 one may use singleton intervals. There are O(m/L+1) intervals.

*Local periodic cover (Inenaga Lemma 20).* In any interval of width at most L/2, the pairs corresponding to offsets with ℓ_s≥L admit a cover of size at most three. Let U=W[0:L]. If at most one offset qualifies, choose one endpoint. Otherwise let a<b be the first/last qualifying offsets in the interval, and p the least period of U, allowing p=L. Every difference v between two qualifying offsets is a period of U by overlap, so p≤v≤L/2. The Fine–Wilf theorem implies gcd(p,v) is also a period, since L≥p+v−gcd(p,v); minimality of p gives p|v. The copies of U starting at qualifying offsets are in the same phase of a p-periodic word, and the extreme copies overlap. Let P and Q be the exclusive ends of the maximal rightward p-periodic extensions from starts 0 and a in W. The overlapping copies ensure Q≥b+L. For each qualifying s, p divides s−a, so the corresponding phase at s is the same as at a; its maximal periodic end is exactly Q. The two suffixes starting at 0,s thus match at least min(P,Q−s) characters, with equality if P≠Q−s. At that position exactly one side stops agreeing with the infinite periodic continuation or ends, while the other still agrees. If the two stopping distances are equal, this occurs for only the one offset s=Q−P; any further agreement is irrelevant to other offsets. Therefore for every qualifying s except possibly that one, one endpoint is respectively P or Q, and for the one exceptional pair we may select either endpoint if a pair exists. Out-of-range endpoints correspond to no pair of the required internal indices. This covers all local pairs with at most three indices. ∎

Apply the local cover independently to each width-L/2 interval. Discard the selected common indices on both sides. Together with the initial few exceptional rows and all j<L, this discards O(L+m/L+1) rows. Choose L=ceil(√(m+1)). Now every cross-color pair among retained indices has identical LCP; colors agree and the pairing of retained rows is exact. ∎

The local proof only needs the classical Fine–Wilf periodicity lemma; it does not rely on the stronger BWT-specific packing refinement in Inenaga §5.2. The key change is that all LCP changes, not just sign changes, force the same endpoint equation.

## 4. Finish

For one-character edits of arbitrary circular words, Lemmas 3–4 imply their retained families have equal measure M*. By Lemma 2, restoring at most k=O(√(n+1)) removed rows to either family increases its measure by an amount between 0 and 2k. Thus |M(S)-M(S')|≤2k. The same result is trivial for empty words and tiny common blocks.

For a linear edit T→T', reverse the two strings with unique endmarkers and apply this circular result to S=reverse(T$), S'=reverse(T'$); one edit remains one edit, and n grows by only one. By §3, their measures are χ(T),χ(T').

For a rotation T=xy→T'=yx, delete the unique sentinel from reverse(T$), producing reverse(T)=reverse(y)reverse(x) as a circular word. This equals reverse(T') up to a cyclic rotation, so its M is the same. Insert the sentinel at the appropriate other cut to obtain reverse(T'$). The two edits cost O(√(n+1)) in absolute measure each, and triangle inequality gives the desired bound for rotations.

The Ω(√n) lower bound in each operation's worst-case sense is the binary construction of Fujimaru et al. Lemmas 6–7 (and their Theorem 1). We thus answer their additive conjecture. For sre, use their additive-constant relation to χ, or adapt the finite context lemma directly.

## 5. What remains

The proof is not a solution of the multiplicative-sensitivity conjecture. It yields χ(T')≤χ(T)+O(√n), so constant multiplicative sensitivity follows in the regime χ(T)=Ω(√n), and asymptotic ratio 1+o(1) for χ(T)=ω(√n). The interesting sparse-suffixient regime remains open; known multiplicative bound via δ is polylogarithmic. Also the stronger BWT refinement in terms of n−r has not been transferred to χ. The colored context representation may be useful in studying these questions.

References:
- H. Fujimaru, G. Navarro, G. Romana, C. Urbina, *Smallest Suffixient Sets: Effectiveness, Resilience, and Calculation*, arXiv:2506.05638v7, July 2026, particularly §8. https://arxiv.org/abs/2506.05638
- S. Inenaga, *Tight bounds for the sensitivity of BWT runs under a single edit*, Hexagon 2612.04353v1, December 2026, §5.1 and Lemma 20. https://hexagonmath.org/2612.04353v1

## Independent small check
An independent substring-enumeration SRE reference and the colored-prefix leaf implementation agreed on all 2,046 nonempty binary words through length 10 after a unique sentinel. The endpoint cover (computed by exhaustive 3-vertex search in each short offset interval, rather than assuming the periodic proof in the checker) was validated on 20,480 one-insertion common-block cases and 126,412 retained discordant-row pairs. Separately, all binary words through length 9 yielded 9,216 checks of the one-row deletion lemma and 55,296 restricted-measure equalities and absolute bound checks across all different x,y∈{empty,0,1}, all common-block cuts. No mismatch. This is a small sanity check, not a proof of the asymptotic bound.
