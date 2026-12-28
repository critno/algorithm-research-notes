# Tight multiplicative sensitivity of terminated CDAWGs under one-character edits

**Theorem.** Let T be any string ending in a unique immutable terminator $, and let T' be obtained by inserting, deleting, or replacing one ordinary character. Write e(T) for the number of edges (right-extension transitions) of CDAWG(T). Then

    e(T') <= 4 e(T) + 7.

The additive constant is absolute, independent of alphabet size. The factor four is asymptotically tight already over a binary alphabet before the terminator: see the lower bound below. This closes the terminated-string sensitivity gap [4,5] for the maximum over all three kinds of one-character edits.

The baseline charging framework is R. Hamai, H. Fujimaru, S. Inenaga, *Constant Multiplicative Sensitivity on the CDAWGs*, CPM 2026, DOI 10.4230/LIPIcs.CPM.2026.8. Its terminated upper bound is 5e+4 (Lemma 26). We retain its N2/Q accounting, but replace the N1/N3A mapping by a suffix **excluding** the changed letter and combine it with the N3B mapping. The latter combination is the new argument.

## 1. Definitions, normalization and elementary facts

Use zero-based half-open intervals. Express an edit as T=P A Q, T'=P B Q, where A,B are empty or single-character words, at least one is nonempty, and A!=B. The unique immutable terminator is contained in Q, which is never empty. The rightmost equivalent insertion/deletion position exists even when the run reaches the last ordinary character, since the terminator differs from every edited character. If T or T' consists only of the terminator, then the other text has at most one ordinary character (for any possible edit); the edge counts are respectively 1 and 2, so the theorem is immediate. We henceforth assume both texts contain an ordinary character. Let i=|P| and t=|B| (zero for deletion, one otherwise); q=i+t is the beginning of the unchanged right text Q in T'. For insertions, choose the rightmost equivalent insertion position by moving an insertion of beta across subsequent beta letters. For deletions, choose the rightmost alpha in the deleted character's run. These shifts leave T and T' unchanged. For substitutions no normalization is needed. **In every case the old symbol a immediately following P differs from the new symbol b immediately following P.** Insertion: a is the first character of Q, which differs from inserted b=beta by normalization. Deletion: a=alpha differs from b=first(Q) by normalization. Substitution: a is the replaced and b the replacement letter.

A nonempty occurrence [l,r) in T' is crossing iff l<=q and r>=i, including touches from either side. For x having crossings, write x_L,x_R for the leftmost/rightmost, with starts l_L,l_R and ends r_L,r_R. Use a special start boundary as a left context. The unique terminator ensures any nonempty maximal repeat omits it and has at least two right extensions.

A maximal repeat has at least two left contexts and two right contexts. Include the empty source and the whole text (sink with degree zero) among maximal substrings. The edge count is the sum d_T(w) of right-extension counts over the source and maximal repeats. For substring v, lexp(v), rexp(v) are its shortest forced extensions to old left and right maximal substrings, respectively. The combined maximal extension lexp(rexp(v))=rexp(lexp(v)) extends every old occurrence of v by the same left and right strings. These facts follow by extending all occurrences in lockstep as long as their next context is forced.

The following uniqueness rule is useful: if w=lexp(v), an occurrence of v inside w can only end at the end of w. Otherwise the forced left extension from that occurrence extends strictly before w in every occurrence of w, giving w a forced left context, contradiction. In particular two distinct prefixes of a fixed string cannot have the same lexp if they are also suffixes of that representation. The symmetric rule holds for rexp. If w is the combined maximal extension of v, then v occurs in w at just its designated offset: an occurrence at an earlier offset forces a common left extension of w, while a later offset forces a common right extension.

We use the crossing-occurrence observation from CPM26 §3: for several crossing occurrences, the preceding chars of every crossing other than x_L equal the preceding char at x_R; the following chars of every crossing other than x_R equal the following char at x_L. This holds for insertion, deletion and substitution, including touching occurrences, by their overlap periodicity lemma. Therefore the extreme occurrences determine which crossing left/right contexts differ.

## 2. Categorization and unchanged charges

Use the CPM26 definitions, omitting source and sink from the nonempty cases. Q consists of old and new maximal repeats; Q1 consists of those whose outdegree grows. N1 consists of new maximal repeats which were old right-maximal but not old left-maximal, N2 those which were old left-maximal but not old right-maximal, and N3 those neither old left nor old right-maximal (this includes absent old words). N3B is the subset of N3 whose crossing occurrences have both left and right diversity, and whose entire new set of right contexts equals the crossing set. Put N3A=N3 minus N3B, A=N1 union N3A, C=N3B.

Every x in A occurred in T (CPM26 Lemma 7): either it was right-maximal, or it has a noncrossing occurrence, since otherwise both crossing sides vary and all right contexts are crossing, making it C. Every x in A has precisely one old left context and is not an old prefix. Every x in C has exactly two new right contexts, those at x_L and x_R, and these differ.

The published §5 and its terminated refinement in Lemma 26 apply uniformly to the three crossing definitions for insertion, deletion and substitution: they give

    sum_{x in N2} d_T'(x) + sum_{x in Q} d_T'(x) <= 2e(T)+2.

For clarity, they charge the newly right-maximal repeats and increases of existing repeats injectively through old maximal representations H,I of prefixes reaching the edit. An N2 word of degree at most three takes two old representatives, or has degree at most two and takes one; a Q1 increment is at most the number of representatives. A non-sink old representative has degree at least two in the terminated model. Thus N2 plus Q1 increases charge at most e(T)+2 including the possible sink exception. Surviving old degrees charge at most e(T). We allow a further +1 separately for a source degree increment (at most one new alphabet symbol) if the published accounting did not include it. Our conservative bound for this part, including source, is thus 2e(T)+3.

## 3. New U mapping using an unchanged suffix

Every x in A is old-present and old-not-left-maximal. Choose G=L if all crossing left contexts agree. Otherwise choose L unless some longer word y in A has either extreme ending at r_L(x); in that case choose R. Define

    S_x = T'[q .. r_G) if r_G>q, and epsilon otherwise;
    U(x) = lexp_T(S_x).

Unlike the original charging suffix, S_x excludes every edited symbol; it is unchanged in T and is a suffix of x.

**Endpoint injectivity.** If all crossing left contexts agree, no longer old-present A word can have an extreme ending at r_L: it would witness the left predecessor of this x in the old text, so all crossing and noncrossing x contexts would agree, contrary to new left-maximality. If left contexts differ, longer A words cannot end at both extremes, since this would witness both old left contexts. An occurrence beginning at the text start also cannot share its endpoint with a longer occurrence. Thus the selected endpoint is not an extreme of any longer A word. All selected endpoints are distinct. Moreover when R rather than L is chosen, the preceding character at x_L is the unique old preceding character of x, witnessed by the longer old word sharing r_L.

**Maximality and injectivity.** For nonempty S_x, this unchanged suffix is old right-maximal. If x belongs to N1, its suffix inherits old right diversity. Otherwise if all crossing right contexts agree, S_x inherits that context from the unchanged right text and another from a noncrossing x. If the crossing right contexts differ and G=L, both occur after the two unchanged right suffixes, since S_L is a suffix of S_R. If G=R and both crossing right contexts differ, x in N3A has a noncrossing right extension distinct from them. Thus U(x) is old maximal, with exactly the same right extension set as S_x. The nonempty chosen S_x are distinct prefixes of the unchanged Q by endpoint injectivity, and the uniqueness rule in §1 gives distinct U images. Empty S_x maps to source; at most t+1<=2 chosen endpoints i<=r_G<=q have this image. Each such x has degree <=d_T(epsilon)+1.

**Ordinary charge.** If G=L and S_x is nonempty, all right contexts of x in T' are old right contexts of S_x: noncrossing contexts are inherited from x, and the two crossing contexts are present after S_L aligned at each of the two unchanged right suffixes. Thus d_T'(x)<=d_T(U(x)). If G=R, only the right context at x_L might not be present after old S_x, and d_T'(x)<=d_T(U(x))+1.

## 4. Central-gap mapping K for C

For y in C write h=l_R-l_L=r_R-r_L>0. By the crossing conditions h<=|y|+t. Define the central word

    J = T'[i-h+t .. i) = T'[q .. i+h),

of length h-t. Both copies are unchanged; equality follows from shifting by h within the two y occurrences. This is the central gap of CPM26 Definition 21, correctly interpreted at touching endpoints. Let

    K(y) = lexp_T(rexp_T(J)) = L J R,

with old forced extension strings L and R. Nonempty J is repeated, so K is maximal; J empty maps to the source.

K is injective, as in CPM26 Lemma 24. For completeness, fixed h determines at most one y: the two y copies form a maximal equality interval of T'[z]=T'[z+h], because their extreme left and right contexts differ. For h>t the interval contains i-1 (left start <=i-h+t, left end >=i), so unique. If h=t=1, the interval's closure contains i; two distinct unequal maximal intervals of equality cannot meet at i since adjacent equalities would merge. Thus each h determines at most one. When h1<h2, the shorter nonempty J1 is both a proper prefix and proper suffix of J2 by its right and left physical occurrences. Equal K representations would then contain J1 at two distinct offsets inside its own maximal extension, contradicting §1. Empty gap's image does not collide with a nonempty one. Each C word has exactly two distinct right extensions.

If R is nonempty its first character is the old right context a of the left J. In that case y_L must touch left (end at i), for otherwise y_L extends to the letter b at index i in T', and by shifting h the right J in old T is followed by the same b. The two distinct old contexts a,b would make J right-maximal, giving R empty.

For t=1, the new right J is immediately preceded by b (the inserted/replaced letter). Let c denote its predecessor in old T. If c!=b and L is nonempty, y_R must touch right (start q=i+1): otherwise y_R includes the edited letter b and shifting its occurrence h left shows that the old left J is preceded by b, contradicting the forced old left context c. This conditional fact suffices; c need not differ from b in an insertion.

## 5. Key collision lemma (all three edits)

**Claim.** If x in A and y in C have U(x)=K(y)=w nonempty, then d_T'(x)<=d_T(w).

If G=L this is already established. Suppose G=R. Then p=r_R(x)-r_L(x)>0, the extreme left contexts differ, and x_L is preceded by the unique old left context of x. Use h,J,L,R for y as in §4, set u=|R|. The selected suffix S_x must equal JR: if it were shorter than JR, its occurrence at the beginning of JR inside K would contradict the lexp uniqueness rule, ending before K's end; if longer, it starts with J whose forced left extension is L, making lexp(S_x) longer than K. Hence

    S_x=JR,   r_R(x)=i+h+u.

**Cyclic matching observation.** For 0<p<h, consider a length-h word W crossing the middle boundary of the two physical J copies. If t=0, W=J (length h), occurring in x_R at q=i and in x_L p positions earlier since S_x=JR. If t=1 and x_R contains the edited letter, W=bJ (length h), occurring in x_R at i and in x_L p positions earlier. In either case the local T' consists of J B J, and the earlier occurrence of W is its cyclic rotation by p, owing to the identical J blocks. Equality of the two W copies forces cyclic invariance by p. In particular the character at index i+h-p is b, W's first letter (b=J[0] for deletion). If x_R includes the following old forced context a at i+h, its shifted copy at x_L would demand that same letter at i+h-p to be a, contradiction a!=b.

### Case I: u>0

Then y_L touches left and R starts a, the unique old right context of J; Jb is absent from T.

If p>h, the copy of S_x in x_L starts q-p earlier than the left J start i-h+t. Since x_L ends at or after i, either it ends strictly after i and contains the forbidden Jb (contradicting old-presence of x), or it ends at i, in which case S_x and K end with J (contradicting old right maximality of K, whose occurrences would all be followed by a). If p=h, the left copy of S_x starts exactly at the left J and the subsequent new character b disagrees with its required next character a. Hence 0<p<h.

For t=0, apply the cyclic observation to J and the following a, contradiction. For t=1 and x_R containing b, apply it to bJ and the following a, contradiction.

The only remaining possibility is t=1 and x_R touching right. Then x=S_x=JR. Because x is not old left-maximal, L is nonempty. The unique old predecessor of x is c, the old predecessor of the physical right J. Since R was chosen and x_L is preceded by c, and the extreme left contexts differ, c!=b (x_R follows the new inserted/replaced b). The conditional §4 fact forces y_R to touch right, and since y_L touches left we have y=J. The x_L prefix J starts at q-p strictly between the extreme crossing starts of y=J. It crosses the edit (its start <=i and end >=i+1). Its preceding character must equal y_R's by the crossing-periodicity observation, namely b. But that same occurrence is x_L, preceded by c!=b. Contradiction.

Thus Case I is impossible when G=R.

### Case II: u=0 and y_L does not touch from the left

The two old right contexts of K include a,b as in §4. Here r_R(x)=i+h, so p<=h. If p=h the left extreme's right context is the new char b at i. If 0<p<h and t=0, the cyclic observation for J gives its right context after the occurrence (i+h-p) as b. If t=1 and x_R contains the edit, use the cyclic observation for bJ with same outcome. Otherwise t=1 and x_R touches right: x=J, and its left physical copy ending i is itself crossing, forcing p=h. The sole possibly uncharged right context is therefore b, already an old right context of K. Claim follows.

### Case III: u=0 and y_L touches from the left

The right extreme endpoints of x and y coincide at i+h. If |x|<|y|, x is a proper suffix of y and y_L supplies an x crossing ending at i, necessarily x_L. Both x extremes are proper suffixes of the equal y copies, so their preceding characters agree. The rule therefore cannot choose R. Equal lengths give x=y, impossible because A,C disjoint. If |x|>|y|, then x_R contains the predecessor of y_R followed by y. But y_L touches from the left and is unchanged, so y exists in T and its left context there is its unique old one (not the text boundary, which would make it old left-maximal). The y_R predecessor differs, so the corresponding extended word cannot occur in T. This contradicts that x occurs in T. Thus Case III also impossible with G=R.

All cases prove the collision claim.

## 6. Global bound

Each non-source old maximal node w receives at most one A and one C word. If both, total charge <=d_T(w)+2<=2d_T(w) by the collision claim. If only A maps, charge <=d_T(w)+1<=2d_T(w); if only C maps, charge 2<=2d_T(w). The source receives at most two A words of degree <=d_T(epsilon)+1, and at most one C word of degree exactly two; its charge is <=2d_T(epsilon)+4. Consequently

    sum_{x in A union C} d_T'(x) <= 2e(T)+4.

Combining with the CPM26 terminated charge for N2/Q, allowing the conservative source allowance, yields

    e(T') <= 4 e(T)+7.

All alphabet sizes are allowed, and the +7 is absolute. The unique terminator must be preserved. The substitution lower family in CDAWG-SENSITIVITY-FACTOR4.md yields ratio approaching four, so the full insertion/deletion/substitution sensitivity (maximum over operations) of terminated CDAWGs has exact asymptotic value four. This proof does not assert that insertions or deletions separately attain four, nor close the unterminated model.

## 7. Sanity testing and attribution

Exact substring-context enumeration verified the modified U collision bound on all binary strings through length 11 and every insertion, deletion and substitution, as well as ternary substitutions through length 9 and random periodic perturbations. Tests were not used as proof. For insertion/deletion the normalization of §1 is important to the proof; the enumerations also found no conflicting degree charge with unnormalized positions.

The original CPM26 partition, crossing-periodicity observation, N2/Q charging, and K maximal-extension mapping are retained explicitly. The new contributions are (i) the sharper unchanged-suffix U charging, (ii) the cross-class K/U collision lemma, with the edit normalization, and (iii) the matching factor-four lower construction proved separately. Together these close the upper/lower asymptotic constant for terminated CDAWGs.



---

# A factor-four lower bound for single-edit CDAWG sensitivity

Rikuya Hamai, Hiroto Fujimaru, Shunsuke Inenaga, "Constant Multiplicative Sensitivity on the CDAWGs", CPM 2026, DOI 10.4230/LIPIcs.CPM.2026.8, https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.CPM.2026.8, proves asymptotic upper bound 8 for general strings and 5 for strings carrying a unique terminal, and Section 8 identifies asymptotic lower bound 2 as the known one. The following elementary binary family improves that lower bound to 4 for substitutions, both with and without a terminal symbol. 

## Family

For k>=1 let A=(01)^k 0, an alternating word of length 2k+1. Define
    T_k = A A 0 = (01)^k 0 (01)^k 00,
    T'_k = A 1 A[1:] 0 = (01)^{k+1} (10)^k 0.
The notation A[1:] removes its first character. T'_k arises by substituting the first 0 of the second A in T_k by 1. Both lengths n=4k+3. With unique terminal appended ($), the corresponding terminated strings also differ by exactly this one substitution.

We prove exact counts
    e(T_k$)=2k+6,      e(T'_k$)=8k+4;
    e(T_k)=2k+3,       e(T'_k)=8k+2
where e is the CDAWG edge count as defined by the CPM 2026 paper. In particular both ratios tend to 4 with k→infinity. This is asymptotic and not merely a finite example.

## Edge-count identity

For any string S of positive length, CDAWG internal non-source/non-sink vertices correspond to nonempty maximal repeated words, those with ≥2 distinct left/right contexts when prefix/suffix boundaries count as contexts. In the terminated version S$, all such repeated words are contained in S and do not contain $. The outdegree equals its number of right-extension characters, including $ if the word occurs as a suffix of S. The empty source has outdegree 3 in our binary terminated texts (0,1,$), or 2 in nonterminated texts; sink outdegree 0. Thus enumerate nonempty maximal repeats and their genuine/augmented right context letter sets. This identity is established in CPM 2026 Section 2; we use it directly.

## Maximal repeats of T_k

T_k consists of two maximal alternating segments A followed by one extra zero. It contains no 11 and exactly two occurrences of 00: between its two copies of A, and at its final two positions.

A repeated word containing 00 must occur with that pair aligned to each of these two locations. A word containing both pairs cannot repeat (there are no further pairs, and their separation is fixed). To the left of the two aligned 00 pairs, equality extends through the preceding 2k alternating characters in each copy of A, giving the two aligned occurrences of A0, with one starting at the beginning of T_k. They cannot both extend farther to the left. Any repeated word containing 00 but starting later than these maximally extended starts has the same one preceding character at both occurrences, hence is not left-maximal. To the right, the second 00 pair is terminal in the raw string, so no repeated word containing the pair can extend beyond it. Thus the only maximal repeat containing 00 is A0. It has left contexts beginning boundary and 0 (second occurrence begins immediately after first A), right contexts 1 and terminating boundary; in T_k$ right letters are 1 and $.

Every other repeated word is alternating. A word starting at 1 has only preceding letter 0, since T_k starts 0 and has no 11; thus not left-maximal. An alternating word starting 0 of even length ends 1, whose only next letter is 0 (not at terminal boundary), so not right-maximal. Remain alternating odd-length words beginning 0. Their maximum possible length is |A|=2k+1. The full A occurs only in the two aligned alternating segments and both copies are followed by 0, so it is not right-maximal. All shorter odd-length alternating words are maximal:
- The word 0 has both left/right alphabet contexts 0 and 1, and both boundary contexts; its right letters in T_k$ are {0,1,$}.
- For j=1,...,k-1 the word (01)^j0 occurs at the beginning of T_k (boundary preceding), at beginning of second A (preceded by 0), and internally (preceded by 1). Occurrences ending at end of an A are followed by 0, whereas internal occurrences followed by 1. It cannot end at the final boundary because final 00 contradicts its alternating length≥3. Thus right letters exactly {0,1}.

So the full list is 0, (01)^j0 for 1<=j<k, and A0. Summing right extensions in terminated case gives 3+2(k-1)+2 for nonempty maximal repeats, plus 3 from source =2k+6. Without terminal subtract the terminal extension of 0 and of A0, plus source's terminal arc: e(T_k)=2k+3.

## Maximal repeats of T'_k

The new string consists of first alternating segment (01)^{k+1} of length 2k+2, second alternating segment (10)^k of length 2k, and one extra final 0. It contains exactly one 11 at the junction of the two segments and exactly one 00 at the end. Any substring containing either doubled pair occurs at most once, because in any two occurrences the relative offset of that unique pair would force identical start. Thus all maximal repeats are alternating.

For every m=1,...,2k, both alternating binary words of length m are maximal. Check the possible start/end symbols using the two alternating segments:
- A word starting 0 of length m≤2k occurs as a prefix of first segment (left boundary) and from position 2 of that segment in zero-based indexing (preceded by 1). A word starting 1 of such length occurs from position 1 of first segment (preceded by 0), and as a prefix of second segment (preceded by 1 at the 11 junction). Thus all are left-maximal.
- A word ending 1 of such length occurs at the end of first segment (followed by 1 at the junction) and ending at the preceding 1 in first segment (followed by 0; enough room since first segment length 2k+2). A word ending 0 occurs at the end of second segment (followed by final 0) and ending at the last 0 in first segment (followed by 1; first segment has sufficiently many characters for m≤2k). Thus all are right-maximal.

The only such word which is also a suffix of T'_k is 0, since any longer suffix contains final 00. Therefore all 4k maximal repeats have two actual right letters {0,1}, and 0 has additional terminal extension in T'_k$. No alternating word of length larger than 2k can repeat: it must occur wholly inside first segment of length 2k+2, and when its length is 2k+1 there is at most one occurrence for either start letter (two possible segment starts have different first letters). Length 2k+2 at most one, larger impossible. Hence e(T'_k$)=8k+1 from repeats plus 3 source =8k+4, and e(T'_k)=8k+2.

## Sensitivity consequence

For n=4k+3,
    e(T'_k$)/e(T_k$)=(8k+4)/(2k+6)=4-20/(2k+6) -> 4,
    e(T'_k)/e(T_k)=(8k+2)/(2k+3)=4-10/(2k+3) -> 4.
Thus limsup worst-case multiplicative sensitivity under a single substitution is at least 4, already for binary alphabet (plus the fixed terminal where used). No additional edits. Together with CPM 2026 upper bound, the terminal-marker case is narrowed to [4,5] asymptotically; general case lower 4 upper 8. This does not prove upper 4 or anything about insertion/deletion-specific lower bounds.

## Verification and scope

Discovery from an independent exhaustive computation of e for all binary strings up to length 17, testing single edits through length 16, followed by the explicit pattern family; direct distinct-word left/right context enumeration checked formulas for k=1..10 and many k through 80. Mathematical proof above is independent of computational search. Cite the primary prior sensitivity theorem and its stated lower gap; describe the focused current-literature check rather than absolute exhaustive priority. This lower bound is about the CDAWG edge-count repetitiveness measure, not size of the smallest grammar, nor RLBWT runs. The previous dynamic CDAWG count theorem is independent of this sensitivity family.

