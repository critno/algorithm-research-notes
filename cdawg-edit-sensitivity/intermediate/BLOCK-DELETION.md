# Length-independent tight factor four for deleting one contiguous block

This is a corollary of ../SINGLE-EDIT.md, with a matching block-deletion lower construction. Let T=P A Q end in a unique immutable terminal, where A is an arbitrary nonempty block of ordinary symbols and Q contains the terminal. Let T'=P Q. Then

    e(T') <= 4e(T)+O(1)

with absolute constant independent of alphabet and |A|. In fact the accounting below allows +2 in the terminated convention. The asymptotic factor four is optimal already for deleting a block of just two consecutive binary symbols.

## Why the single-edit deletion proof extends to an arbitrary block

There is only **one gap** i=|P| in T', no inserted characters. Normalize the deleted window rightward whenever the first symbol of A equals the first symbol of Q: replace P,A,Q by P a, A[1:] a, Q[1:], where a=A[0]=Q[0]. This preserves both old and new strings and length of deletion; repeat until the first deleted symbol a differs from the first remaining symbol b. The process terminates before deleting the immutable terminal, so a!=b as needed.

Now inspect the deletion (t=0) case of the prior full factor-four proof. Crossing occurrences are exactly those touching or containing i. For the A-class words use unchanged suffix S after i and injective end choices U=lexp_T(S). For C=N3B, two extreme crossing occurrences at shift h give the gap

    J=T'[i-h .. i)=T'[i .. i+h),

with the two copies unchanged in T, now separated in that old text by the entire block A. Its maximal extension K=LJR and the gap-injection argument do not require the two old copies to have the same shift as their new coordinates. They only use distinct old occurrences and prefix/suffix nesting for fixed gap. Old first right context after the left J is a, new first right context is b. No later symbol of A is used in the collision proof.

If R is nonempty, its first symbol is a and Jb absent in T; y_L must touch from the left, otherwise the copy of J on the right is followed by b in T by equality alignment in T'. For U(x)=K(y), the selected S is exactly JR by maximal-extension uniqueness, and r_R(x)=i+h+|R|. If the rightmost end was selected in preference to left, let p be their shift. If |R|>0:
- p>h either makes the left S occurrence contain Jb (impossible old-present x), or end exactly at gap i and thus make old K end in J (contradicting its right maximality since J's only right context is a).
- p=h gives a mismatching new b instead of forced a immediately after the left J.
- 0<p<h makes the two J copies in x at p shift a cyclic rotation of J in the local JJ region, so equality forces T'[i+h-p]=b. But x_R includes the first forced a of R, whose shifted copy would require that character a. Contradiction.

If R is empty and y_L does not touch from the left, old K right contexts include a,b. Then p<=h; if p=h the remaining left-crossing extension is b, if p<h the same cyclic calculation gives b. Thus all x' right contexts are old K contexts. Finally if R empty and y_L touches left, x,y right extrema end at same i+h. A shorter x is a proper suffix of y; its left extreme also ends i and its two extreme preceding chars agree, so cannot have selected right in preference to left. Equal x=y impossible across disjoint classes. A longer x would include the novel left predecessor of y at y_R, contradicting old-presence of x, since y_L is unchanged and y old-not-left-maximal. This exhausts deletion cases without any assumption |A|=1.

Consequently the collision proof works as stated, and all nonroot U+K combined charges <=2d_T(w). There is at most one empty U endpoint at a deletion gap, and a deleted block introduces no fresh alphabet symbol. J length h>0 gives no empty K. Root charge therefore fits 2d_T(source). This gives A+C <=2e(T).

## Standalone right-side charge (does not invoke a unit-only lemma)

For N2 (old left-maximal, newly right-maximal) and Q1 (old maximal with increased degree), take each new genuine right extension c absent among old right contexts of x. Choose an extreme crossing occurrence of x having right context c; it exists by crossing periodicity, valid at this sole gap regardless of deleted block length. Let its start be l and P_x=T'[l..i) if l<i, empty otherwise. P_x is an unchanged prefix of the old-present x. Its right representation H=rexp_T(P_x) is maximal since x was old left-maximal and P_x inherits that property. For a uniquely occurring old prefix this representative may be the sink T, whose degree is zero, handled below. Root is the representative of the empty prefix.

Across all chosen new edge contexts of N2/Q1, starts are distinct: if two distinct words had the same chosen start, the longer old-present word would contain the shorter followed by its novel right context, contradiction; the same word can't have two distinct followers at the same start. The nonempty prefixes are nested suffixes of the unchanged fixed left text before the gap, so their right representations are all distinct (forced-extension uniqueness). Empty prefix can occur only for l=i at a deletion gap and also is chosen at most once. Hence old H nodes are all distinct, including at most one sink exception.

For x in N2, its old right context count is at most one, and there is at least one novel right extension (new degree >=2); its new degree is at most twice the number of novel extensions. Charge two units to each assigned H. For x in Q1, degree increase is at most the number of novel extensions; charge one unit per such H. Every old non-sink maximal node in the terminated model has degree >=2 (except trivial texts consisting only of terminator, separately immediate). Thus these charges cost <=e(T)+2 including the possible sink. Old surviving degrees cost <=e(T), and source's alphabet only decreases. The total N2+Q contribution is <=2e(T)+2. Add A+C for e(T')<=4e(T)+2. In particular this right-side proof avoids relying on a published unit-deletion statement beyond its crossing-periodicity fact, which is about occurrences in T' at a gap and remains unchanged.

## Matching lower bound from deleting two characters

Let A=(01)^k0 and T=AA0$. As counted in ../SINGLE-EDIT.md, e(T)=2k+6 (same old family). Delete the two adjacent zeros at the internal copy boundary (last zero of first A and first zero of second A). The resulting text is

    T'=(01)^k (10)^k 0$.

There are two long alternating segments of length 2k, with a double 11 at their junction and a double 00 at the end. For every length ell in 1..2k-1, both alternating words starting with 0 and 1 are maximal repeats. Indeed:
- starting with 0: a prefix occurrence in first segment has text-start context, and an occurrence at offset 1 of second segment has preceding 1;
- starting with 1: an occurrence at the start of second segment has preceding 1 at the junction, while an occurrence at offset 1 of first segment has preceding 0.
- ending with 1: a suffix occurrence ending at the first segment has following 1 at the junction, while an occurrence ending at index 2k-2 within the second segment has following 0;
- ending with 0: a suffix occurrence of second segment has following 0 at the tail, while one ending at index 2k-2 within first segment has following 1.

All these occurrences fit for ell<=2k-1. Thus the 4k-2 distinct alternating words are genuinely maximal and each has at least two real right extensions, giving e(T')>=8k-4. The ratio tends to four. Since the full upper bound holds for every nonempty deleted block even of arbitrary length, this establishes asymptotic factor four for the single-block-deletion model.

This corollary does not apply to replacing a whole block by a long arbitrary new word or inserting an arbitrary long block; those operations can introduce arbitrary new substring complexity. The preceding multi-edit upper theorem can also be refined to count contiguous deletion gaps as single marked sites instead of every deleted character, and applies to several long deletion blocks with quadratic dependence on their number.

