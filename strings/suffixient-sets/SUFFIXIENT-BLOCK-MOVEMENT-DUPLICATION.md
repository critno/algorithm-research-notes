# Tight additive sensitivity of suffixient sets under arbitrary block movement and duplication

Research note, December 27, 2026. This strengthens our single-character additive-sensitivity result. The periodic cover uses the same underlying periodic endpoint argument as Inenaga's December 2026 single-edit BWT-sensitivity proof, with a new joint-block and multiplicity-insensitive interface.

## 1. Theorems

Let chi(T) denote the size of a smallest suffixient set of T with a unique final marker appended. Equivalently it is the number of its supermaximal right extensions (SRE). Write SRE(T\$) for the **set of extension strings** (not just a chosen set of occurrence positions). Let n=max(|T|,|T'|).

**Theorem A.** If T' is obtained from T by cut-paste movement of an arbitrarily long substring, or by copy-pasting an arbitrarily long existing substring once (with the original retained), then

    |chi(T')-chi(T)| = O(sqrt(n+1)),
    |SRE(T\$) symmetric difference SRE(T'\$)| = O(sqrt(n+1)).

There is no dependence on the moved or copied substring's length. The bounds extend to the inverse operation of such a copy-paste. In particular they extend to deleting a substring that is preserved as a separate occurrence, although arbitrary deletion of a long unique block is not covered.

The same bounds hold for any constant-size rearrangement of common block types, even with differing constant multiplicities for the types, provided every type occurs at least once in each of the two arrangements. More quantitatively, with k types U_i of nonempty lengths l_i, total distinct-type length n_0=sum_i l_i, and max multiplicity mu of any type in either arrangement, the symmetric difference and absolute count difference are

    O(mu (k sqrt(n_0+1) + k^2)),

and trivially O(n+1) if this expression exceeds the entire output size. Type labels are purely combinatorial: two types may have identical content but remain distinct. There is no requirement of distinct block strings.

For a single cut-paste operation the lower bound Omega(sqrt(n)) follows from the binary rotation lower family of Fujimaru et al., because moving a prefix to the end is a cut-paste. For a single copy-paste it follows from their binary insertion family: the reverse of the deletion example inserts an ordinary character already appearing elsewhere in the source word, which is copying a length-one substring. For these classes the asymptotic worst-case additive bound is therefore tight. The earlier longest-run padding argument extends the lower families to every sufficiently large input length if desired.

**Theorem B (algorithmic consequence).** A deterministic data structure maintaining the exact SRE set with occurrence representatives and its cardinality under arbitrary single character edits, rotations, and cut-paste operations can achieve soft O(sqrt(n+1)) worst-case update time and soft O(n+1) space, with compressed content-change output. For cut-paste no term proportional to the length moved is necessary. Furthermore, after independent soft-linear preprocessing of a fixed base T (including its SRE dictionary), a single arbitrary copy-paste query on that base can return the exact new chi and the SRE content changes in deterministic soft O(sqrt(|T|+1)) time, without constructing a new expanded suffix array. More generally the same one-off consequence works for any constant-type arrangement with constant multiplicities relative to the original base decomposition. The static base can answer many independent such queries; each query is relative to that fixed base, not an unrestricted evolving sequence of copy-pastes.

We do **not** claim a fully dynamic suffix array supporting arbitrary repeated copy-paste in polylog time, nor a fully dynamic SRE data structure meeting Theorem B across unrestricted repeated copying. The known dynamic-SA copy-paste conditional lower bound (Kempa--Kociumaka STOC 2022) makes that distinction important.

## 2. Mixed-prefix measure

For a circular word S, index one infinite forward periodic context by each position j. Its color is the preceding character in the circular word. Distinct-color contexts always have finite LCP: identical infinite contexts would give identical rotations and hence identical preceding colors.

For any finite indexed collection of such colored contexts, let K_a consist of all finite prefixes that occur both in a color-a context and in one of a different color. Treat K_a as a finite prefix-closed trie, empty if it has no such prefix. Its leaves are the labels (a,p) of maximal mixed prefixes for that color. More generally the same definition works with arbitrary finite contexts or a collection of infinite contexts whose distinct-color pairs have finite LCP.

For S=reverse(T) with a unique marker included (equivalently a rotation of reverse(T\$)), these leaf labels correspond exactly to SRE(T\$), by mapping (a,p) to reverse(p)a. In fact, distinct-color contexts sharing p mean that reverse(p) is a right-maximal substring with extension by a. Extending p corresponds to prepending to that right extension. Cutting the circular contexts at their first sentinel does not change any distinct-color LCP: the unique sentinel appears at different distances from different rows, so the comparison stops by the earlier sentinel. Thus this correspondence is exact, with actual string contents, not merely cardinalities.

**One-row lemma.** Inserting a context of color a changes the leaf-label set in at most four places, and increases its cardinality by at most two. Deletion has the reverse bound. For K_a, all new mixed prefixes lie on the single inserted path, extending an old node or adding a new branch; at most one old leaf can be replaced and at most one new leaf can appear. For any b≠a, a newly mixed prefix for b must have had exclusively color b before insertion. The nonempty supporting sets of old contexts along the inserted path are nested, and once one is monochromatic all deeper nonempty sets must have that same color. Therefore at most one other color b can be affected, and again one path extension changes at most two leaves. Existing mixed nodes are never removed by insertion, and the leaf count cannot decrease. Hence the asserted bounds.

We will delete selected context rows virtually, compare the remaining mixed-prefix tries by **literal prefix contents**, and then restore the deleted rows on both sides using this lemma.

## 3. Common block types and all potentially boundary-crossing pairs

Suppose S and S' are circular concatenations of the same k nonempty block types U_1,...,U_k in arbitrary orders, with each type present on both sides. Their multiplicities need not agree; each is at most mu. For applications with markers, include the same unique sentinel as a length-one type appearing exactly once on each side. The block instances are labeled by their type and occurrence number.

For a row within a block type A, index it by the number j of characters from that row's start to the block's right end, inclusive. The first row of the block has j=l_A; discard it, because its preceding color comes from the prior block and can depend on the arrangement. The remaining rows have 1≤j<l_A and color W_A[j] (zero-based), where W_A=reverse(U_A). Their first j symbols are reverse(W_A[0:j]), independent of the block order and repetition count.

Consider any two remaining rows, in types A and B, with indices j and q≥j, and with distinct colors. Let s=q-j≥0. If their LCP reaches length j, then

    W_A[0:j] = W_B[s:s+j],
    W_A[j] != W_B[s+j].

The second relation is precisely the distinct-color requirement, because q=s+j<l_B. Thus

    j = ell_{A,B}(s) := LCP(W_A, W_B[s:]).

This characterizes every distinct-color row pair whose common prefix even *could* cross a block boundary. It does not require their eventual LCP lengths to differ between S and S'. We intentionally cover all such pairs, including those with accidentally equal LCP lengths beyond a boundary. The possible pair of type-offset labels is (A,ell_{A,B}(s)), (B,s+ell_{A,B}(s)). This equation depends only on the two type strings, not on any surrounding context, and is equally valid for two copies of one type. When A=B and s=0 the colors coincide, so there is no relevant pair.

We prove a small cover of these possible pairs simultaneously for all occurrences of every type.

## 4. Cross-type periodic cover

Fix a positive integer L. For each type discard all offsets j<L (as well as its first row already discarded). This costs at most L offsets per type; if a type is shorter than L, discard the whole type and ignore its pairs.

For an ordered type pair A,B, remaining potential pairs require ell_{A,B}(s)≥L. Then V=W_A[0:L] occurs in W_B at offset s. Partition the possible offsets s∈[0,l_B-L] into intervals of width at most floor(L/2), allowing singleton bins for L=1. The number of bins is O(l_B/L+1). We claim that the potentially relevant endpoint pairs contributed by one bin can be covered by at most three type offsets, irrespective of the bin's size or which block instances generated the pairs.

If zero or one offset qualifies in a bin, this is immediate. Otherwise let a<b be its first/last qualifying offsets, and let p be the least period of V. The overlap length of distinct qualifying occurrences is at least L/2; every positive difference v between such offsets is a period of V, and p≤v≤L/2. Fine--Wilf implies p|v, so all occurrences are in one phase of a p-periodic word. Let P be the exclusive end of the maximal p-periodic prefix of W_A. Let Q be the exclusive end of the maximal p-periodic continuation of W_B starting at a. The extreme copies overlap and are in one phase, so Q≥b+L; for every qualifying offset s in the bin, the maximal rightward periodic end from that occurrence is exactly Q. Their periodic symbols agree with those from W_A. Hence:

* if P<Q-s, the first mismatch or end is at ell_{A,B}(s)=P, so discard offset P of A;
* if P>Q-s, the mismatch or end is at ell_{A,B}(s)=Q-s, so discard offset Q of B;
* P=Q-s can occur for only the single s=Q-P; compute ell at that offset if there is a pair and choose either endpoint.

In the unequal cases one side leaves the common infinite p-periodic pattern while the other still follows it. If it instead reaches its string's end, the LCP also stops there. An out-of-range discarded index corresponds to no valid internal-row pair, as the defining relation requires j<l_A and s+j<l_B. The argument uses different strings W_A and W_B and does not assume one is a suffix of the other. This is the cross-type generalization of the short-interval periodic endpoint cover.

Union the at most three offsets selected per bin over all ordered type pairs. Summing over B for each A, then over A, gives O(k n_0/L+k^2) selected offsets in addition to the O(k L) initial offsets and first rows. Choose L=ceil(sqrt(n_0+1)). The total distinct type-offset cover D is

    O(k sqrt(n_0+1) + k^2).

Discard every row at an offset in this cover in each occurrence of its type, on both sides. Each type occurs at most mu times in either arrangement, so O(mu D) actual rows are deleted in each family.

For every two retained rows with distinct colors, their LCP now stops *strictly before* the shorter of their two in-block lengths. Otherwise the endpoint equation in §3 would make the pair one of the covered pairs. Thus their full common prefix is determined literally by the two type-offset labels, independent of the block arrangement or multiplicity.

## 5. Why duplication of rows of the same type cannot change the mixed tries

This step is essential when the blocks in one circular arrangement are copied.

For any retained type-offset label A,j, its color is fixed. Its context may differ beyond the end of its block depending on which instance is chosen and what follows that instance. However every distinct-color pair's full common prefix is fixed by the two type-offset labels from §4. Every mixed prefix of a color a is precisely a prefix of the common prefix of some distinct-color pair with one endpoint of color a. Therefore for each a, the set K_a of actual prefix strings in the retained family is the union of the prefixes of all such pair common-prefix strings. Since every *type* occurs at least once on both sides, every pair of retained type-offset labels occurs on both sides. Multiple instances of a label have the same color and only repeat the same mixed common-prefix supports. Hence these unions are literally identical on the two sides. This proves equality of the entire K_a trees, and of their leaf-label sets, even when a block type appears once in S and twice in S'.

This is stronger than equality of a cross-color LCP matrix under a bijection; there need not be such a bijection because of the extra copies.

Restore the deleted rows. By the one-row lemma, the SRE label set changes by at most four per restored row. The absolute count difference is bounded by the symmetric difference, so the latter and the former are O(mu D). This proves the common-type bound.

## 6. Specialization to cut-paste and copy-paste

Take the original linear word T and partition it at the two source-substring endpoints, the insertion (or move-destination) position, and the word endpoints. Empty pieces are omitted. This produces at most a constant number of actual substrings; label them as types even if they have identical content. In a cut-paste operation the resulting word is just a permutation of those pieces, each type still present once. In a copy-paste operation all original pieces stay present once, and the copied substring is one or more whole pieces that appear an additional time. If the insertion point is inside the source substring, it simply splits the source into two types, both of which are copied; the argument is unchanged. For cut-paste the destination in the residual word corresponds to a cut in the original outside the moved interval, or the move is a no-op.

Append the unique marker to both texts and work in reverse with the corresponding reversed types plus the marker type. Their distinct-type total length is |T|+1, k is absolute constant, and mu≤2. Theorem A follows. The inverse copy-paste is covered by symmetry of the SRE difference.

For ordinary block movement we do not need to delete all rows in the moved block. Only the type-offset cover above is removed, which contains O(sqrt(n)) rows regardless of moved length.

## 7. Efficient construction of the cover

For constant k the cover is constructible in soft O(sqrt(n+1)) deterministic time using an exact persistent string representation with PILLAR operations. Extract the reversed block strings W_A as handles from the current/original reversed text. For each ordered pair A,B and short offset bin:

1. The qualifying offsets are occurrences of V=W_A[0:L] inside the corresponding O(L)-length window of W_B. The window needs only span the bin and the pattern length, so its length is at most 1.5L+O(1). An internal pattern matching query gives the occurrences as an AP (a singleton or empty allowed). Alternatively split the boundary bin once more if needed to meet the precise IPM overlap condition.
2. If at least two qualify, take the AP step p. By the periodic proof all aligned intermediate occurrences qualify, so this is the least period of V. Compute P=p+LCE(W_A[0:],W_A[p:]) and Q=a+p+LCE(W_B[a:],W_B[a+p:]), truncated to the actual block ends. Test the exceptional offset Q-P for membership in the AP, and if necessary compute its exact cross-type LCP.
3. Translate offset labels to row positions in all old/new occurrences of the type. Make the union of positions, including the O(L) small-offset prefixes, and omit invalid first-row or duplicate entries as appropriate (first rows are separately included for deletion).

All operations are exact, each with polylog overhead using deterministic persistent PILLAR (Kempa--Kociumaka 2022, as summarized by Charalampopoulos--Kociumaka--Wellnitz 2022, §7.2). The number of short bins and explicitly restored positions is O(sqrt(n+1)), so the claimed construction time follows. There is no search over the moved/copied length.

## 8. Maintaining exact labels through virtual row deletion and insertion

For completeness we describe the algorithmic interface required by the preceding collection proof. It is the same one as in our fully dynamic square-root SRE note.

In a fixed snapshot of the word and its unique marker, suffixes of its reversed word in sorted order are the colored contexts, colored by the preceding BWT character. An oracle supplies suffix rank, suffix selection, LCE, access, and counts of an arbitrary preceding color a in any suffix-rank interval. The last query follows from LF: prepend the character a to a queried suffix boundary and subtract the rank of the single-letter a. The unique sentinel color is treated separately. Restricting the active family by virtually deleting k'=O(sqrt(n+1)) rows is implemented by Fenwick or balanced ordered structures on the deleted ranks, with total and per-color counts. Subtracting the deleted rows from the full snapshot counts gives exact active counts. The rank coordinates are recomputed for each new snapshot. No physical text operation is involved in a virtual row deletion.

A lexicographic prefix interval of any query context prefix is found by binary search using rank/select and LCE. Binary searching the prefix length and using active counts finds the longest LCP with any active row, any active row of a specified color, or any active row of a different color, and a witnessing row if nonempty. Each uses only polylogarithmically many primitive queries. Color complements use total count minus color count; there is no alphabet scan.

Maintain a dictionary of each SRE label (a,p) in its literal lexicographic order, storing a same-color active representative whose context begins with p. Its represented length is stored. To add a virtual row q of color a, let lambda_b denote the largest LCP of q with a currently active row of color b, and lambda_not_b the largest with a different color (value -1 if the set is empty). The deepest existing mixed prefix along q in K_a has length d=min(lambda_a,lambda_not_a); the deepest after insertion has length e=lambda_not_a. If e>d, add the leaf (a,q[:e]) and remove (a,q[:d]) if d≥0 and that old label is present. All newly mixed prefixes are along this path. The same update applies to at most one other color b: choose the color of any maximum-LCP old row if it is not a. Its old depth is min(lambda_b,lambda_not_b) and its new depth is lambda_b. If several colors are tied at the maximum they were mixed already, so the update for b is vacuous. If the maximizer is color a, no other color can gain a mixed prefix because the old color a already supports every candidate depth. Thus only a constant number of queries and dictionary modifications are needed.

To virtually delete q, exclude it first and compute these insertion changes in the remaining family. Reverse the operations: remove each corresponding length-e leaf and restore the length-d leaf only if no surviving key of that color extends it (test via the dictionary). If an unchanged dictionary key used the deleted row as representative, find another active same-color representative from its prefix interval. One deleted row can represent at most one key, because its prefixes are comparable and same-color leaves incomparable. All representatives and labels can therefore be updated in polylog oracle operations. Old and new literal labels can be compared via persistent string handles; changes that cancel at the end are removed from the logs.

The representative preservation across the block rearrangement is now particularly simple. After deleting the old cover rows, choose each kept dictionary label's same-color representative at some unremoved type-offset. In the new snapshot every type still occurs at least once; transfer that representative to any corresponding unremoved occurrence of the type. Its represented prefix is literally unchanged, because it is a mixed prefix, and every retained distinct-color common prefix lies strictly within its relevant block contexts by §4. The set of all labels is exactly the same by §5. Any extra new rows from duplicated types that are not in the cover are already part of this new retained family and create no new dictionary labels. Now restore the new excluded rows, one at a time, and use the same update oracle. The entire number of dictionary/representative modifications is O(sqrt(n+1)).

## 9. Accessing the old and new snapshots

### 9.1 Fully dynamic cut-paste

Use the deterministic dynamic suffix array of Kempa--Kociumaka (STOC 2022), which explicitly supports cut-paste in polylogarithmic time, as well as single-character edits. Keep both text orientations and their exact persistent string representations. Rank/select/LCE, plus the LF counts above, suffice for all virtual row operations. Stable row IDs can be maintained by a balanced order rope supporting block movement, mapping retained type-offset representatives to their moved positions without changing all numerical stored endpoints. Copy neither whole blocks nor suffix arrays. Virtual deletion of the old cover uses the old snapshot, then perform the actual cut-paste on the dynamic text indices, then restore the new cover. Every recorded label is a prefix of a represented context handle; the maintained dictionary need not be re-sorted because its retained literal keys do not change.

Worst-case management of the auxiliary persistent grammar store follows the epoch strategy in the earlier dynamic SRE proof: for E=ceil(sqrt(n+1)) updates, incrementally build a fresh store on an immutable epoch-start snapshot, then replay the E actual updates on that store in soft O(E) time at the epoch switch. The actual updates now may include cut-paste, but each replay still uses only a constant number of persistent split/concat operations, not a scan of the moved text. This maintains soft-linear auxiliary space and deterministic soft O(sqrt(n+1)) worst-case update overhead. The standard dynamic SA itself is deamortized by its own theorem. Changed labels are returned as intervals in the old or new snapshot or as corresponding temporarily live compressed handles. The space claim does not include retaining every historical snapshot forever; explicitly materializing the changed strings still costs their total length. This upgrades the earlier fully dynamic SRE bound to cut-paste operations while leaving all single-character and rotation guarantees unchanged.

### 9.2 Independent copy-paste query on a static base

For an arbitrary long copy-paste, use our fixed-base virtual fragment suffix index rather than pretending the dynamic-SA cut-paste primitive supports duplication. Preprocess T and reverse(T) in soft-linear time into the static base range-select/suffix index and the deterministic persistent PILLAR store. Also construct the full old SRE dictionary once, using the known linear-time SRE algorithm or by scanning the original reversed BWT. The old dictionary has at most O(|T|) labels, each represented by an occurrence interval. The new text X is an ordered concatenation of O(1) base pieces, including all original pieces and the additional copied ones; its exact virtual suffix rank/select and LF counts take polylog time by the fixed-base fragment theorem. Its length is at most twice the old length. The covers are computed using the original base types.

Run the virtual-row deletion/transfer/restoration of §8. For the old and new snapshot separately use their exact rank coordinates in the exclusion structures; this is possible even though the new snapshot is only virtually represented. The initial old dictionary can be implemented persistently (or with a log of temporary reversible modifications) so repeated independent queries do not modify the preprocessed original. At the transfer step, representatives of unmodified labels can remain lazily encoded as original type-offset IDs, mapped to chosen original instances in the new query when accessed. This mapping has constant number of block pieces and is evaluated on demand, so unchanged dictionary entries do not require a global remapping pass. Changed labels and replacement representatives are written explicitly. If only the exact new count and content changes are required, the query never enumerates the entire new dictionary; reporting it would of course cost its size. New temporary label handles and exclusion states can be discarded after the query, keeping the base intact.

Thus the change-reporting/count query costs soft O(sqrt(|T|+1)) deterministic time and additional working space no more than its time. A fully explicit output of every label incurs an extra output term. This answers a single long copy-paste query, or independent such queries relative to one fixed base. It does not provide efficient suffix-array updates for an unbounded sequence of copies from an already repeatedly edited text.

## 10. References and scope

- Original additive and lower-bound context: H. Fujimaru, G. Navarro, G. Romana, C. Urbina, *Smallest Suffixient Sets: Effectiveness, Resilience, and Calculation*, arXiv:2506.05638v7, 2026, https://arxiv.org/abs/2506.05638. Their single-character and rotation lower families are used, not newly claimed.
- Periodic endpoint-cover inspiration: S. Inenaga, *Tight bounds for the sensitivity of BWT runs under a single edit*, Hexagon 2612.04353v1, December 2026, https://hexagonmath.org/2612.04353v1.
- Deterministic dynamic SA including cut-paste and the explicit conditional difficulty of copy-paste: D. Kempa, T. Kociumaka, STOC 2022, https://arxiv.org/abs/2201.01285.
- Dynamic persistent PILLAR support: P. Charalampopoulos, T. Kociumaka, P. Wellnitz, arXiv:2204.03087, §7.2, https://arxiv.org/abs/2204.03087.
- Our previous standalone proofs: SUFFIXIENT-TIGHT-ADDITIVE-EDIT-SENSITIVITY.md, SUFFIXIENT-FULLY-DYNAMIC-SQUARE-ROOT.md, DYNAMIC-WORST-CASE-UPGRADE.md, and VIRTUAL-FRAGMENT-SUFFIX-QUERIES.md (December 27, 2026). The static virtual fragment theorem is used for the one-off copy-paste algorithm, not for the combinatorial sensitivity theorem.

The new combinatorial result is independent of word-RAM algorithms, alphabet size and numerical complexity assumptions. It controls actual SRE string differences, not changes of a chosen set of numeric positions (which can obviously shift). Arbitrary substitution of a long independent block, reversal of its orientation, and arbitrary deletion with no surviving common type are outside the claimed bound.
