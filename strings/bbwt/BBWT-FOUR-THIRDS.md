# All BBWT rotation run counts in deterministic $\widetilde O(n^{4/3})$ time

**Research manuscript · 27 December 2026**

## 1. The result

For a nonempty word $w$ of length $n$ over an ordered alphabet, let $R[i]$ count the maximal equal-letter runs of the bijective Burrows–Wheeler transform of $w[i:n]w[0:i]$. Use zero-based text positions, half-open substrings and inclusive intervals of integer cuts.

**Theorem.** All $R[i]$, and hence all minimizing cuts, can be computed deterministically in $\widetilde O(n+d^{4/3})$ time and $\widetilde O(n)$ words, where $d$ is the primitive-root length. The tilde hides fixed powers of $\log(n+2)$. The space bound uses batching and permits polylogarithmic factors.

Use a word RAM with words large enough for polynomial-size addresses and counts. Comparison sorting for initial alphabet ranking is allowed. We use the deterministic **static** compressed suffix array specified in Section 5. The algorithm requires no dynamic BWT run-count primitive.

The problem and the left/right Lyndon tree reduction are from [Badkobeh, Bannai, I and Köppl, Theory of Computing Systems 2026](https://link.springer.com/article/10.1007/s00224-025-10235-w), also [arXiv:2406.16475, proof of Theorem 3](https://arxiv.org/pdf/2406.16475#page=6). The predecessor-color viewpoint and stationary entropy argument build on the local entropy manuscript supplied for this project. We apply entropy to a different object, a compressed text representing whole intervals of cuts.

For $1\le B\le d$ we prove a time bound after preprocessing of
\[
               \widetilde O(dB+d^2/B^2+d).                   \tag{1}
\]
Three steps give the saving.

* Split time into $\widetilde O(d/B)$ segments. Apart from explicitly listed positions, a segment has a constant collection of factors and at most two intervals of positions with changing keys. The total number of explicit position–cut pairs is $\widetilde O(dB)$.
* At prefix lengths $K=B,2B,4B,\ldots$, generate marks with fixed $2K$-prefix, color and time interval. These cover all departures from one default color per $K$-prefix. At level $K$ the implicit part needs only $\widetilde O(d+d^2/(BK))$ records, including their changes over time.
* Gaps between marked $2K$-prefixes have compact emptiness predicates. On each time segment all predicates at all depths use **the same two coordinates**. This permits exact summation by offline rectangle updates.

## 2. Preliminaries

A factor $f=x[l:r]$ contributes the key $x[p:r]f^\infty$ for every $l\le p<r$, with color $x[p-1]$ if $p>l$ and $x[r-1]$ otherwise. The BBWT is the sequence of colors in sorted order of the infinite keys over the nonincreasing Chen–Fox–Lyndon (CFL) factorization. Equal keys have the same color by looking just before a common multiple of their periods. Multiple copies of a factor can be reduced to one for run counting. The first $2d$ letters distinguish all unequal keys of periods at most $d$ by Fine–Wilf.

Lyndon words are unbordered, strictly smaller than every nonempty proper suffix and ordered the same way in finite and infinite comparison. For the last fact, if a Lyndon word $u$ is a proper prefix of another $v$, then $v$ cannot be a prefix of $u^\infty$ by unborderedness. Its first difference from $u^\infty$ must be larger by comparison with the proper suffix starting at $|u|$.

Rotate the primitive root to its Lyndon conjugate $x$, of length $d$, keeping the translation from input cuts to offsets of $x$. At cut $0$ compute the answer directly on $x$. At cuts $t=1,\ldots,d-1$ take the CFL factors of $x[t:d]$ and $x[0:t]$, and one extra fixed copy of $x$ if $n>d$. Indeed the last suffix factor is a proper Lyndon suffix larger than $x$, and the first prefix factor is a proper prefix smaller than $x$. This proves the concatenation rule, including the possible middle copies of $x$. The collection has at most $2d$ positions. The case $d=1$ is immediate.

In the left standard tree a left child $v$ with parent $u$ is active on the prefix side exactly when $r_v\le t<r_u$. In the right standard tree a right child is active on the suffix side exactly when $l_u<t\le l_v$. These are the maximal contained subtrees in the cited reduction. There are $O(d)$ start and stop events. In each tree choose the larger child as heavy, breaking ties consistently. The light children have total length $O(d\log(d+2))$ by charging each leaf once per light edge on its path. Only $O(\log(d+2))$ heavy factors are active at a cut. An active heavy left child has a light right sibling on the path to leaf $t$, and the other side uses leaf $t-1$.

**String primitives.** Preprocess $x$ for suffix order and longest common extensions (LCE). Store $(p,\mathrm{rank}(x[p:d]))$ in a static range tree for counting and selection by position in rectangles. Polylogarithmic costs suffice. A period is specified by constantly many fragments of $x$. To compare $A^\infty,B^\infty$, compare $AB$ and $BA$ by capped LCE on fragments. Up to and including the first infinite mismatch the finite comparison agrees, since a character from the second word uses an already matched position $j-|A|$ or $j-|B|$. If the concatenations agree the periods commute. This gives capped LCE and covers shifted periodic words by rotating the periods. To compare a finite fragment with a periodic word, temporarily repeat the fragment and cap at its length. We can therefore compare concatenations of constantly many such pieces, with optional end symbols below or above the alphabet. Empty pieces are skipped.

## 3. The partition of time

Partition the cuts into blocks $[a,b]$ of $B$ consecutive integers, with a possibly shorter last block. A **segment** will be a further subinterval of one block.

* For a light factor, keep it in a static collection in every block fully covered by its lifetime. In its at most two partial blocks, put each of its positions into an explicit list $E_t$ at every active cut. The sum of these list sizes is $\widetilde O(dB)$.
* Among heavy factors call a prefix factor old if $r\le a$, and a suffix factor old if $l\ge b$. Old prefix factors can only disappear in the block and old suffix factors can only appear. Split at their changes. There are $O(\log(d+2))$ by the endpoint bound. They become static in the resulting pieces.
* Among the remaining heavy prefix factors with $r>a$, at most one has $l<a-4B$. Among the remaining heavy suffix factors with $l<b$, at most one has $r>b+4B$. Call these crossing factors. All other remaining factors lie in intervals of total length $O(B)$ per cut and go into $E_t$. A crossing condition extending outside the text gives no crossing factor on that side.

The prefix crossing nodes contain position $a$ and grow by inclusion. The suffix crossing nodes contain $b-1$ and shrink. This follows from the maximal contained subtree rule. To see the time partition precisely, consider first the containing subtree without requiring it to be heavy. After the relevant prefix leaf becomes available its subtree grows and both crossing inequalities, once true, remain true. On the suffix side both inequalities can only cease to hold. Each path meets $O(\log(d+2))$ heavy paths and has that many light edges. Split at entry and exit of the crossing regime, at changes of heavy path and around the lifetimes of crossing light nodes, which were already made explicit. The common refinement on both sides has
\[
                   S=O((1+d/B)\log(d+2))
\]
segments. In each segment, on either side, a heavy crossing factor is either always absent or always present on one heavy path.

For each such moving factor $f_t=x[l_t:r_t]$ put $L=\max_t l_t$, $c=\min_t r_t$ on the segment. Keep the fixed **core** of starts
\[
                         L<p\le c-4B.                       \tag{2}
\]
Put its other positions in $E_t$. The core can be empty. The number discarded per cut is bounded by $4B+1$ plus the ranges of the two endpoints over the segment. The sum of these ranges equals the change in length along the nested chain. Each heavy edge traversed charges its light sibling's length. Such an edge is charged at most once in its tree. Within a block traversal is monotone. Across blocks the child on a traversed prefix edge has right endpoint in $(a,b]$, and on a suffix edge has left endpoint in $[a,b)$. These ranges determine a unique block. This proves
\[
                         \sum_t |E_t|=\widetilde O(dB).       \tag{3}
\]

The complementary **retained** positions comprise the static light collection, the optional fixed copy, the static heavy factors and at most two moving cores. Every retained position has a fixed color and fixed $B$-prefix throughout the segment. The full keys in the cores may change. Keep the static light factors and optional copy in one ordered multiset of full keys with subtree sizes. Each light node enters and leaves this collection at most once. Static heavy factors need only $O(\log(d+2))$ descriptors at a time.

No full scan per block is needed. For light nodes store whole-block ranges by their endpoints and process the partial blocks separately. Heavy factor–segment intersections total $O(d+S\log(d+2))$, charging each to the start of a factor or to the heavy factors active at a segment boundary. One can first intersect with blocks by the same bound, sort the crossing and old-node events, refine, and then intersect with segments. Expanding the explicit lists and recording moving descriptors per cut fits (3) plus $\widetilde O(d)$.

## 4. Monotonicity of the moving cores

Fix a segment. Every retained key in either moving core has the form
\[
                 x[p:c]Y_t,\qquad Y_t=x[c:r_t]f_t^\infty .
\]
**Lemma 1.** On both sides $Y_t$ is nondecreasing in time, even if both endpoints of the factor vary.

For the prefix side let $v=x[l:r]$ be an earlier active node and $w=x[l':r']$ a later strict ancestor. Here $r'>r$ by the left-child lifetime. In the left tree rooted at $w$, the CFL of $x[l':r]$ ends with $v$ by maximality of the contained node. Its first factor is a proper prefix of $w$, so $v<w$. Since $x[r:r']$ is a proper suffix of $w$, it differs upward from $w$ before that suffix ends. Consequently $x[r:r']w^\infty>w^\infty>v^\infty$. Prepend $x[c:r]$.

For the suffix side let $v=x[l:r]$ be the earlier node and $w=x[l':r']$ its later strict descendant. Here $l'>l$. The CFL of $x[l':r]$ in the right tree rooted at $v$ starts with $w$ followed by $g_1,\ldots,g_k$ spelling $x[r':r]$. Its last factor is a proper suffix of $v$, hence $w>v$ and all $g_i\le w$. Since $g_iw^\infty\le w^\infty$, prepending the $g_i$ in reverse order gives $g_1\cdots g_kv^\infty<w^\infty$. Prepend $x[c:r']$. Repeated nodes give equality. $\square$

## 5. Generating marks in compressed time

Let $K$ range over $B,2B,\ldots$ strictly below the first level $H_*\ge 2d$. A $K$-group consists of positions with a common prefix $C$ of length $K$. We choose a static default color $A_K(C)$ and mark every retained position whose color differs from it. A record specifies the segment, a nonempty interval of cuts, the fixed prefix of length $2K$, the color and the default. The actual factor identifier need not be constant. Every explicit position in $E_t$ is additionally marked at **every** level with a one-cut record, regardless of color.

### 5.1 The auxiliary text

For one $K$ construct a text $T$ ending with a unique least symbol $\$$. Begin with a dictionary copy of $x$. Append the following pieces before the terminator. Designated starts always have their correct predecessor and at least $2K$ correct letters including the start itself.

1. For each possible light factor occurrence $f$ and the optional fixed copy, place $S|f|$ consecutive starts in the periodic word $f^\infty$ starting at phase zero. Prepend the last symbol of $f$ and append $2K$ extra periodic letters **once per piece**. Cycle $s$ designates that factor's positions for segment $s$. Use its slots for retained records only if the factor is retained there.
2. Do the same for $x$ with $S$ cycles. The slot $(s,p)$ is used for a retained heavy position with $p>l_t$ and $p+2K\le r_t$. There is at most one such position at this coordinate at any cut. On the segment the retained heavy domains are disjoint and fixed, and within each domain the endpoint condition has a single interval of validity by nesting. Find the domain by predecessor search among the static heavy intervals and cores, then the time interval by binary search.
3. For every heavy factor occurrence $f=x[l:r]$ intersecting a segment, allocate a piece for that pair. For $|f|>2K$ take the consecutive phases at positions $r-2K+1,\ldots,r-1,l$ in cyclic order. Otherwise take all phases once. Include one cyclic letter before the starts and $2K$ extra letters after them. This uses $O(K)$ letters. For retained records use a slot only if retained and outside rule 2. The node lifetime intersected with the segment gives its interval, since the retained domain for that node is fixed.

Unused slots, extra letters and unintended substrings across pieces participate in choosing the default and in the length bound. They do not have to correspond to actual keys. The mapping from a designated occurrence to a retained record is a polylogarithmic test by piece offsets, integer division and the schedules of Section 3. Every retained position–cut pair has exactly one slot. Conversely, for any explicit position at a specified cut we can also find a slot spelling its color and context by the same rules ignoring the retained filter. This latter lookup is only for reading a default.

There are $\widetilde O(d)$ pieces and the length $N=|T|$ satisfies
\[
        N=\widetilde O(Sd+dK)=\widetilde O(d^2/B+dK).
\]
The text is never expanded. An LZ77-like parse has $\widetilde O(d)$ phrases. Spell the dictionary with single letters, copy an initial period or partial period of each piece from at most two fragments of the dictionary, then double from already emitted copies until the requested length is reached. Finish with the endmarker. This works even for a one-letter factor.

### 5.2 A bound on reported occurrences

Choose $A_K(C)$ to be a most frequent predecessor of $C$ in cyclic $T$, breaking ties by alphabet order. At a uniform cyclic position write $Z_j$ for the symbol at relative offset $j$. Stationarity, conditioning and the reverse chain rule give
\[
 K H(Z_{-1}\mid Z_0,\ldots,Z_{K-1})
 \le H(Z_0,\ldots,Z_{K-1})\le\log_2 N.
\]
Each of the $K$ reverse chain terms conditions on fewer than $K$ following letters. A distribution with maximum mass $p$ has entropy at least $-\log_2 p\ge1-p$. Thus the number of all cyclic positions differing from their default is at most $N\log_2 N/K$. Reporting them and filtering designated slots gives at most
\[
                  \widetilde O(d+d^2/(BK))                     \tag{4}
\]
retained records. The bound holds even if a chosen default is absent at a particular cut.

### 5.3 Finding the occurrences without expanding the text

Use [Kempa and Kociumaka, *Collapsing the Hierarchy of Compressed Data Structures*, Proposition 2.3, Theorems 1.1, 5.24 and 5.25](https://arxiv.org/pdf/2308.03635). An LZ77-like parse with $f$ phrases converts to greedy LZ77 in $\widetilde O(f)$ time. With $z\le f$ greedy phrases and substring complexity $\delta\le z$, deterministic compressed suffix array, inverse suffix array, character access and LCE structures build in $\widetilde O(f)$ time and answer in polylogarithmic time. The inequality $\delta\le z$ follows by charging each distinct length-$h$ string's leftmost occurrence to a phrase end inside it, with at most $h$ offsets per end.

The following deterministic extraction uses just those interfaces and the combinatorial bound $r(T)=O(z\log^2 N)$ of [Kempa and Kociumaka, *Resolution of the Burrows–Wheeler Transform Conjecture*, Theorem 3.2](https://arxiv.org/pdf/1910.10631#page=6).

* Suffix order agrees with cyclic order because of the unique endmarker. At rank $i$ read the cyclic predecessor color and compute $\mathrm{LF}(i)=\mathrm{ISA}[(\mathrm{SA}[i]-1)\bmod N]$. An interval $[i,j]$ is monochromatic iff the endpoint colors agree and $\mathrm{LF}(j)-\mathrm{LF}(i)=j-i$. Within a color LF preserves order and gives consecutive ranks to successive occurrences. Hence recursive bisection, stopping on monochromatic intervals and coalescing neighbors, enumerates the BWT runs in $\widetilde O(1+r(T))$ time.
* At every change of color in that BWT, test whether the two suffixes share $K$ letters. If so, expand the $K$-prefix interval by two binary searches using LCE. Deduplicate the intervals. A cyclic $K$-prefix containing the unique terminator is unique since $K<N$, so ordinary LCE suffices for every mixed group. Every mixed group has such an internal change of color.
* Intersect the disjoint group intervals with BWT runs by a sweep. There are linearly many intersections in the two list sizes. Sum lengths by color in each group, select the default and enumerate the ranks in its nondefault intersections. Use SA to recover positions and filter the slots as in Section 5.1.
* For an explicit record look up its chosen slot by ISA in the disjoint interval table. A hit gives the stored default. On a miss this group is monochromatic in $T$ and the record's own color is the default.

This proves (4) for the retained **construction time** as well. Each explicit record adds polylogarithmic time. All real records can now refer to substrings or periodic keys of $x$, so the compressed auxiliary index can be discarded. Over all depths the number of records including explicit ones, and their generation cost, are
\[
                 \widetilde O(d+d^2/B^2+dB).                    \tag{5}
\]

## 6. Static threshold ranks and suffix–prefix overlaps

For a nonempty finite threshold word $Q$ of length $H$ use $Q^-=Q\bot$ and $Q^+=Q\top$ with $\bot$ below and $\top$ above all real letters. The count of infinite keys strictly below $Q^-$ counts $H$-prefixes strictly below $Q$, and using $Q^+$ counts those at most $Q$. The comparison symbol stays attached to any suffix of this threshold. In this algorithm $Q$ is a prefix of a periodic key and $H=O(d)$.

Consider the keys $x[p:c]Y$ for starts $p$ in one interval ending before $c$. Use the static baseline $x[p:d]a^\infty$ for a fixed real letter $a$, breaking ties by position only for storage. Precompute this order and a range tree as in Section 2. Its threshold count is one range count after a binary search in this order. Replacing the tail $x[c:d]a^\infty$ by $Y$ can affect only starts with
\[
       h=c-p,\qquad 1\le h<H,\qquad x[c-h:c]=Q[0:h].            \tag{6}
\]
At $h=H$ the sign is already determined by the comparison symbol, since both tails supply real letters even at $c=d$. Prefix-occurrence searches below are restricted to starts with enough actual text for the pattern. All padded comparisons are covered by Section 2. Subtract the contributions on (6) with the padded old tail, then add those with the actual tail.

**Lemma 2.** The lengths (6) in a prescribed start interval can be generated as $O(\log(d+2))$ disjoint arithmetic progressions (APs), including singletons, in polylogarithmic time. Each AP contains all solutions in its own integer subinterval.

Split $h$ into $[m,2m)$ for powers of two $m$, and each such range into at most two subranges of span at most $m/2$. Intersect with the allowed range. Find all starts $p=c-h$ in a subrange matching $Q[0:m]$ by its prefix-order interval and the range tree. These starts form a single AP. Indeed consecutive gaps are periods of the pattern and at most $m/2$. For the smallest gap $q$ and any other gap $q'$, Fine–Wilf gives period $\gcd(q,q')$. If it is smaller than $q$, the overlap of the two copies at distance $q$ gives an intermediate occurrence, a contradiction. Every gap is therefore a multiple of $q$, and overlapping copies aligned modulo $q$ fill in every intermediate step. It suffices to obtain the count and first two positions. Handle zero or one by direct testing.

Write the AP as $p_i=p_0+iq$, put $z_0=x[p_0:p_0+q]$, and let $b$ be the first position at which $x[p_0:c]$ deviates from $z_0^\infty$, or $c$ if none. Let $e$ be the matching length of $Q$ against $z_0^\infty$ capped at $H$. The overlapping copies guarantee $b\ge p_{\rm last}+m$. If $b=c$, exactly the positions with $c-p_i\le e$ survive. If $b<c$, the two first deviations must coincide, so only $b-p_i=e$ is possible. Verify it directly. These tests by LCE prove the lemma. $\square$

For a surviving nonsingleton AP of lengths $h=J-jq$, $0\le j\le k$, put $z=x[c-q:c]$ and $W=Q[J:H]$ followed by the comparison symbol. The threshold comparisons on this AP are exactly
\[
                             Y<z^j W.                         \tag{7}
\]
Indeed the overlap at $J-q$ makes $Q[0:J]$ periodic with period $q$ and final block $z$. The copies trimmed from the end are all $z$. The thresholds in (7) are monotone in $j$ since comparing successive ones cancels their common $z^j$. Thus a fixed tail costs just a binary search per AP. This gives polylogarithmic rank for every static heavy factor with $c=r$, $Y=f^\infty$, and also for a snapshot of a moving core. The static light multiset answers directly.

## 7. A common two-coordinate representation of gap tests

**Lemma 3.** For a segment there is one point $(t,\nu_t)$ per cut. For any fixed pair of thresholds as above, emptiness of the interval of retained keys between them can be represented and constructed in polylogarithmic time as a union of polylogarithmically many disjoint rectangles on these points. The same coordinates work for every level and threshold pair. All segment points together can be preprocessed in $\widetilde O(d)$ time.

We prove this by representing threshold ranks. All ranks count positions with multiplicities. Static factors give constants. Use Section 6 to subtract the padded-tail counts and determine exactly the overlaps requiring comparison to the moving tail. Only a polylogarithmic number of APs per threshold is involved.

### 7.1 Suffix core

For the suffix core $c$ equals the final right endpoint. If (6) is nonempty let $J$ be the largest feasible length over all APs. For another length $h<J$, put $q=J-h$. Then $Q[h:J]=x[c-q:c]$. This is a nonempty proper suffix of the final factor by (2). Its first disagreement with the final $Y=f_{\rm final}^{\infty}$ makes $Y$ strictly smaller, by the Lyndon property. Lemma 1 implies $Y_t<Q[h:H]$ with either end symbol at **every** cut. Only $J$ can change its answer, at most once, found by binary search on time. This argument permits the right endpoint to move before reaching $c$.

### 7.2 Prefix core

Here $c$ is the initial right endpoint, $u_t=r_t-c$ is nondecreasing and $0\le u_t\le B$. All overlap lengths are at least $4B$. Singletons change their comparison at most once by Lemma 1. Fix a nonsingleton AP as in (7).

If $q<B$, it is the **same** value for every such AP on the segment. Indeed $x[c-J:c]$ has period $q$, so its final $4B$ symbols have period $q$. Their least period $p_0$ divides $q$ by Fine–Wilf. This smaller period extends to all $J$ symbols by $q$-periodicity, since the last $4B$ symbols contain entire $q$-blocks and $p_0\mid q$. If $p_0<q$, the intermediate length $J-p_0$ satisfies (6) in the same subinterval, contradicting consecutiveness.

Precompute this least period if it is below $B$. For a nonempty core find the first positive shift below $B$ matching the first $2B$ letters of the final $4B$-word within it, using the range tree, and check the whole overlap at this shift. If a least period below $B$ exists, a still smaller such shift would leave its primitive period block unchanged under a nonzero rotation, which is impossible. Thus this test suffices. Empty cores need no period.

Let $\lambda$ be the length of agreement of $x[c:\max_t r_t]$ with $z^\infty$, capped at the fragment length. Split time at $u_t>\lambda$.

**After the first deviation**, $Y_t$ has a fixed first mismatch with $z^\infty$ at offset $\lambda$, in a fixed direction. Let $e'$ be the mismatch offset of $W$ against $z^\infty$, finite because of the end symbol. The thresholds $z^jW$ mismatch at $jq+e'$. Only the single possible equality $jq+e'=\lambda$ can allow the comparison to change. Its change is found by binary search on time. The remaining count is constant on this part and can be obtained by one snapshot and subtraction of the exceptional term.

**Before or at the end of the agreement**, write
\[
 m=\lfloor u_t/q\rfloor,\quad v=u_t\bmod q,\quad
 Y_t=z^m V_t,\quad V_t=z[0:v] f_t^\infty.
\]
Then $V_t<z^\infty$ and its first mismatch is at an offset below $2q$. Indeed the last $q$ letters of $f_t$ are the rotation of $z$ starting at phase $v$, since $x[c-q:c]=z$ and the periodicity continues to $r_t$. This is a proper suffix since $q<J\le c-L-1$. The Lyndon word $f_t$ differs downward from that suffix within $q$ letters. Prepending $v<q$ matched letters proves the claim.

If $W>z^\infty$, all (7) are true. Otherwise write $W=z^e D$ where $e=\lfloor e'/q\rfloor$ and $D$ first differs downward from $z^\infty$ at an offset below $q$. Comparing their first deviations gives the exact table

| Condition | Value of $[Y_t<z^j W]$ |
| --- | --- |
| $j+e<m$ | $0$ |
| $j+e=m$ | $[V_t<D]$ |
| $j+e=m+1$ | $[V_t<zD]$ |
| $j+e\ge m+2$ | $1$ |

The two central cases follow by cancelling $z^m$. In the other cases the side that deviates downward first is strictly smaller. Hence the AP count is the number of $j\in[0,k]$ with $j\ge m+2-e$, plus the two central tests whenever the respective indices are in range. The first term is a clipped affine function of $m$. The two validity tests are intervals of $m$.

If $q\ge B$, $m$ has at most two values. For fixed $m$, $V_t$ is nondecreasing by cancellation in Lemma 1. The tests therefore split time into a constant number of intervals by binary search. If $q<B$, use the common period already proved. Set $\nu_t$ to the sorted rank of $V_t$ among the segment's points in the agreement part, giving equal words equal coordinates. Outside that part or if no small period exists, choose a dummy coordinate. Store the time-ordered $m$ values for the common period. Construction over every segment takes $\widetilde O(d)$ time. The two tests on $V_t$ are now coordinate thresholds found by binary search using the string primitives. Validity and clipping points for $m$ convert to time thresholds by monotonicity of $u_t$.

### 7.3 Subtracting ranks

The union of all breakpoints on each axis for a threshold pair has polylogarithmic size. Form their Cartesian grid, including the agreement boundary if there is a common small period. Each AP count on a cell is constant or affine in the **same** $m(t)$. Outside the common agreement part only constant cases remain. The total number in a gap is a difference of threshold ranks, hence also affine on the cell. Positivity adds at most one time split by binary search, since $m(t)$ is nondecreasing. The grid and the additional splits give disjoint rectangles and cost polylogarithmic time even with all APs and static heavy factors included. This proves Lemma 3. $\square$

For example, between distinct length-$2K$ child prefixes $D_1<D_2$ the open-gap count is $\mathrm{rank}(D_2^-)-\mathrm{rank}(D_1^+)$. For the gap before the first selected child of parent $C$ use $\mathrm{rank}(D_1^-)-\mathrm{rank}(C^-)$, and after the last child use $\mathrm{rank}(C^+)-\mathrm{rank}(D_{\rm last}^+)$. Here $\mathrm{rank}$ counts strictly smaller retained keys. Different endpoint lengths cause no difficulty. In particular no test counts a key of an endpoint child as a gap key.

## 8. Summing the runs without expanding the rectangles over time

For a fixed cut, organize the actual keys by prefixes of lengths $B,2B,\ldots,H_*$. Only the $B$-groups and groups needed by marks have to be represented. Within a parent $C$ of length $K$, a child of length $2K$ is **selected** when it contains at least one current level-$K$ mark. Store distinct selected children in sorted order, with multiplicities and a witness record. Each witness gives the parent's default from Section 5. No assumption that the defaults at consecutive depths agree is made.

### 8.1 Direct contribution of a parent

Every unselected child consists entirely of the parent's default color $A$. Moreover, all explicit positions are marked at this level. Consequently a gap between consecutive selected children, or an exterior gap within the parent, contains only retained positions of color $A$. Its nonemptiness is **exactly** the retained-key predicate from Lemma 3. When there are no selected children, the whole parent is monochromatic and contributes zero internal transitions.

Write $F(D)$ and $L(D)$ for the true first and last colors of a selected child. For consecutive selected children $D,D'$ add
\[
  \begin{cases}
  [L(D)\ne F(D')] & \text{if the gap is empty},\\
  [L(D)\ne A]+[A\ne F(D')] & \text{otherwise}.
  \end{cases}                                                 \tag{8}
\]
For a nonempty leading gap add $[A\ne F(D_{\rm first})]$ and for a nonempty trailing gap add $[L(D_{\rm last})\ne A]$. Empty exterior gaps add zero.

These are only the transitions **between** children. Every transition of different colors inside a $B$-group has a unique deepest common dyadic parent because $H_*\ge 2d$. It is counted exactly once by (8) or its exterior rule. All groups with marks can therefore contribute independently, including groups that are themselves unselected by their parent. Such a group is monochromatic in the actual data, so its own contributions are zero. No traversal of all descendants is triggered when the last parent mark for a child disappears.

### 8.2 Endpoint colors

To find the first color of a selected group, use its witness's actual color if at depth $H_*$ or if it has no marks at its own level. In both cases it is monochromatic. Otherwise return its own default if its leading gap is nonempty, and descend to its first selected child if that gap is empty. For the last color use the trailing gap and last selected child. For a top-level $B$-group with no marks use any actual member held in the top-level dictionary below.

Each endpoint reads only one extreme chain of $O(\log(d+2))$ groups. While the lists and witnesses involved stay fixed, collect the predicates on that chain. For one instance of (8), collect both chains and the middle gap. Each predicate has polylogarithmically many rectangles in the **same** two coordinates. Cut each axis at the union of the rectangle boundaries. The Cartesian grid still has polylogarithmically many cells, on each of which all predicates and hence the desired integer contribution are constant. Cells without actual points can be ignored. This directly evaluates the chain of choices, avoiding recursive multiplication of the number of pieces.

### 8.3 Scheduling changes

Sweep the segments in chronological order with the interval starts and stops of all mark records. Maintain a dictionary for each represented parent and a sorted multiset of its selected children with witnesses. Prefix identities are compared using Section 2 on the fixed record descriptors. The implicit parent at the next shallower level is obtained by truncation. The following precise invalidation rule suffices.

* On a record change at a parent, refresh the constant number of consecutive-child and exterior terms touching the changed child's old or new location, including any joined or split gap. A witness replacement is also a change. Account for the transition between empty and nonempty lists.
* On the ancestor path, refresh the at most two incident terms per ancestor using the child on that path, when selected. Refresh the two incident top-level edges as well. One may follow the entire path even when a nearer endpoint cannot change. This covers every term reading a changed extreme chain.
* Batch all changes at the same cut. Close affected old terms before the changes and open the new ones afterwards. Equivalently record the changed neighborhoods in both states, discarding all zero-duration intermediates. An unchanged term whose extreme chain has changed is included by the ancestor rule. A term that lasts across unrelated changes needs no split.

The number of issued term intervals is polylogarithmic per record event. When a term opens, expand just its current extreme chains and store the rectangle formula from the segment oracle. On closing it intersect the rectangles with its lifetime. All marks expire at segment boundaries, so every such term is local to a segment. Even if an unrelated list changes, the formula remains correct as long as its defining endpoints, defaults, witnesses and extreme choices are unchanged. Gap queries already incorporate every movement of the retained set, and no unselected gap can contain an explicit key.

### 8.4 Top-level boundaries and offline addition

Maintain the actual nonempty $B$-groups in prefix order, with one arbitrary representative color per group. This dictionary persists across segments. Initialize the text positions with their $B$-prefixes and colors on cyclic $x$. For an active factor override its first position and last $B-1$ positions, or all its positions if shorter, by their actual prefix and color. On departure undo its overrides, then install incoming ones, querying only complete cut states. All other positions already have the correct prefix and color. The fixed copy can be held permanently. There are $O(dB)$ position updates by Section 2. Per-group member sets, representative changes and adjacent pairs take logarithmic time per update. There is no copy of this dictionary per segment.

Keep the sum of transitions between adjacent representative colors, which is available at each cut. For each adjacent pair with at least one currently marked $B$-group add a correction equal to the true last-to-first transition minus the representative transition. Issue these corrections as term intervals exactly as above, refreshing on top-level insertions, deletions, representative changes and incident marker or ancestor events. Top-level pairs without marks need no correction. In particular only pairs incident to marks need to be closed and reopened at a segment boundary. This costs $\widetilde O(dB)$ beyond the charges to marks.

For each segment add the rectangles with their signed weights to its points. For example, sweep time, using an insertion at the first cut and a removal just after the last cut of each rectangle. A difference tree on the compressed second coordinates supports interval addition and point evaluation in logarithmic time. At each cut the answer is
\[
   1+\text{representative transitions}+
   \text{top-level corrections}+\text{internal contributions}.
\]
The positions are nonempty, so the initial one is always present. The procedure also covers zero marks, ties of infinite keys and empty moving cores.

## 9. Algorithm and bound

The following is a summary of the data flow. All lists of positions generated from a factor refer to its occurrence, so equal factors have independent lifetimes.

1. Rank the alphabet, reduce to $x$, compute the two trees, preprocess comparisons and range queries. Handle cut zero separately.
2. Form the segments, the retained domains, the explicit lists and the segment coordinates. Record changes of the static light multiset.
3. For each doubling level build the compressed auxiliary text index, emit retained mark intervals and explicit one-cut marks with their defaults, then release the index.
4. Sweep the cuts. Maintain the static multiset, the $B$-group dictionary and the marked-child lists. Issue the direct terms and boundary corrections of Section 8, using Section 7 with the static state of the current segment. Accumulate the weighted rectangle sums.
5. Translate the answers back to input offsets, repeat them modulo $d$ and take the minimum.

Sections 2–4 and the explicit updates take $\widetilde O(d+dB)$ time. At one scale the compressed construction and retained output cost $\widetilde O(d+d^2/(BK))$. Since $\sum_K 1/K\le 2/B$, all record and direct-term costs, including the polylogarithmic factors from chains and grids, fit (1). Without batching the space for the compressed indexes, schedules, marks, dictionaries and rectangles is at most the same bound in words. In particular a text of expanded length $\widetilde O(dK+d^2/B)$ incurs no allocation of that length.

### 9.1 Reducing space by batching

Before constructing any auxiliary texts or expanding the explicit lists, compute $e_t=|E_t|$ in the original partition. Subtract the static lengths and at most two core sizes from the total at each cut. Maintain the whole-block light length by adding and removing scheduled lengths. Also compute $w_t$, the sum of $\min(B,|f|)$ over departing and incoming factors at cut $t$ for the top-level updates of Section 8.4. This planning costs $\widetilde O(d)$ time and words. Put $b_t=e_t+w_t$. We have $b_t\le 4d$ by disjointness on each side of an update and $\sum b_t=\widetilde O(dB)$.

Partition the cuts greedily into consecutive batches. Start a new batch just before the next cut would cause either more than $B$ original segments to be touched or $\sum b_t>8d$ in the batch. A batch closed by the second condition already has more than $4d$ units. A batch closed by the first condition has reached the end of its $B$th segment, so it consumes $B$ different original segment ends. Hence the number of batches is
\[
             O(1+S/B+\textstyle\sum_t b_t/d)
                =\widetilde O(1+d/B^2+B).
\]
Clip each touched segment to the batch and recompute (2) on the clipped interval. The new core contains the old core, hence the actual explicit lists only shrink. Keep the original decisions on whole-block light factors. The monotonicity and rank lemmas apply to each clipped interval with its own $c$ and coordinates.

Run Sections 5–8 separately in each batch, using the number $S'\le B$ of its clipped segments in place of $S$ in the slot construction. There are at most $\widetilde O(d)$ heavy node–segment pairs in one batch. A level now has auxiliary length $\widetilde O(dB+dK)$ with $\widetilde O(d)$ phrases and at most $\widetilde O(d)$ reported occurrences because $K\ge B$. The explicit records and top-level updates fit $\widetilde O(d)$ by the batch budget. Reinitialize the dictionaries on the first cut of a batch by one scan of its actual positions. Remaining static light updates cost $\widetilde O(d)$ even if all light nodes participate. Defaults may change between batches, which is immaterial because every formula is evaluated within its own batch and computes exact transitions.

Each batch thus takes $\widetilde O(d)$ time and words. Reuse its storage after writing the answers. Multiplying by the batch bound gives (1) again. With $B=\lceil d^{1/3}\rceil$, input ranking and writing all $n$ outputs included, the total is $\widetilde O(n+d^{4/3})$ time and $\widetilde O(n)$ words. $\square$

## 10. Reproducible finite checks and limits

From the directory containing this manuscript run the commands below with Python 3.10 or newer and assertions enabled. Neither script requires third-party packages.

~~~text
python verify_segments.py
python verify_periodic.py
~~~

* **Segment and counting check.** The first script builds both trees from longest proper Lyndon prefixes and suffixes, expands the auxiliary texts literally and checks designated slots, fixed colors, contiguous lifetimes, common-core tail monotonicity and the recursive endpoint and direct-transition rules. The reference uses Duval on the entire rotated input and compares periods $A,B$ by $AB$ versus $BA$. The test includes all 224 binary Lyndon roots of lengths 2 through 10 at block sizes 1, 2 and 3, both singly and squared, plus structured and seeded random cases. It also deliberately clips segments using 197 small batches, and checks LF bisection and mixed-group detection on 480 auxiliary texts via literal suffix arrays. All 15,013 nonzero cut checks passed, including 7,736 for squared words. These counts include different schedules for the same input.
* **Periodic prefix check.** The second script tests the AP count of Section 7.2 against explicit comparisons on periodic families and sampled nodes of left Lyndon trees. Both comparison symbols are tested. All 89,704 whole-AP counts agreed with 204,962 individual comparisons, including early deviations, aligned mismatches and changes of left endpoint.

These are small-instance checks. They expand strings, scan gaps or directly evaluate per-cut formulas. They do not implement the compressed suffix-array construction or the high-performance offline rectangle sweep, and they make no empirical claim about asymptotic speed. The complexity statement rests on Sections 2–9.

**Literature scope.** The 2026 article cited in Section 1 poses subquadratic optimal rotation as open. A targeted search of publicly indexed papers and preprints for BBWT, optimal rotations and run minimization did not locate a later direct solution as of the manuscript date. This search is not a claim of priority.
