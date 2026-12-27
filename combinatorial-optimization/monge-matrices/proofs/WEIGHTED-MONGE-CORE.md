# Near-linear core size of weighted range-LIS matrices

Private research proof, 2026-12-26. The central theorem below is independent of the preceding two-dimensional guide machinery. It uses the single-crossing property from Keisuke Korogi's October 2026 preprint, but a different representation invariant (persistent jump arrays) to bound the number of nonzero mixed differences. This addresses the separate weighted-Monge-core question in Appendix B.1 of Gawrychowski, Gorbachev and Kociumaka, arXiv:2408.04613v2. This is a mathematical research result, not a claim of publication or independent peer review.

## Theorem

Let B[1..n] be a sequence of n distinct ordered values with positive arbitrary real weights w[1..n]. Let F(a,b) be the maximum summed weight of a strictly increasing subsequence of B[a+1..b], for 0 <= a <= b <= n, and F(a,a)=0. Extend it below the diagonal to the square matrix M by M(a,b)=-P(a-b) when a>b, for any P>sum_i w[i]; otherwise M(a,b)=F(a,b).

Write the mixed difference at 1<=a,b<=n as

    D_M(a,b) = M(a,b)+M(a-1,b-1)-M(a,b-1)-M(a-1,b).

Then

    number of nonzero D_M(a,b) = O(n log(2+n)).

The bound is independent of weight magnitudes, precision, and number of distinct weights. Moreover, its entire condensed representation (boundary values plus the nonzero mixed differences) can be deterministically constructed in O(n log^2(2+n)) time and space, counting exact real addition, subtraction, comparison, and ordinary O(log n)-bit word operations at unit cost.

Distinctness is not a substantive restriction: rank pairs (B[i],-i) in lexicographic order to preserve strict increasing chains for repeated values, using O(n log n) initial comparisons. Zero weights can be removed or handled by the same weak-inequality proof, but positive weights suffice for the theorem.

This yields an explicit near-linear-size weighted distance matrix for every clean interval/word, not just an oracle for random access. Consequently the core-sparse max-plus composition method from [2] applies to arbitrary real positive weights with the same near-linear (up to logarithms) accounting, rather than depending on an uncontrolled quadratic core.

## 1. Why the mixed differences are nonnegative

Use the planar alignment grid with vertices (i,j) for 0<=i,j<=n, east and north edges of zero weight. After replacing B by its value ranks, add a positive-weight diagonal edge

    (i-1,B[i]-1) -> (i,B[i])      of weight w[i]

for each input position i. Its diagonal lies within a distinct unit cell. Directed paths between the appropriate bottom and top boundary vertices correspond exactly to increasing subsequences of the permitted index interval, and have the same weights.

If a<a'<=b<b', take optimal paths for F(a,b') and F(a',b). Their boundary endpoints alternate around the rectangle: the first starts farther left but ends farther right. By planarity these paths meet at a grid vertex (diagonals do not cross in cell interiors). Swap tails at an intersection. This provides paths for F(a,b) and F(a',b') whose weights sum to the original total, so

    F(a,b)+F(a',b') >= F(a,b')+F(a',b).

The same holds when a'=b by the boundary geometry, or directly since every chain in a larger interval can split into two subchains. Thus the off-diagonal mixed differences above the matrix diagonal are nonnegative. On the diagonal, the prescribed backward extension gives D_M(a,a)=P-w[a]>0. Below the diagonal they vanish by linearity.

It is convenient to count only the off-diagonal density using a continued version. Put W(b)=sum_{i<=b}w[i], with W(0)=0. Define

    G_a(b) = W(min(a,b)) + F(a,b)    if b>=a,
           = W(b)                   if b<a.

Thus G_a(0)=0. Its jump at absolute coordinate b is

    J_a(b)=G_a(b)-G_a(b-1).

For b>a, the mixed difference of G coincides with D_M(a,b) because the constants W(a), W(a-1) cancel. For b<a, both rows of G agree locally; for b=a, G_a(a)=G_{a-1}(a)=W(a), and likewise at a-1. Hence

    J_a(b)-J_{a-1}(b) >= 0  for every a,b,
    D_M(a,b)=J_a(b)-J_{a-1}(b) for b>a,
    D_M(a,a)=P-w[a].

It follows that each absolute-coordinate jump value J_a(b) is nondecreasing through the sequence of floors a=0,1,...,n. The key accounting will use this monotonicity, not the numerical magnitude of a jump.

## 2. Single-crossing first-point envelopes

For an original point p, write E_p(t) for the optimal weight of a chain beginning at p whose indices are at most t, or zero if t<p. For any set T of possible first points, define its envelope f_T(t)=max(0,max_{p in T} E_p(t)).

The profiles are nondecreasing, and their jump at t is at most w[t]. Indeed, a maximizing chain using the new cap point t can drop that last point and retain its first-point restriction unless it is a singleton; for a singleton the old empty choice suffices. All profiles vanish at t=0.

**Single-crossing lemma.** If the values of every point in L are smaller than those of every point in R, then the set of caps t where f_L(t)>f_R(t) is a suffix (possibly empty).

This is the reversal of Korogi [1, Lemma 3.1], where higher-valued terminal points win on a prefix of left boundaries. For completeness, reflect both the index and value axes, so position p becomes n+1-p, rank B[p] becomes n+1-B[p], weight stays the same, and a first-point optimum E_p(t) becomes a last-point optimum in the reflected array with left boundary n+1-t. The lemma of [1] states for two distinct terminal values, the larger terminal strictly wins over the smaller terminal on a prefix of the left-boundary domain, with zero values after the terminal index. Reflecting back, for every p in L and q in R, E_p(t)>E_q(t) holds on a suffix. The zero case is included because both functions are zero before their own start; strict positivity of the winner ensures it is nonempty.

To lift pairwise to sets, if f_L(t0)>f_R(t0), then f_L(t0)>0 and some p in L attains it. That one p strictly beats every q in R at t0, and therefore continues strictly beating every such q for all later t. This implies f_L(t)>f_R(t) at all later t (when R is empty the same reasoning uses positivity and nondecreasing f_L). Ties may consistently favor R. No tie-sensitive witness property is required.

For a fully algebraic proof of the pairwise claim, transpose the point coordinates. For a word U of distinct values, let S_U(a,t) be its weighted optimum with values in (a,t]. We first note: if U is a suffix of VU and a>=b, then S_{VU}(a,t)-S_U(b,t) is nondecreasing in t>=a. Start before the common suffix U is appended, when the second profile is zero. Append its letters z of weight w one at a time. A cap profile f changes at t>=z to max(f(t), f(z-1)+w) if z is above its floor, otherwise is unchanged. For z<=b both profiles unchanged. For b<z<=a only the second changes, so on t>=a the new difference is min(f(t)-g(t), f(t)-c) with constant c, and remains nondecreasing. For z>a define A=f(z-1)+w and B=g(z-1)+w. The old difference at every t>=z-1 is at least A-B. On the tail where g(t)<B, the new difference is max(f(t)-B,A-B), nondecreasing. Where g(t)>=B, f(t)>=A follows from the old difference, so the new difference is the old one. These pieces join monotonically: at the transition the old difference is at least A-B and at least all preceding values f(t)-B (because g(t)<B on that preceding piece). At t<z nothing changed, and the new tail begins at least at A-B. This proves the note by induction.

Now take p in L, q in R, so B[p]<B[q]. If p<q, prepend p to every chain beginning at q; positive w[p] makes E_p(t)>E_q(t) whenever the latter is nonempty, and E_p(t)>0 for p<=t<q. The strict-win set is a suffix. If p>q, transpose the permutation to the value-ordered word whose letter at value z is the original index of z, retaining weights. Increasing chains are preserved by this transpose. A chain beginning at p has subsequent points in the suffix of the transposed word after value B[p], with transposed letters (original indices) in (p,t]; similarly for q. The suffix after B[p] contains the suffix after B[q], and the respective floors p>q. By the note, for caps t>=p their continuation-profile difference is nondecreasing. Adding w[p]-w[q] gives E_p(t)-E_q(t), still nondecreasing there. Below p, E_p(t)=0 and cannot strictly win. This proves the pairwise single crossing on the entire domain, without any geometric endpoint convention. Together with the set lifting above, it supplies an independent proof of exactly the weighted envelope property cited from [1].

## 3. Persistent jump arrays and the one-leaf splice fact

Represent each nondecreasing profile f(0)=0 by the array of jumps

    j_f(t)=f(t)-f(t-1), t=1..n.

Use a complete/padded balanced binary tree on absolute positions 1..N, N a power of two in [n,2n), with zero jumps at padding. Each tree node stores the sum of its jumps. The node at an aligned interval always represents exactly that absolute interval. A prefix sum gives f(t). Path-copying makes the tree persistent.

**One-leaf splice.** Suppose profiles f,g have a single crossing, with f(t)>g(t) exactly on the suffix [c,n], ties favoring g. Their pointwise maximum h is g on t<c and f on t>=c. Consequently

    j_h(t)=j_g(t)  when t<c,
    j_h(c)=f(c)-g(c-1),
    j_h(t)=j_f(t)  when t>c.

If the suffix is empty, h=g and there is no new jump. Otherwise there is at most one jump value for which a new leaf at an absolute position need be created, namely at c; all other leaves are reused at their original absolute coordinates.

The new jump is nonnegative as f(c)>g(c)>=g(c-1). If both input profiles have jumps bounded by w[t], then f(c-1)<=g(c-1), hence j_h(c)<=f(c)-f(c-1)<=w[c]. So the resulting profile preserves the bound, including the c=1 case with zero initial values.

Find c in O(log n) time by descending the two persistent trees simultaneously, maintaining the difference of their prefix masses at the current interval's left boundary. A test at the midpoint uses the two left-child masses; if f(mid)>g(mid), recurse left, otherwise right. First test at n; a false result returns g. For the actual construction copy O(log n) nodes on the root-to-c path, use the new leaf at c, and choose g's fully earlier subtrees and f's fully later subtrees. No subtree is moved to a different absolute location. This proves both O(log n) computational cost and the stronger at-most-one-new-leaf statement.

Point-inserting an additive constant w into all prefix-profile values at t>=p is just adding w to jump j_f(p), also one new leaf and O(log n) copied nodes.

The emphasis on absolute-coordinate leaf values is essential. Persistently storing raw profile scores with a lazy translation would not automatically give the accounting below. In the jump representation, the entire common additive translation cancels except at one boundary.

## 4. Build all suffix roots

Maintain an outer segment tree over the distinct point values. Each nonempty node stores the jump-array root of the envelope of first-point profiles at points whose values lie in its aligned band; empty nodes use a shared all-zero jump tree. Process input indices p=n,n-1,...,1, prepending each point to the currently represented suffix.

First gather the envelope H of all existing suffix first-point profiles with value > B[p]. The value suffix decomposes into O(log n) canonical disjoint bands, and successive bands can be merged in value order. Each merge is a single crossing by Section 2, and is implemented by Section 3. The accumulator remains an envelope of union of its bands, so the same property applies to the next adjacent value band. If no larger value is present use H=0.

The first-point profile of the newly prepended p is exactly

    E_p(t)=0               if t<p,
           w[p]+H(t)       if t>=p.

All old suffix points are at indices >p; hence H(t)=0 for t<=p, and forming E_p changes just the jump at p. The old first-point profiles are unchanged, because prepending a point before their prescribed first member cannot affect them.

Place E_p in the outer leaf B[p] and rebuild its O(log n) outer ancestors by merging their value-separated child envelopes. The outer root is now the optimal weighted increasing-chain profile for the suffix starting at p, as a function of cap t. Save this immutable inner root.

After n prepends we have saved all roots of t -> F(a,t), defining that function to be zero at t<a. Each prepend performs O(log n) inner mergers plus one point jump addition. By Section 3 it creates O(log^2 n) internal nodes and at most O(log n) newly created jump leaves. Across all n prepends,

    total internal nodes = O(n log^2 n),
    total leaf creations = O(n log n).

Initialize zeros in O(n) nodes or use shared-by-height zero trees; either choice contributes at most O(n) distinct absolute zero labels. Every saved profile root is persistent; even temporary accumulator nodes can be kept for the asymptotic proof. No canonical interning or hashing is needed for the stated deterministic running time.

To obtain the continued profile G_a, replace the jump prefix at positions b<=a in root F(a,.) by the corresponding prefix subtrees from the one global jump array w[b]. Since F(a,b)=0 for b<=a, no extra transition offset is needed: exactly these prefix jumps change to w[b], while all later jumps stay unchanged. Persistent prefix replacement creates O(log n) internal nodes and no new leaf values beyond the n global leaf values w[b]. Store all n+1 G roots. These costs are O(n log n).

Therefore the number of distinct pairs (absolute position b, real jump value J_a(b)) appearing across the saved G roots is O(n log n): each such pair is either the initial zero/global weight pair at b or a leaf value created by one of the O(n log n) operations. Reused leaves cannot generate a different absolute position because every splice takes subtrees from the same coordinate intervals.

## 5. Core bound and extraction

For each b, the sequence J_0(b),J_1(b),...,J_n(b) is nondecreasing by Section 1. Every positive difference J_a(b)-J_{a-1}(b) therefore gives a new strictly larger real value at that same absolute coordinate b, never seen in an earlier G root. Charge it to the distinct pair (b,J_a(b)). No two different positive differences have the same charged pair, even if values coincide between different coordinates (coordinate is part of the pair).

Section 4 bounds the total number of pairs by O(n log n); hence the number of positive off-diagonal mixed differences is O(n log n). Add at most n diagonal mixed differences of M. This proves the core bound.

To explicitly output all nonzero differences, compare each consecutive pair of continued roots G_{a-1},G_a. At any aligned segment, compare their stored masses. Every individual leaf difference is nonnegative, so equal masses imply every jump in that segment is unchanged, regardless of whether stored root pointers are identical. If masses differ strictly, recursively compare both children; at a leaf b, emit its positive difference. Each visited nontrivial path leads to at least one changed leaf; for k changed leaves, O(1+k log n) node pairs suffice, counting unchanged siblings reached on such paths. Summed over all a, this is

    O(n + (#positive differences) log n) = O(n log^2 n).

Add the n diagonal entries P-w[a]. The topmost row of M is F(0,b), and can be extracted by a linear leaf traversal of its saved root and accumulating prefix sums; the leftmost column is -Pa. All score arithmetic remains exact. Output size is O(n log n) real-word records.

This completes the theorem, including constructive time/space.

## 6. Consequences and boundaries

1. **Independent core-sparsity question.** The core-size open issue stated in [2, Appendix B.1] has a direct affirmative answer: O(n log n), without any strengthened general Monge multiplication inequality. Korogi [1] subsequently solved the 1D weighted static query issue *without bounding core size*; our result resolves the separate representation issue and supplies a composable matrix, which that paper did not establish.

2. **Composable summary of a clean word.** Transpose the geometric points of any index interval (or any clean sequence subset) and apply the theorem to its value-ordered version. The resulting matrix gives weighted LIS restricted to value interval endpoints, i.e. the exact transfer of that clean word across an index cut. Compress absent value ranks to the word's own distinct ranks (inserting absent ranks adds only boundary/diagonal information, as in [2, Lemma 36]); an interval of k active points admits O(k log k) nontrivial core entries and an O(k log^2 k)-time construction independent of weights.

3. **Max-plus multiplication.** For two consecutive words U,V, their transfer matrices compose by maximizing over an intermediate value threshold; with the large backward penalty, no inadmissible reverse threshold can improve the maximum. The core-sparse product and witness extraction results of [2] therefore apply, with explicit real-weight arithmetic. This gives a near-linear-time product when the union value coordinates are compressed and the total input words are of size k, because every child matrix has O(k log k) core. A segment tree can store such summaries with total near-linear-polylogarithmic setup/space over all nodes. This supplies a potentially important ingredient for fault-aware/dynamic LIS, but does **not** automatically give sublinear fully dynamic updates: rebuilding a root-sized matrix costs near-linear in its active points unless a further dynamic composition method is proved.

4. **Two-dimensional range LIS.** The separate WEIGHTED-RECTANGLE-LIS.md proof and FAST-WEIGHTED-RECTANGLE-LIS.md addendum provide the current exact rectangle oracle bounds. The core theorem may enable simpler near-linear preprocessing, but this implication is not automatic: querying an arbitrary rectangle involves multiplying O(log n) large summaries, and evaluating a single entry of a product is not normally polylog without additional transfer/witness indexing. No improved 2D-query bound is claimed solely from the core theorem.

5. **Weight model.** No unit expansion, integer rounding, bit packing of real values, or precision-dependent bound appears. All leaves store exactly the real jump values computed by addition/subtraction and comparisons. If only addition and comparison are primitive, represent a formal difference x-y by a pair of nonnegative sums and compare cross-additions; unit-cost real arithmetic is the natural simpler model.

## Primary references

[1] Keisuke Korogi. *Near-Linear Preprocessing for Range Weighted Longest Increasing Subsequence Queries*. arXiv:2610.20983v1 (2026). https://arxiv.org/abs/2610.20983 ; Lemma 3.1 and the Section 4 persistent-envelope construction. The paper explicitly states that it does not bound Monge core size. We use its single-crossing theorem and history construction but change the persistent representation and add the monotone-jump charging argument.

[2] Pawel Gawrychowski, Egor Gorbachev and Tomasz Kociumaka. *Core-Sparse Monge Matrix Multiplication: Improved Algorithm and Applications*. ESA 2025; full version arXiv:2408.04613v2. https://arxiv.org/abs/2408.04613 ; Theorem 1, Theorem 2, Appendix B.1 (weighted LIS core-size open question), and Lemmas 36-38. The O(n log n) bound established above is on the weighted matrix core, not merely on its numeric query oracle.

## Related-work correction (Dec 26, follow-up search)

Jaehyun Koo and Dario Moschetti, Near-Linear Time Maximum Weight Clique for Objects Inscribed in a Circle, arXiv:2611.37563v1 (27 Nov 2026), https://arxiv.org/html/2611.37563v1, already proved the weighted compatible bichromatic quadrant structure (Theorem 6), interval variant including weighted range LIS (Corollary 8), and O(n log^2 n) weighted circle/circular-arc/clique (Corollaries 2–3), more generally circle trapezoids and polygon-circle graphs (Theorems 1 and 4). Their Section 5 Lemmas 20–21 and the persistent outer segment tree implement exactly the scalar range-add and true-min chmax collapsed lazy primitive independently rediscovered here. Credit their prior algorithm; do NOT claim novelty of that primitive or those previously solved bounds. Their Sections 1.1 and 1.3 explicitly state that a subquadratic weighted core-size bound was not known, and mention the O(n) WLIS core question. The structural core bound and explicit extraction via newly created absolute jump values here are separate contributions, as are the general sparse weighted alignment transitions with many diagonals per column / horizontal reward bands, and the arbitrary rectangle oracle via normalized planar valley, adjacent-floor interpolation, and stored-root component decomposition. Cite Koo–Moschetti for the lazy technique in all manuscript uses.

Focused primary-source comparison found Tiskin's rational fixed-score expansion and unit-Monge results, Gawrychowski–Gorbachev–Kociumaka (ESA 2025, arXiv:2408.04613) core-sensitive multiplication, Gorbachev–Kociumaka (STOC 2025) integer-cost core bounds O(W times perimeter), Gorbachev (arXiv:2610.01311v2) approximation schemes for general arbitrary-real dense boundary cores, Carmel–Tsur–Ziv-Ukelson (CPM 2016, DOI 10.4230/LIPIcs.CPM.2016.17) almost-Monge nonplanar bridge extension with bounded integer costs/dense-grid time, and Sakai (TCS 2022, DOI 10.1016/j.tcs.2022.02.004) quadratic-time unit substring-substring oracle. No identical sparse arbitrary-real explicit supplied diagonal plus horizontal-band model theorem was located in this follow-up search. Claim the actual scope, not subquadratic for dense full edit-distance input.
