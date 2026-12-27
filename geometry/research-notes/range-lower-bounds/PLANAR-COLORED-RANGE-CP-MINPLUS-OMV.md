# Exact planar bichromatic range closest pair: min-plus and OMv reductions

## Overview

We study a 2D point set with exactly two fixed colors, red and blue, exact Euclidean distance. A query axis-aligned rectangle Q requests the closest pair consisting of one red point and one blue point, both in Q. Returning an actual pair is the standard convention; if no bichromatic pair is present, return infinity/none.

Two independent results:
1. Static exact queries already for vertical strips, with preprocessing P(N) and query Q(N), would compute r-by-r min-plus product in time O(P(2r²)+r² Q(2r²)+r²), even for polynomial-bit integer coordinates. In particular nearlinear preprocess and polylog exact query would yield near-quadratic min-plus product, an important open improvement. This is a reduction, not an assertion of the (now false) classical cubic APSP exponent conjecture.
2. Fully dynamic exact queries even for a vertical halfplane (hence rectangles) have an OMv conditional polynomial update/query tradeoff: exponents u+q≥1, up to subpolynomial factors, assuming polynomial preprocessing and ordinary online Boolean matrix-vector multiplication conjecture. The reduction only inserts/deletes blue points (red static), and coordinates are polynomially bounded positive-distance integer coordinates; it holds even with fixed known coordinate universe, not only arbitrary real. Thus both update/query O(N^{1/2−epsilon}) is excluded conditionally.

This distinguishes colored exact range CP from uncolored planar range CP (our polynomial-spread algorithm is deterministic polylog). It is not a restriction of ordinary whole-set dynamic BCP, which has polylog amortized algorithms.

Prior: Jie Xue, *Colored range closest-pair problem under general distance functions*, SODA 2019, DOI 10.1137/1.9781611975482.24, https://arxiv.org/abs/1807.09977. The paper provides efficient (1+eps)-approximate orthogonal CRCP with nearlinear space and polylog query for fixed eps. Its section 6, Theorem 6.1, shows that even with only 2 colors there can be Omega(N²) distinct candidate pairs over all strip or all quadrant queries. It explicitly calls exact CRCP difficult but does not establish a computational-time lower bound. Our reductions strengthen the obstruction from explicit candidate sets to matrix computation implications. The approximation scheme is not contradicted: our reductions require exact comparisons to row-specific very fine thresholds and exact ordering of additive offsets. Focused searches for CRCP min-plus/OMv reductions found SODA19 candidate bound and later static uncolored work but no identical reduction; not an exhaustive novelty claim.

## 1. Dynamic OMv: one x-boundary, y-coded column and row penalty

Let A be an a-by-b Boolean matrix. The task is to process an online Boolean vector v of length b and report all a bits of Av before the next vector arrives. The multiplication is Boolean OR of AND. Initially red set contains one point for each 1-entry:
    R_{u,k} = (-u, L k + D + C(a-u))
where 1≤u≤a and 1≤k≤b.
Define blue marker
    B_k=(0,Lk)
and make it live iff v_k=1. Red set never changes. Use constants C=a+2, D=C, L=4(D+Ca+a+2), all positive integers. These are polynomial in a. Initial red and possible blue point count ≤ab+b. Euclidean squared distances exact.

For output row i choose vertical halfplane x≥−i (or strip [−i,0] with all y, or a bounded rectangle [−i,0]×[Y_min,Y_max] covering all possible y coordinates). This includes all live blue markers and exactly red rows u≤i. All x-boundary equalities included; integer coordinates allow half-integral separators if the data structure uses strict/open ranges. No other colors.

For matching column k, squared distance of R_{u,k},B_k equals
    f(u)=u² + [D+C(a-u)]².
For 2≤u≤a let z=D+C(a-u)≥D. Then
    f(u-1)-f(u) = -2u+1 + 2Cz+C² > 0
by the chosen C,D. Hence f is strictly decreasing in row index, with integer separation at least 1 between different rows. For a different column k'≠k,
    |y(R_{u,k})-y(B_{k'})| ≥ L - (D+Ca)
    > D+Ca+a ≥ sqrt(f(u')),
for every row u'. Thus every different-column pair is strictly larger than every same-column pair. This remains true if no same-column live pair exists; then all available pairs exceed every row threshold. Same-color pairs are excluded by definition, even if much shorter.

Query answer for row i is less than squared threshold f(i)+1/2 iff the true output bit equals 1. 
- If some k has A_{i,k}=v_k=1, that matching pair is present and has squared distance f(i), below threshold.
- Conversely any same-k present pair from row u<i has f(u)≥f(i)+1, above threshold; no row u>i lies in query. Every different-k pair lies above threshold as well (strict integer-separated squared distances). If no pair exists, infinity also above threshold.
If oracle returns witness, can simply check whether its red row equals i and columns match; distance threshold proof ensures this criterion. Thus all a bits computed by a geometric queries per vector, after ≤b edits of blue marker presence.

The largest coordinate is O(L b + Ca) polynomial in a+b, and all points distinct (there may be coordinate ties in x or y, but no coincident full points since red x<0 and different red k separated by L). Positive intersite distance ≥1. Hence the hardness applies to polynomial spread, fixed universe, fixed colors, and insertion/deletion only of one color. A halfplane query is an anchored rectangle variant, stronger than needing arbitrary four sides. If an update model supports recoloring with activation flags, this still applies without recoloring.

## 2. Formal exponent tradeoff and preprocessing

Ordinary OMv conjecture (Henzinger, Krinninger, Nanongkai, Saranurak, *Unifying and Strengthening Hardness for Dynamic Problems via the Online Matrix-Vector Multiplication Conjecture*, STOC 2015, https://arxiv.org/abs/1511.06773) states that for every fixed epsilon>0 there is no randomized algorithm with bounded error computing r online Boolean matrix-vector products of a fixed r-by-r matrix in O(r^{3-epsilon}) total time. All output bits for a vector must be returned before next vector is revealed. We only invoke this ordinary conjecture, not SETH or the original APSP conjecture, not a hinted/offline vector variant.

Assume fully dynamic geometric operation bounds U(N)=N^{u+o(1)} amortized expected update, Q(N)=N^{q+o(1)} query (worst or amortized as appropriate), u,q≥0, with polynomial initialization P(N)=O(N^p) for finite constant p. For exact Las Vegas or bounded-error randomized data structures in the usual model, use independent repetitions plus majority on the resulting Boolean bits to reduce error to inverse polynomial in r; logarithmic factor absorbed. Expected running time may be converted to bounded-error bounded time via Markov cutoff with constant factor loss. If a model gives guarantees only against oblivious operation sequences, our entire sequence for any fixed input matrix/vector sequence is independent of its random bits (we make all row queries unconditionally), so applies.

For square r-by-r matrix split into row blocks size a≈r^s and column blocks size b≈r^t, where s,t>0 with s,t≤1 chosen below. Replicate geometric structures from Section 1 per (rowblock,colblock), padding partial blocks by all-zero entries. Number of instances O(r²/(ab)) and each N=O(ab+b)=O(ab). Initialize all before receiving any vector. Time O(r² (ab)^{p-1}) for p≥1 (if p<1 replace by 1 for reading), i.e. r^{2+(s+t)(p-1)+o(1)}. For each of r online vectors, update blue markers for its column block in every applicable structure, at most b edits per structure. Then ask every local row query and OR over local column-block answers. Thus global output vector completed before receiving next. Total dynamic time:
    O~(r³/a · U(O(ab)) + r³/b · Q(O(ab)))
    = r^{3-s+(s+t)u+o(1)} + r^{3-t+(s+t)q+o(1)}.
If u+q<1, choose a constant rho with u<rho<1-q, set s=rho*lambda,t=(1-rho)*lambda for small constant lambda>0 so s,t≤1 and lambda(p-1)<1 (e.g. <1/2). Then both operation exponents and preprocess exponent strictly smaller than 3, contradict ordinary OMv. This proves tradeoff u+q≥1 for any fixed polynomial preprocessing. With nearlinear preprocessing, square instances already suffice to exclude simultaneous u,q<1/2; aspect-ratio blocking justifies stronger sum and larger polynomial preprocess. The reduction never uses future vectors. For dynamic operations that are guaranteed to support arbitrary real coordinates and comparison RAM, integer inputs are allowed, so same implication.

As usual for fine-grained conjectures, geometric upper bound measured in a unit-cost real RAM must be simulatable in the computational model of OMv on polynomial-bit integer inputs, or conjecture stated in same model. This excludes circumventing the reduction with unsupported real-word unlimited bit-packing primitives. The reduction itself performs ordinary exact polynomial-bit arithmetic and comparisons. Standard geometric data structures employing fixed-degree predicates, comparisons, and bounded-word indices have this interpretation. If arbitrary opaque unit-cost real operations are allowed, state the matching-model OMv assumption explicitly.

## 3. Static planar vertical-strip CRCP implies min-plus product

Given arbitrary real r-by-r matrices A,B, shift every entry of each matrix by its own global minimum, storing both offsets so final product can be shifted back. Thus all values lie in [0,H], H≥1 chosen by a scan. (For even negative arbitrary values, shifts are valid because min over A_ik+B_kj changes by same scalar for every k.) Choose
    C=4(H+r+1),  D=C,
    L=4(D+2Cr+2H+2r+1).
Create r² red points and r² blue points:
    R_{u,k}=(-u, Lk + D + C(r-u) + A_{u,k}),
    B_{k,v}=(v, Lk - C(r-v) - B_{k,v}^{matrix})
for u,k,v∈[1,r], writing matrix entry with superscript to distinguish point label. Red x negative, blue x positive; all points stable IDs. y coordinate uses column/intermediate label k as a large band and additive data/row penalties as smaller offsets.

For product entry (i,j), query strip x∈[−i,j], all y. Thus red rows u≤i, blue columns v≤j. Use finite y range enclosing the complete data, or half-integer x boundaries −i−1/2,j+1/2 if open-range convention. 

Every pair with equal intermediate k has positive vertical difference
    z_{uvk}= D + C(2r-u-v) + A_{u,k} + B_{k,v}^{matrix}
and horizontal absolute difference u+v≤2r. Its true length is between z and z+(u+v) ≤ z+2r. The largest such length over all u,v,k is at most
    M = D+2Cr+2H+2r.
For different labels k≠k', vertical absolute difference at least
    L - (D+2Cr+2H) > M,
so different-label pairs cannot minimize when any matching pair exists. Every matching label in rows i,j is present, so this exclusion is strict.

Now let Z0=D+C(2r-i-j). For matching k with u≤i,v≤j but (u,v)≠(i,j), we have z_{uvk}≥Z0+C (entries nonnegative, one old index costs ≥C). Every desired matching pair (i,j,k') has distance at most Z0+2H+2r. Since C>2H+2r, every older row/column pair is strictly longer than every desired row/column matching pair. The selected closest bichromatic pair therefore necessarily has endpoints R_{i,k},B_{k,j} for some single k (no wrong rows, columns, intermediate labels).

Among desired pairs, horizontal difference i+j is constant, and vertical difference Z0+A_{i,k}+B_{k,j} is positive. Squared distance (i+j)²+(Z0+A+B)² strictly increasing in the matrix sum. Thus any exact minimizer k is also min-plus minimizer. Read original matrix values of the returned endpoints and recover exact product value, then restore initial two global minimum offsets. No square root required when oracle returns witness.

If oracle supplies only exact numerical distance, mathematical recovery is sqrt(distance²-(i+j)²)-Z0 plus offsets; general real model allowing exact square root suffices. For integer entries and squared-value-only oracle without sqrt, binary search the integer sum in [0,2H] by comparison to (i+j)²+(Z0+s)², taking O(log(H+2)) additional steps. Standard witness-returning query avoids this issue entirely.

Coordinates have magnitude O(rL+2Cr+H) = O(r²(H+r)), hence polynomially bounded if input integers have O(log r) bits. All arithmetic constructing points consists of constant number additions/multiplications by O(log r)-bit integers per point, preserving O(B+log r)-bit size for integer/rational input bit length B (constant number of rational operands per point). Distinct full positions guaranteed by x sign and separation L of y bands within each fixed x row/column. Integer inputs have minimum positive distance ≥1. For arbitrary real inputs no discretization is needed. If input includes infinities one may restrict theorem to finite matrices (general arbitrary finite min-plus already difficult), or replace infinities with dominating real penalty chosen from finite entry bounds and detect invalid products.

One static geometric instance N=2r², preprocessing P(2r²), then r² strip queries. Construction and reading/writing product O(r²). Thus runtime O(P(2r²)+r² Q(2r²)+r²). This also gives implication for offline simultaneous queries when geometry algorithm is batched. If P=N^{1+o(1)} and Q=N^{o(1)}, min-plus is r^{2+o(1)}. If Q=N^{q+o(1)}, cost r^{2+2q+o(1)} under nearlinear preprocess. Classical cubic APSP conjecture has been refuted as of October 2026 (Alman and Vassilevska Williams, https://arxiv.org/abs/2610.06783); do not describe r^{3−epsilon} itself as contradictory. The implication to near-quadratic exact min-plus remains strong and quantifies possible improvement directly. Dynamic result above uses the distinct ordinary OMv conjecture.

## 4. Why no contradiction with ordinary 2D uncolored and approximate colored bounds

The construction deliberately uses same-color pairs that may be much shorter than any allowed bichromatic pair. This disables packing lemma used in exact uncolored planar RCP. It also disables opposite quadrant constant-nearest lemma with red/blue eligibility only: many nearby same-color sites need not produce a valid pair. The requested two colors are fixed, not arbitrary label count. Both reductions allow degenerate vertical x alignment, which query conventions and exact models support; if needed tiny polynomial rational perturbations preserving all strict inequalities can remove coordinate ties for Boolean OMv, but no such perturbation is needed.

SODA 2019 (1+eps)-approximate query returns a feasible pair possibly with a wrong row or column nearest to the true desired matching sum; our coarse row penalties guarantee strict exact comparisons, not a constant multiplicative gap uniform in r and data values. An eps shrinking polynomially in n could restore correctness but their time and space depend polynomially on 1/eps. Therefore no conflict. 

The upper-bound question of exact nearlinear-space colored RCP is genuinely different from plain planar BCP. A straightforward large-canonical-block algorithm can reach update/query exponent sum one using superlinear space; the independent addendum discusses it. The OMv lower bound is a tradeoff, not a space lower bound or proof that nearlinear space is impossible at the frontier.
