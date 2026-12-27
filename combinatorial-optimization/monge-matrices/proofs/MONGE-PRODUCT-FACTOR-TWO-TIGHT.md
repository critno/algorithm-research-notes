# The factor two in core-sparse Monge matrix multiplication is asymptotically tight

26 December 2026. Resolves negatively the proposed constant-factor strengthening in Gawrychowski--Gorbachev--Kociumaka, Core-Sparse Monge Matrix Multiplication: Improved Algorithm and Applications, ESA 2025, DOI 10.4230/LIPIcs.ESA.2025.74, full version arXiv:2408.04613v2 Appendix B.1. Their Theorem 1 proves delta(A⊗B)<=2(delta(A)+delta(B)); Example 16 gives only finite excess 6>2+3. Appendix B.1 asks whether a coefficient c<2 plus a near-linear additive term holds for arbitrary n×n Monge matrices. Our explicit construction rules out EVERY such c<2, in fact even with additive o(n²), with polynomially bounded integer entries.

## Theorem
For every fixed real 0<=c<2, there exist arbitrarily large n and square n×n integer Monge matrices A,B, entries of magnitude poly(n), such that
    delta(A⊗B) - c(delta(A)+delta(B)) = Omega(n²).
Here delta counts nonzero adjacent mixed differences (core size). Consequently no universal inequality delta(A⊗B)<=c(delta(A)+delta(B))+o(n²) with c<2. This proves the GGK sharp coefficient two, even permitting near-linear additive error. Moreover padding by duplicates yields the same obstruction with core density Theta(n^e) for every fixed 1<e<2 (against quasi-linear additive error).

The construction has three very simple stages: an unbalanced 3-row example with ratio approaching two; balance by swapping/transposing two copies in anti-diagonal output blocks; and triangular density tiling which amplifies the excess to quadratic.

## 1. Conventions
For min-Monge matrix A with p rows and q columns, write density
    d_A(i,j)=A(i+1,j)+A(i,j+1)-A(i,j)-A(i+1,j+1)>=0
for 0<=i<p-1,0<=j<q-1. Any nonnegative density array defines a zero-top-row, zero-left-column Monge matrix by
    A(i,j)=-sum_{a<i,b<j} d_A(a,b).
An intermediate-index bias h(j) added to B(j,k) uniformly in k does not change its density; use product C(i,k)=min_j[A(i,j)+B(j,k)+h(j)].

Call an interface balanced when for every intermediate density coordinate j, the column mass sum_i d_A(i,j) equals the row mass sum_k d_B(j,k). Write Q(b) for cumulative mass through layers j<b, T0=Q(q-1) total.

## 2. A 3-row gadget approaching ratio two
Fix integer q>=3. Local A0 is 3×q, B0 q×q, both zero boundaries. Let U,V be positive integers >2q (e.g. U=V=4q). Set
    d_A0(0,0)=U, d_A0(1,q-2)=V,
all other entries zero. B0 density has value 2 on each adjacent diagonal (j,j), j=0..q-2, zero elsewhere. Thus B0(j,k)=-2 min(j,k). Choose bias
    h(j)=j+U*[j>=1].
Then effective A0 row profiles plus h are
    row0: j+U*[j>=1],
    row1: j,
    row2: j-V*[j=q-1].
When multiplying, row0 always uniquely chooses j=0 (U large), row1 uniquely j=k (score j-2 min(j,k), decreasing until k and increasing afterward), row2 uniquely last j=q-1 (V large). Therefore local product C0 rows are
    C0(0,k)=0,
    C0(1,k)=-k,
    C0(2,k)=(q-1)-V-2k.
Both rows of its adjacent density have value 1 for every k=0..q-2. Hence
    delta(A0)=2, delta(B0)=q-1, delta(C0)=2(q-1).
Ratio tends to 2 but only linear density in maximum dimension, so alone does not defeat additive near-linear bound. A0/B0 interface is unbalanced (A mass concentrated in layers 0 and q-2, B uniform), addressed next.

## 3. Balanced anti-diagonal pairing trick
Construct A1 of size (q+2)×q by vertically concatenating *density arrays* of A0 then B0^T. First has 2 density rows, second q-1 density rows, total q+1. Construct B1 q×(q+2) by horizontally concatenating density arrays of A0^T then B0. Again density widths 2 and q-1. This means the corresponding matrix blocks share the boundary row or column, no extra density gap. Matrices zero boundaries.

Both intermediate density mass vectors are now equal, since A1 column masses = A0 column masses + B0 row masses, and B1 row masses exactly same. Thus balanced. Let Q_A0(j)=sum_{a<2,b<j}d_A0(a,b) cumulative original A0 column mass. Use intermediate bias
    h1(j)=h(j)+Q_A0(j).

For top-right output block i=0,1,2 and column 2+k (0<=k<q), A1(i,j)=A0(i,j); B1(j,2+k)=B0(j,k)-Q_A0(j), because all density columns of A0^T have been included before the local B0 copy. Bias cancels Q_A0, so this block equals C0 exactly.
For bottom-left block row 2+x (0<=x<q), col k=0,1,2, A1(2+x,j)=B0^T(x,j)-Q_A0(j); B1(j,k)=A0^T(j,k). Again cancellation, product block equals C0^T. Internal density coordinate sets of the two blocks are disjoint (first 2 rows / last q-1 cols; last q-1 rows / first 2 cols).
Therefore balanced gadget:
    delta(A1)=delta(B1)=q+1,
    delta(C1)>=4(q-1).
Ratio again tends to 2, now with exactly balanced interface. All entries integer, and q will be fixed depending only on desired c<2.

This balancing trick is why anti-diagonal blocks were used: both products see the same preceding cumulative mass shift, unlike diagonal stacking.

## 4. Triangular tiling lemma: quadratic amplification of any balanced gadget

Let A_g be p×q, B_g q×r, zero boundaries, balanced densities with cumulative interface Q(b), total T0, bias h(b). Let gadget product C_g as above. For t>=1 construct larger matrices of dimensions (tp)×(tq) and (tq)×(tr). Coordinates i=(I,a), j=(J,b), k=(K,d), with coarse indices in [0,t), local in [0,p),[0,q),[0,r).

For A density tile (I,J), activate iff I<=J: copy all local gadget positive entries at local (a,b) with a<p-1,b<q-1, and add one large corner density L at (p-1,q-1). For B density tile (J,K), activate iff K<=J: copy B gadget and add L at (q-1,r-1). All other densities zero. Omit any corner outside final global density domain (last row or col of entire matrix). Such omissions only reduce input counts and never appear in prefix sums of valid entries. Matrices zero boundaries. Define T=T0+L even integer so large that T/2 dominates all local residuals below; e.g. T>100(t+1)(T0+max_b |h(b)|+1), L=T-T0. Add j-only bias
    H(J,b)=(T/2)J²+J Q(b)+h(b)
to B'(j,*), preserving density.

Number of active tiles in each input is S_t=t(t+1)/2. Immediately
    delta(A')+delta(B') <= S_t (delta(A_g)+delta(B_g)+2).     (1)

We prove every output block (I,K) with I+K<t has internal p×r product C_g plus separable row/column terms, hence
    delta(A'⊗B') >= S_t delta(C_g).                           (2)

Define Z(I,J)=sum_{u=0}^{I-1}max(0,J-u), the number of fully included active density tiles prior to coarse row I and coarse col J. Their summed mass exactly T Z(I,J), since each complete tile contributes T. Any partial tile excludes its large corner, and partial contributions bounded by (I+J+1) T0 for A; similarly B with Z(K,J). Thus for fixed output (I,a),(K,d), score as function of intermediate (J,b) is coarse
    f(J)=T[-Z(I,J)-Z(K,J)+J²/2]
plus residual with absolute magnitude O(tT0+max|h|), indeed <=(5t+2)T0+max|h| including JQ(b). Consecutive difference
    f(J+1)-f(J)=T[J+1/2 - min(I,J+1)-min(K,J+1)].
For J<max(I,K) at least one min equals J+1, so difference <=-T/2. For J>=max(I,K) it is T[J+1/2-I-K], negative through J<I+K and positive at J>=I+K. Therefore unique minimum J*=I+K when I+K<t, gap >=T/2 to every other J. Our choice of T makes this coarse gap exceed twice residual bound, so every actual minimizing intermediate index has coarse group J*.

Expand the exact partial sums at J*=I+K, which is at least I,K. Let P(a)=local A density mass in rows <a, R(d)=local B density mass in columns <d. Then
    A'(I,a;J*,b)
    = -T Z(I,J*) -(J*-I)P(a) - I Q(b) + A_g(a,b).
Explanation: partial row group I has exactly J*-I prior active column tiles, partial column group J* has I prior active row tiles, and current local prefix is the gadget. Similarly before bias,
    B'(J*,b;K,d)
    = -T Z(K,J*) -(J*-K)R(d) - K Q(b) + B_g(b,d).
Adding H(J*,b) cancels the b-dependent cross term:
    (-I-K+J*)Q(b)=0
because of balance and choice J*. Remaining b-dependent score is exactly A_g(a,b)+B_g(b,d)+h(b), with coarse constant f(J*), row term -(J*-I)P(a), column term -(J*-K)R(d). Minimizing b gives claimed local product plus separable shifts; shifts do not affect internal densities. Number of output blocks I+K<t is S_t, their internal density cells disjoint, proving (2).

All matrices constructed from nonnegative densities and row bias are Monge. The large corner trick ensures coarse optimization independent of arbitrary local biases. This lemma works for ANY balanced gadget; not specific to the previous anti-diagonal pairing.

## 5. Factor-two tightness and models

Apply tiling to A1,B1,h1 from Section 3, dimensions p=r=q+2 and intermediate q. Equations (1),(2) give
    delta(A')+delta(B') <= 2(q+2) S_t,
    delta(A'⊗B') >= 4(q-1) S_t.
Hence ratio ≥ 2(q-1)/(q+2), approaches 2 as fixed q grows. For any chosen c<2 choose fixed q large enough that 4(q-1)-2c(q+2)>0. Then
    delta(C')-c(delta(A')+delta(B')) >= [4(q-1)-2c(q+2)] S_t=Omega(t²).
Pad matched intermediate dimension tq to n=t(q+2) by duplicating last A column and matching last B row (including bias). This adds zero density in duplicate layers, old densities remain, and product unchanged because duplicate candidate costs identical. Output row and col dimensions already n. Thus square matrices with excess Omega(n²).

For fixed q, gadget masses/bias fixed constants, T=O(t) can be chosen, full prefix integration O(T t²)=O(t³). Entries polynomial in n and integer (T even), so O(log n) bit representation. If nonnegative entries desired, add a sufficiently large constant to each input matrix; density unchanged, product shifts by constant only. The factor-two upper is GGK Theorem1, so our lower identifies exact worst asymptotic coefficient (not merely a lower bound on c).

For any fixed e∈(1,2), further pad by duplicates to square side n'=Theta(n^(2/e)): append duplicate rows and columns at outer endpoints, and matched duplicate intermediate indices. Core counts unchanged and product repeats original outer edges. Thus input density Theta(n'^e) (actual tile counts also Omega(t²)); excess Omega(n'^e) beats any near-linear additive. The theorem is not a claim about density O(n polylog n) where additive might mask the effect.

## Primary source and validation
Gawrychowski--Gorbachev--Kociumaka, Core-Sparse Monge Matrix Multiplication: Improved Algorithm and Applications, ESA 2025, DOI 10.4230/LIPIcs.ESA.2025.74; full version https://arxiv.org/html/2408.04613v2, Theorem1, Example16, Appendix B.1 (last paragraphs). They prove coefficient2 and explicitly propose any c<2 plus quasi-linear additive as route to weighted LIS core bound. Our independent weighted LIS Theta(n log n) result shows the LIS-specific structural improvement is possible, but this general-product route provably cannot improve c. Focused literature search 26 Dec found no prior asymptotic coefficient-two construction.

All three stages have elementary arithmetic proofs. Earlier route (MONGE-PRODUCT-ASYMPTOTIC-LOWER.md) constructed weaker balanced gadgets and numerically verified triangular tiling; its analytic gadget lower3/2 is superseded by the present anti-diagonal pairing trick. New proof requires no optimized numerical gadget or random search.

## Direct independent numerical sanity
Exactly evaluated full constructed matrices with q=3,5,10,30 and t=1,3,5 in plain integer arithmetic (all values within 2^53). All 12 cases had no negative product density, zero wrong coarse witness groups for target blocks, internal core count >=4(q-1)S_t, input core sum <=2(q+2)S_t. Example q=30,t=5: δA=δB=475, δC=1789, 1755 of those within guaranteed triangular output blocks (lower bound 1740), ratio 1.883. This check is not part of the asymptotic proof.


## General balancing and variable-density remarks
The anti-diagonal pairing of Section 3 works for ANY rectangular Monge pair, not only the 3-row example. Subtract additive row/column boundaries to obtain zero-boundary A0,B0 and one intermediate bias h (original product differs only by outer row/col offsets). Vertically concatenate densities A0 then B0^T, horizontally concatenate A0^T then B0, bias h+Q_A0. Resulting dimensions (p+r-1)×q and q×(p+r-1), balanced interface, input core counts doubled exactly. The original C and C^T are copied into disjoint internal density blocks by precisely the same cumulative-mass cancellation. Thus the worst possible multiplicative ratio among balanced-interface rectangular pairs has the same supremum as general pairs (up to size padding). This is a useful standalone construction.

Also the triangular tiling preserves balance globally in our square outer-dimension case: for each coarse intermediate group J, A active row tiles I<=J and B active col tiles K<=J are equally numerous; local interface masses and large corner masses match, including symmetric omission at final boundaries. Duplicate padding adds matched zero layers. Hence even imposing balanced interface does NOT improve the sharp factor two.

For growing q,t, the explicit family has n=(q+2)t, input core count Theta(q t²), and ratio at least 2(q-1)/(q+2)=2-O(1/q). Choosing q approx n^(2-e), t approx n^(e-1) for fixed 1<e<2 gives delta(A)+delta(B)=Theta(n^e) and ratio 2-o(1) directly, without padding; weights remain polynomial (U,V=4q, T=O(tq), integrated values O(poly(n))). At e=3/2 the integer core-count gap from twice input is O(n) in this lower construction. These are representation lower bounds, not a runtime lower bound for all matrix multiplication procedures.

## Optional strengthening: doubly stochastic densities

The same asymptotic coefficient 2 lower bound holds even when the two square inputs have nonnegative doubly stochastic core-density arrays (every row and column sum exactly one). This is a structural statement about rational fractional density, not unit permutation density.

Given a square d-by-d nonnegative density array D, first scale both original operand arrays by the same sufficiently small positive rational constant so every row/column sum is at most one; scale all original row/column offsets and intermediate biases too, preserving the core support and the product support. Write r_i=1-sum_j D(i,j), c_j=1-sum_i D(i,j). Complete D as the upper-left block of a 2d-by-2d density array:

    D' = [ D        diag(r) ;
           diag(c)  Q       ],

where Q has row sums 1-c_i and column sums 1-r_j. These sums are nonnegative and have equal totals. Greedy transportation (successively fill the lesser remaining supply or demand) constructs Q with at most 2d-1 nonzero entries. Thus D' is doubly stochastic and its support exceeds that of D by at most 4d-1. Apply this separately to the two square operand densities; the completed matrix dimensions are 2d+1. For a completed operand, the normalized zero-boundary Monge matrix restricted to its first d+1 original row/column indices is exactly the original normalized matrix, since the extra density entries lie outside the original core block. Extend original row/column offsets arbitrarily to dummy coordinates, and add sufficiently large positive intermediate bias to all new middle indices (strictly greater than d). Because all matrices are finite, choose the bias larger than the maximum difference between any original-index candidate and any dummy-index candidate over original output coordinates. Then the original top-left output block equals the old product, and its positive core entries are retained. Row/column offsets do not affect density. Added core support is O(d), while the dense family above has delta_A+delta_B=Theta(d^2) and gap Omega(d^2). The new dimensions only double, so every fixed c<2 still fails with additive o(n^2). Original integer arrays polynomially bounded: use a common integer scale denominator and polynomially large dummy bias; completion entries have that common denominator. This also ensures two operands' shared intermediate marginals are identically one.

