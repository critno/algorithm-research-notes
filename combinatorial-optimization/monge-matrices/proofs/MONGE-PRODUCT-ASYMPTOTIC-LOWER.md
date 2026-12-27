# Asymptotic coefficient >1 for general core-sparse Monge multiplication

26 December 2026. General Monge product core-size question from Gawrychowski--Gorbachev--Kociumaka ESA2025 / arXiv:2408.04613v2. Their Theorem 1 gives delta(A⊗B)<=2(delta(A)+delta(B)). Appendix B.1 considers whether a factor c<2 plus an additive near-linear term can hold. Example 16 gives only a small counterexample to bare additivity (6 vs 5). We prove a superlinear additive excess and a constant lower on c: any bound for arbitrary n×n Monge matrices of form delta(A⊗B)<=c(delta(A)+delta(B))+o(n²) requires c>=27/23. In particular c=1 with any quasi-linear additive allowance is false. We do NOT refute every c<2, and the general factor-two question remains open. This result is independent of weighted LIS's tight Theta(n log n) core theorem.

## 1. Notation and explicit balanced gadget

For a min-Monge matrix A, positive density d_A(i,j)=A[i+1,j]+A[i,j+1]-A[i,j]-A[i+1,j+1]. With zero top row and left column, A[i,j]=-sum_{a<i,b<j}d_A(a,b). Let C=A⊗B min-plus product. Adding a bias h(j) to intermediate row B[j,*] leaves its density unchanged and gives C(i,k)=min_j(A[i,j]+B[j,k]+h(j)).

Balanced interface means column mass sum_i d_A(i,j) equals row mass sum_k d_B(j,k) for each intermediate density coordinate j. Define Q(b)=mass in interface columns j<b, equal to B rows j<b. Total T0=Q(q-1).

Explicit dimensions p=q=r=10, zero boundaries. Nonzero d_A triples (i,j,value):
(0,0,56), (1,2,14), (2,4,30), (3,2,28), (3,6,44),
(4,2,28), (4,6,44), (6,4,30), (7,6,66), (8,6,77).
Nonzero d_B triples (j,k,value):
(0,3,7), (0,4,14), (0,5,21), (0,7,14),
(2,1,25), (2,2,20), (2,6,25), (4,2,24), (4,5,36),
(6,0,21), (6,3,21), (6,4,42), (6,8,147).
Bias h=[60,443,133,684,198,275,563,422,1303,2155].
Both interface mass vectors are [56,0,70,0,60,0,231,0,0], sum 417. Exact computed product density (9×9):
    0 0 0 0 4 21 5 14 12
    0 0 0 0 0 0 14 0 0
    0 0 0 0 0 7 6 0 17
    0 0 5 7 10 6 0 0 44
    0 13 15 0 2 23 0 0 19
    0 0 0 0 0 0 0 0 0
    0 0 7 0 23 0 0 0 0
    0 11 17 21 17 0 0 0 0
    21 1 0 0 0 0 0 0 0
Thus delta(A)=10, delta(B)=13, delta(C)=27.

One can prune intermediate indices not chosen as smallest witness for any C entry, retaining [0,2,4,5,7]. Deleting others preserves product entries and merges adjacent density layers (sum of nonnegative vectors), never increases cores, preserves balance. Here each merged layer contains one original positive-mass layer, so counts remain 10,13. New p=r=10, q=5, h=[60,133,198,275,422], Q=[0,56,126,186,417]. For each adjacent j, 0<=h(j+1)-h(j)<=2(Q(j+1)-Q(j)). Hence h nondecreasing and h−2Q nonincreasing, S=h_last−h_first=362∈[0,2T0]. All calculations reproducible via the displayed density-to-matrix summation and direct min-plus multiplication; no unverified oracle. The reduced gadget is sufficient below.

## 2. Block diagonal repetition with no extra core cost

Take g repeated identical balanced gadget density blocks on A's and B's main block diagonal, all other density entries zero. Each block has p rows/q intermediate positions for A and q intermediate positions/r columns for B; boundary density row/column between successive blocks are zero. Dimensions gp×gq and gq×gr. Matrices still zero boundaries and negative integrated densities; add intermediate bias h'(J,b)=J S+h(b) at intermediate group J∈[0,g), local b∈[0,q). Balance across interface still holds (zero mass in inter-block density layers). Counts exactly g delta(A),g delta(B). Need prove C's diagonal block I has local original C plus constant.

At output coordinates i=(I,a), k=(I,c), compare intermediate j=(J,b). Let P_A(a) be total local A density in rows <a; Q_B(c) total local B density in columns <c. R_A(a,b),R_B(b,c) are local 2D prefix sums of density.
- If J=I, score equals I(-2T0+S)+h(b)-R_A(a,b)-R_B(b,c), i.e. desired local product plus constant.
- If J<I, both local row/col are later than whole intermediate block, score J(-2T0+S)+h(b)-2Q(b). Since S<=2T0 and min(h−2Q)=h_last−2T0, its minimum among J<I is attained at J=I−1 with value I(-2T0+S)+h_first, the current-block b=0 candidate. Thus cannot beat current.
- If J>I, both local row/col preceding it, score -2I T0-P_A(a)-Q_B(c)+J S+h(b). Since S>=0 and min h=h_first, its minimum for J>I attained at J=I+1, value I(-2T0+S)+h_last−P_A(a)−Q_B(c), current-block b=q−1 candidate. Again cannot beat current.

So C has at least g·27 core entries in its disjoint diagonal blocks. Denote this repeated gadget (p',q',r'), total interface mass T1=gT0, and bias h' as above; balance remains. Its input cores g·10,g·13 and product ≥g·27. This amplifies gadget excess before the next construction; no need compute full C.

## 3. Triangular density tiling, asymptotic amplification

Take any fixed balanced gadget dimensions p,q,r, total interface mass T0 and bias h (e.g. repeated gadget of Section 2). Let t grow. Construct matrices of dimensions tp×tq and tq×tr. Use coarse indices I,J,K∈[0,t) and local indices a∈[0,p), b∈[0,q), c∈[0,r). For A's density tile (I,J), activate iff I<=J: copy local gadget density into indices (a,b) with a<p−1,b<q−1, and add one large corner mass L at a=p−1,b=q−1. If global coordinate is at final row/col beyond valid density, omit that corner. All other entries zero. For B's density tile (J,K), activate iff K<=J, analogous copy and one large corner L at b=q−1,c=r−1. Denote T=T0+L, chosen even and sufficiently large (polynomial in t for fixed gadget). Integrated matrices zero boundaries. Add j-only bias
    H(J,b)= (T/2) J² + J Q(b) + h(b)
to B's intermediate row. This does not change B's density.

Input core counting: there are S_t=t(t+1)/2 active tiles in each input. Each contributes at most delta(local gadget)+1 core entries. Thus
    delta(A')+delta(B') <= S_t (delta(A)+delta(B)+2).

We show for every output block (I,K) with I+K<t, its internal p×r product coincides with original local C plus separable row and col terms. Define T-count of fully included active tiles
    Z(I,J)=sum_{u=0}^{I-1} max(0,J-u).
At any A coordinate (I,a),(J,b), full tiles preceding both coarse indices contribute T·Z(I,J) to its integrated negative density sum. Every partial tile excludes the large corner mass (because at least one coordinate lies within its local block), and total partial contribution bounded (I+J+1)T0. Likewise B uses T·Z(K,J). Thus coarse objective depending on J is
    f(J)=T[-Z(I,J)-Z(K,J)+J²/2],
plus residual of absolute magnitude O(t T0+max|h|), including J Q(b). Consecutive difference
    f(J+1)-f(J)=T[J+1/2-min(I,J+1)-min(K,J+1)].
If J<max(I,K), at least one min=J+1, so difference <=-T/2. Otherwise difference=T(J+1/2-I-K), strictly negative for J<I+K and positive for J>=I+K. Hence unique coarse minimizer J*=I+K (within range by assumption), gap >=T/2 to every other J. Choose e.g. T even >100(t+1)(T0+max|h|+1), L=T-T0 positive. Then gap dominates twice residual bound, regardless local a,b,c. This is why adding corner density is useful. All actual minima use J*.

At J*=I+K>=I,K, expand partial contributions exactly. Define local prefix sums as in Section 2. A contributes
    -T Z(I,J*) -(J*-I)P_A(a) - I Q(b) - R_A(a,b).
Indeed full row-groups earlier than I in partial J* tile are all active, number I; full J groups in partial row I from I to J*-1 active, number J*-I. B contributes
    -T Z(K,J*) -(J*-K)Q_B(c) - K Q(b) - R_B(b,c).
Adding H cancels intermediate term (-I-K+J*)Q(b)=0 by interface balance. Min over b therefore equals original local C(a,c) plus coarse f(J*), row term -(J*-I)P_A(a), col term -(J*-K)Q_B(c). Internal mixed differences identical to original C. Because there are S_t output blocks I+K<t, disjoint internal core entries imply
    delta(C') >= S_t delta(C).

Each input and product is Monge by nonnegative densities and usual Monge closure under min-plus. Rectangular dimensions tp×tq, tq×tr can be padded to square N=t max(p,q,r) by repeating last rows/cols and duplicating an existing intermediate j with its costs; density core unchanged, product repeats/unchanged original submatrix (thus lower bound survives). More precisely increase intermediate dimension by duplicating last A column and matching last B row, increase A row dimension by duplicating last row, B column dimension by duplicating last col. No positive new mixed density from duplicate pairs, old density retains. All weights polynomially bounded in t for fixed gadget (negative density cumulative plus bias; optional shift all entries to positive doesn't affect Monge/density and shifts product by constant). Thus valid for polynomial-bit integer matrices too.

## 4. Consequence for coefficient c

Apply Section 3 to g-repeated gadget from Section 2 (g fixed while t grows). Ratio asymptotically at least
    delta(C') / (delta(A')+delta(B')) >= 27g/(23g+2).
The input count and excess both Theta(t²) for any fixed g. Therefore any universal bound delta(C) <= c(delta(A)+delta(B))+o(N²) needs c>=27g/(23g+2), all fixed g; let g grow through constants to obtain c>=27/23. In particular g=1 already yields ratio>=27/25 and difference >=2*S_t=Omega(N²), explicitly rules out even near-linear additive allowance with coefficient 1. Does not establish c=2 tight. For sparse matrices dimension N plus densities much smaller than N², a separate padding/subsampling issue may yield nuanced bounds; theorem concerns worst-case general square inputs as in GGK Appendix B.1.

## Validation/newness scope
Balanced base gadget discovered by finite optimization, then all stated density triples and product density evaluated exactly. The triangular tiling checked in JS for t=1,...,5 using original unpruned dimension10 gadget; expected internal C positive count 27*S_t exactly, zero wrong coarse witness group, input counts <=25*S_t. Algebra above is proof for all t and general balanced gadget, and diagonal repetition is separate exact derivation.
Primary source: GGK arXiv:2408.04613v2 Theorem1 (factor2), Example16 (6>2+3), Appendix B.1 asks c<2 plus near-linear additive. This construction demonstrates that c=1 plus such additive term is impossible. Further focused search for prior asymptotic coefficient lower still recommended; no claim that full open constant question solved.


Padding refinement. For every fixed e in (1,2), duplicate rows, columns and matched intermediate indices to square side N'=Theta(N^(2/e)); core counts remain unchanged, product on original indices unchanged. Thus the same coefficient obstruction holds with delta(A)+delta(B)=Theta(N'^e), still asymptotically larger than any near-linear additive term, not only for dense cores. This is not a claim at genuinely near-linear densities where the additive term might dominate.


# Stronger explicit family: asymptotic coefficient at least 3/2

This replaces the earlier finite optimized gadget as strongest lower theorem. No computational search required. For every c<3/2, there are square polynomial-integer-entry Monge matrices of dimension N with delta(C)-c(delta(A)+delta(B))=Omega(N²), refuting additive o(N²), hence any near-linear allowance. Factor 2 upper remains; cannot yet exclude c in [1.5,2). Padding refinement applies for any core exponent in (1,2).

## Periodic balanced local gadget
Fix layers k>=2 and repetitions m>=4, n=km. Local matrices A n×(k+1), B (k+1)×n have zero boundaries and densities:
    d_A(i,j)=1 iff j=i mod k, 0<=i<n-1, 0<=j<k;
    d_B(j,z)=1 iff j=z mod k, 0<=z<n-1, 0<=j<k.
Both have n−1 core entries and identical interface masses per layer (balanced). Add intermediate bias h(j)=jm−gamma_j, for 0<=j<=k, with all gamma_j distinct in (0,1), gamma_0 largest and gamma_k second-largest. Choose e.g. gamma_0=(k+1)/(k+2), gamma_k=k/(k+2), gamma_j=j/(k+2) for 1<=j<=k-1. Multiply whole matrices and bias by k+2 for integer entries if desired; support unchanged.

At output i=ka+r, z=kb+s, with residues 0<=r,s<k, prefix-count formula gives
    A(i,j)=-ja-min(j,r), B(j,z)=-jb-min(j,s).
Thus H(i,z)=-C(i,z) equals
    H_d(r,s)=max_{0<=j<=k} [jd+min(j,r)+min(j,s)+gamma_j],
    d=a+b-m.
The same formula extends residues r or s to k, because min(j,k)=j, exactly equivalent to incrementing corresponding quotient and resetting residue to zero. So the adjacent mixed difference at any cell equals
    H_d(r,s)+H_d(r+1,s+1)-H_d(r+1,s)-H_d(r,s+1)
using this local residue formula even at wraps.

For d<=-3, j=0 dominates (any j>0 integer base<=-j, gamma spread<1), H constant. For d>=1, j=k dominates (each increment of j increases integer base at least1), H additive across r,s. No positive density in either regime.

For d=-2, integer base 0 exactly for j<=min(r,s), negative otherwise, so
    H_{-2}(r,s)=P(min(r,s)), P(u)=max_{0<=j<=u} gamma_j.
Positive residue densities precisely at r=s where P(r+1)>P(r). Count L−1, where L=#prefix record maxima in gamma_0..gamma_k (including first).

For d=0, integer base r+s exactly for j>=max(r,s) and smaller otherwise, so
    H_0(r,s)=r+s+S(max(r,s)), S(u)=max_{u<=j<=k} gamma_j.
Positive residue densities precisely diagonal r=s where S(r)>S(r+1). Count R−1, where R=#suffix record maxima (including last).

For d=-1, integer base min(r,s) exactly for min(r,s)<=j<=max(r,s), smaller outside; hence
    H_{-1}(r,s)=min(r,s)+max_{min(r,s)<=j<=max(r,s)} gamma_j.
On residue diagonal r=s, mixed difference equals 1−|gamma_r−gamma_{r+1}|>0. Exactly k such entries. For r<s, min terms cancel; write M=max gamma_{r+1..s}. Mixed difference
    max(gamma_r,M)+max(M,gamma_{s+1})-M-max(gamma_r,M,gamma_{s+1})
is positive iff both gamma_r,gamma_{s+1}>M, in which case equals min(gamma_r,gamma_{s+1})−M. This is a horizontal visibility edge between nonadjacent endpoints of gamma sequence. Each such edge yields one cell for r<s and one symmetric r>s. Count the visibility graph: for any i<j, endpoints both larger than all interior values iff the smaller endpoint has the other as its nearest strictly larger neighbor on the appropriate side. Every vertex has at most one nearest larger left and right. Missing left neighbors precisely prefix records (L), missing right neighbors suffix records (R). Since edges charged uniquely to smaller endpoint, total edges 2(k+1)−L−R. Exactly k adjacent edges, so nonadjacent edges k+2−L−R. Hence d=-1 residue density count = k+2(k+2−L−R) = 3k+4−2(L+R).

Summing the three d regimes gives 3k+2−L−R. Our gamma choice L=1,R=2 (largest at first, second largest at last), so exactly 3k−1 positive residue cells across all relevant d. This exact count includes residues at block boundaries by above wrap identity, no missing case.

For fixed d=-2,-1,0, valid macroblock indices a,b∈[0,m) with a+b=m+d number m−1,m,m−1 respectively. Density coordinate restrictions i,z<=n−2 can remove at most two pairs per residue (last coordinate forbidden). Consequently each positive residue contributes between m−3 and m actual positive density cells. Thus
    (m−3)(3k−1) <= delta(C) <= m(3k−1).
Input sum delta(A)+delta(B)=2km−2. Local ratio tends to (3k−1)/(2k) as m→infty, and then to 3/2 as k grows. Dimensions rectangular but general tiling accepts them.

## Square amplification of local ratio
Apply the triangular balanced density tiling of Section 3 above directly to this local gadget, not the old optimized gadget or diagonal repetition. Its balance is immediate by symmetric cyclic support. One extra corner density per active tile in each input yields upper bound 2km per tile in delta(A')+delta(B'). Every triangular output block reproduces the local C internal density; lower (m−3)(3k−1) per tile. Padding gives N=t*max(n,k+1). Thus asymptotic ratio >=(m−3)(3k−1)/(2km), arbitrarily close to 3/2 by selecting large fixed k,m then t→infty. Entries can be polynomial integers for fixed k,m, since scale gamma denominators and choose coarse T polynomial in t. Gap for any coefficient c<3/2 is Omega(t²)=Omega(N²), defeating additive o(N²). The 3/2 lower is a genuine barrier on the GGK Appendix B.1 factor-improvement question. This construction does not itself settle whether c=3/2 or some c<2 universal upper exists.

Observed small checks of k=2 gave output counts 5n/2−4 exactly (n even) using gamma=(appropriate distinct ordered fractions), and direct residue enumeration confirms 3k−1; main result fully analytic. The earlier arbitrary 10×10 gadget and 27/23 lower are obsolete for headline, retained only as route history and validation of tiling.

