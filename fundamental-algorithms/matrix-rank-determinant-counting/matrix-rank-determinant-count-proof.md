# Dense fixed-degree polynomial counting networks and exact matrix rank/determinant distributions

2026-12-31. Independent extension of the dense affine polynomial counting layout. The external counting engine is Ni's Theorem 2.3. New components: a single shared-input transform network for arbitrary fixed-degree polynomial maps, counting rank by kernel moments, and a canonical valuation-pivot factorization for nonzero determinants modulo prime powers whose static constraints have only quadratically many entries.

## 1. Precise results and limitations

Let b=bits(modulus)+8; matrix dimensions and numbers of variables/constraints below are <=b^C for one fixed constant C. All integer inputs are explicit binary descriptions; polynomial factors in their actual encoding length are charged. Counts are EXACT nonnegative integers. Matrix entries are canonical residues independently allowed in specified intervals (possibly singleton/empty), with O(number of coordinates) additional fixed-degree polynomial equations permitted using the first lemma.

**Theorem A (dense map compiler).** Given a degree-at-most-D (fixed D) polynomial map over Z/m Z, with r input words and s output words, explicit coefficient/monomial descriptions, modulus m>=2, and H=r+s+1<=b^C, there is a parsimonious counting-network representation of the graph of the map with total shared bits O_{C,D}(H b). One can count choices of input entries in prescribed intervals satisfying output interval/equality constraints in deterministic time

    2^{O_{C,D}(Hb/sqrt(log b))} * poly_{C,D}(actual input length+b).  (1)

Degree is total degree. Coefficients are known constants, not unknown extra variables for every term. The constant in (1) is independent of monomial count; that count is paid in explicit input and local evaluation time. More than a linear number of extra output comparisons must be charged separately. This generalizes our earlier affine compiler: dense matrix multiplication as a vector polynomial map of degree 2 has O(number of entries) variable words, and thus needs O(number of entries*b) shared bits irrespective of its number of sequential multiplication gates. This is NOT a faster ordinary sequential matrix multiplication algorithm.

**Theorem B (rank distribution).** Over prime field F_p, for an R by S matrix A each entry independently ranging over a specified interval of [0,p-1], compute the exact number of A of EACH rank in

    2^{O_C(R S b/sqrt(log b))} * poly_C(R S b).                       (2)

This includes any desired rank, min/max possible rank and exact uniform rank probabilities (counts). It is not merely the well-known unrestricted whole-field rank formula; arbitrary different interval boxes per coordinate are allowed. Additional fixed-degree constraints on A of O(RS) output words preserve this bound. The same method gives conditional ranks after pinning entries, if desired.

**Theorem C (determinant distribution query).** For a prime power M=p^a>=2 explicitly given p prime, a>=1, b=bits(M)+8, and a k by k matrix A with arbitrary specified entry intervals in [0,M-1], compute the exact number of A whose least nonnegative determinant residue belongs to ANY given interval [l,u] subset [0,M-1], including singleton exact residues, or the exact sum of determinant residues over A, in

    2^{O_C(k^2 b/sqrt(log b))} * poly_C(k^2 b).                       (3)

One can include 0 in the interval; we do NOT enumerate all M determinant residues when asking one interval/query. The proof handles nonunit as well as unit nonzero determinants over a prime power; over a prime field it reduces to usual pivot LU. It does not assume that an arbitrary nonzero ring element is invertible. Modulo a general composite m, exact count of invertible A alone has the same bound (unique inverse B with AB=I), without factoring m. The arbitrary determinant distribution over a general many-prime modulus is not claimed at (3).

For integer k by k A with signed entries of magnitude <=N, choose power of two modulus M>2*k!*max(1,N)^k; bits(M)=O(k(b0+log k)) where b0=bits(N+1)+8. Uniquely recover actual determinant from its residue on [-B,B], B=k!*max(1,N)^k, since M>2B. Thus exact count of matrices over specified integer entry intervals with determinant equal to a specified integer, sign, or belonging to any specified integer interval (convert to at most two disjoint intervals of residues) follows in

    2^{O(k^3(b0+log k)/sqrt(log(k(b0+log k))))} * poly(k,b0,input).   (4)

This statement concerns actual integer interval endpoints and deterministic bit arithmetic; it does NOT count real-valued matrices, nor output every possible determinant value. To ensure dimension condition use k<=b0^C or absorb k into bit budget. Relative to brute-force N^{k^2}, (4) is useful e.g. k=o(sqrt(log b0)) and log k=O(b0); no claim fixed degree alone is novel (a fixed k is already amenable to the fixed-size arithmetic theorem).

The common-subexpression sharing in Theorem A builds on our previous dense affine FFT layout and Tulsyan/Ni's exact convolution/counting machinery; it avoids treating arbitrary coefficient arrays as free operations in a usual arithmetic complexity model. A prior search found literature on asymptotic/bound counts of ranks/determinants of restricted matrices (e.g. [On some matrix counting problems](https://londmathsoc.onlinelibrary.wiley.com/doi/full/10.1112/jlms.70044)) but not this uniform rank/determinant exact algorithm. Do not claim absolute priority or fastest known without more complete prior search. Whole-field counts can be much faster by classical product formulas.

## 2. Shared transforms for a fixed-degree polynomial map

Input r unknown residue words x_i in [0,m-1], known polynomial maps Q_j(x), total degree <=D constant, canonical output y_j=[Q_j(x)]_m. Reduce coefficients mod m to nonnegative [0,m), eliminating negative terms only in the modular evaluation. The known coefficient descriptions have at most (r+D)^D monomials per output. A coefficient of zero is fine. Define Q_j^+ as polynomial with the nonnegative coefficient representatives and ordinary integer arguments. Its value is nonnegative and <(r+D)^D*m^{D+1}; hence O_{C,D}(b) bits, and quotient on division by m has same order bound. Range checks on output and quotient ensure uniqueness.

Use an O_{C,D}(b)-bit top word budget B, including factor/quotient words, common radix R0=2^h with h=Theta(sqrt B), ell=d0^2=Theta(sqrt B) limbs, d0 a power of two of order B^{1/4}; choose roundings up so h ell>=B. Word w becomes a d0 by d0 grid polynomial W(U,V)=sum limb_{i+d0 j}(w) U^i V^j. For degree D with one coefficient-word extra multiply, product of at most D+1 such grid polynomials has support coordinates <=(D+1)(d0-1). Choose padded side L a power of two, (D+1)d0<=L<2(D+1)d0, taking L>=2d0 also for D=0. Then ordinary convolution has no wraparound.

To obtain exact convolution coefficients, choose J a positive multiple of L/2 with

    2^J > (r+D)^D * (ell R0)^{D+1}.

Its bit size J=O_{C,D}(sqrt b) as r<=b^C; rounding to multiple of L/2 adds O_D(b^{1/4}). Let F=2^J+1, omega=2^{2J/L} mod F, so omega^{L/2}=-1. Every nontrivial geometric sum length L cancels by pairing half-order-separated terms (L power of two); L is invertible in the odd modulus F. Thus 2D forward/inverse DFT is valid over this ring, composite or not.

For every input word x_i, compute its forward row and column transforms once, producing X_i(freq). For every fixed coefficient a_{j,alpha}, precompute the DFT A_{j,alpha}(freq) of its grid, outside unknown assignment. At each frequency cell introduce one local check that reads all r transformed input and s transformed output residue words, requiring

    Y_j(freq)=sum_alpha A_{j,alpha}(freq) product_i X_i(freq)^{alpha_i}
                  mod F      (all j=1..s).                          (5)

Its arity is r+s labels, NOT number of monomials. The check can calculate every term and sum using ordinary polynomial time in explicit coefficient arrays, r,s,b and fixed D. When Q_j are entries of a product of matrices, this check computes a matrix product of the transformed scalar entries in its local arithmetic. No shared wire is introduced per term or scalar multiplication. Coefficient transforms are known and can be stored explicitly in the reader data; polynomial input cost accounts for them. All output labels Y are uniquely determined by X.

Inverse transforms of each Y_j array recover exactly the ordinary grid coefficient convolution of Q_j^+(x). Indeed its unreduced nonnegative coefficients are bounded by our chosen F (even total absolute coefficient mass is below F). Flatten coordinate (i,j) into exponent i+d0*j; each exponent receives at most D+2 grid cells, so flattening is constant-arity for fixed D. Their represented integer is exactly Q_j^+(x). Enforce Q_j^+(x)=m q_j+y_j by a known m times quotient convolution (ordinary 2D transform multiplication) and exact signed carry chain on the coefficient difference, padded to common O_D(ell) positions. Require 0<=y_j<m, and nonnegative q_j under the explicit polynomial-value bound. Integer equality via carry chain c_t+D_t=R0 c_{t+1}, zero initial/final carries: necessity by telescoping; sufficiency/existence when equality holds because initial sums divisible by next radix power by the higher-digit remainder. Carries are uniquely forced by the recurrence and have O_D(sqrt b)-bit magnitude encoding, since coefficient bound is <F and radix >=2. The quotient-remainder equality uniquely forces y and q. Negative original coefficients were correctly reduced modulo m; no claim that Q^+ equals original integer value when sign matters.

All source radix representations, transforms, per-frequency outputs, flattening, carries and quotients are uniquely forced for each permitted input. Additional polynomial relations can be imposed by pinning corresponding output to zero or comparing actual residue words. Fixed/range constraints exclude representations outside canonical domain.

## 3. Actual network budget and uniform contraction

Each label (limb, transform residue, bounded carry) has O_{C,D}(sqrt b) bits; each word's L^2=O_D(sqrt b) grid points. A transform stage uses O_D(b^{1/4}) row/column vertices of degree O_D(b^{1/4}); carry/range/comparison check stages use O_D(sqrt b) constant-degree vertices per word. At each of O_D(sqrt b) frequency cells the additional (5) vertex has r+s degree. Its total shared bits O_D((r+s)b); all r inputs' transforms, s inverse transforms, output quotient/convolution checks, and source/output register copies also use O_D((r+s)b). A register used in many polynomial monomials is used ONCE in (5) per cell; additional explicit constraints may add copies proportional to their actual incidence, not automatically paid when exotic predicates are added.

Group each vertex stage family evenly over g nodes, as in earlier exact 2D arithmetic layout. A family of v vertices of degree Delta and label width w contributes <=O((v/g+1)Delta w) bits per node. In particular the dense-map frequency family contributes O(H(b/g+sqrt b)), transforms/other checks sum O(H(b/g+b^{3/4})). Store internal labels once and cross-node wire labels with equality interactions between the two endpoint copies, concatenating per node pair. Local checks are binary-valued, and all readers and input preparation polynomial in the actual explicit description. Therefore the actual generic shared-label system (Ni Definition 2.2) has

    U=O_{C,D}(H b),
    P=O_{C,D}(H(b/g+b^{3/4}+1)).                                    (6)

We use Ni [Exact prime counting and deterministic prime finding in time N^{o(1)}](https://hexagonmath.org/2612.00123v1) Theorem 2.3, the generic counting-network bound imported from Anthropic's engine. Do not apply his fixed-spread arithmetic theorem uniformly to growing numbers of factors/variables. Choose largest permitted clique level K<=b^{1/40}, g=3K^8. Its fixed-power growth schedule yields log K=Theta(log b), all grouping parameters polynomial b (H<=b^C). By (6)

    gP/K=O(H b/K + H K^7 b^{3/4}+H K^7)
         =O(H b/K + H b^{37/40})=o(Hb/sqrt(log b)).

Let lambda=ceil((U+gP/K)/K^2), B'=ceil(2gP/K)+g^2 for unit weights. Main exponent e_l K^2 lambda+2gP/K is O(Hb/sqrt(log b)) because e_l=O(1/sqrt(log K)). The K^g and clique polynomial-size overhead logarithms O_C(b^{9/40}log b+b^{1/20}log b) are lower order. The reader/context generation and finite-alphabet Turing overhead are polynomial with fixed exponents depending on C,D. Counts themselves have O(Hb) or polynomial b bits; exact integer output arithmetic is charged. This gives (1). The same algebra of layout is that in our independent affine/floor-sum note; here the larger pad and coefficient bound are explicitly checked for fixed degree D. No new counting engine is asserted.

## 4. Rank moments, exact recovery, and composite invertibility

For rank distribution over F_p, let k0=min(R,S). For each l=0,1,..,k0 count pairs (A,B), B an arbitrary S by l matrix over F_p, A in the supplied entry box, satisfying A B=0. For l=0 this is simply the count of all A. Each rank-r matrix A has kernel dimension S-r, so number of columns in kernel is p^{S-r}; l ordered columns give exactly p^{l(S-r)} choices, independent. Consequently if C_r is the number of A of rank r, the exact counts M_l satisfy

    M_l=sum_{r=0}^{k0} C_r (p^{S-r})^l.

All equations (entries of AB) have degree 2. Their input/output coordinate count is RS+Sl+Rl=O(RS) for l<=min(R,S); Theorem A gives (2) per count. No per-pair matrix multiplication circuit of k^omega shared gadgets is required. Extra fixed-degree constraints of O(RS) output words can be merged into the same map if all have bounded degree and explicit polynomial-size descriptions (increase constant D).

The nodes z_r=p^{S-r} are distinct positive integers. For each r define Lagrange polynomial L_r(Z)=product_{t!=r}(Z-z_t)/(z_r-z_t). It is degree k0 and L_r(z_s)=1[s=r]. Thus C_r=sum_l coeff_l(L_r) M_l. Compute integer numerator coefficients and common nonzero denominator by multiplication, perform exact division of the final integer sum. Bit lengths polynomial in dimensions+b (e.g. each z_r exponent <=S and M_l<=p^{RS+Sl}). This is an actual exact inversion procedure, not a projected-count oracle. The additional k0+1 calls and integer processing are polynomial factors in (2).

For invertible matrix count modulo arbitrary composite m, count pairs A,B of k×k matrices with AB=I modulo m, A in entry box, B unrestricted. AB=I means A defines a surjective endomorphism of the finite module (Z/m)^k, hence bijective; inverse B is unique. Conversely any invertible A has unique B. Theorem A applies to quadratic coefficients with O(k²) words, giving (3) for this particular query, no factoring/unproved group property. This alone does not give determinant distribution for general m.

## 5. Unique canonical valuation-pivot PLUQ over a prime power

Work in R=Z/p^a Z with canonical residues [0,M), M=p^a. For residue v, define nu(v)=v_p(v) if v!=0, nu(0)=a. Units have valuation0. Divisible by p^e is unambiguous for e<=a. Target here is nonzero determinant, not necessarily unit.

Canonical deterministic elimination algorithm on A: at each stage j (indices 1..k), among entries of the remaining row/column submatrix find minimum valuation e_j, then lexicographically smallest ORIGINAL row ID pi(j) having an entry of that valuation, then smallest ORIGINAL column ID sigma(j) attaining it in that row. Permute that row and column into next position; use the pivot residual u_jj. If e_j=a then remaining residual all zero, determinant zero. Otherwise every entry in remaining matrix divisible by p^{e_j}; for each remaining row t>j, choose UNIQUE lambda in [0,p^{a-e_j}) with

    lambda*u_jj = R_tj mod M.                                       (7)

Existence and uniqueness hold: divide both by p^{e_j}, and invert u_jj/p^{e_j} modulo p^{a-e_j}. Subtract lambda times current pivot row from that row, preserving determinant except the row/col permutations. Then all still-remaining entries divisible by p^{e_j}, so e_j nondecreasing. Record multipliers in L (unit lower triangular) following the FINAL row order, and pivot rows in U upper triangular following FINAL column order. As usual, subsequent row permutations rearrange already-recorded multipliers in remaining rows; subsequent column permutations rearrange old pivot-row entries in remaining columns. Identity follows by Gaussian elimination even with nonunit pivots, because clearing uses valid row subtractions (invertible elementary operations), not division by a nonunit in R:

    P A Q = L U,                                                     (8)

where P_{t,i}=1 iff i=pi(t), Q_{i,c}=1 iff i=sigma(c). If det A nonzero in R then this algorithm never encounters a zero pivot and sum_j e_j<a, since det L=1 and determinant equals sign(pi)sign(sigma) product of pivots; valuations of the product add until reaching a (when zero). Conversely a factorization (8) with these conditions implies nonzero determinant.

We now encode this unique actual factorization WITHOUT storing O(k^3) residual matrix entries or O(k^3) prefix row operations. Besides (8), triangular/pin/permutation conditions, and all e_j in [0,a-1] nondecreasing with sum<a, impose:

(A) All U_{j,c} in each row c>=j are divisible by p^{e_j}; pivot u_jj has valuation exactly e_j. Every L_{t,j} for t>j satisfies 0<=L_{t,j}<p^{a-e_j} in its canonical residue. (L_jj=1 by unit lower condition.)

(B) Let M_s^row=max{pi(j) : j<=s and e_j=e_s}, a maximum over the prefix of s's same-valuation block. For all t>=s with L_{t,s} a UNIT (nonzero modulo p), require
       pi(t) >= M_s^row.
    These are only O(k^2) predicates and k prefix maxima; include t=s as its diagonal L_ss=1.

(C) For all c>j with sigma(c)<sigma(j), require U_{j,c}/p^{e_j} divisible by p (ordinary integer quotient of its canonical residue; (A) guarantees exact divisibility). Equivalently that entry has valuation >e_j or is zero.

We prove both necessity and sufficiency, which ensures no existential multiplicities in the count.

Given (8), fix stage j after eliminating earlier columns in the final permuted matrix. Its residual entry in row t>=j and column c>=j is

    R_{t,c}^{(j)} = sum_{s>=j} L_{t,s} U_{s,c},                     (9)

provided previous pivot coefficients were those of L: subtract earlier pivot rows sum_{s<j} L_{t,s} U_{s,*} from row t, as follows inductively. Rows of U with s>=j are divisible by p^{e_s}, hence every remaining entry divisible by p^{e_j}. Pivot position (j,j) equals U_jj and has exact valuation e_j; minimum valuation of residual is thus e_j.

Divide the residual rows by p^{e_j} and reduce modulo p (well-defined since a-e_j>=1). Terms with e_s>e_j vanish. The row vectors U_{s,j..k}/p^{e_j} mod p for s>=j with e_s=e_j are linearly independent: their submatrix on column indices in that same-valuation block is upper triangular with nonzero diagonal. A residual row t has some entry of exact minimum valuation e_j iff at least one coefficient L_{t,s} is a unit for s>=j,e_s=e_j (s<=t by lower triangularity). This follows from the stated independence, not from an invalid inference that sums of modules cannot cancel.

If such a unit L_{t,s} exists, condition (B) ensures pi(t)>=M_s^row>=pi(j). Row j itself has L_jj=1 and pivot nonzero at minimum valuation. Thus (B) ensures the canonical smallest original row is exactly pi(j). In that chosen row j, residual row from (9) is just U_{j,*} (lower triangle), so (C) ensures no smaller original col with minimum valuation; pivot col sigma(j) is exact canonical chosen column. Then for row t>j, residual in pivot column is L_{t,j} U_jj since U_{s,j}=0 for s>j. Condition (A)'s bound makes L_{t,j} precisely the unique elimination coefficient (7). Induction on j now shows ANY static satisfying P,Q,L,U follows the actual deterministic algorithm and has exactly its values.

Conversely in the actual algorithm, (A) and e nondecreasing have already been noted. The equality (9) holds after previous pivots by its recorded LU relation. For every unit L_{t,s}, for each earlier or equal j in the same valuation block (j<=s,e_j=e_s), t>=s ensures row t remains at stage j, and the independence just proved shows it was eligible at minimum valuation. Canonical row choice at that stage implies pi(t)>=pi(j) for every such j, hence (B). Canonical column tie choice in pivot row gives (C). Thus all constraints are necessary. The factorization is unique for every nonzero-det input over the prime power, including p=2 and arbitrary nonunit pivots. This argument did not require “zero residual” to mean orthogonality in a field or assume nonzero elements are units.

## 6. Quadratic-size implementation of the static constraints

Matrix permutations P,Q represented by binary entries, with exactly one 1 per row and column. Check row/column counts as ordinary small integer counts, NOT modulo p^a (could wrap). Each row/column check reads k bits, computes sum exactly; the row check can also supply pi(t) or column permutation ID sigma(c), unique log k-bit word. To check Q derive sigma(c) from its column. Read each bit at its row and column checks; use constant copies to numeric word-source representation. Total O(k²) bits for this portion plus O(k log k) ID bits. All comparisons between original IDs use bit words of width O(log k), and their O(k) copies per ID cost O(k² log k) <=O_C(k² b). A local reader of k bit inputs is polynomial time; in grouping its extra node burden O(k) is below the overall (6) for H=Theta(k²).

Equation (8) is a fixed-degree polynomial map (degree 3 for PAQ, degree 2 LU; or introduce B=PA and use two bilinear maps), with O(k²) words and equations. Include pins for triangular L,U and identity diagonal; all entries are canonical residues. Nonzero determinant constraints add e_j in [0,a-1], and comparisons nondecreasing and sum e_j<a, using O(k log b) bit widths plus ordinary additions. We next generate needed p powers with bit cost O(k b), NOT O(k b log b) by multiplying unknown exponent bits.

For each e_j, a small integer register with O(log(a+1))=O(log b) bits, define two natural word outputs

    P_j=p^{e_j},     Q_j=p^{a-e_j},

bounded by M and hence O(b) bits (Q_j can equal M). These are uniquely forced via LOCAL LIMB CHECKS: for each output limb vertex read the short e_j bits via copies and the corresponding output limb value, compute p^{e_j} or p^{a-e_j} exactly by binary integer powering in the reader (output bitlength <=b; exponent <=a<=b), derive the required radix limb and compare. No full-width input word is fed to a high-degree lookup tensor. There are O(sqrt b) limbs per pivot word, each reading O(log b) bits from the e source. Thus total extra wire bits O(k sqrt b log b) for these address copies plus ordinary O(kb) output bits. Per-node imbalance from a short-address fanout source is O(k sqrt b log b), dominated by O_C(k² b^{3/4}) for large b; evenly distribute limb checks as in Section 3. All arithmetic contexts and powering computations polynomial b, and variables remain unique. This is a concrete cheap short-address generator, not arbitrary lookup on a full b-bit secret.

Enforce U_{j,c}=P_j * v_{j,c} with 0<=v_{j,c}<Q_j by a modular multiplication constraint and integer comparison; since P_j Q_j=M, the range implies no wrap, so this is EXACT ordinary divisibility and v quotient unique. For each v compute its residue mod p through q*p+r=v, proper ranges, ordinary quotient-remainder gadget. Require pivot's residue nonzero, and condition (C) using residue zero under corresponding column comparison. Bound L_{t,j}<Q_j, test its residue mod p similarly, mark unit iff nonzero. Prefix max M_s^row computed locally from previous maximum, previous/current exponent words, and pi(s) by ordinary max/reset on O(log b+log k) inputs. Then condition (B) is one comparison+implication per pair. All quotient variables O(b) bit, constant-size arithmetic per entry. Each P_j,Q_j shared by O(k) cells, copy incidences O(k² b) (not k³). Node burden of copied pivot words can be balanced by per-limb equality stars; even direct source of O(k) copies adds O(k² sqrt b) or O(k b) per heavily-hosting stage, both inside P=O(k²(b/g+b^{3/4})); assign one source check per limb and balance across g as in affine compiler. No check involving all residual matrix triples is used.

Compute determinant sign from XOR of inversion parity of pi and sigma (one bit per pair, O(k² log k) checks); if p=2 signs coincide where modulus semantics says so. Product of k U_jj mod M via k ordinary modular multiplication gadgets gives residue z=sign(pi)sign(sigma)*product U_jj mod M. The sign multiplication can be encoded by one affine-dependent product or a conditional negation (constant number of O(b)-bit objects). The condition sum e<a guarantees this z is nonzero. Add desired residue interval constraint or a genuine free multiplicity w in [0,z) for residue sum.

Thus (8) plus (A)--(C) and all auxiliary comparisons/powers have O(k² b) total shared bits and P=O(k²(b/g+b^{3/4}+1)) with a polynomial local reader. Theorem A/Section 3 contraction proves (3) for nonzero determinant queries. Each nonzero-det A counted exactly once by the uniqueness proof; each actual arithmetic check's quotients/remainders/carries also unique. For desired 0 count, subtract total nonzero count (same network with z unrestricted nonzero) from total allowed A (product entry interval cardinalities), or from general constraint count via Theorem A. If interval contains 0 add this term separately; residue sum requires no zero term. No multiplicity of matrices with nonunit pivots is silently divided away.

## 7. Further scope and prior

Canonical elimination and PLUQ themselves are standard linear algebra. The novelty claimed is the small static verifier in the p-adic nonunit case plus the shared dense polynomial map, together producing the actual O(k² b) counting network for determinant distribution. The usual field LU case is simpler (all e_j=0); it is included. The method uses arithmetic-only counts, not cryptographic DLP or randomized pivots.

For exact integer determinant, bound |det A|<=k!N^k by Leibniz expansion (or Hadamard). Reduce each signed interval into one or two intervals of canonical residues modulo M>2k!N^k (injected since M>2N); the sign split can be encoded per entry with simple OR check on residue in the union of up to two specified intervals, no enumeration of 2^{k²} sign patterns. Determinant residue then determines unique integer in [-B,B]. An integer query interval clipped to [-B,B] maps to at most two disjoint modular intervals; count each via Theorem C. Bits(M)=O(k(b0+log k)), giving (4). The count remains for integer entries, not row operations over Q; all matrix algebra occurs modulo the explicit power of two.

For arbitrary composite m, one can factor into prime powers using known factoring results or supplied factorization, and use a separate canonical factorization per component. However combining all component reduction constraints and CRT outputs with total O(k² b) width when the number of factors grows requires further work: copying b-bit A entries into every reduction could increase width. This note claims only (3) for a single prime power plus general composite unit-count via unique inverse, not the unrestricted determinant distribution at the same width. Section 9 below gives a separate arbitrary-composite rate with loglog overhead.

Companion tests verify the actual dense degree-2/3 shared transform in finite instances, exact rank moment interpolation, and the canonical valuation PLUQ constraints against enumeration, including nonunit pivots, p=2 and a>1, negative integer-entry residue reduction, and zero determinants. The imported counting engine is external and not executed by these finite checks.

## 8. Addendum: unique factorization also for ZERO determinants

The nonzero proof already suffices for (3), but a fully parsimonious graph of determinant including zero is useful to combine moduli. Here is a minor, exact extension. Do not stop the canonical elimination algorithm when remaining submatrix is all zero: instead take e_j=a, choose smallest remaining original row ID and smallest remaining original column ID, pivot 0, and set all remaining elimination coefficients at this stage to zero. Continue through all k positions (can reorder the zero tail by ID). Record U_j row all zero, all L_{t,j}=0 for t>j, L_jj=1. Earlier recorded rows/multipliers permute just as before. This leaves (8) valid. In the static verifier:
- Allow 0<=e_j<=a and nondecreasing, REMOVE sum e<a.
- Continue (A): U row j divisible by p^{e_j}, pivot valuation equal e_j including nu(0)=a, canonical L bound <p^{a-e_j}. For e_j=a, these force U row identically zero and below-diagonal L entries 0.
- Keep (B) (diagonal unit in a zero-tail block forces pi increasing there), and (C) (automatically true for zero rows). Explicitly enforce sigma increasing within consecutive e_j=a tail.
- In (A), pivot's integer quotient by p^{e_j} is required unit mod p only if e_j<a. If e_j=a the quotient is 0 as already forced.

The proof by (9) now splits: when e_j<a the triangular-independence argument is unchanged, even if later U rows are zero; previous eligible pivots are uniquely canonical. When e_j=a, all remaining U rows zero, residual all zero, L below at this stage zero and pi/sigma increasing through the tail, so canonical continuation is uniquely forced. Conversely the actual zero-tail algorithm satisfies all conditions, including (B) on the tail. Even if zero determinant arises without any zero pivot (sum e_j>=a), the nonzero-pivot coefficient selection remains unique. Product of pivots automatically yields correct zero residue. The same static circuit cost applies; for e=a use natural P_j=M, Q_j=1, multiplication with quotient v=0 by range gives exact U=0. Exact equality U=P_j*v_j is safe for all e because 0<=v_j<Q_j implies P_j*v_j<M. This gives a unique auxiliary witness for EVERY matrix, and improves the earlier zero subtraction to a direct parsimonious constraint det(A)=z with z variable. All other bounds in Section 6 unchanged.

## 9. Arbitrary composite modulus: a mixed-scale shared reduction with only loglog overhead

The following strictly extends the single-prime-power determinant query result, using the zero-inclusive verifier above.

**Theorem D.** For arbitrary integer modulus M>=2, b=bits(M)+8, dimensions k<=b^C, and k by k entry intervals in [0,M-1], exact count of determinant residues in any interval [l,u] in [0,M-1] (or sum of residue weights) can be computed in deterministic time

    2^{O_C(k² b log_2 log_2(b+4) / sqrt(log_2 b))} * poly_C(k² b).    (10)

Prime-power factorization may be supplied or computed within this budget. This is a subexponential-in-total-coordinate-bit algorithm with the denominator saving sqrt(log b)/loglog b. Theorem C retains its sharper no-loglog rate for a single prime power. We do not claim (10) for entry sets described by arbitrary extra computational predicates; plain intervals, pins, and bounded-degree constraints of O(k²) residue outputs are within scope.

Factorization: if not supplied, one can get it directly from the fixed-size arithmetic count (as in Davis's ETH-counterexample integer factoring result cited by Sulmone--Jarvis and Ni): count nontrivial integer divisors d of an input n by d e=n, 2<=d<n, e positive, with fixed polynomial arithmetic constraints, O(bits n) widths. This can alternatively be encoded by degree-2 modular map modulo 2^{2 bits n+2} and domain d,e<n, where congruence equals exact equality. Bisection on d recovers smallest divisor (prime) for a composite n; recurse by division, at most b times. Primality can also be tested deterministically as known. Time 2^{O(b/sqrt(log b))}poly b fits (10) for k>=1. Check supplied factorization's product and primes, poly b time. No randomized integer factoring or discrete logs.

### 9.1 Partition factors into comparable-width groups

Write M=product of coprime prime-power factors m_i. Set integer L0=max(2,ceil(b^{3/4})) (use a rational integer rounding to compute exact bound). Call a factor large if bits(m_i)>L0. Each large factor retained as its own bottom-level modulus. Accumulate the small factors greedily into coprime-product blocks: append factors until the current product's bitlength is >=L0, then close the block. Every completed small block has bitlength between L0 and 2L0 (previous product smaller, appended factor width <=L0). At most one unfinished block of width <L0 remains; retain it if nontrivial, treat its allocated word width as L0. This costs at most L0 extra padding once. All factors/blocks are pairwise coprime.

Group large factors by dyadic width: group g consists of widths in [beta_g/2,beta_g], with beta_g a rounded power of 2 and beta_g=Omega(L0). All small blocks constitute one group with beta_g=2L0 (all comparable except one padded). There are G=O(log b) nonempty groups. Let M_g be product of group moduli, B_g=bits(M_g). If r_g components in group g, then

    r_g beta_g = O(B_g + beta_g),   sum_g B_g <= b+O(log b),
    sum_g beta_g = O(b)                     (dyadic geometric series plus small group).

All nontrivial groups have B_g>=Omega(L0) except possibly sole unfinished small group, padded as above. The group products M_g are pairwise coprime.

### 9.2 Exact reductions to groups

For every one of k² original matrix entries x in [0,M), plus the free candidate determinant residue z in [0,M), introduce its group residues X_g=x mod M_g (and analogous for z) using a balanced binary tree of the group moduli. An internal node represents the product M_v of its leaves, has known modulus and residue X_v (root X=x), children c with known modulus M_c|M_v. Require X_v=M_c q_c+X_c, 0<=X_c<M_c, q_c nonnegative and bounded by M_v. These ordinary integer product/equality/range gadgets uniquely force child quotient and residue; parent shared to two child arithmetic gadgets. The tree of G leaves depth O(log G)=O(loglog b), and sum of modulus bit lengths at any depth <=b+O(G), since nodes there are disjoint products. Pad each tiny last group to L0 bits and, if necessary, its path; added O(L0 loglog b) is absorbed. Therefore all group reductions of one word cost O(b loglog b) shared bits, with individual gadgets of parent width B_v=O(b), lower nominal width Omega(L0) after padding, and actual node excess per object O(B_v^{3/4}). Use ordinary binary limb representation at each own word width; where a child word is fed into a wider parent carry/quotient gadget, copy its actual low bits to the padded representation and fix extra bits zero. Unique representation ensures no multiplicity. A fixed wire copying bits between limb shapes costs O(the bits copied), fully included.

### 9.3 Exact reductions within a group by the shared dense affine map

For one group residue X_g, split its binary digits into chunks of beta_g bits: X_g=sum_{j=0}^{h-1} x_j 2^{beta_g j}, with h=ceil(B_g/beta_g) and last chunk padded with fixed zeros (if one unfinished block, h=1 is fine). Each chunk is an actual substring, not a new arithmetic unknown: copy the corresponding binary bits between word/limb source representations into each chunk's own beta_g-bit word. This costs O(B_g+beta_g) bits; local per-word source imbalance is at most word limb width for each group stage. Let group moduli m_{g,i}, i=1..r_g be known. Then all desired component residues are

    y_i = sum_{j=0}^{h-1} c_{ij} x_j mod m_{g,i},
    c_{ij} = 2^{beta_g*j} mod m_{g,i}, 0<=y_i<m_{g,i}.               (11)

This is one fixed dense affine map with ROW-SPECIFIC modulus. Our earlier matrix-vector DFT gadget is unchanged: coefficients and chunk inputs have O(beta_g) bits, integer dot products use O(beta_g+log h) bits, and each row separately uses its own known modulus and unique quotient-remainder equality. The logarithmic addition <=O(beta_g) since beta_g>=Omega(b^{3/4}) and h<=poly b; all intermediate transforms and carries are at word width O(beta_g). No row-specific modulus needs to be prime. All h chunk input transforms are shared for the r_g outputs. The group's cost is O((h+r_g) beta_g)=O(B_g+beta_g) bits and per-node additive O((B_g+beta_g)/beta_g^{1/4}) by the actual stage layout. Original x's group reduction and these maps uniquely determine every component residue; the same algorithm reduces candidate z. In particular no original b-bit word is copied separately to each of potentially many small factors.

### 9.4 Determinant checks for large prime powers and small product blocks

For each retained LARGE prime-power component, apply the zero-inclusive canonical PLUQ verifier of Section 8 to its matrix of component residues and candidate determinant residue z_i. All its auxiliaries unique, word-size actual width b_i=bits(m_i)=Omega(L0); shared cost O(k² b_i), node excess O(k² b_i^{3/4}).

For each SMALL product block of width at most 2L0, do NOT factor/expand its determinant into a matrix of further auxiliary witnesses. Use one polynomial-time local check that reads its k² entry residues and proposed determinant residue z_i, computes determinant of the integer representative matrix exactly and reduces modulo this block. This reader is polynomial in k,L0 even for a composite block: e.g. sequentially compute S^i, i=1..k, for the integer representative matrix S, by at most k-1 ordinary matrix multiplications, then tr(S^i). Starting E_0=1, set E_j=(1/j) sum_{i=1}^j (-1)^{i-1} E_{j-i} tr(S^i). These are the elementary characteristic coefficients of S, as follows from the coefficient identity for the logarithmic derivative of det(I+T S) (integer determinant coefficients); hence each division by j is exact and E_k=det(S). Entries of S^i have magnitude <=k^{i-1}M_block^i, characteristic coefficients bounded by O(k!*M_block^k) in this crude range, so all products/sums/integer divisions have O(poly(k,L0)) bit lengths. Naive multiplication and exact integer division thus give a fixed polynomial bit-time reader, not a unit-cost determinant oracle; it returns E_k mod M_block and compares to z_i. Alternatively ordinary exact rational Gaussian elimination is polynomial bit time. Its output check is a scalar Boolean predicate and has no extra witnesses. Its degree/bit burden O(k² L0) can be large, but we will choose grouping K small enough, so it fits the global P. Total over all small blocks O(k² b) shared bits; evenly distributing their check vertices contributes additive O(k² L0) to P, explicitly paid. No degree-limit assertion from a fixed-size layout is needed.

All checks together enforce z mod m_i = det(A mod m_i) for pairwise coprime blocks/large factors with product M. Therefore z∈[0,M) is uniquely the desired determinant residue by CRT. This directly supports intervals/weights including zero, with no inclusion-exclusion over groups. All component reductions and canonical factorization witnesses are unique, and the local checks introduce none. Thus each original allowed matrix contributes exactly one accepted z, and add w<z for weighted residue sum.

### 9.5 Uniform shared-bit and grouping bill

Combining the group remainder-tree and maps (k²+1 source words), prime-power verifiers and small local checks gives total shared bits

    U = O_C(k² b loglog b).

Every ordinary word-width gadget is based on actual width B>=Omega(L0) (padding small final group), or a sub-register of such a gadget. Its per-node excess from stage ceilings is O(B^{3/4}) times the counted number of word objects, as in the fixed-degree transform layout; short-bit indices, copies and predicates are dominated by these bounds (or by O(k² b^{3/4})). Balanced remainder tree width sum O(b loglog b), intra-group reductions and prime-power checks width O(b). Since B^{3/4}<=B/L0^{1/4} for B>=L0 (harmless constants for lower bound), all their aggregate excess is O_C(k² b loglog b / L0^{1/4}). Add the small-block local predicate excess O(k² L0). Thus

    P = O_C(k² ( b loglog b/g + b loglog b/L0^{1/4} + L0 )).

The source bit copies across differing limb representations may be grouped via the same per-limb balanced source checks. A source limb with h=O(sqrt B) bits emits at most one copy of each actual bit to a particular destination representation, even if it straddles several destination limbs, so its total incident copying burden is O(h), with O(B/g+sqrt B) allocated bits per stage, absorbed by O(B/g+B^{3/4}). Each variable only connects parent-to-two-children, group-to-chunks, then unique residue blocks. Their per-node extra is at most the sum of relevant word-stage ceiling terms (one extra limb per stage, as above), not one whole original word per component.

Use actual grouping level K<=b^{1/100}, g=3 K^8. Since L0~b^{3/4}, L0^{-1/4}~b^{-3/16}. Then

    gP/K = O_C(k² (b loglog b/K
                    + b^{13/16+7/100} loglog b
                    + b^{3/4+7/100})),

where 13/16+7/100=0.8825 and 3/4+7/100=0.82. This is lower order than k² b loglog b/sqrt(log b). Main clique exponent e_l U thus yields (10); extra clique/grouping overheads are lower order as before. All contexts (including factorization, moduli products, constant transforms) and readers are constructible polynomial in k,b except the optional factorization already charged. The polynomial local determinant reader is NOT an expensive unknown computation: it is explicitly on at most k² integers of O(L0) bits, and exact arithmetic complexity polynomial.

This is an actual workaround for large composite moduli: factor, use coarse bit-width groups, linear-width many-modulus reduction WITHIN each group, only loglog-level remainder tree BETWEEN groups, use local small-block determinant computation rather than a huge number of tiny component graphs. A naive O(k² b * number of prime factors) CRT wire bill would not prove (10).

All theorems continue to be exact deterministic consequences of the external counting engine as stated; no claim of whole-field/classical determinant count novelty or improved sequential linear algebra. The addendum is tested separately on zero-inclusive canonical witnesses and mixed-size composite reductions, including reconstructing tuple residues and exact whole determinant comparison.
