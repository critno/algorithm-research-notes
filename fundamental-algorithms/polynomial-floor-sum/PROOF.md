# Polynomial floor sums parameterized by nonscalar multiplications

Mathematical research note. We use the imported deterministic counting-network engine in Ni (2026), not a new universal counting engine. The actual new reduction is a dense fixed-matrix/vector arithmetic constraint with a linear-in-ROWS-PLUS-COLUMNS shared-bit layout, rather than one full multiplication gadget per matrix entry. This lets us compile arithmetic circuits according to their nonscalar multiplication count, and yields a growing-degree polynomial floor-sum result.

## 1. Statements

Let N>=1, m>=2, b=bits(max(N,m))+8. Input a polynomial P in Z[X], degree d, with arbitrary signed binary coefficients in an explicit array (or sparse list with degree stated). Let A be its encoded length. Assume d<=b^C for some fixed constant C (in the interesting subpolynomial regime d=o(log b), this is automatic).

**Theorem A.** There is one deterministic Turing algorithm computing the exact integer

    F(N,m,P) = sum_{x=0}^{N-1} floor(P(x)/m),

as well as the exact sum of least nonnegative residues

    R(N,m,P) = sum_{x=0}^{N-1} [P(x)]_m

and any exact interval count #{0<=x<N : l<= [P(x)]_m <=u} for 0<=l<=u<m, in time

    2^{O_C( b sqrt(d+1) / sqrt(log_2 b) )} * poly_C(A+b).            (1)

The input height does not appear in the exponential parameter; actual reading, exact signed sum and output bit lengths are charged by the polynomial factor. If d=o(log b) and m,N have comparable log sizes, in particular log m=O(log N), both the exponential factor and, for A=N^{o(1)}, total time are N^{o(1)}. For fixed d the time exponent coincides with Ni's fixed-size counting bound; that fixed-degree observation by itself is an immediate known-interface corollary, not the contribution here. For d=1, classical Euclidean floor_sum is far better; no improvement is claimed for the linear case. m=1 or N=0, if allowed, are handled directly.

The same bound counts the primes x<N whose polynomial residue lies in [l,u], or sums their least residues exactly, using Ni's certified prime indicator with one prime head; we do not claim (1) for exact prime-only floor sums where the exact, potentially high-degree polynomial power sum over primes must additionally be computed.

**Theorem B (more general arithmetic-circuit encoder).** Consider a division-free arithmetic circuit over Z/m Z whose u input residues are free choices in explicitly given intervals and with v designated outputs. Gates are scalar affine operations (including multiplication by a fixed known residue) or nonscalar multiplication. Let t be the number of nonscalar multiplication gates in the supplied representation, H=u+v+t+1, and A_C its input encoding length including constants, connections, and output predicates. Assume H<=b^C and all moduli/input bounds are O(b) bits. There is a uniform encoding whose count of satisfying inputs (for comparison/interval/conjunction constraints on the designated output residues, or with one or a fixed number of output-residue weights) runs in

    2^{O_C( Hb / sqrt(log_2 b) )} * poly_C(A_C+b).                    (2)

We do not assert minimization of t or count projected distinct outputs; every input arises uniquely, and distinct inputs are counted separately. This statement permits arbitrarily many scalar/linear gates in the input; they contribute to polynomial symbolic preparation, not to shared width proportional to their count. We assume all designated comparison/weight constraints are provided as polynomially many unary interval/range checks or a linear number O(H) of ordinary binary comparisons, and the number of weights is fixed (or charge more explicitly their extra variable copies to H). Many intervals on one residue can be intersected first. This is not a bound for arbitrary Boolean circuits silently included in the scalar part.

Theorem A follows by the classical Paterson--Stockmeyer block polynomial evaluation (M. Paterson and L. Stockmeyer, [SIAM J. Comput. 2 (1973), 60--66](https://doi.org/10.1137/0202007)), with t=O(sqrt(d+1)). Their arithmetic strategy does NOT by itself imply (2), because the number of scalar products/additions can be Theta(d) and ordinary counting arithmetic gadgets would charge them all. The dense affine relation below is needed.

## 2. Collapse the circuit into one affine relation

Topologically enumerate t nonscalar multiplication gates. Introduce a word z_g for the output of each g, all in [0,m). Temporarily treat the input words x_1..x_u and each z_g as formal independent generators over Z/m Z. Then every scalar/linear gate value is an affine linear form in these generators. In one pass through the circuit propagate coefficient vectors of length u+t+1, reducing coefficients modulo m; record the two operand forms for each nonscalar multiplication and the v designated output forms. At each nonscalar multiplication replace the computed value by its corresponding generator z_g; its operands only use previous z_h and input generators. This process is polynomial in A_C,H,b; arbitrary known constants are reduced mod m first, coefficient multiplication is ordinary polynomial-time arithmetic, and acyclicity makes it deterministic.

Let U=(1,x_1,..,x_u,z_1,..,z_t) be an r=u+t+1 vector of canonical residues (the first coordinate fixed1), and V the s=2t+v-vector of operand and output values. The whole affine part is

    V=A U mod m,    A in (Z/m Z)^{s x r} explicitly known.           (3)

All U,V words must be in [0,m). Enforce additionally the t modular multiplication constraints z_g=V_{g,1} V_{g,2} mod m. For each genuine input x, unique z values follow successively by topological order because the two operand forms use only earlier z. Then all V are uniquely forced by (3), and all intended outputs are correct. Conversely any satisfying values agree with the actual circuit by induction. Fully fixed or unused variables cause no extra choices; each independent input is supposed to be counted even if unused. Each arithmetic register will be stored once and copied to its own fixed number of consumers: one matrix transform input (for U words), and the appropriate modular multiplication role or output check. Large original scalar fan-out has already collapsed into A and introduces no separate variable wire bundles.

Below we compile (3) with O((r+s)b) bits, where r,s=O(H); using O(rs) ordinary modular multiplication constraints is forbidden for the desired rate.

## 3. Dense fixed matrix times unknown vector: exact frequency-wise checks

We construct a parsimonious local shared-bit network in ordinary natural integers with canonical ranges, for

    z_j = sum_{i=1}^r a_{ji} u_i (mod m),  0<=u_i,z_j<m,
    a_{ji} in [0,m) fixed.                                         (4)

The affine constant column is included via u_1=1. For each j, the actual nonnegative dot product y_j=sum a_{ji}u_i is < r m^2. Hence quotient h_j=floor(y_j/m) satisfies 0<=h_j<r m, and y_j=m h_j+z_j is unique. Choose nominal word bit budget B=O_C(b) large enough for m,h_j, and any other coordinate bounds, e.g. 4(b+ceil(log_2(r+1))+4). Assume r,s<=O(b^C). All words have binary limb representation in radix R=2^h with h=Theta(sqrt B), number of limbs L0=d0^2=Theta(sqrt B), d0 a power of two of order B^{1/4}. Choose h,L0 by rounding up so hL0>=B. Range-check every word's actual numeric bound; the padded representation is NOT permission to introduce extra values.

Associate limb t=i+d0*j with grid coordinates 0<=i,j<d0. A word w is polynomial W(U,V)=sum w_{i+d0*j} U^i V^j. Integer word multiplication is 2D coefficient convolution followed by substitution exponents i+d0*j and radix-R carrying. Pad the two axes to length 2d0 to avoid wrap-around on multiplying two d0-square-supported polynomials.

Choose Fermat modulus F=2^J+1 with J a positive multiple of d0 and 2^J> r L0 (R-1)^2. Round J up to the next multiple of d0; J=O_C(sqrt B), including log r and log L0. Let omega=2^{J/d0} mod F. Then omega^{d0}=-1, omega^{2d0}=1, and every nontrivial length-2d0 geometric sum is zero by cancellation in pairs separated by half of the 2-power order (write its exponent as 2^a times an odd integer). Since F odd, 2d0 is invertible. The ordinary 2D inverse DFT formula thus holds exactly even though F can be composite.

For each input word u_i do its forward row and column DFT once, producing transformed values U_i(freq). For each constant a_{ji} precompute its padded 2D transform A_{ji}(freq) deterministically outside the unknown assignments (polynomial time in r,s,B). At EVERY frequency cell freq enforce the single local relation

    Y_j(freq) = sum_{i=1}^r A_{ji}(freq) U_i(freq) mod F
       for all j=1,...,s.                                          (5)

This local check reads all r input and s output residue words at that cell; it is one vertex of degree r+s (plus constant local data), not rs output-wire copies. It can compute all dot products (5) using O(rs) ordinary modular products and additions INSIDE the reader. Fixed scalar transforms are in the polynomial-size input context, not shared unknown wire labels. This is exactly the useful distinction between local polynomial time and number of shared bits. Each transformed input value used by all output rows is read ONCE at its frequency check.

For each j independently perform inverse column then row DFT on the Y_j(freq) array. By linearity and exact convolution theorem this recovers the coefficient array of sum_i A_{ji}(U,V) U_i(U,V) (here untransformed polynomials), modulo F. Each true coefficient is nonnegative <=r L0(R-1)^2<F, so the canonical residue equals the exact integer coefficient. No carries or cancellations invalidate the convolution: the sum over i remains below F by its chosen bound. Flatten exponents i+d0*j. At a flattened position there are at most two contributions because first coordinate interval length 2d0-1<2d0; flattening uses constant many wire reads per position.

We enforce y_j=m h_j+z_j via an ordinary exact signed carry equality. Compute the coefficient convolution of m*h_j by the same 2D gadget (m fixed, unique output); z_j is a padded linear digit word. At each position t let D_t=coefficient of y_j minus that of m h_j minus digit of z_j; pad to a common length >=2L0. Require

    c_0=0, c_t+D_t=R c_{t+1}, c_final=0.

This is equivalent to equality of the represented integers by telescoping. Conversely true equality implies each initial partial sum divisible by the corresponding radix power (negation of the higher-digit remainder), so each carry exists and is unique. Signed carry size is bounded by geometric recurrence |c_{t+1}|<=(|c_t|+O(r L0 R^2))/R, hence O(r L0 R) magnitude and O_C(sqrt B) bits. Width B chosen large enough includes the quotient and eventual integer products; coefficient grids cover their ordinary convolution even if highest carried digit is beyond its support, because the signed carry test has zero final carry exactly when total difference is zero. Actual ranges h_j<r m, z_j<m ensure unique quotient and residue; no dependence on invertibility of m.

Word source representations, transforms, per-frequency map outputs, flatteners, carries, quotient and comparisons are uniquely constrained. For each u satisfying input range, exactly one z and all auxiliary assignments exist. (The quotient/remainder uniqueness is why one cannot simply encode congruence without range conditions.) Constant m,n etc are pinned integers. Thus the gadget is parsimonious.

## 4. Actual incidence and node-width accounting

We give the raw bit budget so no arbitrary growing-arity claim is hidden in the fixed-size arithmetic compiler.

Each radix-limb/transform/flattened/carry label above has O_C(sqrt b) bits. There are O(L0)=O(sqrt b) points per primitive word. Row and column checks for one transform each have O(d0) vertices of degree O(d0); pointwise and carry/comparison families O(L0) constant-degree vertices. For the dense map, the single additional family has (2d0)^2=O(L0) vertices of degree r+s=O(H). Number of wires in this family is O((r+s)L0), not O(rs L0). The outside forward transforms r, inverse transforms s, and per-output quotient gadgets s all use O((r+s)L0) wires; source and destination word copies likewise, with constant arity per register outside this structure. Hence their total bit incidence is O(H b).

To fit Ni Theorem 2.3, partition each stage family, including per-frequency vector maps, into g contiguous evenly-sized blocks as in Tulsyan's arithmetic network. Each family of v vertices with degree delta and width w labels contributes O((v/g+1)delta w) bits at any one node; for the frequency family this is O(H(b/g+sqrt b)), and for transforms/carries/comparisons the sum is O(H(b/g+b^{3/4})). Place local source pins and multiplicity comparisons into analogous stages. Inside each node, store primitive wires with both endpoints there ONCE; between nodes take two copies and shared equality interaction for their concatenation. Local weights 0/1 enforce all incident primitive check predicates; local readers compute exact transform rows, modular vector maps, carry and comparison checks polynomially in H,A_C,b (no materialization of exponential local tables). All shared weights are binary; if two primitive wires run between the same pair of nodes, concatenate their bits in the prescribed equality string. This is a valid generic shared-label system of Ni Definition 2.2, with

    U = O_C(H b),
    P = O_C(H (b/g + b^{3/4} +1)).                                  (6)

The full circuit additionally needs t individual modular multiplication gadgets for z_g=v_{g,1}v_{g,2} mod m; use the same form of multiplication/quotient/unique carry above (r=1 for product, plus m times quotient), each O(b) shared bits and O(b^{3/4}) per-node add-on. They are covered by H. Other domain/output checks, including free multiplicity w<z for a weighted residue, use the ordinary comparison scan. If input x is an external integer in [0,N) rather than canonical residue word, add the single quotient/remainder x=m q+x0, 0<=x0<m; q<=N and all bit budgets are still O(b). All variables remain unique for each originally intended input except explicitly counted free choices. Reading the full circuit/constructing A and constant DFTs costs polynomial actual input; any exponentially large list of linear gates is still charged as input, but no longer as exponentially many network wires.

## 5. Uniform contraction rate and constant-size prime head

Use Ni [Exact prime counting and deterministic prime finding in time N^{o(1)}](https://hexagonmath.org/2612.00123v1), Theorem 2.3, the general counting-network algorithm imported from the Anthropic engine and Tulsyan-style two-dimensional multiplication layouts. The usual compiler's fixed-spread arithmetic theorem (Ni Theorem 2.6) is not used for the variable H; (6) is a direct construction with actual degree and label bounds. Select largest available clique level K<=b^{1/40}, g=3K^8. The engine's bounded-power growth schedule implies log K=Theta(log b), all explicit parameters polynomial b (for H<=b^C). From (6),

    gP/K = O_C(H b/K + H K^7 b^{3/4} + H K^7)
         <= O_C(H b/K + H b^{37/40})
         = o(H b/sqrt(log b)).

Put lambda=ceil((U+gP/K)/K^2), B'=ceil(2gP/K)+g^2 (unit weight bound), which are polynomial in b. Main clique exponent e_l K^2 lambda+2gP/K is O(Hb/sqrt(log b)), e_l=O(1/sqrt(log K)). Extra logarithms of K^g and clique overhead of exponent O(K^2) are O_C(b^{9/40}log b + b^{1/20}log b), negligible. Local reader time is polynomial actual input and b; all descriptor words polynomial, and finite-alphabet Turing overhead remains fixed-polynomial as in Ni. Hence exact count time satisfies (2). Counting a residue weight uses a genuine free natural w with 0<=w<output, and thus yields exactly its nonnegative integer weight; reconstructing the integer count/output takes polynomial-length arithmetic. No opaque DLP or external-port lookup is assumed.

For the optional prime-filtered residue count/sum, use Ni's explicit Section 3 Ramanujan prime indicator for candidate n>=2. Its terms over d|n, x in U(n),y in U(d) are four analytic factors with weight from our residue w choices (or 1 for count). There are at most N^4*m base terms; choose beta=8(b+1), use certified Tables 5--7 analytic approximation error <=2^{-6beta-6}, factor magnitude O(beta). Telescoped four-factor total error <1/2. Expand the chosen poles/components/signs into polynomially many integer kernel counts, each with O(1) extra arithmetic objects/unique quotient-inverse witnesses of O(b) bits and nonnegative multiplicity variables, as in Ni Sections 7.1--7.2. Attach these to the very same n digit/word source; their raw incidence adds O(b) and max node load O(b/g+b^{3/4}), absorbed by H>=1. Exact signed Gaussian recombination and real rounding thus recover the desired integer residue sum or interval count over primes within (1). The polynomial PS arithmetic and kernel head remain independent of each other's auxiliaries. This is a growing-degree improvement over a naive fixed polynomial theorem, not a new prime indicator.

## 6. Polynomial floor sums and PS block evaluation

For given P(X)=sum_{i=0}^d c_i X^i, reduce coefficients modulo m (all reading/time poly A). Choose r=ceil(sqrt(d+1)), t0=ceil((d+1)/r). Use block decomposition

    P(x)= sum_{j=0}^{t0-1} Q_j(x) (x^r)^j,
    Q_j(x)=sum_{i=0}^{r-1} c_{jr+i} x^i,

where missing coefficients are zero. Compute powers 1,x,..,x^r by <=r sequential nonscalar multiplications (x itself free, 1 fixed); linear forms Q_j in that power list are scalar-affine; then evaluate sum in y=x^r by t0-1 Horner multiplications. Thus total nonscalar gates <=r+t0=O(sqrt(d+1)). H=O(sqrt(d+1)) for one free x and output. Theorem B sums residues exactly via the extra free w in [0,output), or counts residues in any query interval, proving (1) for these.

To recover the floor sum with SIGNED integer coefficients, use exact Euclidean division at m>0:

    P(x)=m floor(P(x)/m)+[P(x)]_m,    0<= [P(x)]_m<m.

Compute T=sum_{x=0}^{N-1} P(x) without evaluating at every x. Initialize S_0=N; for k>=1, telescoping (x+1)^{k+1}-x^{k+1} gives

    N^{k+1}=sum_{j=0}^k binom(k+1,j) S_j,
    S_k=( N^{k+1}-sum_{j=0}^{k-1} binom(k+1,j) S_j )/(k+1).

This exact integer division computes S_k=sum x^k recursively for k<=d. Big integers have O((d+1)b) bits here (plus coefficient bits in final T), and using ordinary polynomial-time arithmetic, binomial recurrence, and powers suffices for poly(A+b+d) bit time, covered by stated input-degree assumption. Then T=sum c_k S_k, and

    F(N,m,P)=(T-R(N,m,P))/m

is exact even when P(x)<0, with conventional floor rather than truncation toward zero. We have not hidden a high-degree exact power of x inside the counting network; only the modular P is evaluated there, width O(b). The potentially large exact T is computed symbolically and paid for in polynomial input/output time.

## 7. Scope / prior

Paterson--Stockmeyer nonscalar multiplication reduction and the affine normal form for multiplication-gate operands are classical arithmetic-complexity ideas (source above). The two-dimensional Fermat-ring convolution layout is reused from the arithmetic counting compiler. The new ingredient is to SHARE all input transforms and check the arbitrary constant matrix map once per frequency, making the actual counted-network bill depend on rows+columns, and hence nonscalar count, rather than coefficient count. This is an arithmetic-network encoding improvement; it does not imply a faster ordinary sequential matrix-vector multiplication or bypass the time of reading the coefficient matrix. Its local readers may do Theta(rs) arithmetic, charged in the polynomial factor.

Targeted primary search found the classic PS work and standard floor-sum Euclidean methods; Ni's fixed-size arithmetic framework itself already handles fixed polynomial degree via direct modular quotient counts. We do not claim absolute priority for variable parameter encodings from incomplete literature review, and do not claim an unconditional lower bound for this floor-sum problem. For arbitrary degree d≈b or larger, (1) does not guarantee subpolynomial numeric-range time; arbitrary circuits of huge nonlinear count likewise. A new result for arbitrary prime modulus factorial/primorial would need compress variable-exponent group computation beyond this argument.

Companion finite tests verify actual 2D convolution matrix map and transform/flatten coefficient bounds with signed coefficients reduced mod m, exact quotient/residue uniqueness, affine normal-form parsimony for random circuits, PS blocks, residue interval counts and exact floor division, including negative polynomials and composite moduli. They do not run the imported counting engine or the analytic prime evaluator.
