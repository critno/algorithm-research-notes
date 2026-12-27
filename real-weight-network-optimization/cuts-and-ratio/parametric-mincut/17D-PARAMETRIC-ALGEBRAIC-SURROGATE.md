# Deterministic near-linear monotone parametric mincut with arbitrary real low-dimensional slopes and intercepts

## Main statement

Generalize the companion low-real-intercept-dimension theorem: fixed cut capacities and unary intercepts are given as integer linear combinations of a supplied arbitrary real basis alpha in R^{d_a}, and unary slope weights are given as integer linear combinations of another supplied arbitrary real basis beta in R^{d_b}. Every actual slope w_v>=0 and every physical fixed capacity u_e>=0. The coefficient vectors are integers, and the sum of their absolute values over the instance is at most B_a for intercepts/capacities and B_b for slopes. Assume B_a,B_b polynomial in input graph size N=n+m, and d_a,d_b fixed. Actual real coefficient magnitudes, cancellations, irrationality and relative scales are unrestricted.

There is a deterministic exact algorithm to output the entire nested family of inclusion-minimal parametric cuts in N^{1+o(1)} operations, strongly polynomial in N for fixed dimensions and polynomial coefficient bounds, using a deterministic almost-linear exact integer-capacity maxflow black box (e.g. arXiv:2309.16629 on polynomially bounded integral inputs). With any such solver of bound T(N), complexity is O(polylog(N) [T(N)+N]) plus reading coefficient vectors and polylogarithmic preprocessing. This does NOT depend on a conjectural real-capacity solver. It works in a field model with multiplication/comparison of the original real inputs, since we form pairwise products of the two real bases. It is not an unrestricted arbitrary-real parametric mincut result when dimensions grow to N.

The key new reduction avoids assuming a rational surrogate of arbitrary bilinear sign data exists. Construct a bounded-height algebraic surrogate of the two basis vectors in a single fixed-degree number field. It preserves all line comparisons needed to determine the original parametric envelope, including all ties. The surrogate intersections have separation at least inverse polynomial in N (or safely 2^{-polylog N}), permitting ordinary numerical bisection and contraction with a provably bounded depth. At every surrogate parameter, reduce the actual mincut query further to small integers by another real sign compression. Original breakpoints are recovered directly by ratios of original coefficients. Thus no primitive algebraic extension support is required from the maxflow solver.

## 1. Feature vector and a small sign-preserving region

Let D=d_a+d_b+d_a d_b, with feature vector

T=(alpha_1,...,alpha_{d_a}, beta_1,...,beta_{d_b}, (alpha_i beta_j)_{i,j}).

Let C=10 max(1,B_a) max(1,B_b)+10, which upper-bounds every coordinate of every integer test vector used below. We want to preserve sign(T dot x) for all integer x in [-C,C]^D.

The proof of the real Frank-Tardos theorem in arXiv:2610.10153, Section 3.1, especially Corollary 3.3, gives a particularly useful restriction certificate. Rather than retaining only the final compressed integer vector, keep its sequence of rounded integer directions p_1,...,p_r from the simultaneous Dirichlet residual construction.

Explicitly, set T_0=T. If T_{j-1} !=0, let rho_j=||T_{j-1}||_infty, choose Q=2DC+2, and apply that corollary to obtain q_j>=1 integer and p_j in Z^D with

||q_j T_{j-1}-rho_j p_j||_infty < rho_j/Q,
q_j <= 2^{D^2+D} Q^D.

Set T_j=q_j T_{j-1}-rho_j p_j. A zero coordinate remains zero because |p_j[i]|<1 there. At least one previously nonzero coordinate of maximum magnitude becomes exactly zero because T_{j-1}[i]/rho_j is +1 or -1 and the approximation error is strictly less than one. Thus after r<=D steps T_r=0. All p_j have O(D^2+D log(DC+2)) bits. In the all-zero case the parameter problem is constant/trivial; otherwise r>=1.

Define gamma_j=rho_j/(q_1 ... q_j)>0. By expanding the recurrences,

T = sum_{j=1}^r gamma_j p_j,
||sum_{i>j} gamma_i p_i||_infty < gamma_j/Q  for every j.

The latter follows by identifying the sum as T_j/(q_1...q_j). Now define the region of all vectors T' representable as sum_j g_j p_j with g_j>0 and the same strict coordinate inequalities on every tail, namely |sum_{i>j} g_i p_i[k]|<g_j/Q. This region contains the original T.

Every vector in this region has exactly the same sign on every allowed integer test x. If all p_j dot x=0 then so does T' dot x. Otherwise let j be the first nonzero; it is a nonzero integer, so the leading contribution g_j p_j dot x has magnitude at least g_j. The remaining tail has dot-product magnitude <DC g_j/Q<g_j. Therefore the sign is the sign of the first nonzero p_j dot x, independently of the chosen positive g's. This includes exact zero preservation, not only strict inequalities. The certificate has at most O(D^2) small rational linear constraints and uses the original real input only during the initial Dirichlet approximations. It is stronger for this purpose than a single compressed integer feature vector, which need not satisfy any rank-one product consistency.

## 2. Bounded-height algebraic surrogate by fixed-dimensional sampling

Introduce unknowns A_i (i=1..d_a), B_j (j=1..d_b), and positive g_1,...,g_r. Impose the equations

(A,B,(A_i B_j)_{i,j}) = sum_{j=1}^r g_j p_j,

and the strict linear inequalities on g from Section 1. This is a basic semialgebraic set with a fixed number of variables and constraints, degrees at most two, and rational coefficient bit length poly(log(B_a+B_b+2)) (fixed dimensions). It is nonempty because the original alpha,beta and gamma satisfy it. We do NOT replace the product matrix by an arbitrary independent integer matrix, which might not be realizable as an outer product; nor do we require a rational solution to this semialgebraic set, which can be impossible because exact bilinear equalities may force irrational ratios.

Use standard fixed-dimensional exact real-algebraic sampling to find one point in this nonempty basic semialgebraic set. Reference: Basu, Pollack, Roy, *Algorithms in Real Algebraic Geometry*, 2nd ed., 2006, https://link.springer.com/book/10.1007/3-540-33099-2, Chapter 13 (realizable sign conditions and Algorithm 13.12 Sampling); their real univariate representations supply a sample point in each realized sign component, including equality/strict inequality combinations, with degree bounded by a function of number of variables and input degree and coefficient bit size poly(input bit size) for fixed dimension. Since here all dimensions, degrees and constraint counts are fixed, this costs poly(log(B_a+B_b+2)) bit operations and yields a real algebraic point of bounded degree and polylogarithmic height. Standard exact fixed-degree polynomial factorization/root isolation and field-arithmetic operations have polynomial bit complexity. This is a classical algebraic algorithm applied to a new small certificate, not a call to a numerical approximate solver.

Write alpha'=A and beta'=B for the resulting basis vectors, and T'=(A,B,(A_i B_j)). All bounded test signs of T' equal those of T by the preceding certificate. All coordinates lie in one real algebraic number field K of degree at most a constant depending on d_a,d_b, given by a common real univariate representation; its coefficient bit lengths depend only on the integer bounds, not original real values.

One may implement all later signs and arithmetic on these surrogate coordinates symbolically in that number field. The original real field operations are not required to include extraction of algebraic roots as primitives.

## 3. Quantitative magnitude and separation bounds

We need an explicit small-bit bound H such that every nonzero linear form L=x dot T' with integer |x_i|<=C lies between 1/H and H in absolute value.

Here is a standard elementary number-field argument making this quantitative. Choose the irreducible factor P of the sample point's univariate defining polynomial containing its isolated real root xi, using exact polynomial factorization/root isolation. Clear denominators of P, and let l be its leading coefficient. The number theta=l xi is an algebraic integer: substituting theta/l and multiplying P by l^{deg(P)-1} gives a monic integer polynomial for theta. All coefficients have polynomial bit length in the original sample representation, and the Cauchy root bound bounds the magnitude of every conjugate of theta by 2^{polylog N}. Express each rational-function coordinate of T' as a polynomial in xi of degree less than deg(P), with rational coefficients, by inversion of its denominator modulo P (nonzero at the represented root and therefore coprime to irreducible P). Substitute xi=theta/l. Clearing all finitely many rational denominators gives a positive integer D0 of polynomial bit length such that every D0 T'_j is an integer-coefficient polynomial in theta; hence all are algebraic integers.

Using the explicit coefficient bounds and root bound, compute an integer upper bound K0=2^{polylog N} on the absolute values of all conjugates of all D0 T'_j. For any tested x, D0 L is an algebraic integer whose conjugates are bounded by K1=max(2, D C K0). If L!=0, its algebraic norm is a nonzero integer of absolute value at least one. Thus at the specified real root, |D0 L|>=K1^{-(deg(P)-1)}; also |D0 L|<=K1. Taking H=max(2,D0 K1^{deg(P)-1},K1), or the next power of two, proves the required bounds. Its bit length is poly(log(B_a+B_b+2)), and it can be computed in that time. This argument does not assume any irrationality measure of the original inputs.

A possible surrogate line intersection is (z dot alpha')/(k dot beta') with nonzero denominator, where z,k are cut coefficient difference vectors bounded respectively by 2B_a,2B_b. Numerator and denominator are allowed linear tests on T', so every such ratio has absolute value at most H^2. For distinct ratios a/b and a'/b', the numerator ab'-a'b is a nonzero linear form in the product-feature coordinates of T', with coefficients bounded by 8B_a B_b<C. Its absolute value is >=1/H, whereas |bb'|<=H^2. Thus distinct surrogate intersections differ by at least H^{-3}. Choose an initial dyadic interval [-2H^2,2H^2] and desired final width strictly less than H^{-3}. O(log H) bisection levels suffice.

## 4. Combinatorial preservation of the complete envelope

For each feasible cut A let z_A be its intercept coefficient vector and k_A its slope coefficient vector. Their norms are within B_a,B_b. The original line is

L_A(lambda)=z_A dot alpha-lambda(k_A dot beta),

and the surrogate line uses alpha',beta'. The signs of all physical fixed capacities and actual slope weights are preserved because their coefficient vectors are allowed tests on the alpha or beta feature coordinates. So original and surrogate are both valid monotone unary-cut instances. For any two lines, equality and sign of their slope difference is preserved (beta test); parallel lines' intercept order/equality is preserved (alpha test).

Orient each finite line intersection denominator positive, which is the same orientation in both instances. The order and equality of two such ratios are determined by the sign of a cross product difference, an allowed linear test on the product-feature vector; Section 1 preserves it exactly. Therefore there is a strictly increasing bijection of the real parameter line mapping every distinct original intersection to its surrogate counterpart, preserving all weak orders. This is an existence argument only. It implies every pairwise cost comparison at corresponding parameters agrees, since for nonparallel lines the sign is determined by their slope difference sign and the side of their intersection, and for parallel lines by their intercept difference. Thus the entire minimizer family and especially the canonical inclusion-minimal cuts agree after reparametrization. Ties between different intersections and coincident lines are included.

If all actual slopes are zero, one static cut suffices. Otherwise the two outer surrogate parameters chosen in Section 3 lie strictly beyond all finite intersections.

## 5. Computing every numerical surrogate mincut using only small integers

Run the compressed bisection with endpoint contractions exactly as in the companion low-intercept-dimension note. At each subproblem keep integer coefficient vectors for the reduced unary intercepts (original intercept plus/minus fixed-side physical capacities) and for the unchanged slopes. Retain original internal arc coefficient vectors. Any reduced intercept coefficient vector consists only of original unary and incident arc terms with sign +/-; each original arc contributes at most once to a variable term within any one subproblem. Thus each subproblem's total absolute coefficient bounds remain O(B_a+B_b).

At a query dyadic surrogate parameter tau, all numeric cut energies are linear combinations of the basis

(alpha'_1,...,alpha'_{d_a}, tau beta'_1,...,tau beta'_{d_b}),

with cut coefficient vectors bounded as above (use negative coefficients for slope contributions). Instead of asking the maxflow solver to manipulate algebraic numbers, apply the real Frank-Tardos sign compression of the companion note to this small basis, with coefficient bound O(B_a+B_b). All cut energy differences are exactly preserved, including ties, and all internal physical capacities remain nonnegative. The output integer coordinates have O(log N) bits for fixed dimensions and polynomial coefficient bounds. Unary intercepts at tau may be negative, but represent any integer unary value a as sink arc capacity max(0,a), source arc capacity max(0,-a), plus the common constant min(0,a). This gives an ordinary nonnegative bounded-integer mincut problem. An exact maxflow returns its inclusion-minimal cut by residual reachability, and that same cut is exactly canonical for the surrogate subproblem.

The per-query sign compression can use exact number-field arithmetic of polylogarithmic bit size: all its required original-value comparisons are bounded-size linear combinations of the fixed algebraic sample and dyadic tau; the Dirichlet approximation and residual recursion have fixed dimension and polynomial bit bounds. Thus this adds only polylogarithmic overhead per nonempty recursive subproblem. The integer maxflow itself uses no algebraic or arbitrary-real coefficients. For rational original inputs, the original feature operations and Dirichlet residual arithmetic have polynomial encoding length as usual; the algorithm does not extract or approximate the original numbers at a scale tied to their magnitude.

## 6. Bisection accounting and exact original output

At a node of the recursion with known endpoint canonical cuts A_l subset A_r, only U=A_r\A_l is active. Use reduced unaries by pinning the fixed included/excluded sides; internal physical arcs remain. At midpoint find canonical X subset U. The child active sets X and U\X partition U. Cross-child arcs' effects are computed immediately into child unary vectors, and these arcs leave the active graph permanently on both sides. At any depth, active vertices and internal active arcs of distinct subproblems are disjoint. Hence the sum of mincut graph sizes at one depth is O(N); also the number of nonempty subproblems per level is at most n, so polylogarithmic local compression overhead sums to N polylog N per level. The depth is O(log H), polylog N. Use a standard near/almost-linear deterministic integer maxflow algorithm such as *A Deterministic Almost-Linear Time Algorithm for Minimum-Cost Flow*, arXiv:2309.16629, restricted to maxflow with polynomially bounded integral capacities. The total claimed time follows without invoking the December real-capacity candidate.

Canonical cuts are nested; for a given scalar parameter the inclusion-minimal minimizer at a finite transition equals its left limit, by submodularity and continuity. This remains true in the surrogate and original instances. Stop a subproblem if endpoints agree. Once interval width is strictly below H^{-3}, any differing endpoints can have at most one genuine breakpoint. All active vertices then enter simultaneously at one transition inside [l,r), possibly exactly the left endpoint. Return the ORIGINAL real transition value

(sum_{v in U} reduced original unary intercept a_v)/(sum_{v in U} actual original slope w_v).

The numerator can be evaluated directly as an original-basis integer vector dot alpha, the denominator as a slope vector dot beta. The reduced endpoint cuts are empty/full in U, so all internal cut contributions vanish at both and equality of their affine energies gives precisely this ratio; its denominator is positive since a different canonical cut cannot appear between identical parallel optimal lines. The never/always side labels follow from the two outer endpoint cuts. Thus original results are exact, not rounded or surrogate values.

## 7. Scope and alternate randomized proof

This deterministic algorithm works for fixed dimensions and polynomially bounded coefficient representations, including real slopes with arbitrary magnitudes and algebraic relations. The direct integer surrogate of the companion note is simpler when slopes are integer multiples of one shared real unit. A separate randomized approach could count candidate tuples (z,k) whose real ratio lies strictly in an interval using per-row sign compression and Barvinok fixed-dimensional integer-point counting, then sample a uniformly random tuple as a pivot; the expected active-path depth is logarithmic in tuple count. This also works but is unnecessary once the small algebraic region construction is available.

No claim is made that the original arbitrary real inputs can always be replaced by small rational parameters. Exact multiplicative equalities are the reason our surrogate is algebraic. The theorem concerns order-preservation of the complete one-dimensional affine arrangement arising from low-dimensional coefficient bases, and uses that monotone cuts partition active graphs during bisection. Fully arbitrary intercept/slopes of dimension Theta(N), arbitrary large integer coefficient sizes, and nonmonotone interior affine arcs remain outside the near-linear theorem.
