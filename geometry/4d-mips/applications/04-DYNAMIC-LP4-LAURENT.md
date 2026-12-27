# Fully dynamic exact linear programming in four dimensions via affine MIPS

## Abstract and theorem

Maintain at most N closed affine inequalities a_i·x≤b_i in R^d, with insertion and deletion by ID. A query supplies an arbitrary real objective vector c and asks to minimize c·x over the current intersection. Output infeasibility, unboundedness, or an exact finite optimal value and optimal point. In the unbounded feasible case an explicit feasible point and improving recession direction are available as well. No boundedness, nondegeneracy, coordinate range, or bit-length assumption is made.

Suppose exact fully dynamic MIPS in R^d admits a work-efficient polylog-depth affine-comparison implementation as in the companion deterministic MEB proof, with worst-case work Q(N), amortized update U(N), and space S(N). Then the above problem admits deterministic worst-case query Q(N) polylog N, amortized update O(U(N)) up to constant-size per-update arithmetic and standard capacity management, and O(S(N)) space up to data-structure bookkeeping. Polylog overhead covers optional witness or subset queries. More precisely the optimizer cost is O_d(K log(K+2)(D log(K+2)+1)^d) for oracle work K and logical comparison depth D. All computations are exact real field operations with comparison; the formal infinitesimals here are constant-size coefficient arrays, not numerical approximations.

Consequently, the existing explicit 4D MIPS candidate with x=1/3−ε, ε=2^(-(2^80+100)), gives deterministic exact fully dynamic FOUR-dimensional linear programming with worst-case query O(N^(1/3−ε/2)), amortized update O(N^(1/3−ε/2)), and space O(N^(4/3−ε/2)). This consequence depends on that candidate MIPS theorem, including its validated affine-query implementation; it is not an independent proof of its geometric incidence theorem.

## 1. Three support queries, not a dimensional lift

For each inequality with b_i≠0 divide both sides by |b_i|. For b_i=0 leave it unchanged. The resulting constraints have offsets t_i∈{−1,0,1} and are a_i'·x≤t_i. This does not change their common feasible region, including zero normal vectors, inconsistent constant constraints, or repeated constraints.

Define h_i(x)=a_i'·x−t_i and
V(x)=max(0, max_i h_i(x)).
The extra term 0 is explicit and ensures V≥0 even for an empty system. Maintain the normalized normal vectors in three MIPS structures, one per t_i. A query to each nonempty group returns its maximum dot product; subtract its constant t_i and compare the three values and 0. A maximizing record of V is obtained. Each query-dependent comparison is an affine predicate in x, and the three calls may run in parallel. Each actual update changes only one group. Record IDs handle multiplicities.

A generic max-affine objective would use a (d+1)-dimensional lifting. Here scaling each constraint does not preserve its numerical violation but preserves exactly the LP region, and thus the three constant-offset groups suffice in dimension d.

## 2. Exact regularized maximum of affine functions

Consider a finite max-affine function G(x)=max_i h_i(x)+η c·x, where h_i have real coefficients and η is either 0 or a positive formal infinitesimal. An explicit h_0=0 can be included. Fix a still smaller positive infinitesimal σ and put
F(x)=σ||x||²+G(x).

For each fixed positive real η (or η=0), σ>0, F is strongly convex and coercive on every nonempty affine flat, hence has a unique minimizer. The affine-comparison parallel oracle for max_i h_i does not depend on η c·x, since this term is common to every record. The same oracle can therefore drive the deterministic multidimensional parametric search even with formal parameters.

We give the necessary extension of the optimizer explicitly. Every recursive slice restricts x to an affine flat E with real coefficient matrix and RHS affine in the fresh slicing infinitesimals δ_1,...,δ_j; the order of limits is η first, σ smaller than all η-dependent quantities, then δ_1,... in order of decreasing magnitude. At most d fresh slicing variables are simultaneously present. When η=0 omit it. Tests on a formal point involving L(x) are performed by comparing its finite Laurent representation as described below.

For fixed choices of sufficiently small positive real parameters, let x_E be the unique optimizer on E. Let i be any maximizing record at x_E. Let E' be the subflat of E where all other active h_j agree with h_i. At a neighborhood of x_E relative to E', inactive functions remain strictly smaller, so F agrees there with the smooth quadratic σ||x||²+(a_i+η c)·x+b_i. Consequently x_E is the orthogonal projection of −(a_i+η c)/(2σ) onto E'. There is a real independent equation description of E' of length at most d; its RHS contains only a real constant and affine combinations of slicing parameters, since the active equalities h_i=h_j have real coefficients and the existing slice normals have real coefficients. Orthogonal projection by elimination consequently yields coordinates of the form
x_E = A/σ + (η/σ) B + C + Σ_{j=1}^k E_j δ_j
for real vectors A,B,C,E_j. The number of vectors is O_d(1). No division by a symbolic polynomial is necessary: only the fixed real linear system is inverted, and 1/σ is represented as a monomial.

The above is a finite family of candidate expressions for any given E. For each candidate, all active-set predicates and affine-oracle tests are finite Laurent polynomials; objective values are formed by squaring the expression, multiplying by σ, and adding the affine terms. Their exponents and number of terms are bounded solely by d. In particular there is no growth with N or recursion query count. Their signs are found exactly by collecting identical exponents and lexicographically selecting the first nonzero coefficient, prioritizing the *smallest-scale* variable's exponent first (including negative exponents), and then earlier variables. This implements the nested limit: for any finite collection of such expressions, fix all earlier parameters sufficiently small, then take each next positive parameter sufficiently small. Their signs are exactly the signs given by the coefficient test. Thus these symbolic computations have the same mathematical meaning as a sufficiently small real regularization with nested real perturbations, without choosing numerical sizes.

For each symbolic flat, the finite candidate list is used only for the proof of bounded representation and stabilization, never enumerated. The actual minimizer is obtained by the following recursive algorithm.

### 2.1 Deterministic side decision

To resolve a real affine predicate L(x) at the unknown minimizer on E, determine first whether L is constant on E by real elimination, evaluating its RHS using coefficient arrays. Otherwise L maps E onto the real line. For any fixed real realization of earlier infinitesimals, define the strongly convex profile g(t)=min{F(x):x∈E,L(x)=t}. Let t* be its unique minimizer. Compute by three lower-dimensional optimizations the values at t=0,δ,−δ, where δ is a new still smaller positive slicing infinitesimal.

If g(δ)<g(0), t*>0. If g(−δ)<g(0), t*<0. If neither, t*=0, and the optimizer of the unshifted slice is an exact optimizer of the current problem. This follows directly from convexity: if t*>0, interpolation toward t* makes every sufficiently small positive t improve on g(0), and negative t cannot improve; the other sign is symmetric, and if t*=0 neither improves. The profile is strictly convex even with σ extremely small but positive. Stabilization of finite Laurent expressions proves that this test is valid in nested symbolic arithmetic as well. Each side decision reduces dimension by one in all recursive optimizations.

### 2.2 Batch all comparisons and finish the simulation

At a comparison layer of the support-query oracle, list W real affine predicates. Resolve constant predicates on E. For the remaining zero hyperplanes, build a deterministic constant-factor real cutting. For example, a constant-accuracy deterministic epsilon-approximation by Chazelle–Matoušek (JCSS 1995) for ranges crossing open simplices, followed by arranging that constant sample and triangulating the full-dimensional cells (possibly unbounded), gives cells with at most W/2 crossing hyperplanes; no general position is required. Alternatively use Chazelle's DCG 1993 cutting theorem. All cutting arithmetic is on *real* coefficients, not symbolic ones.

Apply 2.1 to each of the constant number of facet hyperplanes, and choose a cell whose closed inequalities contain the unknown optimizer. If a facet equality is found and the facet does not contain E, 2.1 has already returned the optimizer. Otherwise all active facets of the chosen cell contain E, and their intersection is the affine hull of its minimal face at the optimizer. A noncrossing hyperplane through the optimizer would contain that face and therefore E; it cannot be a still-unresolved nonconstant predicate. Hence all noncrossing predicates have their strict sign as at a cell interior point. Rebuild a cutting for the unresolved crossing predicates, halving their number each time. This costs O(W log(W+2)) conservatively, with O(log(W+2)) side decisions, independent of earlier formal coordinates. Fixed-dimension tests of whether a simplex interior is crossed and of signs at a representative are real affine feasibility/algebraic tests with constant cost.

Continue the original affine-comparison oracle, now evaluating it at the unknown optimizer by these batched signs. If no side call has returned the optimizer, all nonconstant tested predicates are strict relative to E, and the same maximizing record is locally selected in a neighborhood of the optimizer inside E. Thus the optimizer is precisely the projection of −(a_i+η c)/(2σ) onto E, computed directly. At dimension zero return the unique point and its evaluated objective. All returned vectors have the finite representation proved above; shifted slice answers are used only in side signs, while a return to the parent uses only an unshifted slice. This is a constructive algorithm, not an existence argument.

For Q(N) support work K up to polylogs, D comparison depth, the recurrence is T_j≤O_d(K log(K+2))+O_d(D log(K+2))·3 T_{j−1}, T_0=O(K). This gives the stated bound. The 4D MIPS affine parallel interface was checked in the companion deterministic MEB proof: its internal samples, fixed cone decompositions and group table choices use only affine signs; all children parallelize, and the classical halfspace emptiness leaf (Agarwal–Matoušek 1993 §3.2) has O(log N) parallel steps with the required processor bound and affine simplex queries. Threshold parametric search keeps affine expressions and returns an original record. The input dimension here is exactly four.

## 3. Exact unregularization, including unboundedness

At the top-level E=R^d there are no slicing parameters in the answer. A returned unshifted optimizer has exactly
x_σ=(A+ηB)/σ+C.
This follows from 2 via real projection on a flat with a real RHS (any unshifted slices impose only real equalities). For a fixed sufficiently small real η, consider the polyhedral convex G.

Case 1: G is bounded below. Its finite infimum is attained because minimizing a finite max of affine functions is an ordinary linear program in an epigraph, and a feasible linear program with finite infimum attains it. Choose any minimizer y. By regularized optimality,
G(x_σ)+σ||x_σ||² ≤ G(y)+σ||y||².
Since G(x_σ)≥G(y), ||x_σ||≤||y|| for every σ>0. Therefore the stabilized answer cannot have a nonzero coefficient A+ηB of 1/σ. It follows by letting σ tend to zero that its constant part C minimizes G. Indeed the inequality gives G(C)≤G(y)+σ||y||² for arbitrarily small σ. The same norm inequality shows C is its minimum-norm minimizer. As η varies sufficiently close to zero this conclusion remains true for each realization with stabilized signs. The algorithm has actually computed C, with real coordinates.

Case 2: G is unbounded below. If the returned coefficient A+ηB of 1/σ were zero, x_σ=C for arbitrarily small σ. For every real y, regularized optimality would then imply G(C)≤G(y) in the limit σ→0, a contradiction. Thus the Laurent coefficient is nonzero. In particular for symbolic η the exact test is whether both A and B vanish (omit B for η=0). A nonzero real affine function A+ηB is nonzero at all sufficiently small positive η, so the nested interpretation is unambiguous. This proves an actual exact unboundedness detector, without assessing sizes or running a sequence of smaller numerical σ.

## 4. The linear program in two calls

### Feasibility first
Set η=0 and G=V. This is nonnegative, so §3 necessarily returns its real minimizer x0, with min V obtained by one ordinary support query. The original system is infeasible iff V(x0)>0. If V(x0)=0 then x0 is a feasible point. This also handles empty systems (V=0), inconsistent constant inequalities, redundant constraints, and lower-dimensional feasible regions.

### Optimize if feasible
Now take η>0 infinitesimal and G_η(x)=V(x)+η c·x. If the original LP is unbounded below on feasible points, G_η is unbounded below for each fixed η>0, since V=0 there. Section 3 detects this by its nonzero Laurent coefficient, and returns status UNBOUNDED.

If the original LP has finite optimum v, attained at y, ordinary LP duality gives nonnegative multipliers λ_i with c+Σλ_i a_i'=0 and v=−Σλ_i t_i. For any x,
c·x=v−Σλ_i h_i(x) ≥ v−(Σλ_i)V(x).
Writing Λ=Σλ_i, for every sufficiently small η>0,
G_η(x) ≥ η v+(1−ηΛ)V(x).
An infinitesimal η works regardless of how large Λ is. At y equality equals η v. Moreover, if V(x)>0 the displayed lower bound is strictly greater than η v; if V(x)=0, achieving η v is exactly achieving c·x=v. Thus the minimum face of G_η is *exactly* the original LP optimum face for all sufficiently small η. No dual computation or estimate of Λ is required: all η comparisons are by symbolic coefficient arithmetic.

By §3, the algorithm returns its real minimum-norm optimizer C (with no Laurent divergence), which is a feasible original primal optimizer. Compute c·C for the exact original value. If c=0, the answer is the minimum-norm feasible point from either call.

### Optional explicit improving ray
In the UNBOUNDED case we already have feasible x0. The recession-cone criterion for a nonempty polyhedron having unbounded objective asserts that there exists r with a_i'·r≤0 for all i and c·r≤−1. This follows from the LP alternative/duality. Apply the feasibility procedure to these homogeneous inequalities plus the one explicit extra constraint. Their violation maximum is obtained by querying the three original normal groups, ignoring t_i, and adding c·r+1; no rebuilding or real update is needed. The result is an exact feasible r, and x0+tr remains feasible with objective tending to −∞. This is one further optimizer call.

## 5. Prior work and exact comparison

The generic LP query problem and its reduction to halfspace emptiness using multidimensional parametric search are classical, not new. In particular:
- Jiří Matoušek and Otfried Schwarzkopf, Linear Optimization Queries (SODA 1992; Journal of Algorithms 14(3), 1993, pp. 432–448), https://doi.org/10.1006/jagm.1993.1023 . The conference source with explicit dynamic statement is https://courses.cs.duke.edu/cps296.2/spring07/papers/p16-matouscaronek.pdf#page=1 . Its abstract states, for n≤m≤n^floor(d/2), preprocessing/space O(m^(1+δ)), LP query O((n/m^(1/floor(d/2))+|Γ_q|) polylog n), and amortized insert/delete O(m^(1+δ)/n), for any fixed δ>0. Here Γ_q is an optional extra query constraint set. In dimension four, m=n^(4/3) balances the polynomial exponents at 1/3, but the positive δ loss gives a classical simultaneous O(n^(1/3+γ)) bound for any fixed γ>0.
- Agarwal and Matoušek, Dynamic Half-Space Range Reporting and Its Applications, Algorithmica 13 (1995), pp. 325–345, printed p. 328: https://kam.mff.cuni.cz/~matousek/aga-mat-dynamic.pdf#page=4 . It explicitly transfers its dynamic halfspace emptiness tradeoff to dynamic linear optimization via earlier parametric search.
- Timothy M. Chan, Fixed-Dimensional Linear Programming Queries Made Easy, SoCG 1996, https://tmc.web.engr.illinois.edu/lpq.pdf , §§1–3, discusses both the prior deterministic multidimensional reduction under polylog-depth/structural conditions and an alternative randomized LP-to-halfspace-reporting reduction based on Clarkson. Its dynamization by skip lists and linear-space query tradeoffs do not yield a balanced exponent below 1/3 in dimension four with the classical halfspace structures. The few-query special case (§4) is not an indefinitely fully dynamic data structure.
- A focused literature search did not identify a subsequent published general deterministic fully dynamic exact arbitrary-halfspace LP in dimension four with balanced power <1/3. This is not an exhaustive priority claim. In particular the recent dynamic packing/covering LP literature treats a different (variable dimension, approximate) model, and planar/3D convex hull algorithms are not a direct four-dimensional solution.

Thus the new numerical exponent is a candidate improvement over this classical balanced 4D dynamic LP tradeoff, *via* the existing 4D MIPS improvement. The three-group normalization and finite-Laurent exact optimizer are a direct proof of how to transfer the improvement in this model, including infeasible and unbounded systems; we do not claim that reducing dynamic LP to separation or halfspace queries is a novel principle. The extremely small epsilon is theoretical and entails very large hidden constants. It is not a practical speedup claim.
