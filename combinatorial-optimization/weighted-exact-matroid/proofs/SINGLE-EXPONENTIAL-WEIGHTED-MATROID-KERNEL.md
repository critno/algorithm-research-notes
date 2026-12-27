# Weighted exact bounded-statistic matroid basis kernel with single-exponential size

This is a static consequence of the weighted sensitivity theorem and color-dominance/dummy-buffer construction, independent of dynamic data structures. It improves the preprocessing/instance reduction parameter dependence; **does NOT solve the full weighted optimizer in singly exponential time**, because residual weighted exact optimization remains.

## 1. Statement

For graph G (N vertices, m edges), integer labels W_e in [-B,B]^d, exact target b and arbitrary real edge rewards, reduce exact maximum-weight spanning tree to an equivalent exact maximum-weight spanning tree problem on

    (1+dB)^{O(d)} vertices and edges,

with same d,B and adjusted target and fixed contracted reward offset. Deterministic arithmetic/comparison preprocessing

    (1+dB)^{O(d^2)} (m+N+1) log^{O(d+1)}(m+N+2).

No enumeration of exponentially many type-count vectors or all 2^t subset ranks. The kernel actual edge list contains original edges only (possibly parallel after contraction), and any optimal kernel solution lifts by adding fixed original forest. If original problem infeasible, may report infeasible during preprocessing or produce infeasible kernel; if target feasible then kernel exact optimum exists and lift optimal. Real-weights arithmetic model, no arbitrary-real bit claim. With rational weights one may subsequently apply Frank--Tardos compression of kernel rewards to preserve all subset comparisons and bound output bits independently of original magnitudes, if wanted; not needed for arithmetic theorem.

For arbitrary matroids, analogous reduction to rank and number of elements (1+dB)^{O(d)}, with single-exponential-parameter polynomial input/oracle work (naive type exchange graphs O(rank*m) independence tests per migration). Contraction/restriction gives a derived oracle on retained elements; not a claim of finite standard-encoding kernel for arbitrary black-box oracle. For explicit linear matroid, actual contraction matrix has row/column size parameter bound; finite field/encoding details separate. Rank-preserving parallel copies and direct sums below valid for any matroid.

Uses weighted LP-vertex proximity in WEIGHTED-MATROID-PROXIMITY-STREAMLINED.md (arbitrary matroids); initial d-dimensional LP price search in NEARLINEAR-EXACT-BOUNDED-STAT-GRAPHIC-MATROID.md and one-log improvement; one-unit optimal type migration in its Section9. Color dominance is classical Frederickson--Srinivas SIAM J Comput 1989, DOI 10.1137/0218008, Theorem2; our dummy buffer and fallback are methods in dynamic notes. The new consequence is single-exponential-size weighted kernel and single-exponential-parameter near-linear graph preprocessing. Primary FOCS24 arXiv2404.03747 unweighted exact-label feasibility FPT and proximity; they address weighted extension as open direction. Do not claim residual optimizer solved.

## 2. Make exact LP feasible without enumerating type-rank inequalities

Let t=(2B+1)^d possible label types. For graph of rank N-1 candidate target outside componentwise box [-B(N-1),B(N-1)] immediately infeasible. Otherwise add universal fallback star: each nonroot vertex gets t parallel root edges of all labels. Lex maximize (#original edges, original real reward, formal edge-ID membership vector). Target feasible via fallback (componentwise distribute integer b_i across N-1 slots); original optimum if feasible uses all original edges; otherwise optimal first priority <N-1. This also handles disconnected original graph. For arbitrary matroid rank r, choose any basis Q0; add parallel clone of every element in Q0 for every possible label. All fallback choices (one clone per basis element) realize any target in [-Br,Br]^d. Independence oracle maps clones to originals, rejects duplicates and calls original oracle. All-original optimal iff original target feasible.

Work on augmented graph/matroid, ordinary LP slice with target b is guaranteed nonempty and integral feasible. Use lex full edge membership isolation as in dynamic notes, or scalar place-value isolation from static proof Section6; lex raw objective including all IDs separates every distinct fractional vertex. Finite specialization makes it a real objective for existence arguments, formal affine arithmetic computes exact solution.

Initial LP dual price search only d-dimensional:

    min_lambda max_basis_X [c(X)-lambda W(X)] + lambda b.

Because fallback ensures feasible slice, minimizer attained. No need separately compute projection polymatroid subset ranks or detect infeasible LP. Active-cut recursion works as in prior static proof: at most t^2 families of implicit pairwise adjusted-edge equality hyperplanes, fixed integer normals, sorted per-type difference rows. At each dimension weighted median pivot, recurse on hyperplane, use aggregate residual sign to retain minimizer side, discard constant fraction. O(t^2 log(m+N)) splits per dimension, nearlinear row work each. At end O(t^2) surviving closed bounds and affine linear objective on retained polyhedron; return price and mixture of parameter-many greedy bases via active cut normal-cone certificate. Section3 below makes parameter LP implementation explicitly t^{O(d)}, no Fourier--Motzkin blowup and no type-rank preprocessing. Formal tuple cost comparisons/linear arithmetic; active cuts use count residual rational only. Candidate pair-order differences stored implicitly.

Recover unique LP-optimal vertex x* (lex isolation); minimal original matroid-polytope face dim<=d, at most 2d nonfixed element coordinates. Every support basis B0 in returned positive-weight mixture agrees on fixed coordinates and differs from x* in L1 <=2d. It maximizes price-adjusted raw lex reward, hence is count-optimal at its own counts. Weighted exact-target proximity (alternatively apply target sensitivity to adjusted objective with old target W(B0), new b, distance <=2d^2 B) implies unique exact optimum P of augmented problem within Hamming radius

    K=(1+dB)^{O(d)}

of B0. Use explicit radius formula from streamlined theorem; unique lex raw optimum means the particular desired P is close. No need find P. Fallback star chosen lex first ensures if real exact feasible then P uses zero fallback; if not, final kernel reveals infeasibility.

## 3. Fixed-dimensional polyhedral operations with t^{O(d)} time

The active-cut algorithm retains O(t^2) normal/constant inequalities in <=d price coordinates. Need feasibility, relative interior, affine minimization (known finite attained), and active normal conic certificate. All normals rational from bounded integer type normals and tangent restrictions; constants cost tuples. Avoid elimination scheme with double-exponential exponent in dimension.

Lemma: For nonempty real polyhedron P={x: A x<=b} in k dimensions with M inequalities, a feasible point can be found by enumerating all subsets I of <=k independent row normals; take least-Euclidean-norm solution of A_I x=b_I (for independent rows, x=A_I^T(A_I A_I^T)^(-1)b_I), test all inequalities. One such point exists. Indeed minimum norm point of P exists by closedness; KKT/normal-cone says it belongs to span of active row normals. Choose independent subset spanning them at that point, equations hold and point in row span hence least-norm solution of those equations. Empty subset gives zero. No need evaluate norms to implement.

If linear objective g^T x has finite attained minimum on P, take minimum-norm point on optimum face. At any optimal point, -g is conic combination of active normals (normal-cone characterization). Normal space of optimum face at its min-norm point is generated by active inequality normals and g (treat optimum equality); since g in their span, min-norm point still in span of active normals of P. Thus one enumerated candidate is optimal; choose feasible candidate with minimum affine objective. Works even unbounded polyhedron/lineality, no artificial numeric box. For relative interior, for each inequality maximize bounded slack delta in [0,1] alongside it (dimension k+1, finite attained); average witnesses of positive slack and any feasible point, universal equalities retained. This is exactly active-cut relint step. For normal cone certificate enumerate <=k linearly independent active generators representing given g (conic Caratheodory), solve/test nonnegative coeff. Rational matrices independent costs; objective slope from integer counts. Lex RHS linear operations, comparisons justified by finite small-positive perturbation specialization: same finite branch decisions and validity as ordinary real runs, no norm products evaluated in algorithm.

Cost M^{O(k+1)} poly(k) arithmetic, so t^{O(d+1)} per parameter LP/relint, independent m, values. Recursion depth <=d, branching O(t^2 log(m+N)), total (dB)^{O(d^2)} (m+N) log^{O(d+1)} including greedy basis scans and implicit family pivot row work. Static price search uses affine combinations of parameter-many edge cost differences per price coordinate; sparse formal lex ID terms as in FALLBACK-STAR... Section5 avoid giant place weights if desired. No T-dimensional price recursion used here.

## 4. Dummy extreme count bases via short type migration, not arbitrary count optimizer

Add preferred dummy buffer to fallback-augmented matroid (or graph leaves): for each type j, create (t-1)R rank-one slots, each t possible ordinary label elements, preferred choice has type j. R=K (integer upper Hamming bound), enough for all count coordinates. Lex prepend priority maximize chosen preferred slots; otherwise prior objective intact; all original rewards dummy zero. Add preferred label sum to target. Every optimal exact basis uses all preferred slots, since fallback ensures original augmented exact feasibility. Actual optimum P_aug=P+preferred; baseline Q=B0+preferred is count-optimal at its own counts q (if all preferred chosen, original B0 count-optimal; any nonpreferred loses first priority). P_aug differs physical from Q by <=K.

For each j define extreme count vector q^j:

    q^j_i=q_i+R for i!=j;
    q^j_j=q_j-(t-1)R.

Feasible by changing R preferred-j slots to each other type. Can compute its unique count-optimal B^j WITHOUT generic high-dim partition optimizer:
  1. Start at Q. Compute raw type exchange losses via feasible one-swaps; each ordered type a,b arc min raw loss c_e-c_f with witness. Supporting type price exists for Q by integral partition slice LP; find via difference constraints on type graph (lex tuple shortest potentials).
  2. For each current surplus/deficit counts toward q^j, choose reachable pair in arc graph. Feasible q^j implies by M-convex transfer and reachability argument at least one pair. Each one-unit migration uses shortest adjusted-loss path and reprice by truncated distances, choose fewest-hop zero-loss path, perform witness swaps in increasing path order. Exposed-face fundamental circuit argument guarantees feasibility and adjusted optimality (earlier static Section9). Path <=t-1 arcs, net one count transfer, retain supporting price.
  3. Repeat at most (t-1)R unit transfers (only source type j actually needed). Output unique q^j optimum; restart/copy Q for next j.

Graph type losses computed O(t(m+N)polylog) via baseline reconstruction tree or HLD path minima of each removed type (prices constant by type so raw min enough). Rebuild after each unit transfer O(t(m+N)polylog), parameter-only t^O(1) R iterations across all extremes. Dummy/fallback augmented size m+O(tN+t^3R) still (dB)^O(d)(m+N+1). Arbitrary matroid can test every possible e in basis/f outside for exchange availability via rank/independence oracle (O(rm) each), greedy/support difference constraints and price comparisons polynomial input times same parameter. No exponential in number of types enumeration or 2^t rank oracle.

Why color dominance? Starting from unique count-optimal P_aug, counts x, any q^j has componentwise >=x in every type i!=j (because x within K of q), j coordinate <=x_j by rank sum. Move from x to q^j through feasible transfers all sourced at j (M-convexity); each optimal-migration path distinct types removes exactly one j-element and inserts no j-element. End at unique B^j. Hence every j-colored element of B^j belongs to P_aug. This is classical dominance theorem, proof via our earlier short migration.

Set C=union_j (type-j edges/elements of B^j). Add all preferred slots, known in P_aug; C'=C union preferred. By dominance C' subset of unique augmented optimal basis, so independent. Size

    |C| = sum_j q^j_j = rank_aug - t(t-1)R.

After contracting C', residual rank <=t(t-1)R=(dB)^O(d). C' contains all preferred dummy slots, so all other dummy parallel choices become loops, discard. Undo dummy contribution from target/reward; no dummy choices remain. If C' includes any fallback element, original infeasible (fallback real-edge priority and C' subset P_aug). Otherwise C' original part is genuine independent set/forest F to force in original problem; original optimum if feasible contains F. Contract F in original graph/matroid, discard all fallback edges, adjust target b-W(F), add constant original reward c(F). If P used fallback but none in C', residual real-only instance may be infeasible; that's allowed and equivalent. Any feasible residual tree lifts to real exact original; if original feasible, unique all-real P survives contraction. No false positives.

## 5. Single-exponential element sparsification after contraction

Residual rank r<=t(t-1)R. For each label type in contracted matroid, keep a maximum-reward GREEDY maximal independent set G_j of that type alone (size<=r). For any omitted e type j, earlier/equal-cost selected G_j elements span e: greedy processed descending cost, e rejected as dependent (or loop). In any basis X containing e, not all these spanning elements can be in closure of X-e (would imply e also spanned, contradiction independence). Pick f among them outside closure(X-e), so X-e+f basis, same label, reward >= c_e. f retained and not X. Repeating reduces number omitted. Thus union of retained G_j preserves every exact label feasible target and optimal reward. For graphic matroid they are per-type maximum spanning forests in quotient; proof equivalent path/cut. Parallel edges allowed. Quotient vertices <=r+1 in graph case, O(t r) retained edges/elements. Size bound (1+dB)^O(d).

General represented matroid: contract original independent F by standard Gaussian elimination / quotient matrix rows, restrict to retained columns; rank and columns parameter-bounded. Derived oracle after contraction checks F∪subset independence in original; no finite encoding bound for abstract independence oracle claimed. Weighted costs arbitrary real; if rational, Frank--Tardos compression on parameter-many retained element costs, norm bound for difference of basis indicators <=2t r, preserves ordering, gives integer costs with bit lengths polynomial in retained size (input-bit-time polynomial for compression). Kernel labels bounded, adjusted target if outside [-rB,rB]^d reject, so numeric label/target encoding bounded by parameter. Original chosen edge recovery via maps and contracted forest, constant reward offset computed separately.

## 6. Accounting and limitations

t=(2B+1)^d, R=(1+dB)^O(d), all dummy/clone additions size poly(t,R). Price LP initial stage t^{O(d+1)} log^{O(d+1)} graph scans, parameter LP enumerate independent active rows t^{O(d+1)}, no extra 2^t. Extreme migration t(t-1)R count steps each type graph and t-vertex price operations, polynomial t,R. Contract F and maximum forests per type one graph scan/sort. Total (1+dB)^{O(d^2)} (m+N+1) log^{O(d+1)}. Fixed d,B factors independent of arbitrary numerical rewards. Graph kernel O(t^3 R) edges, O(t^2 R) vertices; integral target bound O(rB). Could solve it exactly via existing weighted FPT methods, but overall parameter becomes exponential in t or r, so NOT a singly exponential weighted optimizer claim.

This is more than radius alone: actual explicit small input independent of m,N, with nearlinear singly-exponential-parameter preprocessing. It may be useful for future algebraic coefficient valuation or exact optimization attempts on reduced graph. For arbitrary matroids oracle lower bounds on pseudopolynomial exact-label feasibility still apply, so do not assert polynomial-in-kernel-size optimizer for general oracle. The weighted kernel is consistent with those lower bounds (exponential residual optimization allowed).

