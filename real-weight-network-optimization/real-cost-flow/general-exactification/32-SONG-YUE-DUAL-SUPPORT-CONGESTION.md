# Dual Song–Yue support recovery: exact integer-margin reversal and a single congestion-router interface

Private Dec 27 research. Source: Zhao Song and Song Yue, Deterministic Strongly Polynomial Maximum Flow in Almost-Linear Time, Hexagon 2612.06531v1 (Dec 23 deposit, 64 pages), https://hexagonmath.org/pdf/2612.06531v1. Actual PDF reviewed. The present note is a new dual support-recovery reduction, NOT an unconditional general arbitrary-real MCF algorithm or a claim that the required dynamic congestion router is already available with all the needed interfaces.

## 1. Why the original support algorithm does not immediately optimize arbitrary real costs

Song–Yue pp.4–10 §1.2–1.3 describes capacity-to-demand conversion, deterministic union-of-support recovery and subsequent binary-cost cycle elimination. Theorem 7.1 (p.47) assumes c in {-1,0,1}, b arbitrary real, nonempty bounded feasible set. Lemma 7.4 (pp.47–49) constructs a strictly complementary dual r with r_e=0 on optimal support and 1/N≤r_e≤2N+3 outside it. It obtains the lower bound by subtracting 1/N from forward arcs outside the union of optimal support in a residual graph where every such simple cycle has INTEGER positive cost≥1. Lemma 7.6 (p.49) equalities use exact tightness of every contracted arc to retain the SAME reduced-cost vector after forest contraction. Algorithm 5 contracts when z_e≥M. Lemma 7.21 then uses the positive gap in the potential lower bound, not simply feasibility or small numerical error.

For arbitrary real c, positive residual-cycle costs can be arbitrarily small. It is incorrect to contract merely nearly tight arcs: on a forest edge e with true small slack r_e>0, computing offsets by true c rather than unknown dual equality introduces a signed error r_e. Along an internal forest path this accumulates; surviving true-support edges can obtain negative reduced cost in the guessed quotient. The potential l_e≈1/M near contraction is much smaller than the allowed small slack O(N log N/M) from total potential. A direct approximate contraction does not preserve Song–Yue's descent proof. The difficulty is NOT Section 5's scalar costs: Theorem 5.1 (pp.35–36) explicitly takes real signed g and positive control-grid lengths. Lemma 5.9 (p.40) preserves arbitrary real costs through a max-error correction circulation, with ratio d_a/d_max of magnitude ≤1 used only in the analysis. Theorem 6.1 (p.41) accepts arbitrary real demands.

## 2. Dual formulation reverses which side needs a discrete margin

Let G directed, incidence B measures net outflow. Consider

  min { c·x : Bx=b, x≥0 },

with nonempty bounded feasible set, arbitrary real c and polynomially bounded INTEGER b (or b on one known real scaling unit with integer normalized magnitudes). Let S be the union of positive support of primal optimal flows. A primal optimal vertex is integral because B is totally unimodular. For each e∈S there is an optimal vertex positive on e: maximize x_e over the bounded optimal face and take an extreme-point optimizer, which is also a vertex of the original polytope. Average at most m such vertices to get a fixed but unknown optimal x* with

  x*_e≥1/m if e∈S; x*_e=0 if e∉S; x*_e≤B_+ := Σ_{v:b_v>0} b_v.

The last upper bound follows from bounded feasibility: the directed graph has no directed cycle that can carry an unbounded nonnegative circulation, because any feasible x plus such a circulation is feasible for arbitrary coefficient. Thus every feasible nonnegative flow decomposes into source–sink paths of total mass B_+. (If B_+=0 the only feasible flow is zero; handle separately.) The strict-complementarity theorem, or the standard LP optimal face separation, gives an optimal dual slack r*=c−B^T y* with r*_e=0 on S and r*_e>0 on E\S. For analysis only, existence of one optimal nonnegative slack is enough; positivity on every off-support edge is useful for interpretation, not the potential decrease. No lower bound on positive r* is used.

The dual reduces to minimizing x0·r over r≥0, r−c∈im B^T, where x0 is ANY signed feasible flow Bx0=b, because x0·r=x0·c−b·y. In this formulation the space of homogeneous directions is the CUT (gradient) space im B^T, not the circulation space. The unknown nonnegative reduced-cost vector for this dual optimization is the primal optimum x*, with the needed 1/m margin by integrality of b. A safe contraction in the dual variable r corresponds to deleting a physical primal edge e whose x*_e=0, which is outside the UNION of primal support (since x*>0 on all of S). There is no need to compute a dual cost basis or maintain x0 under deletions: below, every queried linear form on a gradient uses only b−Bl.

At each deletion state, retain E'⊇S, restrict B,c,x*,r* to surviving records. x* remains a feasible primal flow with the original b, so b balances on every undirected component. Restricted r* lies in c+im B^T and is nonnegative. Complementarity x*·r*=0 persists. The original optimum is attainable on this graph.

## 3. Abstract dual norm/recovery algorithm

Maintain z>0 on E' and penalty ψ as in Song–Yue Definition 7.12 (p.51): ψ(z)=δ/z−1 below δ, −ln(z/δ) above; w(z)=−ψ'(z)=max(1/z,δ/z²). Potential

  Φ(z)=Σ_e [x*_e z_e + ψ(z_e)+ln(2M/δ)].

Pick δ=N^{-C1} sufficiently small relative to the polynomial bound B_+, M=N^{C2} sufficiently large, and z_min=δ/N^{C3} for fixed constants. For example choose M=N² Lstop (rounded control powers as SY), Lstop=C log(NB_++2) with C large (or simply M=N³ for convenience); choose δ≤N^{-3}/(B_++1), z_min=δ/(N²) small enough that δ/z_min dominates initial Φ. Initially z=δ and Φ=O(N log N), since B_+≤N^{O(1)}. All terms nonnegative while z≤2M. A surviving arc in S has x*≥1/m, so if z≥M then its term exceeds initial Φ for sufficiently large constants. Every contraction threshold can therefore safely delete e (outside S) if potential never exceeds its initial value.

Let l_e rounded w(last refreshed z_e) within the relative tolerance of the original proof, and L(f)=Σ l_e|f_e|. Take A,K≥1 approximation factors for the two queries, τ=2/A, η=1/(AK), A≥8. The following exact abstract queries suffice:
- CUT query: either certify |(b−Bl)^T y|≤τ L(B^T y) for every y, or give f=B^Ty, mass D>0 with L(f)≤D and (b−Bl)^T y≤−τ D/K.
- AFFINE ROUTE query: give p∈c+im B^T and D≥L(p), D≤(A/8) min_{q∈c+im B^T} L(q). If optimum is zero, return D=0 and p=0, with an exact zero certificate.

When CUT yields f, the potential approximate derivative satisfies (x*−l)·f=(b−Bl)^Ty≤−2D/(AK). When CUT certifies and AFFINE ROUTE gives p, note p−r* is a gradient, hence

  (x*−l)·p = −L(r*)+(x*−l)·(p−r*)
             ≤−L(r*)+τ [L(p)+L(r*)] ≤−4D/A

using r*≥0, x*·r*=0 and D≤(A/8)L(r*). Thus the SAME scaled direction z←z+η f/D gives linear term≤−2η² and weighted movement≤η. Song–Yue Lemmas 7.18–7.21 (pp.52–55, precise page break may vary by PDF viewer) use only these descent/weighted movement inequalities, bounds on x* (here substitute for r), stale rounded derivative and initial potential; the scalar Taylor proof is unchanged. One may alternatively rederive elementary per-coordinate second derivative bound: if |Δz_e|≤η/l_e, then |Δz_e|/z_e≤O(η) and w changes multiplicatively O(η) since |(log w)'|≤2/z; summing weighted movement yields O(η²) quadratic error, and choose a smaller constant multiple step to give strict Ω(η²) descent. Relative stale tolerance O(η) ensures derivative error O(η²). Nonnegativity, z_min and 2M guards continue. Delete any arc whose exact z≥M after a refresh; its term is nonnegative, so deleting cannot increase potential. Bounds imply only O(N (AK)^2 log N) full updates and significant derivative refreshes, and at most m safe deletions. Unlike primal forest contraction, no offset changes or b updates are needed for an actual deletion; x*,r* restricted directly.

If AFFINE ROUTE returns D=0, then c is a gradient on the remaining graph. STOP. Indeed all feasible flows on E' then share one objective, and x* is feasible there, so every such flow is globally optimal. A primal output can be found by one exact feasibility/maxflow on E' (Song–Yue Theorem 8.1 on the usual super-source/sink construction with capacities B_+). There is no need to isolate a forest or identify every forced-zero feasible edge. If CUT never gives certificate but supplies strict descent, finite potential forces eventual zero-rank stop. If the graph becomes empty, b=0 by feasibility and the same stop applies. The algorithm recovers an optimal primal face by *deleting* arcs, not necessarily exactly the union S if some edges remaining in gradient graph are never feasible-positive. This is sufficient for optimization.

This proof is exact on arbitrary real c and polynomial integral b, independent of |c| and min positive dual slack, provided the direction interfaces and lazy updates are implemented. Finite-cap integer original flow converts to this uncapacitated bounded transshipment by Song–Yue's arc-node q_a construction: for a=(v,w), x_{v→q_a}=u_a−f_a and x_{w→q_a}=f_a, adjust b_v by Σout u_a in the appropriate net-outflow sign convention; send original cost c_a on w→q_a, zero on v→q_a. Both capacities and balances integral/polybounded produce integral/polybounded new b. Conversely arbitrary real original capacity implies real q_a demands, so the margin assumption fails in the general model. No silent extension.

## 4. One linear oblivious congestion router gives BOTH direction queries

At a fixed current graph and positive length/weight array l, define weighted congestion ||u||_{l,∞}=max_e |u_e|/l_e and dual norm L(f)=Σ_e l_e|f_e|. Suppose R is a linear right inverse of B on component-balanced demands and

  B R d=d,
  ||R B u||_{l,∞} ≤Γ ||u||_{l,∞}

for all signed edge u. This is the standard ℓ∞ oblivious-congestion guarantee (approximately optimal route of any demand). Extend R by first subtracting each component mean if a total linear map on all vertex arrays is convenient.

CUT: d=b−Bl is balanced. Compute z=R d. If ||z||_{l,∞}≤τ, then for every y,

  |d^T y|=|z^T B^T y|≤τ L(B^T y),

an EXACT certificate, because BRd=d. Otherwise choose any edge a with |z_a|/l_a>τ. Set

  y=−sign(z_a) R^T e_a/l_a,
  f=B^T y.

By duality of weighted norms, ||B^T R^T||_{L→L}=||R B||_{l,∞→l,∞}≤Γ. Since L(e_a/l_a)=1, L(f)≤Γ. Also d·y=−|z_a|/l_a<−τ. So return D=Γ, K=Γ (or rounded-up integer factors). No actual minimum cut call, no directed reachability, no real objective oracle.

AFFINE ROUTE: set p=(I−B^T R^T)c. For every gradient B^T y, B^T R^T B^T y=B^T y because BR is identity on all balanced demands. Thus Q=I−B^T R^T annihilates gradients, p∈c+im B^T and L(p)≤(1+Γ)L(q) for every q in that affine class. In particular p=0 iff c is a gradient. Return exact mass L(p), A=8(1+Γ), or any compactly available charge D bounded by an additional polylog/subpoly factor times the optimum. Both queries come from ONE operator. The exact right-inverse identity matters; an arbitrary norm estimator or approximate numerical routing without exact divergence does not automatically give the certificate or zero test.

More generally the theorem only needs the abstract CUT/AFFINE ROUTE interfaces §3. It does NOT require the same linear R. An approximate dynamic min-ratio-cut structure and any dynamically maintained weighted L1 gradient fitter can serve independently; the latter may be nonlinear as long as it returns an exact affine price and measurable charge.

## 5. Dynamic complexity and why this is a new precise interface, not a finished almost-linear proof

Desired dynamic data structure maintains R or independent directions for weight l refreshes and physical deletions, plus point updates to d=b−Bl (each one-edge l change/physical deletion modifies two endpoints). It should:
1. Maintain z=R d or its max congestion, with exact leaf values when selected; apply R^T e_a/l_a on request as a compact gradient direction, give weighted movement bound.
2. Maintain affine route p=c−B^T R^T c for fixed arbitrary-real c restricted to current graph, support exact zero detection, and compact weighted charge. Cost updates due deleted records only; no global recomputation per query.
3. Apply scaled full directions lazily to dual z (support iterate; do not confuse with CUT router output). A gradient direction has vertex-price difference form f=B^T y; AFFINE ROUTE adds a common multiplier of fixed c plus such a gradient. Significant edge changes detected at weighted O(η) thresholds, preserving exact pending counters across graph/representation changes. Need O(N^{o(1)}) amortized cost per unit query/edit/report, and subpolynomial approximation Γ, with true controls polynomial range, arbitrary real price arithmetic exact.
4. Every reported physical support deletion known safe as above and can be applied without cost shifts or b updates. The total number of direction/refresh/deletion events is N^{1+o(1)}. A final real-cap maxflow feasibility call costs N^{1+o(1)} by SY. If the router interface with target factor Γ and overhead 2^{O(log^{2/3}N(loglog N)^{1/3})} is realized, this immediately supplies that deterministic exponent for this dual model. It is independent of the existing Matoya candidate, and could be simpler if the congestion map is available.

FOCS 2024 van den Brand et al., https://arxiv.org/abs/2407.10830v1 (Definition 1.3, Theorems 4.1–5.1 / Sections 4–5) already gives a fully dynamic approximate min-ratio CUT structure, based on tree cut sparsifiers for polynomially bounded capacities, with deterministic N^{o(1)} overhead. Its Section 5.2 reports large potential changes across edges; it is highly relevant to updating gradient directions f=B^Ty. This covers the CUT side in principle (threshold certification from ratio approximation; threshold-selected approximate ratio must return either exact certificate or a direction). However a tree cut sparsifier with only inequalities between cut capacities does not explicitly supply an actual graph R satisfying BR=I, nor R^T c for arbitrary reals. The published dual IPM uses feasible iterates and does not need our arbitrary-affine ROUTE operation. It does not provide an exact optimal-face support procedure for arbitrary real cost magnitudes.

Song–Yue Section 6's DynamicRouting is ℓ1 LENGTH routing, not congestion routing. Replacing its cost norm by ℓ∞ without a proof is invalid (conversion would lose m). The Matoya weighted price fitting in previous notes supplies static local approximations, dynamic protected price corrections, and hierarchy aggregation, but must be checked for an affine routing charge and full-step lazy application from arbitrary real c. A static ordinary L1 fitter alone would cost a full scan each direction iteration and yield quadratic work. The exact new interface above isolates precisely what needs to be reused or strengthened.

A useful freezing fact: if a static oblivious congestion router R0 is valid on a block graph and edges are only deleted or capacity-changed, keep its old output on unchanged surviving edges and discard the others. On demands routable in the current graph with congestion U, provided unchanged old capacities and current graph is a subgraph of an old graph with capacity upper bounds, its retained partial flow has congestion≤Γ U. Unrouted residual is supported only at endpoints of edited records, since BR0d=d before removing those parts. This is the congestion analogue of Song–Yue §6's stopped transfers, and may permit a recursive terminal congestion sparsifier. To obtain the final exact R one still needs an explicit low-congestion linear lift for the terminal correction; cut values alone do not provide it. In the recovery problem l both increases and decreases, so choose blocks where edited capacity increases are treated as new direct edges and split old demand into their contributions or handle new arc endpoints as terminals; unqualified current-subgraph domination is false for capacity increases.

## 6. General arbitrary real b AND c remains unresolved

The original and dual SY recoveries require a discrete margin on opposite sides: c integral/bounded gives a gap for positive r; b integral/bounded yields a gap for positive x. Simultaneously arbitrary real inputs can make positive x or r arbitrarily small. Scaling costs by one global factor handles max slack but not min positive slack; scaling balances handles max flow but not min positive support flow. Running the two potential methods in parallel does not justify either safe deletion unless one has certified a discrete margin or an independent proximity witness. The earlier paired cost/RHS safe-filter proofs (26-DETERMINISTIC-ROUNDED-SUPPORT-PREDICTOR etc.) remain relevant, but their mixed total scan volume is not fixed by replacing the bounded-int-cost solver with Song–Yue.

Possible next direction: use rounded integer proxy on one side with exact original data on other, plus compact terminal corrections; combine both safe tests on same graph, and exploit cut-space cost-independent recovery instead of restarting full graph. A genuine advance needs total dynamic event/scan volume, not just one safely detected arc per scale. A further promising dynamic direction is to exploit the fact that old c is fixed and every AFFINE ROUTE output is c plus a gradient, so compact full-step application may use a shared scalar clock for c and hierarchical potential offsets. This still needs a real-cost weighted L1 fitter satisfying the required compact charge.
