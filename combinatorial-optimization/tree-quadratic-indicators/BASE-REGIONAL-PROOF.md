# Exact quadratic optimization with indicators on arbitrary trees in nearly linear time

Research manuscript, 2026-12-27.

## 1. Theorem and literature

Let Q be a symmetric positive definite n×n real matrix whose graph of nonzero off-diagonal entries is a forest. Given arbitrary real vectors c and λ, solve exactly

    min (1/2) x^T Q x + c^T x + λ^T z
    over x∈R^n, z∈{0,1}^n, subject to x_i(1−z_i)=0 for every i.           (1)

There is a deterministic algorithm returning a global optimum x,z and its value in O(n log²(n+2)) operations and O(n log²(n+2)) words. The model is real field arithmetic/comparisons augmented with exact bounded-degree real algebraic root isolation/comparison (equivalently fixed-size fixed-degree semialgebraic decomposition). A more conservative implementation using O(log² n) implicit breakpoint queries instead of the augmented-tree O(log n) query described below gives O(n log³ n) operations. No bound on matrix condition number, cost magnitudes, penalty magnitudes or margin is assumed. Rational input yields rational optimal witness and objective of polynomial encoding length, and all intermediate algebraic quantities admit polynomial-length, bounded-degree representations; see §10. Square roots alone are sufficient for the separate offline path improvement, but the general-tree theorem here uses the stronger bounded-degree root/QE model.

Prior work and credit:
- A. Bhathena, S. Fattahi, A. Gómez, S. Küçükyavuz, *A parametric approach for solving convex quadratic optimization with indicators over trees*, Mathematical Programming 218 (2026), 291–336, online May 2025, https://arxiv.org/abs/2404.08178, full publisher PDF mirror https://d-nb.info/1370796560/34. Their Equation (9) gives the conjugate recurrence; Proposition 1 and Lemma 4 give additive O(n) piece bound and globally consistent full-polynomial envelope structure; Algorithm 2 and Theorem 2 give O(n²) time and memory on arbitrary SPD tree support. Their breakpoint stack method computes one conjugate in linear time in its number of pieces, rescan at each node leading to quadratic time. We credit their DP, conjugation and consistency ideas explicitly.
- Same authors, *Solving Convex Quadratic Optimization with Indicators Over Structured Graphs*, arXiv:2603.02103 (March 2026), https://arxiv.org/abs/2603.02103, https://optimization-online.org/wp-content/uploads/2026/03/Tree_Decomposition_oo.pdf. Their Theorem 1 (PDF pp. 24–26) explicitly assumes (k,η)-margin (Definition 5 bounds the number k of support patterns within η of the best constant term in each local similarity class) and polynomial volume growth Δ_m≤δ m^γ (Assumption 1). Its time bound is O(n ω² δ k^{2δ} 4^{Δ_{m+1}}), space O(n ω² k^δ 2^{Δ_{m+1}}), where ω is treewidth and m is a function of η, a solution magnitude bound U, condition numbers κ₂,κ_∞ and volume-growth parameters. Corollary 1 specializes linear growth and becomes linear in n for fixed such parameters; their discussion pp. 26–27 explicitly recalls the older unconditional O(n²) tree bound and gives a linear-in-n conditional case for bounded-leaf trees. Our theorem is for unrestricted SPD tree support without a margin, volume-growth, bounded-degree or conditioning promise.
- The companion offline path proof uses a kinetic certificate with known future path kernels and O(n log n) field+sqrt bound. Its online append variant uses a fixed-degree algebraic threshold and achieves O(log n) amortized updates. This manuscript gives a complete stand-alone arbitrary-tree adaptation using heavy-light decomposition, region-specific transforms, and a persistent range-max threshold structure. It does not require those path algorithms as black boxes.

A targeted primary-source check found the above closest results, not the same margin-free nearly-linear worst-case tree algorithm. This is not a comprehensive priority guarantee. The contribution here is not the known scalar DP; it is retaining the large profile lazily through many local Gaussian updates, with certificates that remain valid under regional lower-bound transforms, and charging all light-side breakpoints and record changes to heavy-light.

## 2. Scalar DP and full-polynomial global lower bounds

Choose a root in each component. Sign-flip x coordinates along the tree so every nonzero off-diagonal Q_uv=-w_uv<0, w_uv>0. This diagonal ±1 congruence preserves SPD, modifies c accordingly, and can be undone on the output. Write d_u=Q_uu>0.

For λ_u≥0, minimize its indicator by paying λ_u exactly when x_u≠0. If λ_u<0, an optimum can always set z_u=1 even when x_u=0, so its cost is the constant λ_u.

Let f_u(x) be the optimal objective in subtree rooted at u with x_u=x. Define F_u=f_u* (ordinary convex conjugate, though f_u need not be convex). Every principal Q block is SPD and the penalties are finite constants on finitely many support choices, so all relevant minima and conjugate maxima are attained and finite. Conditional on parent x, children separate:

    g_u(x)=d_u x²/2 + c_u x − sum_{v child u} F_v(w_uv x),
    f_u(x)=g_u(x)+λ_u 1[x≠0]  if λ_u≥0,
           g_u(x)+λ_u         if λ_u<0.

Thus letting

    h_u = sum_{v child u} F_v(0),
    J_u(y) = sup_x [ y x − d_u x²/2 − c_u x
                        + sum_v F_v(w_uv x) ] − λ_u,                (2)

we have F_u=max(J_u,h_u) when λ_u≥0, and F_u=J_u otherwise.

Each F_u is globally the maximum of a finite family of convex quadratic polynomials, not merely a piecewise function defined on local intervals. Reason: fix a particular allowed support pattern in the subtree and choose whether u is enabled. If u is forced zero, its conjugate is a constant. Otherwise optimize a positive definite quadratic over a fixed coordinate subset; after eliminating all but x_u, its minimized objective is a strongly convex quadratic in x_u (positive Schur complement), and its conjugate is a finite convex quadratic. Taking all support patterns produces the max. Therefore every *full polynomial* that occurs on an active interval of F_u is itself a global lower bound to F_u on the entire line. Even the active constant polynomial has this property; restricting to an interval is unnecessary for the bound. We retain only active polynomials for the algorithm, but each still has the full support-pattern meaning.

Represent F_u by its canonical list of positive-length active intervals and the full quadratics, in increasing argument order. Drop isolated winners (continuity ensures the value and an attaining neighboring support remain). Adjacent identical polynomials are coalesced; the same polynomial may occur twice separated by a higher interval, and these are distinct occurrence IDs. Any two distinct adjacent active quadratics cross at the unique root of q_right−q_left whose derivative is positive, so the upward derivative jump at such a breakpoint is strict. This is just the sign-changing property of a degree-two polynomial; a repeated root cannot change sign.

An SPD Schur complement fact used repeatedly: if full child polynomials q_v have curvature a_v and correspond to arbitrary fixed support choices, then d_u−sum_v a_v w_uv²>0. Indeed choosing all those child supports and allowing u gives a principal SPD system; eliminate child variables, or use the standard Schur complement. This is true even if those support choices are not active at a given x.

## 3. Heavy-light organization and regional Gaussian kernels

At each nonleaf u designate a child h of maximum subtree size as heavy; the other children are light. Set w=w_uh>0. Let

    L(x) = sum_{v light} F_v(w_uv x).

Its convex PLQ profile is computed by merging all the light children's scaled breakpoint lists. On any region R of its partition, L agrees with one full quadratic

    L_R(x)=a_R x²/2+b_R x+c_R.

Crucially L_R(x)≤L(x) for **all real x**: each of its constituent full child polynomials is a global lower bound by §2, and summation preserves this. A child's constant active piece is also such a full polynomial. We do not use a child polynomial restricted to its active interval or a clamp-generated boundary surrogate to form this global L_R. This distinction is essential to the later soundness of old certificates.

Every genuine light breakpoint contributes a strictly upward derivative jump after positive scaling. Other light functions are convex, so jumps do not cancel. Hence every union breakpoint is genuine for L (coincident breakpoints are merged). If there are no light children L≡0.

For the heavy profile argument use t=w x. Split its active occurrence intervals at every t=w times a light breakpoint. Each resulting occurrence has a closed source interval I_r (overlapping other intervals only at endpoints), a full heavy quadratic q_r, and one region R(r) whose L_R applies there. New IDs are assigned to all split fragments; unsplit IDs and quadratics are unchanged. Regions are disjoint ordered intervals covering the whole t-axis.

On the source interval of record r, the contribution to J_u is

    G_r(y) = sup_{t∈I_r} [q_r(t)+K_{R(r)}(t,y)],

where the Gaussian kernel is

    K_R(t,y)=−A_R t²/2+B_R t y+E_R t+G_R y²/2+L'_R y+D_R,
    A_R=(d_u−a_R)/w², B_R=1/w>0, E_R=(b_R−c_u)/w,
    G_R=L'_R=0, D_R=c_R−λ_u.                                    (3)

Here L'_R denotes an output linear coefficient of the kernel, not the derivative of the light function. We henceforth use generic kernel names (A,B,E,G,L,D) when no ambiguity. All regional B are the same at a given parent. The denominator A_R−a_r>0 for every full heavy quadratic of curvature a_r, by the SPD fact above. In particular A_R>0. The actual J_u is max_r G_r. If u is a leaf, use a dummy heavy argument t=x, w=1, heavy profile q=0 on R, and no light pieces; this gives its single quadratic-before-constant directly.

Define the unrestricted operator T_R H(y)=sup_t[H(t)+K_R(t,y)]. Since L_R is a global lower bound to L, for any H≤F_h,

    T_R H ≤ J_u ≤ F_u                                            (4)

everywhere, where the second inequality is equality except optional constant insertion. This remains valid for t outside R and for H coming from a previously restricted nonlinear branch. Each regional operator is monotone and commutes with pointwise max; (4) is the substitute for the uniform full-path transform and permits persistent certificates across tree levels.

### Ordered candidates and full-polynomial winning pieces

For a record r with q_r(t)=a t²/2+b t+c, maximization over its source interval gives unique

    t_r(y)=clamp((B_R y+E_R+b)/(A_R−a), I_r).

Its value is an explicit function with at most three quadratic pieces. Its derivative is G_R y+L'_R+B_R t_r(y)=B t_r(y). If r<s, the source intervals are ordered, so derivative of G_s−G_r is nonnegative and indeed strictly positive:
- If their intervals have a positive gap, t_s>t_r.
- If their intervals meet at an endpoint t0, the combined convex source F_h(t)+L(t/w) has a strict upward derivative jump there. Such a boundary is either a genuine heavy breakpoint or a genuine light breakpoint (or both). Subtracting the common differentiable base quadratic and linear terms retains that jump. A simultaneous left upper-clamp and right lower-clamp would require left derivative of the maximized expression ≥0 and right derivative ≤0, impossible with strict upward jump.
Thus G_s−G_r is strictly increasing, with opposite signs at the two infinite output tails (eventually the smaller available source t is preferred at y→−∞, and the larger at y→+∞). It has one crossover χ_rs; compute by solving quadratic equality over the O(1) overlapping clamp subintervals, selecting the unique valid root. This argument applies even across different *regional* kernels because their output linear coupling B is uniform and output quadratic/linear terms G_R,L'_R are zero.

Consequently these restricted candidates are ordered pseudolines. On any open winning interval, the optimal source t is strictly interior to its source record interval: at a combined convex source breakpoint, the derivative of source minus common smooth quadratic plus y-linear term has an upward jump, so cannot have a local maximum there. Thus a winning occurrence's value is its unrestricted full transformed quadratic T_R q_r, not a clamp-boundary function. Its identity follows the old occurrence in the ordered pseudoline sequence. At a crossover, continuity gives both adjacent full quadratic values. The order of winning occurrences is a subsequence of the source order; singleton winners may be dropped. Distinct adjacent output polys have a positive-derivative crossing. The same full quadratic cannot appear in two old occurrences and become adjacent as genuine surviving occurrences with a vanished middle gap: if a source full polynomial was strictly dominated over a positive-width gap, its unrestricted optimal input over the corresponding output range is in that gap and is strictly dominated by the actual source there. With different regional quadratics it is convenient to view the common full source polynomial q_r+L_R(t/w); the same argument applies to it. Distinct adjacent source polys cannot transform to identical full output polys under the common elimination operator applied to these combined polys, since the quadratic coefficient/linear term transformations are invertible on positive-curvature pieces. In the exact canonical partition each adjacent combined source polynomial is distinct (strict upward jump), and nonadjacent identical combined polys that both survive cannot become adjacent by the gap argument. Thus no coalescence creates additional IDs. Constant insertion also uses a new constant distinct from every strictly convex transformed branch.

There is no multiplicative growth in pieces: splitting creates one extra occurrence per internal light breakpoint; Gaussian transform only removes occurrences; adding a constant to a convex envelope adds at most two pieces (splitting a single old active interval, or trimming boundary intervals). Thus if R_u is the number of positive-length active pieces,

    R_u ≤ R_h + sum_{v light}(R_v−1) + 2 ≤ 2 n_u+1,

where n_u is subtree size, with leaf R_u≤3. This also follows from the prior structural result. We will exploit the stronger amortized record count across heavy paths below.

## 4. Local certificates and their exact threshold

We restate the online path threshold mechanism self-containedly since the regional extension uses it.

### 4.1. A snapshot of three records

At some stage take three ordered, disjoint-interior source intervals I_i<I_j<I_k of a heavy profile, with their full quadratic polynomials q_i,q_j,q_k. If two touch they are genuine adjacent distinct polynomials of that profile, so their derivative jump is upward. Nonadjacent intervals with gaps are allowed. A split at a light breakpoint only produces equal-heavy-polynomial touching intervals in *different* regions, for which we never build a common-kernel certificate; within a single region touching heavy polynomials therefore satisfy the needed strictness.

Set amax = maximum curvature of the three q's. For a real penalty a>amax define

    H_r^a(y) = sup_{t∈I_r} [q_r(t)−a t²/2+y t].

The same clamp formula proves H_i,H_j,H_k are ordered, pairwise have unique crossovers, and H_j^a is globally dominated by max(H_i^a,H_k^a) iff its left crossover is ≥ its right crossover. Let (D_a) denote this domination. It is permanent as a decreases within a>amax:

    H_r^{a'}(y) = sup_z [H_r^a(z)−(z−y)²/(2(a−a'))], a'>amax, a'<a.

Indeed interchange the sup over t,z and complete the square. All suprema are finite on the stated range. This operator is monotone and preserves max, so D_a implies D_{a'}. For all large enough a the middle record wins somewhere: choose t0 strictly inside its interval at a positive distance from both other intervals, y=a t0−q_j'(t0). The maximized expression loses a(t−t0)²/2 relative to t0, while every remaining term is a fixed quadratic whose ratio to (t−t0)² is bounded on the other intervals, even if unbounded. Thus middle wins strictly for large a. The active set is open in a since strict inequalities at a chosen y persist by continuity on a>amax. Therefore there is either no failure at all, or a finite threshold θ>amax with

    D_a holds exactly when amax<a≤θ.                              (5)

Store never-failure with a separate −∞ sentinel.

Compute θ with a constant-size fixed-degree algebraic subroutine: enumerate all 27 clamp status choices for the three H functions. In the interior the formula is c_r+(y+b_r)²/[2(a−a_r)]; a clamped finite endpoint has affine expression q_r(t0)−a t0²/2+yt0. Clamp conditions are linear inequalities in a,y. Clear the positive denominators in the two strict winner inequalities H_j>H_i,H_j>H_k. Existentially project the resulting fixed-size universally bounded-degree system onto the a axis. A standard exact fixed-dimensional sign decomposition / quantifier elimination (CAD in two variables; see Basu–Pollack–Roy, *Algorithms in Real Algebraic Geometry*, 2nd ed. 2006) takes O(1) bounded-degree real algebraic operations in the stated model: leading coefficients, discriminants, subresultants, fixed-degree root isolation, sign cells. It deals with polynomial coincidences without genericity assumptions. By (5), output the unique finite threshold or sentinel. This is the only additional algebraic power compared with the simpler offline path proof using integer-stage binary search and square roots.

### 4.2. How the threshold evolves under a common future kernel

For a generic kernel K(t,y)=−A t²/2+Bty+Et+G y²/2+Ly+D with B>0, define T H(y)=sup_t[H(t)+K(t,y)]. The affine bijection y↦B y+E and common output quadratic do not affect pointwise dominance of the three snapshot transforms. From (5) a certificate is due under this transform iff A≤θ within the admissible SPD domain.

If θ<A (surviving certificate), then its threshold **relative to the new output coordinate** becomes

    θ_new = G+B²/(A−θ).                                           (6)

Proof: a later kernel with input penalty α composes with current kernel by eliminating the intermediate coordinate, giving the effective old penalty A_eff=A−B²/(α−G). The denominator α−G>0 for any actual valid composed transform (Schur complement positivity; alternatively if it were nonpositive a fixed old source point gives a quadratic lower bound making the next supremum infinite for some output). Therefore A_eff≤θ iff α≤G+B²/(A−θ). The map (6) is strictly increasing on θ<A. For never-failure sentinel keep it as sentinel, since every actual composed effective penalty remains in the original positive-curvature domain. This is exactly the curvature transform of a full polynomial.

A certificate stored at an interior record of a stable profile is conceptually attached to its current ordered triple of consecutive IDs. It remembers some earlier snapshot triple (which may then have had gaps if created during deletion cleanup) and a sequence of common transforms applied to these three occurrences while the certificate remained valid. Only the current relative threshold needs to be stored. It is invalidated when any of its IDs are replaced/deleted or the triple membership changes. **In the tree algorithm it is also invalidated before any stage where the three source records are not in the same regional kernel.** This additional invalidation is cheap because region boundaries are few. A certificate kept through a stage receives a uniform transform (6) and retains this interpretation.

### 4.3. Constant-size composable transform tags

For lazy polynomial updates, use the invertible 7×7 lift from the path result, stated here explicitly. In the free optimizer relation p=q'(t),

    y=(A t−p−E)/B,  z=(Tq)'(y)=G y+B t+L,  q_out=q(t)+K(t,y).

The first two relations form an invertible affine map with determinant 1 on (t,p); the last adds a quadratic polynomial. Lift to coordinates (t²,tp,p²,t,p,1,q) to get an invertible constant-size matrix. Composing tags is matrix multiplication. From affine rows y=u11 t+u12 p+u13, z=u21 t+u22 p+u23 recover B=−1/u12, A=B u11, E=−B u13, G=u22/u12, L=u23−G u13; evaluate the last row at t=0,p=−E,q=0 to recover D. SPD ensures B>0 and valid denominators on every actual sequence.

The full quadratic q(t)=a t²/2+b t+c becomes

    Tq(y)=G y²/2+L y+D+c+(B y+E+b)²/[2(A−a)].

Hence a uniform tag updates an arbitrary record polynomial in O(1); its certificate threshold receives the same fractional-curvature map (6). Tags can also store a separate 2×2 Möbius matrix for thresholds; combining maps is constant time. Every finite certificate in a tagged subtree survives all component transforms (due values removed before applying tags), so pushing the composite tag has positive denominator. The sentinel is unchanged. The matrix for regional kernel (3) is obtainable in O(1). For a sequence of common regional transformations of a valid triple, the positive-curvature condition is preserved on every full stored quadratic: each full transform corresponds to a fixed support pattern in the heavy subtree extended with the light patterns selected by the regional full polynomials and newly enabled parent variables. All these principal systems and successive Schur complements remain positive definite, so the composed kernel satisfies A−a_r>0 for the three birth polynomials. This also ensures the restricted candidates' maximizing inputs are unique for the composed kernel.

## 5. Decisive regional lineage lemma; old certificate soundness and completeness

This section is the central extension beyond a path. It is not merely applying the old path recurrence in each region independently.

### 5.1. Lineage under regional *lower-bound* transforms

Suppose a record r retains its ID through several parent stages along a heavy path. At its snapshot it was the full active polynomial restricted to its exact source interval. At each next stage it receives its assigned regional transform. Let H_r be the conceptual result of applying that sequence of unrestricted regional operators to its snapshot-restricted function.

Then at each stable profile along its lifetime,

    H_r ≤ F_current everywhere,
    H_r = F_current on r's current active interval.                (7)

Proof by induction. At birth this is immediate. Each assigned regional T_R preserves the lower bound by (4), even though its polynomial L_R may only be active on one region; the global lower bound L_R≤actual light sum makes the inequality valid on the *whole line*. If the record wins at a current output y, its unique previous maximizing input t belongs to its old active interval, and the actual light sum equals L_R there. The snapshot transform attains the same value at that input by induction. Hence equality on the new open active interval and by continuity on its endpoints. Any subsequently inserted constant only raises the envelope; on the surviving region where r still wins equality remains. If a light split or constant insertion trims/splits an occurrence, give the fragments fresh IDs and snapshots, so (7) is never silently reused from the wrong source domain.

For a valid old triple certificate, all three member records have shared *the same regional operators since its creation*. If their birth restrictions H_i,H_j,H_k were ordered, their transformed functions continue to have unique ordered crossovers by the composed Gaussian kernel and §4.1 (with its positive B and common output terms). At a stable stage where all three are consecutive genuine active records, the two actual intervening profile boundaries equal these unique crossovers because both snapshot-transformed functions attain the common profile value there by (7). Consequently, if J_j denotes the middle's current active interval and q_j its full polynomial, then

- on the interior of J_j, H_j=F_current and H_j>H_i,H_k strictly;
- outside J_j, H_j≤max(H_i,H_k);
- everywhere H_j≤max(H_i,H_k, q_j|J_j), interpreting restriction as −infinity outside J_j.

The certificate can have been created when its intervals had gaps (after a cleanup deletion); at later stable stages the same unique-crossover argument holds once they are consecutive active records.

### 5.2. Soundness of every deletion in regional cleanup

Fix one parent step and its source profile after splitting at light cuts. The actual one-step candidates are G_r=T_{R(r)}(q_r|I_r) with source intervals I_r fixed at the input partition for this step. The ordered pseudoline property in §3 applies to all of them, regardless of regional differences. We remove two types of middle records:

(a) Cross-region triple: at least one of i,j,k belongs to a different region. Compute two actual restricted crossovers using their own kernels. If χ_ij≥χ_jk, then G_j≤max(G_i,G_k); j cannot be a strict winner on any open interval. Direct deletion safe.

(b) Same-region triple: all three receive a common kernel T_R. If their valid relative θ≥A_R, the threshold says T_R H_j≤max(T_R H_i,T_R H_k), where H functions are from their common snapshot lineage. For a freshly built certificate at the current pre-transform source intervals, this is simply direct domination of G_j by its neighbors. For an older certificate the three unchanged consecutive records were genuine at the preceding stable stage. Because they were not split here, the middle source interval I_j is its current active J_j. Apply §5.1.

Suppose j were the unique winning occurrence on an open output interval of the *entire one-step envelope* J_u. Pick y in that interval. Its maximizing source t is unique (strict concavity in its piece, and all other occurrences strictly lose) and is inside I_j. Thus T_R H_j(y)=J_u(y) by (7). From (4), both T_R H_i,T_R H_k are at most J_u. For either to attain equality, its maximizing source must be that same unique input t: the true global transformed source F_h+actual L dominates regional H+L_R everywhere, so any other optimizer attaining the same output value would also maximize the actual envelope, contrary to uniqueness. But H_i(t),H_k(t) are strictly lower than F_h(t) by §5.1. Hence neither regional transform equals J_u(y), contradiction. This proves j cannot be a genuine open winner and can be removed.

Notice why we cannot simply treat arbitrary pieces of a convex PLQ as global lower bounds (they need not be); here L_R is a sum of support-pattern **full global-envelope quadratics**, not arbitrary pieces or restriction boundary polynomials. This is exactly what makes the preceding comparison safe even for maximizing inputs outside R.

The soundness proof refers to the entire one-step envelope before *any* cleanup deletions. It does not assume its witness neighbors survive indefinitely. Therefore simultaneous or sequential events cannot mutually delete all winners. Removing any collection of certified inactive occurrences preserves the true envelope; isolated ties are covered by neighboring open winners and continuity.

### 5.3. Completeness: there is always a detectable local violation

Suppose after processing all pending due events and cross-region tests a remaining occurrence is not a genuine open winner. By soundness the remaining candidates still give the full envelope. They are ordered pseudolines, so some consecutive triple i,j,k has G_j≤max(G_i,G_k) (otherwise every adjacent crossover pair is strictly increasing and every record wins over a nonempty open interval).

If it spans regions, the direct cross test detects it. If wholly in one region and its certificate was newly built from the pre-transform intervals, the threshold test θ≥A_R detects it directly.

Otherwise its old valid snapshot certificate has survived as a consecutive triple through the preceding stable profile, and none was split here. By §5.1, H_j≤max(H_i,H_k,q_j|I_j). Apply the common region operator T_R, using monotonicity/distribution over max:

    T_R H_j ≤ max(T_R H_i, T_R H_k,G_j).

Since H_i,H_k coincide with their full old polynomials on their true active source intervals, T_R H_i≥G_i and T_R H_k≥G_k. The assumed inversion G_j≤max(G_i,G_k) implies T_R H_j≤max(T_R H_i,T_R H_k), so its older relative threshold is indeed due. Contradiction. Thus no inactive occurrence is missed by the regional cleanup.

When deleting an occurrence creates newly adjacent triples before the current transformed profile is stable, use the **fixed pre-transform source intervals**, not newly extended intervals from the shortened list. Those source intervals may have positive gaps after deletions; the threshold and direct crossover arguments require only ordered disjoint interiors, so both soundness and completeness continue to hold. This rule is essential.

## 6. Persistent sequence tree with regional max-threshold updates

We describe a concrete implementation to make the stated bound more than an abstract per-region oracle. A balanced BST / persistent AVL sequence tree orders records by immutable real labels in (0,1); insert new IDs between exterior existing labels by dyadic midpoint (polynomial bit lengths), sentinel labels 0,1. Path copying preserves each node's completed profile for later primal recovery and for use as a light child. A record stores its full current q, its local θ for the triple centered there (or sentinel if no triple, never-failure, or marked cross/dirty), label and ID. Every subtree stores first/last record polynomials, min/max labels, size/height, maximum finite local θ and its attaining ID, and lazy tags.

### 6.1. Tree operations

Ordinary split/join, insert/delete, predecessor/successor and key lookup take O(log n) on n vertices/records up to logarithmic total size; clones same count. A subtree-wide Gaussian operation (on all records **and all valid same-region threshold fields in that subtree**) applies:
- full polynomial transform q→Tq to root record and first/last polynomial metadata via §4.3;
- transform finite θ and stored subtree maximum by monotone map (6); sentinel unchanged;
- compose the lazy 7×7 tag, and optionally an independent 2×2 Möbius tag for threshold values.
All O(1) after a range split, provided subtree maximum θ<A. This precondition is ensured by cleanup. On push to children multiply the pending tags and apply their effects to child stored aggregates. A later split/rotation pushes before modifying structure, standard. A sequence of valid Gaussian kernels composes to a new kernel and the fractional map to its matching threshold transform. For finite thresholds all constituent denominators positive because due ones removed before tag creation; equivalently the composed map has positive denominator (use the identity A_eff=A−B²/(α−G) in §4.2). Thus lazy pushing cannot cross a pole. Cross/dirty sentinel values never get a numerical transform.

Range maxθ and range transform on contiguous labels take O(log n) via split/join (or ordinary augmented search). Range max returns an attaining middle record. A field for one record can be updated by a path copy of O(log n). Certificate generations need not maintain a stale numerical heap: each current middle's field represents only its current triple; overwrite/reset it on every adjacency change. A transient cross queue uses IDs/generation for direct checks, with no numeric priority.

To find a polynomial at an argument y in any *stable* profile, use the actual increasing breakpoints, each equal to the positive-derivative root of adjacent full quadratics. At a BST node evaluate its left breakpoint using its left subtree's last q if present, otherwise the predecessor carried from ancestors. First/last q metadata and inherited lazy transformations give these polynomials in O(1) at that node: compose accumulated constant-size tags along the descent. Root-polynomial crossing uses O(1) field/sqrt operations. Comparing with y selects left/right like ordinary ordered predecessor search. Thus O(log n) queries with O(1) work at each visited node. If a simpler implementation does independent predecessor/polynomial lookups at each tested vertex, this becomes O(log² n) and final O(n log³ n) is a valid conservative version. Actual interval endpoints for a known key are obtained by its predecessor/successor q and positive-derivative crossings in O(log n).

One can enumerate the entire current stable profile in O(number of records) by traversing its persistent tree with composed lazy tags, computing successive boundary roots. This permits light-side enumeration without touching heavy records.

### 6.2. Preparing a parent step

Compute L's full profile from light child profiles: scale each child breakpoint by 1/w_uv into x-coordinate, sort all such events, start with sum of left tail polynomials and add the corresponding coefficient differences at every event. All active child polynomial coefficients read from their stored versions. Sort/merge coincident event coordinates exactly. The required work O(k log(k+2)+#lightchildren·log n) where k is total light pieces (O(k log n) suffices). Also sum F_v(0) for all children via stored profile query, producing h_u.

Take heavy child's persistent current root. For each light breakpoint x=b find t=w b in the **original heavy stable profile**. If t lies strictly within an old occurrence, replace that ID by fragments at all cuts inside it, with new labels and same full q. If the cut equals an existing heavy boundary just mark the cut. Multiple cuts in one record can be grouped by original key and inserted together; total edits O(k). For region boundaries store cut labels between the last record of each region and first of next, so region membership of any current record is a binary search in ordered cut labels (O(log n)) and region remains a contiguous label range even after deletions. Empty regions can be skipped. For newly split fragments retain their exact source interval endpoints in a temporary dictionary of O(k) records. Every unsplit record's exact source interval and q can still be queried by its original immutable key in the untouched heavy root. Use this fixed source reference throughout cleanup: never recompute source intervals from shortened list adjacency.

Initialize validity for all triples:
- Any split/replaced ID or changed adjacency invalidates its affected centered triples (constant per edit). Mark dirty.
- At each regional cut, mark the one/two bordering middle records whose triple crosses the cut; these triples cannot keep an old common-transform certificate even if no ID was split. The number is O(k). Cross triples get sentinel numerical fields and queued direct checks, not a lazy θ update.
- For all changed triples wholly within a single region, create new θ by §4 from their fixed input source interval/poly values (possibly after prior deleted gaps). Unaffected same-region triple keeps its old valid relative threshold. First/last records have no triple field.
This inspects only O(k) neighborhoods, not all records.

### 6.3. Cleanup without scanning unaffected regions

Maintain a queue of region tasks, initially every nonempty region, and a queue of cross-triple direct checks. Each region task obtains its current range maximum θ. If ≥A_R, delete that attaining middle record by §5.2; otherwise no pending valid same-region event there. Each cross event first checks IDs still consecutive and actually span regions, then computes its two restricted crossovers from fixed source intervals and corresponding kernels; delete middle iff inverted. A stale direct event can be discarded.

On any deletion update predecessor/successor adjacency. Only the triples centered at its immediate predecessor and successor can be newly formed; record's own field disappears. If a new triple is wholly in one region, construct its threshold from the fixed pre-transform source intervals (not necessarily adjacent in original profile) and update field, enqueue region; if cross, mark sentinel and enqueue direct test. After each due same-region deletion re-enqueue that region even if no new same-region triple, because other unaffected due entries may remain. Re-enqueue other affected regions as needed. Every queue insertion is charged to a region's initial presence or a constant-size adjacency change/deletion. An unchanged cross triple which passed its test need not be rechecked: its fixed source intervals, kernels and pairwise comparisons do not depend on unrelated records. Queues eventually empty. By §5.3 all surviving occurrences are exactly genuine positive-length winners.

### 6.4. Apply regional tags, finish constant insertion

For each nonempty label range apply its Gaussian polynomial transform (3) and monotone threshold map using lazy split/join. Every finite θ in that range is valid for a same-region triple and θ<A_R; cross fields were set to sentinel. Thus maxθ and all thresholds transform safely. Because every remaining record is a genuine winner, the result is a new stable J_u profile; its active intervals/boundaries now obtained directly from adjacent transformed full polynomials.

Rebuild each surviving cross-region centered triple with a **fresh certificate using its actual new stable interval and full polynomial**. Enumerate the original region cuts and their adjacent extant records to find them; empty regions may yield duplicate detections (deduplicate or accept O(k) repetitions). There are O(k) such triples. Same-region unchanged certificates have already received the proper Möbius update, so there is no exhaustive recertification.

If λ_u≥0, insert the optional constant h_u as in (2). The current J_u is strongly convex, hence {y:J_u(y)<h_u} is empty or one bounded open interval. Using the stable tree's ordered one-sided derivatives and breakpoint values, find its minimum and the two threshold roots by O(log n) implicit boundary searches (or O(log²n) conservative), solving quadratics on located pieces. If no strict interval, no new record. Otherwise remove all fully covered occurrences, trim/split boundary pieces with new IDs, insert the constant, and rebuild only changed consecutive triples from the resulting stable profile. A record can be deleted by rank/label individually; later bounds charge each removed ID at most once. Each constant insertion creates at most three new IDs (two remnants and the constant). λ_u<0 has no max constant; already included as shift in (3).

For completeness the breakpoint-search predicates are as follows: for minimum find first finite left boundary b_j whose right derivative is nonnegative; determine kink or preceding stationary point using its left derivative. If none, use last piece. Let y* minimize. On a strict sublevel, the left root is in the piece preceding the first boundary b_j with (b_j>y*) OR (J_u(b_j)≤h_u); the right root is in the piece preceding the first boundary with (b_j≥y*) AND (J_u(b_j)≥h_u). Left sentinel −infinity is excluded; if none use last piece. Both are monotone false-to-true predicates. Thus ordinary augmented-tree descent gives the desired operation count. Equality endpoints handled by choosing correct root.

Store the resulting persistent root for F_u. It now has valid local thresholds at every interior triple (sentinel for never failure) and can serve as a heavy profile at its parent or a read-only light profile. Child roots remain intact.

## 7. Near-linear amortization on arbitrary tree

For every rooted vertex u, choose maximum-size child as heavy. If v is light then n_v≤(n_u−1)/2. Thus each original vertex is in the subtree of at most O(log n) light children on its root path. Consequently

    sum_{u} sum_{v light child of u} n_v = O(n log(n+2)).

By §3 F_v has O(n_v) active pieces. The total number K of enumerated light pieces/breakpoints over all parent steps is therefore O(n log n). Light profile sorting/merging costs O(K log n)=O(n log² n). Summing F_child(0) queries across all children costs O(n log n).

Count record IDs globally, not the repeated size of a heavy profile:
- A leaf creates O(1) records.
- Splitting heavy occurrences at light cuts creates O(number of light breakpoints) fresh IDs, replacing the originals; one split contributes at most constant new IDs even if many cuts in one original interval (r cuts into r+1 fragments).
- An indicator constant insertion creates at most three fresh IDs.
- Gaussian transform only discards inactive occurrences, never introduces new ones.
- No additional IDs from coalescence are required: §3 shows genuine different combined source pieces keep distinct adjoining transforms, and identical nonadjacent polys with a higher gap cannot become adjacent while both survive. Keep canonical representations and omit singleton winners; in particular the only new-ID events are the splits and constant insertions listed above.

An ID lives on just one heavy path: each parent inherits only the heavy child's record list; light profiles are read only and their IDs are not physically merged into the heavy list. Persistent child snapshots do not count new occurrences. A live ID is removed at most once on its heavy path. Therefore initial/split/indicator-created IDs are O(n+K), and total removals/adjacency edits are O(n+K). The source split dictionary size summed over stages is at most O(K).

At a node with k light breakpoint cuts and D record deletions, all affected internal/cross triple fields and new cert constructions cost O(k+D+1) constant-size operations times their logarithmic source/sequence accesses. Cross queue checks, region task checks, and range transforms are O(k+D+1): initially k+1 regions and O(k) cross triples, subsequent tasks charged to local edits. Every record deletion, insertion, certificate rebuild, interval/profile search and range update is O(log n) tree operations/field/algebraic work in §6. No operation scans an unaffected heavy interval; no re-evaluation of all old triples occurs when a region's tag changes. The total is

    O(n log²(n+2)) operations, O(n log²(n+2)) persistent nodes/words.

If implementation uses O(log² n) searches for implicit breakpoints, O(n log³ n) is immediate without altering any proof. This is still an unconditional nearly-linear bound independent of all input magnitudes and margin on arbitrary SPD trees. A high-degree node with many light pieces costs correspondingly more; the global heavy-light charge covers it. A path has no light cuts and all tags uniform, recovers the O(n log n) threshold method, and the different field+sqrt offline path proof remains stronger in arithmetic-model scope.

## 8. Recover and verify the exact full optimum

After bottom-up processing, each component root r has F_r and minimum original value −F_r(0). To reconstruct:
1. Set y_r=0. At a queried node u with argument y_u, locate its active full polynomial q in persistent F_u, choose either attaining branch at a finite breakpoint, and set x_u=q'(y_u).
2. Every child v receives y_v=w_uv x_u. Repeat step 1 recursively.
3. Set z_u=1 iff x_u≠0 if λ_u≥0; if λ_u<0 choose z_u=1. Undo sign flips in x.

An active full polynomial corresponds to a support pattern and the Gaussian optimizer of the conjugate at that chosen y. For a newly inserted constant its derivative is zero, so the actual choice is x_u=0 and F_child(0) values were used. For a nonconstant transformed branch the derivative yields its unique optimizer x_u in (2); if at a tie boundary either active polynomial attains the true max, and its own optimizer lies in its old valid region (by the restricted envelope correctness), so gives a valid child-argument choice. With λ_u>0 a transformed branch choosing x_u=0 would be worse than the inserted constant by λ_u, so cannot be active unless λ_u=0 (where either z is valid). Recursing into children yields the optimum prefix/subtree contribution in (2) exactly. Therefore the assembled x,z attain the global optimum, obey every indicator constraint and minimize (1). The reconstruction uses O(n log n) operations (or conservative O(n log² n)). This is a nonconvex mixed-integer problem, so we do not claim an ordinary convex dual optimality certificate.

## 9. Why the regional proof is not a trivial path reuse

One cannot merely maintain a global max-threshold heap from the path algorithm: distinct regions undergo different kernels at the same node, so the relative priorities can reorder. The sequence tree stores **range-local** maxθ and only applies a uniform monotone map after all actual due certificates in that particular range are removed. Cross-region triples are explicitly invalid and checked directly with separate kernels. Likewise, using an old certificate on a piece where the light polynomial is known only on a local interval would be unsound, since the unrestricted certificate transform can optimize outside that interval. The support-pattern global lower bound in §2–3 is what rules out that failure. Both elements are necessary to the complexity and correctness.

No stale numerical heap key crosses a regional pole: each record's one current threshold is overwritten when its triple changes, cross ones marked sentinel, and the entire range max is strictly below A_R before the Möbius transform. Old versions in the persistent tree are static, not eligible for future event processing; only current heavy root is transformed. Cross checking uses a queue/generation but no continuous priorities. Source intervals remain immutable through cleanup, as stated.

## 10. Arithmetic/bit scope

Threshold computations are the fixed-size bivariate polynomial projection of §4.1. We explicitly require bounded-degree exact root/QE operations; we do not claim that the general-tree threshold can always be expressed by square roots. Other operations use field arithmetic, comparisons and at most quadratic root extraction. This is stronger than the field+sqrt model of the independent offline path algorithm.

For rational input, every full stored polynomial corresponds to one support-pattern quadratic elimination in an original subtree, so its coefficients have polynomial input bit lengths by SPD principal-system determinant bounds. Its stable breakpoint is a root of equality of two such rational quadratics (degree ≤2). Sums of light profile polynomial coefficients are rational of polynomial bit length; their scaled breakpoints have bounded algebraic degree. The one-step kernel (3) uses rational polynomial-bit coefficients. Any lazy composed lift is the product of at most polynomially many constant-size rational matrices of actual Gaussian transformations along a heavy path; clear denominators of factors, then bit lengths grow at most linearly with total factor sizes. Pushing/copying tags does not apply a transform twice to a record. Certificate birth endpoints are only actual stable breakpoints or light-cut coordinates (bounded degree), and the constant-size threshold computation produces a fixed-degree algebraic θ of polynomial coefficient height. Subsequent relative thresholds undergo rational Möbius maps, preserving bounded degree and polynomial encoding size. Cross-region crossover tests use at most three clamp pieces per record and a quadratic equation over a constant number of such algebraic endpoints, hence bounded algebraic degree and polynomial bit sizes. These transient roots used for tests are not stored as later active boundaries; actual stable boundaries always computed from full-polynomial equality. Immutable dyadic label length O(number of record insertions) is polynomial. The witness recovery uses derivatives of rational polynomials at rational arguments (start at zero and multiply by rational w), so produces rational x and value. This gives a strongly polynomial count of the specified field and bounded-degree algebraic operations, not a near-linear bit-operation bound.

## 11. Targeted reference verification

tree_reference_test.py implements the regional cleanup logic on small trees. It is deliberately slow: scans triples and profiles, uses explicit historical common-kernel compositions for old certificate tests rather than Θ priority lazy updates, and uses floating-point bisection for restricted crossovers. This exercises soundness/completeness with the proper old snapshots and distinct regional kernels, source intervals fixed during cleanup, constant insertion, and witness reconstruction; it does not measure the claimed optimized runtime or implement the fixed-degree QE oracle. The continuous threshold/lazy update identity is proven above and was separately developed in the online path addendum.

A run of 350 random SPD trees of size 2–10 (half diagonally dominant, half SPD by non-diagonally-dominant LDL^T construction) compared the returned value against all 2^n support masks, their exact-form tree Gaussian optimal objective, and the objective of the reconstructed x,z. At each node it compared the transformed active profile over multiple breakpoints/interior/preset argument probes against direct max of *all* its pre-step restricted candidates before cleanup. Numbers: 61 deletions by old snapshot certificates, 278 cross-region deletions, 1,582 heavy record splits, 25,738 profile probes, maximum relative profile error 2.887734925193042e−15. All passed. The test is numerical sanity evidence; the proof states exact field/algebraic operations.

The earlier path reference tests (470 instances) and exact rational check of the 7×7 lift over 1271 ranges are separate and applicable to mechanisms shared here, not a substitute for this regional proof.

## 12. Scope

This is a static unrestricted SPD tree-support result for continuous x with unary binary indicators and arbitrary real penalties; zero edges split components. It does not imply bounded treewidth three or larger, arbitrary graph MIQP, integer-valued flows, non-SPD unbounded instances, nor arbitrary online updates of the tree. It uses fixed-degree algebraic threshold solving; the path-only offline field+sqrt O(n log n) theorem is separate. The near-linear improvement comes from light-side size charging together with the new global-lower-bound regional snapshot certificate lemma.
