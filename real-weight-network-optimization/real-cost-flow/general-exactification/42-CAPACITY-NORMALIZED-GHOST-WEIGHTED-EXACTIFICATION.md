# Capacity-normalized ghost potential and weighted exactification certificates

Research note, December 27. This is an extension of 35-GHOST-DUAL-TWO-SIDED-SPLIT. The potential argument is exact conditional on an arbitrary-spread dynamic protected direction/price interface. The existing Matoya 2/3 interface explicitly assumes polynomial control-weight spread; the static router/affine results in 40–41 do not automatically supply that dynamic interface. No general exact MCF runtime is claimed.

## 1. Per-record normalization

For a finite-capacity physical arc e of positive cap u, use the standard cap node q with two nonnegative outgoing variables (physical flow and complementary slack) summing exactly to u, with costs c and 0. Give BOTH variables base a_e=u (or a certified smaller upper bound for the chosen optimum). Zero-width variables can be removed. Arbitrary real balances remain unchanged.

Let the normalized support coordinate be z_e, physical coordinate w_e=z_e/a_e. For a fixed true optimal primal x* use

 Φ=Σ_active [x*_e z_e/a_e + ψ(z_e)+shift],

where ψ, δ, M, shift and initialization are exactly as in 35. Since x*_e/a_e≤1, the initial potential bound O(N log N) is unchanged, with no capacity ratio. Physical active control length is l_e=a_e max(1/z_e,δ/z_e²), up to the same relative rounding/staleness. Its derivative is with respect to physical w_e: ∂Φ/∂w_e=x*_e−l_e. For a physical gradient direction f=B^Tv, update w by η f/D and equivalently z by a_eη f/D. Weighted movement l_e|Δw_e| is exactly normalized movement max(1/z,δ/z²)|Δz_e|. The scalar Taylor and stale controls of 35 therefore hold with the same constants.

When normalized z_e≥M, nonnegative potential term certifies x*_e≤a_e Φbar/M simultaneously for EVERY true optimum; similarly late threshold T=M^α gives x*_e≤a_e Φbar/T. Choose M large polynomial. For an original cap pair, a_e≤u, so this strictly bounds member flow below u/2, regardless how tiny u is compared with total supply. The mate is therefore truly positive in every optimum and its cost equality can be contracted. Every first ghost event on an original cap pair can now charge an actual mate contraction, rather than allowing arbitrarily small unpaired cap exceptions. The remaining ghost retains exact cost and a strict artificial cap chosen above all true optimum flows.

For the derivative, use physical gain d=b−B_A l_A, ghost weights l_F≥U_F/ρ as before. For gradient f, identity (x*_A−l_A)·f_A=d·v−x*_F·f_F unchanged. For affine residual p, with true optimal dual r*≥0, same bound

 (x*_A−l_A)·p_A ≤ −(3/4)L_full(r*) + H,

provided H≥L_F(r*) and the arbitrary-spread protected affine/cut guarantees hold. Descent steps, ghost removals, and true contractions have exactly the previous O(N poly(K)log N) potential accounting, and only structural reporting work is additional. The new l range is a_e times a polynomial control factor; because a_e are arbitrary real this is genuinely outside the stated polynomial-range dynamic interface.

## 2. Computing a weighted gap scale without knowing OPT

Let the present EXACT capped feasible polytope have a central flow x_c and choose a_e≥max_{feasible x} x_e with x_c_e≥a_e/Kc; the primal center theorem supplies polynomial Kc. For original cap pairs we may use u when justified by such an approximate maximum; if one certified upper bound is strictly smaller than u, the mate is positive in all feasible solutions and can already be contracted. For ghost records include their true safe caps. These assertions must refer to the present feasible polytope, not an earlier uncapped one. A genuine mate contraction of q into one physical endpoint plus the strict cap on the ghost gives an exact finite-bound formulation: the eliminated variable is reconstructed as u−ghost, hence nonnegative. More general positive-edge contractions retain only the stated optimum-projection guarantees.

Let G=c·x_c−OPT. This number is not assumed known. A true optimal dual r*=c−B^Ty*≥0 exists from the original nonnegative-variable formulation and remains compatible with all strict ghost caps and exact tight contractions. Since x*·r*=0,

 L_a(r*)=Σ a_e r*_e ≤Kc x_c·r*=Kc G.

On the other hand, for any potential p, G=(x_c−x*)·(c−B^Tp)≤Σ a_e|c−B^Tp|, since their difference circulates and each coordinate is in [0,a_e]. Thus

 G≤ inf_p L_a(c−B^Tp) ≤ L_a(r*) ≤Kc G.

The static ratio/gain affine fitter in 41 gives a computable polynomial-factor approximation to this scale without computing OPT. Projection through true tight contractions preserves the circulation identity and objective gap as long as the center remains feasible in the projected domain; new ghost caps may invalidate it and cannot silently be ignored.

## 3. Weighted stop controls actual objective variation

At affine stopping, Γ≤4K H as before. Late ghosts remove any active z_e≥T, so on remaining A, l_e≥a_e/(2T). Hence

 Σ_A a_e |p_e| ≤2T Γ.

For ghost arcs the exact safe cap U_e≤ρ l_e and thus Σ_F U_e |p_e|≤ρ Γ. In particular for any two feasible flows of the CURRENT capped domain, both with active coordinates≤a and ghost coordinates within their safe caps, the objective difference in this gauge has magnitude≤(2T+ρ)Γ. This is a genuine weighted objective-range statement, not a uniform per-edge residual bound.

If the weights used in H have ghost l_F=O(a_e Φbar/(ρ M)) (early ghosts only), then H≤O(Φbar/(ρ M))L_a(r*)≤poly(N,Kc,K)G/M. Choose T=M^α; the objective range after all caps becomes at most poly(N,Kc,K) M^{α−1} times G. A present central flow cannot already have been feasible in this same unchanged capped domain with G>0, since its own objective gap G belongs to that range. Thus a stop forces a change of the feasible domain by new safe caps, or exact-gradient/objective-constant termination. Each new original paired ghost causes real mate contraction. After many caps, old x_c may cease being feasible; recomputing a center after each event is expensive and this note does not assume a free update.

## 4. Heterogeneous exact primal bound from a proxy dual

Let c^0 be any proxy cost with same exact current finite bounds/supplies. Let x0,p0 be exact proxy optimum and dual, and put r^0=c^0−B^Tp0. Let a_e bound coordinate range (upper minus lower), and set E=Σ a_e|c−c^0|. For any true optimum x*, proxy objective gap ≤E because

 (c^0)^T(x*−x0)=c^T(x*−x0)−(c−c^0)^T(x*−x0)≤E.

Proxy complementarity makes the left side

 Σ_{r^0_e>0} r^0_e(x*_e−L_e) + Σ_{r^0_e<0}|r^0_e|(U_e−x*_e),

a sum of nonnegative terms. Thus for each positive slack, x*_e−L_e≤E/r^0_e; symmetric for negative. On an original active cap-pair member with lower bound zero and total pair cap u, a positive proxy reduced cost with u r^0_e>2E implies true mate positivity and an exact contraction certificate. This uses weighted error, not an invalid uniform cycle-error estimate. For previously ghosted arcs with strict artificial upper U≥2 max_true x*, negative proxy reduced cost magnitude ≤2E/U. Large positive slack may justify a tighter safe cap, but repeated shrinking of an old ghost's cap is not automatically a genuine contraction.

There is a sharper scale-aware cap from conformal cycles. Assume c^0=c exactly on F (ghosts), and |c−c^0|≤η/a_e on the other A records. Any simple sign-conformal cycle in x*−x0 carrying a residual direction of positive proxy slack r>0 must include a main A record with |c−c^0|≥r/n: its true cost is nonpositive, its proxy cost≥r, and at most n cost perturbations occur. Thus every such cycle uses an A record with a_e≤nη/r. Total mass of these cycles is bounded by the sum of widths of A records in that fixed capacity prefix (counting physical signed difference only once). So a direction at positive proxy slack r has true bound departure≤Σ_{A:a_e≤nη/r} width_e, exactly zero if the prefix is empty. This skips artificial numeric scales using actual active capacity thresholds, but can still produce O(N) distinct prefix events per old ghost. An aggregate progress bound needs more.

## 5. Feasible affine prices before pair elimination

On an original cap-node pair q→u and q→v with costs 0,c, choose q price so both reduced costs are nonnegative and one is zero. For physical vertex potentials, put Δ=c+p_v−p_u. The minimized feasible pair slack sum equals

 l_physical max(Δ,0)+l_slack max(−Δ,0).

Minimizing this over physical p is asymmetric weighted L1 fitting, with dual a circulation signed box [−l_slack,l_physical] (sign orientation chosen consistently). Zero flow is feasible. The static arbitrary-weight fitter reduction in 41 extends verbatim to asymmetric boxes, replacing a_e by the corresponding positive/negative bound; the residual margin formula is unchanged. Thus one can obtain a feasible price p on the full cap-node graph comparable to optimal feasible r*, not merely an arbitrary infeasible price. Gradient comparison uses |d·(y*−p)|≤ρ_opt(L(r*)+L(p)), so no comparison to every infeasible price is necessary for the potential branch.

With such a feasible p, every affine-branch active update is nonnegative in physical w and normalized z; l only decreases in that branch. Gradient steps may still be nonmonotone. After actual mate contraction, any required exact price equality must be preserved; the simple asymmetric-box fitter on the unchanged original pair representation does not by itself enforce all previous contractions.

## 6. Remaining bottlenecks

- Arbitrary-spread dynamic affine and direction reporter (ordinary static fitter 41 and local static linear router 40 are not a protected dynamic solution).
- Maintaining a center or an equivalent weight/gap normalization without repeated full scans when newly safe caps alter feasible domain.
- Exactifying old ghost capacities whose large weighted slack implies only smaller upper bounds rather than strict zero.
- Total ghost-only optimizer work.

The key genuinely new progress is that every original paired ghost at its own normalized scale yields an actual positive mate, and weighted (rather than absolute) residual error has a clean exact positivity certificate.
