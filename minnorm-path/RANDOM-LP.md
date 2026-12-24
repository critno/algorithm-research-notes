# Polynomial-density transport using randomized linear programming
December 25, 2026 — alternative constructive proof. This replaces PSD feasibility by exact rational LP and random grid samples; the deterministic SDP gap-decision theorem remains available.

## Setup and concentrated source

Use nonnegative rational d-dimensional edge costs normalized so the promise is existence of an s-t path with every coordinate sum≤1. Remove individually >1 edges and layer the graph for H≤n−1 edges with zero padding at t (cycle deletion is safe); only t in last layer, all surviving earlier vertices have some outgoing transition. Use source polynomial U=P²/B^d from [direct proof](PROOF.md): P is the total-degree Kd Legendre projection of the tensor product of compactly supported univariate bumps b_h, h=ε/4, support J=[−h,h], over I=[−4,4]. Choose K≤(C/ε)^{O(1)} so normalized squared projection error η≤10^{-5}, a FIXED constant, by finite spectral moments and Markov for the sum of d independent spectral degree variables. No dependence on H in K; direct first-exit objective below charges each initial offset once. This gives ∫_{I^d} U≤1, ∫_{I^d\J^d}U≤η, ∫_{J^d}U≥(1−sqrtη)². Polynomial U has rational coefficients and degree D=2Kd; its coefficients and shifts by x∈[0,1]^d have explicitly bounded polynomial-bit common magnitude. All monomial counts exp(O(d log(K+1))). Use safe box K0=[−1,1+2h]^d and auxiliary box L=[−2,3]^d. Whenever current q∈K0 and edge a∈[0,1]^d, q−a∈L and q+a∈L; L−[0,1]^d⊂I^d.

Take common denominator M of all costs and h, grid spacing Δ=1/(4M 2^N), so translations and all rectangles aligned exactly. Use measure Δ^d per grid point. Choose N large enough for the source's Riemann sums: on any relevant rectangle, U shifted by x∈[0,1]^d differs by at most η between grid sum and continuous integral. This follows from absolute coefficient/gradient bounds with polynomial log size; choose additionally the uniform polynomial L1 comparison bound below. Thus Z0=grid mass U on J^d≥.9, grid U outside J^d in I^d≤3η and max grid integral of shifted U on L≤1+η. Rectangles' exact rational sums in polynomial time by expanding monomials and Faulhaber recurrence. Number grid points may be huge; never enumerate.

Define the direct exit functional for any edge polynomials F_e in pre-edge coordinate:
    R(F)=Σ_e Δ^d Σ_{q∈K0 on grid: q+a_e∉K0} F_e(q).
Each sum is difference of two rectangle sums K0 and K0∩(K0−a_e). For exact feasible path with prefix costs X_j≤1, F_e(q)=U(q−X_{j−1}) along its arcs, zero elsewhere. Transform q to q0=q−X_{j−1}. Since all costs nonnegative, membership of q0+X_j in K0 over j is a contiguous interval (possibly empty), so first-exit sets are pairwise disjoint across arcs. Each q0 counted lies within I^d and outside J^d, since for q0∈J^d all true prefixes are safe. Thus R(F)≤3η, without union over H or d. This is the crucial direct theorem observation in the direct proof.

## Uniform low-degree sup/L1 comparison on the lattice

Let P be any real polynomial in d variables with total degree ≤D=2Kd, no restriction on coefficients. Under uniform probability on L=[−2,3]^d, the product normalized Legendre polynomials form an orthonormal basis; one coordinate factor has sup sqrt(2n+1). At any q∈L, reproducing kernel diagonal of the total-degree subspace ≤C, where
    C=binom(d+D,d)*(1+4K)^d.
Indeed number of terms is binom(d+D,d); for each multi-index α with sum≤2Kd, product_i(2α_i+1)≤(1+4K)^d by AM-GM. C=exp(O(d log(K+1))). Cauchy–Schwarz yields sup|P|≤sqrt(C)||P||_2 and ||P||_2²≤sup|P|*E_cont|P|. Hence
    sup_L|P|≤C E_cont|P|.
Here norm is with normalized probability measure. By the univariate Markov derivative inequality applied with the other coordinates fixed, sup_L|∂_iP|≤(2D²/5) sup_L|P|. Couple the continuous uniform coordinate on length-5 interval with the discrete uniform on grid endpoints using quantile intervals, so coordinate difference ≤Δ (for q_k=−2+kΔ, k=0,...,5/Δ, both quantile endpoints within Δ). Product of these couplings gives
    |E_grid|P|−E_cont|P||≤ (2dD² Δ/5) sup_L|P|.
Choose Δ≤1/[10 C d (D+1)²], with no new asymptotic log-bit burden. Then
    sup_L|P|≤2 C E_grid|P|
uniformly for ALL polynomials of allowed degree. In particular this also holds for evaluations on the finite grid. This discrete proof avoids any dependence on LP coefficient bounds when transferring positivity to integrated mass.

## Random ε-net for near-positivity, and an exact LP

Set ρ=1/[1000 (H+1)(m_layer+1)] and τ=ρ/(2C), where m_layer is the number of arcs in the layered graph. Sample independently uniformly from the grid L, with replacement, a sufficient number of points
    N_s=O(τ^{-1}[(Dmon+1)log((Dmon+1)/τ)+log 100]),
where Dmon=binom(d+D,d). This is polynomial in explicit monomial count, C, H, m_layer. By the standard VC epsilon-net theorem (a class of halfspaces on monomial feature vectors in R^Dmon), with probability ≥.99 the sample hits every set {q:P(q)<0} having uniform grid mass>τ, for all real polys P of total degree ≤D simultaneously. Strict inequality is harmless for VC dimension ≤Dmon+1. Uniform lattice sample requires only d bounded integer choices with polynomial-bit endpoints. One common sample works for all edge polynomials.

Use exact rational LP with one free polynomial coefficient vector for every edge e. Constrain:
1. F_e(q_s)≥0 for every sample point.
2. ∫_L^grid F_e≤2 for every edge.
3. Exact coefficient transport identities, for nonterminals v:
       Σ_{e out v}F_e(q)=1_{v=s}U(q)+Σ_{e=(u,v)}F_e(q−a_e).
4. R(F)≤.05.
5. Optional explicit coefficient bounds [−Q,Q], with Q larger than all shifted U witness coefficients (computable by binomial coefficient and absolute coefficient bounds). These ensure a well-bounded LP; exact rational LP feasibility is polynomial in its explicit input size even without the bounds.

All coefficients and translations rational polynomial bit size. True witness F_e=shifted U or zero meets sample positivity for EVERY sample, ∫ constraints, transport identities, and R(F)≤3η by first-exit disjointness. Thus LP infeasibility is a deterministic certificate of NO original 1-feasible path, independent of sample quality.

On an epsilon-net-good sample, write F_e^- = max(−F_e,0), F_e^+=max(F_e,0) on the grid, and use previous sup comparison:
    ∫_L F_e^- ≤ τ Vol_grid(L) sup|F_e| ≤2Cτ ∫_L|F_e|=ρ∫_L|F_e|.
Since ∫F_e=∫|F_e|−2∫F_e^- ≥(1−2ρ)∫|F_e| and LP imposes ∫F_e≤2, we get ∫|F_e|≤4, ∫F_e^-≤4ρ. This is an integrated (L1), not pointwise, positivity guarantee. No need certify the random sample was good.

Let G_e=F_e^+ pointwise. Transport equations after clipping incur integrated residual on K0:
    O^G_v(q)−I^G_v(q)−1_{v=s}U(q)
       =Σ_{out} F_e^-(q)−Σ_{in} F_e^-(q−a_e).
Their total absolute integral summed over all nonterminals/layers≤2 Σ_e ∫_L F_e^- ≤8ρ m_layer. Pre-state q∈K0 and shifted q−a_e∈L guarantee each term bounded by its negative mass in L, translation preserving grid measure. Exit functional R(G)≤R(F)+Σ_e∫F_e^- ≤.05+4ρ m_layer. Both inequalities hold despite clipped G not being a polynomial; only evaluating it is needed.

## Verified extraction and full Las Vegas promise solver

Start Q0 distributed proportionally to U on J^d grid, using exact rectangle sums and sequential conditional-coordinate inverse CDF sampling. At current safe state (v,q), choose edge e with probability G_e(q)/Σ_out G, fail if denominator0. Move to (head,q+a_e); kill if outside K0. Accept at final t only. G evaluation is exact rational max(F,0). Verify actual original path's vector cost≤1+3h≤1+ε; this always holds on success since Q0_i≥−h and Q_H_i≤1+2h. No output can violate this even on a bad sample. Cycle deletion preserves nonnegative cost.

For good sample, the same dominated-mass proof as in the direct proof works with integrated residuals: use unnormalized initial density U restricted J, mass Z0≥.9. At each layer split current live mass μ into part pointwise dominated by O^G and excess. Dominated routes produce at most declared translated G edge densities; hence after clipping the next layer's excess increases only by integrated absolute conservation residual for that layer. Thus each layer excess≤S=8ρ m_layer. Lost mass (exit or O^G=0) ≤R(G)+H S≤.05+4ρ m_layer+8Hρ m_layer<.1 with chosen ρ. The success probability≥.8. This is valid for ANY feasible LP solution on good sample, regardless of whether a 1-valid witness existed.

The complete procedure repeats fresh sample+LP+extraction until either LP infeasible (return NO original feasible) or verified path found (return augmented witness). If LP feasible but extraction fails, do not claim NO, simply retry. Good sample probability >=.99, on each good iteration either infeasible (correct NO) or feasible and >=.8 extraction success; therefore termination probability per independent trial≥.79, yielding expected constant trials on every input, including gap inputs. If original feasible, no LP can ever be infeasible. If no augmented path, extraction never returns wrong path; good sample forces LP infeasible. In the gap, either answer allowed by augmentation promise. This is a full Las Vegas (zero error) algorithm, with no SDP and no macro or local sampled-counter MDP. Expected total time (C0/ε)^{O(d)} poly(input,1/ε). This uses standard exact rational LP and standard VC epsilon-net theorem; no assumption of deterministic construction of samples. Layering n−1 costs only polynomial input factor. Combining with deterministic norm-box cover gives generalized vector monotone norm approximation if running threshold guesses with verified promise solver; combining rank-slot guesses gives original scalar symmetric MinNorm expected polynomial PTAS for d=O(log m), fixed ε.

## Limitation of a separable LP positivity basis

A nonnegative coefficient cone generated solely by products ∏_i p_i(q_i), each p_i≥0 on I and sum individual degrees≤Kd, cannot replace SOS to supply a concentrated witness. Normalize each nonzero p_i to integral1. On fixed J⊂I, any nonnegative univariate polynomial of degree≤2K with integral1 has ∫_{I\J}p_i≥c_K>0 uniformly: the normalized finite-dimensional set is compact in coefficient topology (L1 a norm), and zero leakage would make polynomial vanish on open intervals, impossible. Every product term has ≥d/2 coordinates of degree≤2K, so its mass in J^d ≤(1−c_K)^{d/2}. Positive mixtures of such products inherit the bound. Thus positive tensor Bernstein / positive separable mixture at bounded total degree cannot capture structural U's almost-full cube concentration. The random epsilon-net LP avoids this by allowing signed polynomials with tiny integrated negative mass, rather than a fixed separable cone.
