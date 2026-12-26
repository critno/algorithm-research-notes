# Monotone unary graph-cut optimization on poset incomparability graphs

## Theorems
Let P=(V,<) be any finite poset. Its incomparability graph G joins u,v exactly when neither precedes the other. Associate to each v a positive real factor α_v and an arbitrary real unary coefficient c_v. Internal edge uv has capacity α_uα_v. Suppose normalized unary coefficients are order-preserving:

   u<v ⇒ c_u/α_u <= c_v/α_v.

Then the minimum over ALL subsets S⊆V (including empty and full) of

   J(S)=Σ_{uv∈δ_G(S)} α_uα_v + Σ_{v∈S} c_v

is attained at a poset downset. More specifically define M=Σ_v α_v, weighted predecessor/successor sums p_v=Σ_{u<v}α_u, q_v=Σ_{v<u}α_u, and score

   b_v=M+p_v−q_v+c_v/α_v.

An optimal subset is a prefix after sorting by increasing b_v. Evaluate all weighted prefix sums and masses to choose the best, in O(n log n) comparison/arithmetic operations and O(n) auxiliary space, given the weighted predecessor/successor sums. The case α_v=1 gives unit internal capacities and arbitrary real monotone unary c_v, with score n+p_v−q_v+c_v. This theorem does not require constructing the potentially quadratic graph. For fixed-dimensional product-order representations, weighted predecessor/successor sums are weighted orthogonal dominance queries.

Equivalently consider two external pinned vertices s (source) and t (sink), with attachments b_v from s to v and a_v from v to t, all nonnegative real. The min s-t cut objective on internal S (source side) equals J(S)+Σ b_v+capacity(s,t), with c_v=a_v−b_v. Exact sorting solution holds whenever (a_v−b_v)/α_v is order-preserving. In particular this includes normalized a increasing and normalized b decreasing, but difference monotonicity alone is enough. This is not an arbitrary weighted mincut theorem: internal weights must factor as vertex products; monotonicity is a restriction on unary terms. It is a pinned-terminal theorem, with empty/full internal S allowed.

## Lemma 1: an antitone fractional minimizer exists
Define normalized unary h_v=c_v/α_v. For ε>0 let φ_ε(z)=sqrt(z²+ε²)−ε, an even smooth convex uniform approximation of |z|, with odd nondecreasing derivative having Lipschitz constant L_ε=1/ε. On the cube X=[0,1]^V minimize the convex differentiable energy

   E_ε(x)=Σ_{uv∈E(G)} α_uα_v φ_ε(x_u−x_v)+Σ_v c_v x_v.

Call x antitone if u<v implies x_u>=x_v. Let g=∇E_ε and normalized gradient G_v=g_v/α_v. For comparable u<v at antitone x set Δ=x_u−x_v>=0. Since comparable vertices have no edge, group their neighbor contributions into common and exclusive neighbors. For any z adjacent to both, its contribution to G_u−G_v equals α_z[φ'(x_u−x_z)−φ'(x_v−x_z)]<=α_z L_ε Δ. If z adjacent to u but not v, z is comparable to v and must satisfy z<v (if v<z then u<v<z contradicts incomparability u,z), so x_z>=x_v. Its exclusive contribution is α_z φ'(x_u−x_z)<=α_z L_ε Δ, since x_u−x_z<=Δ, φ' nondecreasing, φ'(0)=0. If z adjacent to v but not u, similarly z>u, x_z<=x_u, and its contribution −α_z φ'(x_v−x_z)<=α_z L_ε Δ. Each neighbor z contributes once; h_u−h_v<=0. Summing yields

   G_u−G_v<=M L_ε Δ.

Perform a diagonal-metric projected gradient step with step η=1/(2M L_ε):

   x'_v=clip_[0,1](x_v−η G_v).

Before clipping the difference on a comparable pair u<v is Δ−η(G_u−G_v)>=Δ/2>=0. Coordinate clipping is increasing, so antitonicity is preserved. Thus starting at x=0 every iterate is antitone.

For completeness, convergence to a minimizer is standard projected convex gradient descent in the positive diagonal metric diag(α), and follows quantitatively from smoothness: for any vector z, Hessian quadratic form bounded above by

   L_ε Σ_{uv∈E} α_uα_v(z_u−z_v)² <= 2M L_ε Σ_v α_v z_v².

Hence E_ε has gradient Lipschitz constant at most 2M L_ε in this metric, and the chosen step is at most its inverse. The projected-gradient inequality with any minimizer x* is

   E_ε(x')−E_ε(x*) <= (||x−x*||_α²−||x'−x*||_α²)/(2η),

where ||z||_α²=Σ α_v z_v². It follows by summing and monotonicity of objective that objective values tend to optimum; compactness gives an optimal accumulation point. The antitone region is closed, so one minimizer x^ε is antitone. (No actual gradient computation is required in the final algorithm; this is purely an existence proof.)

As ε→0, E_ε uniformly converges on the compact cube to E(x)=Σ_edges α_uα_v|x_u−x_v|+Σ c_v x_v, since |φ_ε(z)−|z||<=ε and the graph finite. Any accumulation point of the antitone minimizers x^ε is therefore an antitone minimizer x* of E.

## Lemma 2: coarea gives an optimal ideal
For θ∈[0,1], set S_θ={v:x*_v>θ}. Antitonicity ensures S_θ is a downset. The coarea identities for a pair and vertex are

   |x_u−x_v|=∫_0^1 |1_{u∈S_θ}−1_{v∈S_θ}| dθ,
   x_v=∫_0^1 1_{v∈S_θ} dθ.

Consequently E(x*)=∫_0^1 J(S_θ)dθ. Every binary vector is feasible in the cube, so E(x*)<=min_S J(S). Conversely the integral is an average of feasible subset objective values and at least that minimum. Equality, and a threshold (indeed almost every threshold away from endpoints since finitely many cut patterns) attains the minimum. Thus an optimal downset exists. The reasoning permits signed arbitrary real unary terms because the integral remains exact.

## Lemma 3: score ordering for weighted ideals
For a downset S put m_S=Σ_S α_v. The total weighted degree of v is α_v(M−α_v−p_v−q_v). All predecessors of a selected vertex are internal. Each unordered internal pair is either comparable or incomparable, yielding

   2|E_G(S)|_weighted = m_S²−Σ_S α_v²−2Σ_S α_v p_v.

Subtract internal contributions twice from total degree and add unary:

   J(S)=Σ_{v∈S} α_v(M+p_v−q_v+c_v/α_v)−m_S²
        =Σ_S α_v b_v−m_S².

For u<v, p_v>=p_u+α_u and q_u>=q_v+α_v; normalized unary monotonicity gives b_v−b_u>=α_u+α_v>0. Every score prefix is therefore an ideal.

Let S* be an optimal ideal (possibly empty/full) with m*=m_{S*}. For any S, concavity of −m² gives

   −m_S² <= (m*)²−2m* m_S,

with equality at S*. Minimize the tangent surrogate (m*)²+Σ_{v∈S}α_v(b_v−2m*) over arbitrary subsets: take all b_v<2m*, exclude all >2m*, choose either convention for equal scores. Such a subset R is a score prefix and hence ideal. Its actual objective is at most its surrogate, which is at most the surrogate at S*, equal to J(S*). Optimality forces equality. Thus a score prefix is optimal. Scanning all n+1 prefixes with cumulative α mass and α b sum computes it, with no continuous optimization or graph construction in the algorithm.

## Consequences and caveats
- Unit factors: equivalent simple fixed-cardinality ideal argument since J(S)=Σ_S b_v−|S|²; r lowest scores minimize at each r.
- Hard pins: if a source set A is a downset and a disjoint sink set B is an upset, encode inclusion/exclusion by c_v/α_v=−K on A, +K on B, 0 elsewhere, with K exceeding total ordinary edge capacity divided by min α. This assignment is order-preserving. In particular single s minimal in the poset and single t maximal can be pinned at no extra constraints; exact s-t cut on such pair follows by score sorting. For arbitrary interior terminals, forcing whole downset(s) and upset(t) may be stronger than the original problem; earlier counterexamples rule out naive general all-pairs prefix formula.
- The unrestricted weighted **nonempty proper global cut** is not obtained by setting all c=0 in this theorem (empty/full trivially optimal). E.g. arbitrary vertex-product weights on nested interval graphs defeat the unweighted global structure. The companion unweighted global theorem uses a different structural argument. This theorem does genuinely permit arbitrary real capacities of product form internally and arbitrary real monotone normalized unary.
- Multiple external pinned terminals can be aggregated into source and sink attachments; only signed normalized difference monotonicity required. This is stronger and simpler than the previous monotone-terminal global mincut subproblem, which asked for a cut anywhere including isolation of any nonterminal.
