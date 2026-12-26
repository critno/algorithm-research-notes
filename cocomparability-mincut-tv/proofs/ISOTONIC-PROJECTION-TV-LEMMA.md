# Short finite proof: weighted isotonic projection decreases incomparability total variation

This replaces Lemma 1 (smooth approximation/gradient iteration) in MONOTONE-UNARY-INCOMPARABILITY-MINCUT.md by a short finite convex argument. All subsequent coarea and score-order arguments remain unchanged.

For arbitrary x∈[0,1]^V, let y be its nearest point in the closed convex antitone cone C={z∈R^V : u<v ⇒ z_u>=z_v} under the weighted Euclidean norm ||z||_α²=Σ α_v z_v². Since coordinate clipping to [0,1] preserves antitonicity and can only improve distance to x, uniqueness of the nearest point implies y∈[0,1]^V. Here α_v>0.

Consider E(y)=Σ_{uv∈E(G)} α_uα_v |y_u−y_v|+Σ c_v y_v. Use a valid subgradient g obtained by choosing sign(0)=0 on each edge, and write normalized G_v=g_v/α_v=Σ_{z∼v}α_z sign(y_v−y_z)+c_v/α_v.

For comparable u<v with y_u=y_v, common-neighbor contributions to G_u−G_v cancel. A neighbor z of u but not v must satisfy z<v (other comparability direction would give u<z), hence y_z>=y_v=y_u, so its contribution to G_u is nonpositive. A neighbor z of v but not u must satisfy z>u, hence y_z<=y_u=y_v, so its contribution to G_v is nonnegative. Normalized unary monotonicity gives c_u/α_u<=c_v/α_v. Therefore G_u<=G_v at every tight antitone constraint y_u=y_v.

It follows that z=y−ηG is antitone for every sufficiently small η>0: tight constraints preserved by the preceding inequality; each non-tight comparable pair has a strictly positive gap and there are finitely many pairs. There is no need for z to remain in the unit cube, since the projection set C is the unbounded cone.

Nearest-point variational inequality says ⟨x−y,z−y⟩_α<=0 for all z∈C (differentiate squared norm on the feasible segment from y to z). Applying the particular z=y−ηG yields

  Σ_v g_v(x_v−y_v)=⟨G,x−y⟩_α>=0.

Convexity of E, via this subgradient, now gives E(x)>=E(y)+Σ g_v(x_v−y_v)>=E(y). Thus antitone projection never increases the energy. Take x a globally optimal binary subset (or any optimum in the cube); y antitone and no larger fractional objective. Coarea identities from the main note produce an optimal downset. This establishes the theorem with no smoothness, iteration, limiting approximation, graph size dependence or algorithmic isotonic regression requirement.

Even more generally, the proof works for any even convex pair potential φ(y_u−y_v) shared by all incomparable pairs, replacing sign by an odd nondecreasing chosen subgradient with value 0 at zero (e.g. squared differences). For separable convex unary functions whose normalized subgradients can be chosen order-preserving at equal arguments, the same projection inequality holds. The exact binary prefix algorithm specifically uses absolute variation and linear unary costs.
