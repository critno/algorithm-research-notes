# Per-root parity exposure intervals and direct witness-safe exactification

This supplements PARITY-KRUSKAL-UPPER-PROFILE-CERTIFICATE.md; notation p>=U, a_e=c_e+p_u+p_v, P=sum p, A(p)=sum of ascending odd+odd merges, Δ=P−A(p).

## Elementary threshold proof and sharper individual errors

Let o(t) count odd components of G_t formed by edges a_e<=t. The number of counted parity merges through t equals q(t)=(n−o(t))/2. For every near-perfect matching M missing v, the number of its edges with weight a_e<=t is at most Σ_{C components} floor(|C|/2)=q(t). This follows by counting used endpoints in each threshold component; no low-weight edge crosses a component boundary. If the component containing v is even then this bound improves by one, since v unavailable and the even component has at most floor((|C|−1)/2)=|C|/2−1 matching edges.

All matchings considered have r=(n−1)/2 edges, and parity merge list also has r entries. If two lists of r real numbers have respectively low-value counts m(t),q(t), their sum difference is the integral ∫(q(t)−m(t))dt over any interval spanning all numbers (outside it both low-counts agree). Thus for every such matching

  a(M)−A(p) >= ∫ 1{the G_t component containing v has even size} dt =: ell_v.

The integral has finite support between min and max edge lengths; initially singleton odd and finally whole n odd. Form raw Kruskal merge tree batched by equal a. Each even node B contributes lifetime h(parent(B))−h(B) to every leaf in B; sum via one depth-first traversal with accumulated even ancestor lifetime, O(n) after tree construction.

For optimal M_v, a(M)=U_v+P−p_v. Consequently

  0 <= p_v−U_v <= Δ−ell_v.

This improves the basic uniform Δ certificate, which itself follows from nonnegative integrand even without completion theorem. In particular ell_v=Δ certifies p_v exact and each even component lifetime <=Δ. For true p=U all components odd by known canonical tree, A(U)=ΣU; monotonicity of odd+odd merge thresholds under edgewise increasing lengths gives upper inequality Δ<=sum errors as proved in the main note.

## Nonuniform robust profile intervals

Set ε_v=Δ−ell_v >=0; exact interval p_v−ε_v <= U_v <= p_v. Thus define b^-_e=c_e+p_u+p_v−ε_u−ε_v and b^+_e=a_e. True b_e=c_e+U_u+U_v lies between them. For any original edge/vertex pair obtain minimax bottleneck H^-(u,v), H^+(u,v) in the two corresponding length graphs (Kruskal LCA trees). Monotonicity gives H^-<=H_true<=H^+. Therefore if b^-_e>H^+(u,v), true canonical slack positive, edge safely deletable for all root optima. This can dominate uniform interval testing where either endpoint already exact; it need not strictly outperform all methods on every instance.

For each candidate nontrivial proper set B that is a component of the upper Kruskal tree, let q^+(B) be its formation height, and p^-(B)=min_{e crossing B} b^-_e. If q^+<p^-, true b graph connects B internally using upper spanning tree at q^+, and no true boundary edge below p^-; hence B is true positive odd cluster, necessarily saturated by every root optimum. Similar test on a candidate component B from the lower tree: compute upper bottleneck *restricted within B* (not global unrestricted path) and min lower boundary; strict separation suffices. A batch of upper-tree component boundary minima is near-linear: for each original edge with lower weight, apply path-chmin on both endpoint ancestor paths up to LCA, using HLD segment tree lazy min tags, then read each node. Since upper subtree spanning threshold already q^+, total O(m log²n+n log n). For lower-tree candidates one may compute inside-B upper bottleneck via offline small-to-large or simply omit that additional family; upper test suffices for stated bound.

## More direct exactification using actual witness upper profiles

If p_v is actual cost of some near-perfect witness M_v (not only arbitrary upper estimate), compute the fixed-y optimal laminar completion for y_v=K−p_v, 2K>=max a. Its multiplier z and domination produce per-root bound L_v=p_v−Δ. For any near-perfect M missing v:

  c(M)−L_v = Σ_{e in M} σ_e + Σ_B z_B (k_B−|M∩E(B)|),

every term nonnegative. In particular for all actual witnesses M_v this gap is exactly Δ, and for all globally optimal v-matchings it is <=Δ. Consequently:
- any σ_e>Δ implies e absent from every current witness and every true optimum, and can be deleted;
- any z_B>Δ implies every current witness and every optimum saturates B internally with k_B edges.
These safe B need not be canonical; they arise from host-completion family, and all lie in one laminar tree. This directly gives exactification threshold Δ rather than comparing approximate canonical height gaps to 4ε. If p are upper estimates without supplied witness, optimum safety still holds.

After any such edge deletion p stays an upper vector (indeed old witnesses survive). A_new(p)>=A_old(p) by parity merge monotonicity under deletion of edges, hence Δ_new<=Δ_old. One can attempt repeated filtering without rerunning a weighted oracle. No guarantee of strict error reduction; raw MST-nonmember deletion leaves A unchanged. The theorem is safe even if deletion offers no numerical improvement.

After locking a discovered B, recursively solve critical B and critical quotient as in EXACT-FROM-APPROXIMATE-ALL-ROOT.md. All old witnesses also saturate B, so a current approximate witness family can be reused whenever useful. For root inside B, its matching uses zero crossing B and internal near-perfect; for root outside B, exactly one crossing B and internal near-perfect missing that port. These statements follow from saturation and parity, independent of how costs were approximated.

## Actual integer-rounding oracle guarantees

Given any scale λ>0, round each real edge cost to multiple of λ (nearest, error<=λ/2), after shifting all costs by a constant to keep integers nonnegative if desired. Solve rounded minimum-critical problem returning structured blossom tree. Its witness M_v minimizes rounded cost at each root; original optimum M*_v is also a feasible rounded matching. For either matching at most r edges rounding error≤rλ/2. Thus actual cost p_v=c(M_v) satisfies

  U_v <= p_v <= U_v + rλ.

The family actual costs can all be read in O(n log n) time using cycle recurrence and Euler offsets (previous note), not n matching materializations. Then Δ<=Σ(p−U)<=nrλ; in practice evaluate actual Δ, possibly much smaller, and use direct witness-safe dual filter above. If Δ=0, the actual witness family is exact. This is a strongly polynomial *certification and refinement primitive* at any chosen scaling; arbitrary real exact global running time still not bounded by bit count of weights because repeated scales/locks may be needed.
