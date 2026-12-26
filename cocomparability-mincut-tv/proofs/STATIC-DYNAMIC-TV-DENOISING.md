# Exact static and dynamic TV denoising on incomparability graphs

## Theorem (quadratic fidelity)
Let P be any finite poset on V, G its incomparability graph. Let real α_v>0 and antitone observations y_v (u<v implies y_u>=y_v). Define

  E(x)=Σ_{uv∈E(G)} α_uα_v|x_u−x_v| + (1/2)Σ_v α_v(x_v−y_v)^2,

minimized over x∈R^V. Its unique minimizer can be computed without listing edges, in O(n log n) time and O(n) space given weighted predecessor/successor sums p_v,q_v. Sort by score b_v=M+p_v−q_v−y_v, where M=Σα_v. Then a single ordinary weighted decreasing isotonic regression (PAVA) in this total order solves the original TV problem exactly. The construction also yields a dynamic data structure, described below, supporting promised antitone observation changes and supplied transitive relation updates in O(log²n) time, and fitted-value queries in O(log²n), with O(n) space. Quadratic optimal objective itself is maintained in constant query time.

No novelty claim is made for isotonic regression, coarea or parametric cuts individually; the new graph-specific ingredient is the weighted monotone unary cut theorem in MONOTONE-UNARY-INCOMPARABILITY-MINCUT.md and its finite isotonic projection proof.

## Score order carries the complete optimum
Let L=min y, U=max y. Clipping any x into [L,U] decreases TV and does not increase fidelity, so a minimizer exists there. For t∈[L,U] and S_t={v:x_v>t}, coarea for TV and the fundamental theorem of calculus for each quadratic give, up to the constant (1/2)Σα(L−y)^2,

  E(x)=∫_L^U [ C_G(S_t)+Σ_{v∈S_t} α_v(t−y_v) ] dt.

At each t, normalized unary t−y_v is order-preserving, so the weighted monotone unary theorem gives an optimal prefix of increasing score M+p−q+t−y, which is the **same score order b** for all t. Fix arbitrary tie ordering (comparable vertices have strictly different scores). For prefix r with X_r=Σ_{i<=r}α_i and B_r=Σ_{i<=r}α_i b_i, its level objective is B_r−X_r²+t X_r. Thus select a minimizing prefix rank r(t). For t1<t2 and any minimizers r1,r2, adding the two optimality inequalities yields (t2−t1)(X_{r2}−X_{r1})<=0. The α factors positive imply r2<=r1. Consequently level-optimal subsets are nested decreasing through t; choose consistent tie convention and define x_v=L+measure{t:v∈prefix r(t)}. Its superlevel subsets match these optima except at finitely many breakpoints. It attains the integral lower bound, hence is globally optimal. In particular x is decreasing in the b order. This proves existence in that linear order; strict quadratic fidelity gives uniqueness, so it suffices to solve the energy restricted to this order. Clipping proves the same restricted optimum lies in [L,U].

## Reduction to one-dimensional weighted regression
Index vertices by increasing b. Since b strictly increases on comparable pairs (y antitone), all predecessors of vertex i lie earlier and successors later. On decreasing vectors x_1>=...>=x_n, TV becomes the linear form Σ_i α_i ℓ_i x_i, where

  ℓ_i=(mass of incomparable successors in total order)−(mass of incomparable predecessors in total order)
     =M+p_i−q_i−2X_{i−1}−α_i.

The normalized shifted target is

  z_i=y_i−ℓ_i=2X_{i−1}+α_i−b_i.

Complete square: the restricted objective differs by an x-independent constant from (1/2)Σ_i α_i(x_i−z_i)^2. Hence the standard weighted decreasing PAVA algorithm solves it in O(n), after sorting and computing z_i. It is the projection of z onto the order cone in weighted Euclidean metric. Equivalently fitted x_i is the slope of the least concave majorant (upper convex hull) of cumulative points (X_j,Y_j) for j=0...n, where

  Y_j=Σ_{i<=j}α_i z_i = X_j²−B_j,

by telescoping the mass-square increments. This equality is the essential link to the dynamic score-mincut data structure.

## Dynamic structure: fixed n, fixed α, changing observations or poset relations
An observation point update y_v changes only b_v, under the promise y remains antitone. Adding/deleting strict relation u<v (supplied, promised preserves transitivity and antitone condition) changes only p_v,q_u by ±α_u,±α_v and hence two scores. Coordinate graph updates affecting many relations are not each a single update in this model. Arbitrary factor α updates are not claimed.

Maintain the ordered score records (α_i,b_i), keyed by (b_i,vertex ID); record changes are delete+insert. Maintain cumulative gap points (X_j,Y_j) j=0..n. Deleting a record (a,b) removes its corresponding gap point, and for every following point, using new coordinate X'=X−a,

  X' = X−a,
  Y' = Y−2aX'−a²+ab.

Insertion duplicates the predecessor gap, shifts suffix and uses inverse affine operation (new X'=X+a, Y'=Y+2aX'−a²−ab). These formulas follow from Y=X²−Σα b and account for rank/mass shifts exactly. The affine transformations and gap insert/delete are supported by the O(n)-space implicit bridge hull sequence in OPTIMIZED-IMPLICIT-AFFINE-HULL.md (apply to −Y to get upper hull). This gives O(log²n) worst-case update. A vertex fitted-value query locates its score-order gap i (between cumulative points i−1 and i). At each bridge-tree node with upper bridge endpoints p<q, if p<i<=q, its bridge spans the requested gap and the answer is its slope; if i<=p descend left retained hull, else descend right retained hull. These segments are unmodified by the merge on their respective retained sides. Lazy affine tags compose, so coordinates and bridge slope can be recovered in O(log²n) time (or O(log n) if endpoints stored with composed local coordinates). Each descent has logarithmic height.

### Maintaining the quadratic objective value
Augment the hull with the integral I=Σ consecutive upper-hull segments (ΔY/ΔX)^2 ΔX (sum of fitted α_i x_i²), as well as its span ΔX,ΔY. Segment/path aggregates are additive; a lazy affine transformation X→X+d, Y→Y+aX+b updates slopes by a, hence

  I' = I + 2a ΔY + a² ΔX.

A bridge merge retains a prefix of left hull and a suffix of right hull and adds one bridge segment. The corresponding aggregates of a retained prefix/suffix at a specified hull vertex can be retrieved recursively from one child path plus full stored aggregate of the other retained side and bridge (O(log n)); store these retained aggregate summaries in each node during merge, not separately materializing hulls. Collinear intermediate vertices can be dropped without affecting I or individual fitted slopes. Thus recomputing bridge and aggregate both cost O(log n) at each touched outer tree node, total O(log²n) update, O(n) storage.

At the decreasing-cone projection x of z, ⟨z−x,x⟩_α=0: both 0 and 2x belong to cone, so projection variational inequality in opposite directions forces equality. Original energy is (1/2)Σα x²−Σα z x+(1/2)Σα y², hence optimal value (1/2)(Σα y²−I). Maintain the first sum by observation point updates, and I at hull root. Objective query O(1). This value includes the original TV and fidelity, not merely the shifted regression loss.

## Common convex fidelity generalization
Replace quadratic by Σ_vα_v[φ(x_v)−y_v x_v], with common differentiable strictly convex φ whose derivative admits an increasing inverse on the relevant range (e.g. φ' maps R onto R). Unary at level t becomes normalized φ'(t)−y_v, order-preserving, with same b ordering independent of t. Clipping to nearest individual minimizer range [min φ'^{-1}(y_v), max φ'^{-1}(y_v)] is valid. The same coarea and nested-prefix proof yields score-ordered optimizer. Restricted objective becomes Σα[φ(x_i)−z_i x_i]. Weighted PAVA of z_i produces block means r_i, and solution x_i=(φ')^{-1}(r_i). One may prove by KKT or threshold argument: r projection has nonincreasing sequence and weighted residual prefix inequalities complementary on strict gaps; transformation preserves those gaps, and gradient of restricted convex objective is α(r−z), the same KKT certificate. Thus static sorting+PAVA and dynamic fitted-value queries remain valid assuming O(1) evaluation of φ'^{-1}. The quadratic objective aggregate formula does not automatically extend to arbitrary φ, so no O(1) general objective-query claim.

A constant TV coefficient λ>0 is allowed by replacing base score with λ(M+p−q), and X² with λX² in cumulative points (or normalizing fidelity). Changing λ globally may reorder all scores and is not claimed a single fast update.
