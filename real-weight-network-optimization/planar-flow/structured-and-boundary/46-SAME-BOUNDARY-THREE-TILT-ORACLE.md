# Three static MSSPs for same-boundary annular parametric distances

## Theorem

Let a finite directed plane graph be embedded in an annulus, with independent finite nonnegative dart costs and reverse darts (or adequate finite padding to ensure needed distances). Fix integer signed seam crossing coefficients b on darts, antisymmetric under reversal, and a consistent sheet labeling of one annular boundary (cut at a fixed wedge, then order all of its base boundary terminals in one period). Let finite nonnegative numbers \(F_-,F_+\) be lower bounds on the costs of all essential simple cycles with winding −1 and +1 respectively. They may be the global minimum positive/negative essential cycle costs of a larger containing annular graph; only the lower bound inside the present graph is needed. Thus throughout \(J=[-F_-,F_+]\) all tilted costs \(c_e-\lambda b_e\) have no negative cycle.

For **any vertices p,q on the same designated boundary**, their ordinary directed tilted distance \(D_{pq}(\lambda)\) at arbitrary real \(\lambda\in J\) has an exact oracle with \(\widetilde O(N)\) preprocessing/space and polylog entry time, simultaneously for all p,q, constructed from just three static planar MSSPs (with feasible real reweighting). It is not a winding-constrained interior or cross-boundary distance oracle; it reports the ordinary minimum over all winding classes at that numeric tilt.

Let \(\lambda_0=(F_+-F_-)/2\). Define three static matrices
\[
 A_{pq}=D_{pq}(F_+)+F_+,\qquad
 B_{pq}=D_{pq}(-F_-)+F_-,\qquad
 E_{pq}=d^{(2)}_{p^0,q^0}(\lambda_0)
\]
where the last is the ordinary shortest tilted distance in the two-sheet **parity** cover between the chosen base copies of p,q. Then
\[
 D_{pq}(\lambda)=\min\{A_{pq}-\lambda,\ B_{pq}+\lambda,\ E_{pq}\}
 \quad\text{for every }\lambda\in J .
 \tag{1}
\]
All expressions exact for arbitrary real edge costs. Endpoint cap values can be zero; if both zero, trivial single tilt. If some pair is entirely disconnected, handle absent paths consistently; assume finite relevant ordinary distances below for simpler presentation.

The underlying ingredients (parity homology cover, planar MSSP, tilted dual cut weights) are classical. This exact three-metric formula is a separate simplification for same-boundary ordinary parametric queries; it is **not** a solution to directional cut recovery by parity alone, since it uses two signed endpoint tilts as well.

## Proof

### 1. Only three possible windings of a simple same-boundary path

Give the terminals p,q their base sheet labels in a common oriented boundary period, as in the integer cover. A simple directed path between two distinct points of that one boundary has signed winding in \(\{-1,0,1\}\) relative to these labels. To see this topologically, close it with the non-winding boundary subarc lying between these two boundary positions inside their fixed linear period. A simple path that touches the boundary elsewhere can be moved infinitesimally into the annulus interior away from all boundary points except its endpoints, preserving homotopy and simplicity (use a regular neighborhood of the simple arc and slight pushes at other boundary contacts). The closure is then a simple Jordan curve, so its winding about the puncture is −1,0 or +1. The chosen boundary arc has zero integer displacement in the base period; this proves the claim. For p=q, the trivial path winding0 suffices for ordinary shortest distance because there are no negative cycles; nontrivial simple cycles have the same ±1/0 range anyway. If using arbitrary initial gauges, relabel terminal sheets to the common actual boundary period first; restore affine endpoint shifts afterwards.

Let \(C_-,C_0,C_+\) be the minimum base costs of simple directed p→q paths of these three winding classes, with infinity if missing, and with trivial p=q cost0 allowed. As long as tilted graph no negative cycles, an ordinary shortest path has a simple representative, hence on J
\[
 D_{pq}(\lambda)=\min(C_-+\lambda,\ C_0,\ C_+-\lambda).
 \tag{2}
\]
This is a concave piecewise-affine function whose slopes are among +1,0,−1. All original costs nonnegative. We do not assume the individual constrained winding cost equals these simple-path minima or is convex; repeated cheap essential loops are possible but cannot improve ordinary tilted distance below a simple path.

### 2. The two extreme supporting lines

Because slopes of (2) lie in [-1,1], for all \(\lambda\in J\)
\[
 D(\lambda)\le D(F_+)+F_+-\lambda=A-\lambda,
 \qquad
 D(\lambda)\le D(-F_-)+F_-+\lambda=B+\lambda .
\]
Alternatively follow the corresponding Lipschitz inequality from each endpoint. If the slope−1 line \(C_+-\lambda\) is ever minimizing on J, it is minimizing at the largest parameter \(F_+\) (differences with all other feasible lines only decrease further). In that case A=C_+. Similarly if \(C_-+\lambda\) ever minimizing, it remains so at \(-F_-\) and B=C_-. Thus the first two expressions of (1) are safe upper bounds everywhere and equal D at every point where an extreme line of (2) attains D. It remains to handle the constant line.

### 3. Even-parity middle metric at a balanced tilt

The parity cover of the annulus is again a planar annulus (equivalently two-sheet sphere cover branched at the two puncture points). A path between the chosen base copies \(p^0,q^0\) corresponds exactly to a projected walk with even signed winding. Hence E is the minimum tilted cost at λ0 over all even-winding projected walks. It is well-defined because any lifted negative cycle would project to a negative closed walk in the already negative-cycle-free base tilted graph. All even walks may be decomposed into a simple projected p→q skeleton with winding \(h_s\in\{-1,0,1\}\) and a multiset of simple directed closed cycles (chronological cycle erasure suffices; cycles may be nested in the original walk but weights and signed crossing counts always add). If p=q allow empty skeleton.

At the balanced tilt \(\lambda_0=(F_+-F_-)/2\), every essential (+1 or −1) simple cycle has tilted cost at least
\[
 L_0=(F_++F_-)/2
\]
because for +1 its base cost≥F_+, subtract λ0, and for −1 its base cost≥F_-, add λ0. Contractible zero-winding cycles also nonnegative. If skeleton has winding0, its tilted base cost≥C0, and deleting other cycles never increases cost at λ0. If skeleton has winding +1 or −1, at least one essential cycle must be present in the decomposition (skeleton parity odd, total parity even). Its total tilted cost therefore is at least
\[
 C_+-\lambda_0+L_0 = C_++F_-
 \quad\text{or}\quad
 C_-+\lambda_0+L_0 = C_-+F_+ .
\]
Consequently
\[
 E\ge\min\{C_0,\ C_++F_-,\ C_-+F_+\}.
\]
Each of the three expressions on the right is an upper bound on D(λ) **for every** λ∈J: C0 by (2); \(C_++F_-\) is the maximum of the +1 line at the left cap; \(C_-+F_+\) the maximum of the −1 line at right cap. Their minimum therefore is still ≥D(λ). Thus E is a valid globally upper-bounding constant, even if its realizing even walk projects to winding ±2 or more (this is the reason the balanced tilt is important; an unbalanced parity oracle might undercut the true middle branch).

If C0 is ever attaining D at some λ*∈J, then at that point \(C_0\le C_+-\lambda_*\le C_++F_-\) and \(C_0\le C_-+\lambda_*\le C_-+F_+\). Hence the above lower bound on E is C0. But a simple zero-winding path of cost C0 is itself admissible in the even cover and its tilted cost at λ0 is C0, so E≤C0. Therefore E=C0. If C0 never active, E need not equal the simple zero-winding cost, but it remains a safe upper constant. At every λ at least one of the three lines in (2) is active; for that line the corresponding expression in (1) is exact, and all three candidates upper-bound D. This proves (1).

### 4. Building the three planar distance oracles

The two endpoint tilt graphs have arbitrary real arc weights, possibly negative individual darts, but no negative cycles by the F± hypothesis. Compute a feasible potential in each connected component by the classical strongly-polynomial planar shortest-path routine for negative real lengths, or by one appropriate Erickson anchor sweep at each endpoint (reference field normalized via gradient as 37). Reweight to nonnegative, preserving original distances by endpoint potential differences. Build ordinary static MSSP on the designated boundary for each endpoint graph.

At λ0 the tilted graph also has no negative cycle. Lift its feasible potential to both sheets; then all lifted darts nonnegative after reweighting. The two-sheet branched parity cover is planar (38 proof), and both sheets' lifts of the designated boundary form one circumferential cycle (if no winding connectivity, treat components separately). In particular the chosen p^0,q^0 copies lie on a common face of the lifted graph, so one standard planar MSSP handles all even-distance entries. Include private boundary leaves/auxiliary large arcs if needed for repeated corners or finite entry padding, with original signed coefficients assigned geometrically; all oracles can be built after the same augmentation. All three graphs have O(N) size. Restore endpoint potentials when reading distance entries. Each static MSSP nearlinear time/space and polylog entry access, giving claimed cost for entire two-parameter lookup (p,q plus numeric λ). No sweep per source/target pair; three fixed metric snapshots.

For ordered-group validity padding one may choose a large finite scalar Z exactly as 37/40, sufficient across simple projected and two-sheet paths in the finite oracle graphs at the three fixed parameter values. Perform this formula on scalar padded lengths, then decode ordinary tilted shortest-path value if needed; dynamic real offsets are added only after decoding, not compared against Z. If global F± themselves depend on padding, they are fixed real constants available first; the formula and all metric comparisons still exact scalar arithmetic.

## Scope

This theorem improves the per-anchor **same-boundary side DDG tilted entry** storage/preprocessing in 42–43: one may replace k sweeps for each C boundary by three MSSPs. It does not on its own improve their dominant opposite-boundary anchor cost. It also suggests a recursive approach to static winding metrics (45): side interface ordinary parametric distances are compactly represented by three line matrices. Combining many same-boundary side metrics in a global separator graph while preserving signed winding and obtaining nearlinear all-source opposite-boundary preprocessing is still a separate unresolved task. In particular (1) should not be generalized to arbitrary interior target pairs, because simple paths there can have large winding and 41's nonconvex example applies. The proof uses parity only for the balanced middle snapshot; it does not claim a bare parity oracle gives one prescribed directed cut orientation.

