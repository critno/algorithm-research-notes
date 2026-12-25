# Deterministic leading-one precision exponent, even for arbitrarily slowly growing precision

25 Dec 2026 Beijing. Combine the new stratified oracle (logbgt-sharp-stratified-oracle-dec25.md) with joint prefix/terminal interval refinement in the depth-first framework of [logbgt-63-deterministic-path-dec25.md](logbgt-63-deterministic-path-dec25.md). On nonnegative rational edge vectors the deterministic algorithm returns a \((1+\varepsilon)\)-augmented witness or correctly declares there is no exact witness. For \(0<\varepsilon\le1,\ p=\log_2(1/\varepsilon)\), its running time is
\[
  [C(1+p)/\varepsilon]^d\,\operatorname{poly}(\text{input length},1/\varepsilon).
\]
The polynomial exponent is absolute. The main exponential term is \(2^{dp+d\log_2(p+1)+O(d)}\), with leading coefficient one as \(p\to\infty\) without any growth requirement relative to \(\log\log\log d\) or \(\log\log n\). The separate polynomial in inverse precision contributes \(O(p)\) to the logarithm, negligible compared to \(dp\) when \(d\to\infty\). A unit-cost mixed exact-counter bound is given below.

## Invariant and parameters

As in the original theorem, remove zero-budget coordinates after forbidding edges positive there; normalize the rest to one, remove individually violating edges, unfold to \(H=n-1\) layers with terminal padding. Handle trivial endpoint/length cases separately. Let \(w_e=1+\sum_i\lceil Hc_{e,i}\rceil,\ D=3dH\); a true path has weight at most \(D\). At depth \(\ell\) put \(k=2^\ell,\ W_\ell=\lfloor D/k\rfloor,\ r_\ell=2^{\lfloor\ell/4\rfloor}\). Every nonempty path of weight at most \(W_\ell\) has a median edge whose left and right portions separately respect \(W_{\ell+1}\). Keep error \(E_\ell\) for previous splits at depth \(\ell\), initially zero. Choose dyadic \(h\) between \(\varepsilon/2^{16}\) and \(\varepsilon/2^{15}\), and \(\eta=h/[10^7(D+1)^4]\).

A nonroot node stores a box \(R\) and \(b\in R\) within \(\eta\) in supremum norm of the mean of some distribution on actual cap-respecting subpaths in \(R\). Root has \(R=[0,1]^d,\ b=\mathbf1\), using the true witness instead. At a split set \(A_\ell=\{i:E_{\ell,i}\ge h/r_\ell\}\), \(S=A_\ell\cup A_{\ell+1}\), \(\rho_i=r_{\ell+1}\) on \(S\) and \(1\) elsewhere, \(\delta_i=h/(2k\rho_i)\). These are target widths for the child boxes. Normalize \((E_\ell)_+\) to an \(\ell_1\)-unit direction \(\lambda\), or use zero if it vanishes. Some node path in \(R\) has \(\lambda\cdot X(P)\le\lambda\cdot b+\eta\) by the mean invariant (or the true root path).

## One joint localization at each split

Put \(T=\max(2,\lceil\log_2(C_*/h)\rceil)\) with a sufficiently large absolute constant \(C_*\), \(v_i=\delta_i/(100T)\), \(\kappa=\eta/[100(T+2)]\) and \(U_i=\sup R_i\ge0\). Use grid envelope \(U_i^*=U_i+(10T+10)v_i\). Initialize the cumulative *left-prefix* and *terminal-total* intervals by \(I_L^0=[0,U],\ I_T^0=R\). The right load will be total minus prefix minus the marker edge.

Try each physical median edge at each permitted layer. Enforce the parent weight cap and the two child-portion caps by ordinary integer states bounded by \(D\), a polynomial factor. Restrict the marker layer to that physical edge. Run the stratified oracle on these two initial boxes, with objective threshold \(a_0=\lambda\cdot b+\eta\). The previous path and its median guarantee some test passes. Retain the first passing edge. Its hidden distribution on this very graph has cumulative prefix/terminal loads in the indicated boxes widened by \([-4v,4v]\), and expected objective at most \(a_0+\kappa\).

For each axis choose a power-of-two radix \(s_i\ge2\) satisfying
\[
 (1+U_i/\delta_i)^{1/T}\le s_i\le4(1+U_i/\delta_i)^{1/T}.
\]
This uses rational comparisons. For \(t=1,\ldots,T\), enlarge both previously chosen boxes by \([-4v,4v]\), divide each axis into \(s_i\) closed equal pieces, and round piece endpoints outward to integer multiples of \(v_i\). Try all joint choices of a prefix and a terminal subbox at threshold \(a_t=a_0+t\kappa\) on the same retained edge graph. Choose any passing pair. The previous distribution has some support path with objective at most \(a_{t-1}+\kappa=a_t\), and one new pair contains both cumulative loads of that path without relaxation. Thus a new test passes. Its new distribution need not restrict the old one. Only one pair is kept per round. Every tested upper bound lies inside \(U^*\).

If an unexpanded interval had width \(z\), its new unexpanded width is at most \((z+8v_i)/s_i+2v_i\). Iterating with \(s_i\ge2\) yields final unexpanded width at most \(U_i/s_i^T+12v_i\le\delta_i+12v_i\). After the last oracle support expansion both cumulative load intervals have width at most \(\delta_i+20v_i\). Each refinement can move an endpoint outside the previous unexpanded interval by at most \(5v_i\); thus all final actual terminal loads lie within \((5T+4)v_i\) of the *original* \(R_i\). This last drift bound explains the factor \(T\) in kernel precision.

Take \(R_L\) to be the final widened prefix box, and \(R_R\) the widened terminal box minus the widened prefix box minus \(c_e\), using interval differences enclosing all possible differences. Optionally round outward to the current \(v_i\)-grid and intersect with the nonnegative orthant. Both child boxes have width at most \(4\delta_i\). Round and clip the final oracle’s left/right means to their respective child boxes; clipping cannot move them farther from their true marginal means. These \(b_L,b_R\) are within \(\kappa\le\eta\) of the corresponding marginal means of ONE genuine joint path distribution. The two marginal laws have appropriate child endpoints and weight caps. An empty child uses the singleton zero path. Thus both new child invariants hold.

## The depth-first proof is unchanged

Put \(u=c_e+b_L+b_R-b\), update \(E_\ell\) by \(u\), recurse left fully and then right. The joint mean and orientation give
\[
 (E_\ell)_+\cdot u
 \le [\eta+(T+1)\kappa+2\kappa]\|(E_\ell)_+\|_1
 \le 2\eta\|(E_\ell)_+\|_1.
\]
At a nonroot node let \(\Delta_i\) denote the creation-time target width of the node, so its \(R_i\) has width at most \(4\Delta_i\). By the final terminal drift and mean estimates,
\[
 |u_i|\le4\Delta_i+(5T+4)v_i+2\kappa\le6h/k.
\]
If \(i\) was active at depth \(\ell\) both at creation and just before this split, then \(\Delta_i=h/(kr_\ell)\) and \(\delta_i\le h/(2kr_\ell)\), improving this to \(6h/(kr_\ell)\); here \(\kappa\ll h/D^2\). At root only the upper bound \(u_i\le (5T+4)v_i+2\kappa\le6h\) is needed.

These are the precise error inequalities of the original deterministic paper. There are at most \(k\) updates per depth, so the squared norm of the positive part rises by at most \(2(E_\ell)_+\cdot u+\|u\|_2^2\le38dh^2/k^2\) per update (root checked directly). Thus \(|A_\ell|\le38d r_\ell^2/k\le38d/\sqrt k\). Between creation and splitting a node at most one other update occurs at the same depth, namely the left sibling. A coordinate already at \(h/r_\ell+6h/k\) was active when that node was created, so increments while above this level are at most \(6h/(k r_\ell)\). Include the last upward crossing and sum at most \(k\) such increments to obtain \(E_{\ell,i}\le19h/r_\ell\). Permanent-edge telescoping gives \(X_{\rm out}-\mathbf1=\sum_\ell E_\ell\). Since \(\sum_\ell 1/r_\ell=8\), each final cost is at most \(1+152h<1+\varepsilon\). Erase cycles after concatenation.

## Size and rational implementation

At each split \(\prod_i\rho_i\le C_1^d\), by the active-set bound and boundedness of \(\log(2k)/\sqrt{k}\). The hidden nonroot mean has sum at most \(W_\ell/H\le3d/k\), so its allowed box widths give \(\sum_i U_i\le4d/k\). The root has \(U_i=1\). Consequently, by AM–GM,
\[
 \prod_i(1+U_i/\delta_i)
 \le\Big(\prod_i\rho_i\Big)\prod_i(1+2kU_i/h)
 \le(C_2/h)^d.
\]
In particular \(\prod_i s_i^2\le C_3^d\) by the choice of \(T\). A coordinate with \(U_i/\delta_i\) much larger than \(1/h\) is handled by a larger radix in that coordinate rather than adding \(\log d\) rounds. Per tested pair, the grid cell count of the stratified oracle is at most
\[
 C^d\prod_i(1+U_i^*/v_i)
 \le (C_4 T)^d\prod_i(1+U_i/\delta_i)\le(C_5 T/h)^d.
\]
A split pays polynomially many physical marker tests and at most \(T C_3^d\) refined tests; it does NOT pay \(\varepsilon^{-d}\) separate per-box oracle invocations. The physical and integer-automaton graph sizes, \(1/\eta\), and \(1/\kappa\) are polynomial in original input and \(1/\varepsilon\). There are at most \(H\) nonempty nodes, proving the claimed time including on a failed run (all earlier nonroot nodes still had certificates). Outward grid rounding bounds endpoint denominators; right-child subtraction uses one original edge, or can also be rounded outward. Declared means are quantized before clipping, so LP or multiplicative-weight denominators do not propagate to later nodes. Original rational edge denominators have polynomial total bit size.

## Integral exact-coordinate variant and saturation

For integral unit coordinates with caps \(B_i\), choose a set \(J\) of dimensions to treat EXACTLY with \(\log_2(B_i+1)=O(p+1)\) on \(J\). In the energy argument and the weight \(w_e\) sum over approximate coordinates only (keep \(D=3dH\)). On each node's physical graph track exact cumulative integer counters from zero, rejecting overshoots of the required terminal upper bounds. At root their terminal intervals are \([0,B_i]\), and at nonroot they are singleton targets. Start each midpoint interval at \([0,B_i]\) or the narrower node cap. In each refinement round partition the allowed integers as evenly as possible without widening or rounding. Use radix \(2^{\max(1,\lceil\log_2(B_i+1)/T\rceil)}\) on exact axis \(i\). Then product of their squared radices is \(C^{|J|}\) and each final selected integer interval is a singleton. Impose these exact marker/terminal filters directly on the concrete counter states, not kernel coordinates. The preceding hidden support path is always eligible in some joint branch, with no exact-axis drift. The left prefix, marker edge and full terminal counts now specify both exact child targets. On concatenation the selected integer target at root is respected exactly.

The integral lift multiplies time by \(Q=\prod_{i\in J}(B_i+1)\) only LINEARLY. The detailed sparse oracle of the companion note scans the edge-state/sample incidence list each iteration; its iteration count, quadrature, loss bound and simplex radius depend on horizon \(H\), not the number of vertices. Lifting by counter tuples multiplies incidence construction and scans by \(O(Q)\), with only polynomial logarithmic indexing factors. Do not raise the lemma’s unspecified graph-size polynomial to a power of \(Q\). Try physical median edges rather than individual lifted copies: allow every exact-counter-state copy of the chosen physical edge satisfying the requested integer filter. Only polynomially many physical choices are enumerated. Several exact-counter states may end at the last physical sink; the complete mass and cut proofs sum them. No graph inherits the previous node's counter-state copies. If all coordinates are exact use ordinary exact DP instead.

Taking \(J=\{i:B_i+1\le(1+p)/\varepsilon\}\) thus gives
\[
 C^d\prod_i\min\{B_i+1,(1+p)/\varepsilon\}\operatorname{poly}(\text{input},1/\varepsilon).
\]
For \(B_i=2^i\) the logarithm of the main term is \(\sum_i\min(i,p)+O(d\log(p+2))\). The conditional Log-SeCoCo time reduction and the unconditional matching-formulation lower use \(G=\sum_i\min(i,p)+O(d)\); distinguish those two models. Exact-counter DP removes the extraneous polynomial in \(1/\varepsilon\) in the fully exact regime. The separate shorter macro algorithm remains an independent proof under its growth restriction.
