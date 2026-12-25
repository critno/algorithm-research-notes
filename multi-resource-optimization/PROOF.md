# Direct polynomial-density transport for multidimensional paths

December 25, 2026 — mathematical research draft. The theorem uses nonnegative rational resource costs and a rational bit model. The constructive part is Las Vegas; the gap-decision part is deterministic.

## 1. Statement and setup

Given an explicitly represented directed graph with source \(s\), target \(t\), \(d\) nonnegative rational resource costs per arc and positive rational budgets, scale every resource's budget to 1. A zero budget can first be enforced by deleting all arcs with positive cost in that coordinate. For rational \(0<\varepsilon\le1\), distinguish an instance admitting a 1-feasible path from one with no \((1+\varepsilon)\)-feasible path, in deterministic time
\[
 (C/\varepsilon)^{O(d)}\operatorname{poly}(|I|).
\]
If accepted, a \((1+\varepsilon)\)-feasible path is extracted in expected time bounded by the same expression. Thus a 1-feasible input is never falsely rejected. On a gap instance either answer is permitted; the returned path is verified.

Delete any arc with some cost exceeding 1. This preserves a 1-feasible witness, and we only need to find an augmented path in this subgraph. Nonnegative costs allow cycle erasure, so a witness can be simple. Layer the graph for \(H\le n-1\) hops, making the target absorbing with zero-cost padding and pruning states that cannot reach the unique terminal. All full-length paths terminate at that terminal. This expansion has polynomial size; write \(V,E\) for the expanded vertex and edge sets. The case \(s=t\) is immediate.

## 2. A concentrated low-total-degree polynomial

Let \(I_0=[-4,4]\), \(h=\varepsilon/4\), \(J=[-h,h]\). Define the compactly supported one-dimensional bump
\[
 b_h(x)=\begin{cases}(1-x^2/h^2)^2,& |x|\le h,\\0,&\text{otherwise}.\end{cases}
\]
Let \(B=\int_{I_0} b_h^2>0\). Write \(L_j(x)=P_j(x/4)\) for the standard Legendre polynomials, with squared norms \(H_j=8/(2j+1)\). The expansion coefficients
\[
 \beta_j=H_j^{-1}\int_{I_0} b_h L_j
\]
are rational. Parseval defines a probability distribution \(W\) on nonnegative integers by \(\Pr(W=j)=\beta_j^2H_j/B\).

The operator \(T=-\frac{d}{dx}((16-x^2)\frac{d}{dx})\) has eigenfunctions \(L_j\) with eigenvalues \(j(j+1)\). Both the bump and its first derivative vanish at its support boundary; integration by parts and the Legendre expansion therefore give
\[
 \mathbf E[W(W+1)] =\frac{\int_{I_0}(16-x^2)(b_h'(x))^2\,dx}{B}
 \le C_0/h^2,
\]
an absolute constant by substitution \(x=hy\). Hence \(\mathbf E W\le \sqrt{C_0}/h\).

Take independent \(W_1,\ldots,W_d\). Fix an integer \(K\ge 10^6\sqrt{C_0}/h\). By Markov's inequality, \(\Pr(\sum_i W_i>Kd)\le10^{-6}\).
Put \(D=Kd\), \(f(x)=\prod_i b_h(x_i)\), and let
\[
 P(x)=\sum_{|\alpha|_1\le D}\prod_{i=1}^d\beta_{\alpha_i}L_{\alpha_i}(x_i),
 \qquad U(x)=P(x)^2/B^d.
\]
This is the total-degree orthogonal projection followed by squaring. Orthogonality and the product distribution imply
\[
 \int_{I_0^d}(P-f)^2/B^d\le 10^{-6}.
\]
In particular \(U\) is a nonnegative polynomial, its mass outside \(J^d\) in \(I_0^d\) is at most \(10^{-6}\), and its mass inside \(J^d\) is at least \((1-10^{-3})^2\) by the reverse triangle inequality in \(L^2\).

The monomial basis up to total degree \(2D\) has \(\binom{d+2D}{d}\le(C/\varepsilon)^{O(d)}\) elements. Crucially this is a total-degree bound, not a separate degree bound of order \(d\) per coordinate. Rational Legendre coefficients and polynomial integrals can be computed by elementary polynomial arithmetic; all their bit lengths are polynomial in the expanded representation size, \(1/\varepsilon\), and the input bit length. Translation by input rational vectors preserves this bound.

## 3. Lattice and exact rectangle sums

Let \(M\) be a common denominator of every normalized edge coordinate and \(h\) (the product of denominators suffices, with polynomial bit length). Choose mesh \(\delta=1/(M2^N)\) so that all edge translations and box boundaries preserve the lattice. We use counting measure assigning mass \(\delta^d\) to each grid point. The safe region is \(K_0=[-1,1+2h]^d\); the source starts in \(J^d\). A point leaving the safe region lies in \([-1,3]^d\), since the retained edge coordinates are in \([0,1]\).

For any polynomial \(G\) of degree at most \(2D\), its exact lattice integral over a box can be evaluated without enumerating grid points: each monomial separates into one-dimensional power sums over consecutive integers. The latter can be calculated from the recurrence obtained by telescoping \((j+1)^r-j^r\). All evaluations are rational; a closed box minus another box is evaluated by subtraction. The runtime and bit lengths are polynomial in the number of monomials and the binary lengths of the bounds and mesh.

Choose \(N\) by an explicit coefficient bound on the sup norm and gradients of \(U\) on \(I_0^d\). For the fixed boxes \([-2,2]^d\) and \(J^d\), a Riemann-sum error bound is \(\delta\) times a polynomial in \(d\), the coefficient/derivative bound, and an exponential-in-\(d\) box-volume bound. Thus we can choose a polynomial-bit \(N\) giving errors at most \(10^{-6}\), and \(\delta<1/4\). For example, the sum of absolute coefficients times \(5^{2D}(1+2D)d\) bounds the requisite functions. Consequently
\[
 Z_0=\int_{J^d}U\,d\mu_\delta>0.99,\qquad
 \int_{[-2,2]^d\setminus J^d}U\,d\mu_\delta\le3\cdot10^{-6}.
\]
No numerical integration or sampling of continuous real numbers is needed.

## 4. Semidefinite density transport

Write \(z(q)\) for the vector of monomials of total degree at most \(D\). Associate each directed arc \(e\) of vector cost \(a_e\) with a polynomial of its pre-edge resource state,
\[
 F_e(q)=z(q)^T G_e z(q),\qquad G_e\succeq0.
\]
The Gram matrices are SDP variables, ensuring nonnegativity of all densities. Let \(O_v(q)=\sum_{e\text{ out of }v}F_e(q)\) and \(I_v(q)=\sum_{e=(u,v)}F_e(q-a_e)\). Enforce coefficientwise transport conservation at every nonterminal vertex:
\[
 O_v(q)=\mathbf 1_{\{v=s\}}U(q)+I_v(q).
\]
Allow a coefficient residual of absolute value at most a small rational \(\tau>0\) chosen below.

Define the first-exit flux, a rational linear expression in the Gram variables:
\[
 R=\sum_{e\in E}\int_{\{q\in K_0:q+a_e\notin K_0\}} F_e(q)\,d\mu_\delta(q) \le 0.05.
\]
Each integral is the difference of rectangle sums over \(K_0\) and \(K_0\cap(K_0-a_e)\). The objective counts the mass that exits the acceptable region while actually traversing an edge.

### Completeness

A 1-feasible witness has prefix sums \(X_0=0,X_1,\ldots,X_H\in[0,1]^d\). On its \(j\)-th arc set \(F_e(q)=U(q-X_{j-1})\); all other arc polynomials are zero. These polynomials admit PSD Gram matrices because \(U\) is a square times a positive rational. They satisfy exact conservation.

For an initial grid offset \(q_0\), the trajectory \(q_0+X_j\) is coordinatewise nondecreasing. Such a trajectory can leave the box \(K_0\) at most once while starting a step inside it: once a coordinate exceeds the upper face it never decreases. Even if it initially lies below \(K_0\), its visits to the box form one contiguous interval. At every charged exit the pre-edge shift gives \(q_0\in K_0-X_{j-1}\subseteq[-2,2]^d\), and an exiting coordinate satisfies \(q_{0,i}>1+2h-X_{j,i}\ge 2h>h\). Thus \(q_0\notin J^d\).

Translation preserves the lattice, and the charged sets of initial offsets for distinct steps are disjoint. Hence the entire witness flux, regardless of path length, obeys
\[
 R\le\int_{[-2,2]^d\setminus J^d}U\,d\mu_\delta\le3\cdot10^{-6}.
\]
This is the key improvement over summing unrelated exit slabs, which would multiply leakage by the horizon.

### Rational feasibility and polynomial bit complexity

Let \(Q\) be twice a computable upper bound (plus 1) on absolute witness Gram entries, using the coefficients of \(P(q-X)\) for \(X\in[0,1]^d\) and the rational normalization \(B^{-d}\). Impose \(|G_{e,ij}|\le Q\). All coefficient and flux equations have explicit rational coefficients of polynomial bit length. Let \(b=\binom{d+2D}{d}\) and choose
\[
 \tau=\frac{10^{-4}}{(H+1)(|V|+1)4^d b\,3^{2D}}.
\]
To avoid relying on exact feasibility of a possibly singular SDP, add a sufficiently small uniform rational \(\gamma I\) to every witness Gram for the interior-ball argument. Bound the row norms of all linear constraint functionals; choose \(\gamma\) small enough that all linear constraints have at least half their permitted slack, the entry caps have strict margin, and the flux remains below \(0.05\). Each PSD block has eigenvalues at least \(\gamma\); the feasible region contains a Euclidean ball of rational lower-bounded radius \(\min\{\gamma/4,\tau/(4L_c),0.005/(1+L_R),1/4\}\), using sufficiently large rational row-norm bounds \(L_c,L_R\) and accounting for symmetric off-diagonal coordinates. Both outer radius and inverse inner radius have polynomial binary logarithms. Rational ellipsoid feasibility with exact separating inequalities for linear constraints and a rational negative quadratic-form separator for any non-PSD matrix therefore yields a feasible rational point in polynomial time on every 1-feasible instance. If none is found within this bound, reject. Soundness below proves that acceptance always implies an augmented feasible path; no claim of exact budget feasibility is made.

## 5. Construct a path

Sample \(q_0\) from \(U\) restricted to the lattice in \(J^d\), normalized by \(Z_0\). The sample is obtained exactly using successive conditional coordinate interval sums and binary search. At state \((v,q)\), sample an outgoing arc \(e\) with probability \(F_e(q)/O_v(q)\). If its denominator is zero, fail this trial. Move to \(q+a_e\); kill the trial on first exit from \(K_0\). If the terminal is reached alive, report the corresponding original walk after cycle erasure. All choices use rational probabilities and fair-bit sampling in expected polynomial time.

To bound failure, consider unnormalized live density \(\mu_v(q)\) with initial mass \(Z_0\). For the current layer \(j\), let
\[
 \Delta_j=\sum_{v,q\in K_0}\delta^d(\mu_v(q)-O_v(q))_+.
\]
On \(K_0\), pointwise magnitude of conservation residual is at most \(E_{\rm err}=\tau b3^{2D}\). In any layer, the portion of density dominated by \(O_v\) follows each arc with density at most \(F_e\); after translation the dominated influx at any successor point is at most \(I_v\). The remaining excess has total mass at most \(\Delta_j\), whether it exits or survives. The next layer's excess is thus bounded by \(\Delta_j\) plus its total residual mass. At the source the same bound holds since \(U1_{J^d}\le U\). The grid-counting volume of \(K_0\) is at most \(4^d\); consequently \(\Delta_j\le|V|4^d E_{\rm err}\). Zero-denominator deaths can only arise from excess, and first exits of the dominated portion are charged against \(R\). Summing over all layers gives loss at most \(R+H|V|4^d E_{\rm err}<0.1\). The final transition into the terminal is covered by the outgoing flux of its predecessor. The success probability after normalization is at least \(0.8\).

A successful trial has true accumulated resource vector \(q_H-q_0\), exactly, so each resource is at most \(1+2h+h\le1+\varepsilon\). Nonnegative cycle erasure preserves this bound. Verify the path's rational resource sums, and retry on failure. The expected number of trials is constant, and the output is never wrong. The deterministic SDP acceptance test therefore distinguishes the promised yes/no cases even without extraction.

## 6. Different accuracy by coordinate

Set \(h_i=\varepsilon_i/4\), use individual one-variable bumps and a rectangular safe box, and retain the tensor Legendre basis terms with weighted degree \(\sum_i h_i\alpha_i\le C'd\). The spectral means satisfy \(\mathbf E[h_i W_i]\le\sqrt{C_0}\), so Markov again bounds total truncated mass by \(10^{-6}\) with a large absolute \(C'\). Translations never increase weighted degree. The number of indices is at most \(2^{O(d)}\prod_i(1+1/h_i)\): group indices by \(\lfloor h_i\alpha_i\rfloor\), which form nonnegative compositions of total \(O(d)\), then each coordinate has \(O(1+1/h_i)\) possibilities. Squaring doubles the weighted degree. All previous rectangle and flux arguments work coordinatewise, with residual error bounded using the maximum ordinary degree \(O(d/\min h_i)\), polynomial in the expanded representation size. Thus unequal tolerances have product rather than worst-coordinate exponential dependence.

## 7. Scope

This is a path-search result with additive nonnegative resources, finite rational input, and multiplicative budget augmentation. For \(d=O(\log m)\) fixed accuracy yields polynomial time. It does not yet give deterministic constructive extraction, exact feasibility, a uniform FPTAS exponent for growing \(d\), or general signed costs. The first-exit argument expressly uses monotone accumulated resources. See [RANK-SLOT.md](RANK-SLOT.md) for the scalar minimum-norm path objective and [APPLICATIONS.md](APPLICATIONS.md) for related problems.
