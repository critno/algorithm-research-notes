# Weighted exact-label matroid proximity: streamlined proof

## Theorems

Let M be any finite matroid, with arbitrary real additive costs c(e) and integer label vectors W(e) in [-B,B]^d, d,B>=1. At an attainable integer target beta, optimize c(X) over bases X with W(X):=sum_{e in X}W(e)=beta.

**Optimal target sensitivity.** For ANY old optimum basis Q at beta, and ANY attainable new target beta', there is an optimum P at beta' such that

    |P symmetric-difference Q| <= (1+dB)^{O(d)} (1+||beta'-beta||_1).

**Optimal LP-vertex proximity.** For ANY optimal vertex x* of the continuous base-polytope relaxation W x=beta at an attainable exact beta, there is an optimal exact basis P with

    ||chi(P)-x*||_1 <= (1+dB)^{O(d)}.

No matroid representation or restriction of the real objective coefficient magnitudes is required. This gives the weighted proximity extension of the unweighted result of Eisenbrand--Rohwedder--Węgrzycki, FOCS 2024, arXiv:2404.03747v2, posed in their introduction. Their small-coefficient cone tools are also prior work. The main ingredients here are strict coarse local prices, M-concavity, and a monotone parametric price segment.

## 1. Compress counts without losing physical distance

Fix Q in the first theorem. Partition elements by (their W label, bit 1[e in Q]); call these T classes, T<=2(2B+1)^d. Let v_i be the W label of class i (the label can repeat because of the bit), V the d-by-T label matrix, and q the class-count vector of Q.

For any attainable integer class-count vector x let F(x) be the maximum additive objective of a basis with those counts, or -infinity if unattainable. All feasible counts sum to rank(M). Importantly q completely fills its inside-Q classes and is zero in every outside-Q class. Thus for ANY basis X with class counts x,

    ||x-q||_1 = |X symmetric-difference Q|.          (1)

No basis-lifting lemma is needed.

By the standard closure of M-concave functions under partition aggregation, F is M-concave. Indeed additive cost on matroid base incidences is M-concave by symmetric basis exchange preserving total cost across the two exchanged bases. Aggregation takes the maximum over incidences with prescribed group sums. In our sign convention M-concavity means: for attainable x,y and x_i>y_i there exists j with x_j<y_j such that both exchanged counts are attainable and

    F(x-e_i+e_j)+F(y+e_i-e_j) >= F(x)+F(y).           (EX)

See Murota, *Discrete Convex Analysis*, chapter 6; partition aggregation is also explicitly discussed in section 8.4 of https://kzmurota.fpark.tmu.ac.jp/mybooks/DCAamsExtr.pdf. Coordinate box restriction and addition of a linear function preserve (EX). Real concavity on integral averages follows directly from LP: F(x) agrees at integer x with max c·z over the matroid base polytope and prescribed type counts x, because integer type counts give an integral partition matroid intersection. This LP value is concave by convex mixing.

Choose p maximizing F subject to Vp=beta', and, among these, minimizing ||p-q||_1. Restrict F to the coordinate box C whose endpoints are p,q. On C, the distance l(x)=||x-q||_1 is linear plus a constant. Replace F by

    f(x)=F(x)-eta l(x)

for a sufficiently small positive eta, preserving every strict ordering of original F-values on the finite domain within C. This does not choose a different original optimum: p remains f-optimal at beta', with no equal-or-better point of that exact fiber closer to q, and q is the unique f-optimum at beta. It is simply a proof tie-break.

Take

    D = ceil((max(1,2B) sqrt(d+1))^(d+1)),
    alpha = (d+1) D,
    M0 = T (T-1) (alpha-1).

If T=1 the theorem is immediate.

## 2. Strict coarse local prices exist at both endpoints

At either endpoint x=p or q, list all feasible transfers x+alpha a_l within C, where a_l=e_j-e_i. Write delta_l=V a_l (integer entries within [-2B,2B]) and g_l=f(x+alpha a_l)-f(x). We claim there exists theta_x in R^d such that

    g_l + alpha theta_x·delta_l < 0                  (2)

for every listed move. If the list is empty, choose any price.

Otherwise suppose (2) infeasible. The strict theorem of alternatives gives nonnegative coefficients lambda_l, not all zero, with sum lambda_l delta_l=0 and sum lambda_l g_l>=0. Normalize their sum to one and maximize sum lambda_l g_l over this compact feasible simplex section. Choose an extreme optimizer. It has support size s<=d+1, and by Cramer's rule/clearing its basic denominator, we obtain nonzero integer coefficients z_l>=0, still supported on at most s indices, with

    z_l <= D, sum z_l delta_l=0, sum z_l g_l>=0.

(The independent active equations have coefficients from [-2B,2B] or 1 and RHS 0 or 1; Hadamard bounds the cofactors.)

For each supported move, downsize the alpha-step to length s z_l<=alpha. The downsized count is integral, feasible, and by concavity has gain at least (s z_l/alpha) g_l. Average these s points. Their average is x_hat=x+sum z_l a_l, integral, feasible, in C, with V x_hat=Vx and f(x_hat)>=f(x).

Since x is an endpoint of the box, every listed move is conformal coordinatewise toward the OTHER endpoint. The nonzero combination cannot cancel and moves strictly closer to that endpoint. For x=p this contradicts the original closest-optimum choice preserved by f; for x=q it contradicts q's unique optimum. This proves (2).

## 3. Elementary strict alpha-local proximity

If h is M-concave and x has strict alpha-local optimality, i.e. h(x+alpha(e_j-e_i))<h(x) for every feasible such move, then every global maximizer y satisfies

    ||x-y||_infty <= (T-1)(alpha-1).                 (3)

This is a strict variant of the classical M-convex scaling proximity theorem (Murota, compare Theorem 2.1 of Moriguchi--Murota, METR02-15); the short proof requires only (EX).

If x_i-y_i>(T-1)(alpha-1), repeatedly apply (EX) from the SAME surplus source i toward fixed y, keep y unchanged, and move current x's unit. Every step is nondecreasing in h since the exchanged point at y cannot improve global maximum y. Some target j receives >=alpha such steps.

Drop all other steps. For moves a=e_j-e_i, b=e_k-e_i with one common source, (EX) between z and z+a+b, choosing surplus i at z, gives both intermediate points feasible and

    h(z)+h(z+a+b) <= h(z+a)+h(z+b).

All submultisets of a feasible same-source sequence are feasible as well: from its full endpoint toward original x, (EX) in any designated excess target coordinate must undo a move to the common source i (its unique coordinate deficit). Iterate to delete desired moves. Now the two-move inequality shows that removing any preceding unretained step cannot decrease the marginal of adding a retained step. The alpha retained j moves therefore have nonnegative total gain at x, a contradiction. The case y_i-x_i>(T-1)(alpha-1) is identical with a fixed target i, using the same two-move inequality (choose the single excess target at z+a+b). This proves (3).

By (2) and (3), any maxima p0,q0 of f+theta_p V and f+theta_q V on C satisfy

    ||p-p0||_1 <= M0, ||q-q0||_1 <= M0.               (4)

We will make a tiny further analysis perturbation before selecting these maxima; it preserves strict systems (2), hence (4).

## 4. The price segment has short monotone path

Put r=theta_p-theta_q. Resource labels of different refined classes can coincide, so generic RESOURCE prices need not separate their move slopes. Instead, AFTER fixing the two strict price systems, add a tiny generic linear TYPE objective tau·x to f. Choose it so all initial price-adjusted count intercepts

    f(x)+tau·x+theta_q·Vx, x in finite domain C,

are distinct. Existence follows by avoiding finitely many proper hyperplanes in arbitrarily small neighborhoods of zero. The finite strict inequalities (2) persist. The first tiny perturbation selected p,q consistently with original optimum objectives; this later perturbation is solely for analyzing the already-fixed p,q via (2). We do NOT need that p,q are still exact-label optima under this second perturbation; consequently no originally chosen optimum is replaced.

Now choose p0,q0 as maximizers after this second perturbation; (4) remains true. Interpolate objectives

    h_t(x)=f(x)+tau·x+(theta_q+t r)·Vx,  0<=t<=1.

Each candidate x gives an affine line with distinct intercept and slope r·Vx. Between finitely many breakpoints of their upper envelope, the optimizer is unique. At a breakpoint, the optimizer set is M-convex by (EX). All distinct optimizers have distinct slopes: otherwise their equal values at this t and equal slopes imply equal initial intercepts.

At each interior breakpoint, the preceding optimizer is minimum-slope among tied optima, the following is maximum-slope. Use symmetric unit exchanges within this maximizing count set toward the fixed maximum-slope target y. From current x choose i surplus to y, and the symmetric partner j via (EX). Both exchanged points are in the optimizer set, and the exchange at y cannot increase its maximum slope; hence the exchange at x strictly increases slope (zero impossible), and reduces distance to y. The path terminates. At t=0 connect the initial q0 to the maximum-slope outgoing optimizer in the same way. At t=1 connect the arriving minimum-slope optimizer to the prescribed p0 by reversing a slope-decreasing exchange path from p0 toward that fixed minimum. This also handles endpoint or whole-interval degeneracies.

Thus there is a finite path of unit count exchanges from q0 to p0 such that every step satisfies r·(v_j-v_i)>0.

Replace this potentially unbounded real normal r by an integer normal u with same signs INCLUDING ZERO on ALL pairwise label differences. Form a system signed_delta·u>=1 for nonzero products with r, and delta·u=0 for zero products. Feasible by scaling r, and minimizing auxiliary upper bound t for |u_i| gives an optimal vertex; Cramer and Hadamard as above after clearing denominator give ||u||_infty<=D. If all products are zero, take u=0 and the above path is empty (same unique optimizer throughout).

Every step in the path strictly increases the INTEGER potential u·Vx by at least 1. Its total length N therefore satisfies

    N <= u·V(p0-q0)
      <= D (||beta'-beta||_1 + 2dB M0).

The last inequality uses (4) and ||V column||_1<=dB. Combining (1), (4), and unit-exchange path l1 length 2N proves

    |P symmetric-difference Q|=||p-q||_1
       <= 2M0 + 2D(||beta'-beta||_1 + 2dB M0)
       <= (1+dB)^{O(d)} (1+||beta'-beta||_1).

For d=1 one may use D=2B for kernel coefficients, alpha=4B+2 and |u|<=1, giving the explicit O(B^4+||beta'-beta||_1) physical bound. No step assumes M itself is representable. Aggregation/nonlinear linear extension facts also give sensitivity for arbitrary valuated matroids.

## 5. LP vertex corollary

Let x* be an optimal vertex in the exact continuous slice. Its minimal face H in the original matroid base polytope has dimension <=d (otherwise a nonzero affine tangent direction in the kernel of the d label rows contradicts sliced-vertex extremality). Choose a basis Q in H with l1 distance <=2d from x*: every matroid face is a matroid base polytope of a direct sum of minors, and each of its nonfixed connected coordinate components has size>=2 and dimension size-1, so H has <=2d nonfixed coordinates. FOCS24 Lemma5 gives the sharper d distance if desired.

LP duality yields a resource price theta such that x* and all vertices of H, in particular Q, maximize the adjusted linear objective c+theta·W on the unsliced base polytope. Thus Q is an optimum for its own integer resource vector W(Q), with label discrepancy <=2d^2B from beta. Apply the first theorem under this adjusted linear objective between W(Q) and beta. On the latter exact fiber, adjusted and original cost order agree. Adding the 2d original rounding distance proves the second theorem.

## 6. Consequences and distinctions

- One arbitrary element reward edit, availability force/forbid (same rank, feasible case), or bounded column edit reduces to the first theorem with one more bounded binary LABEL row singling out the edited element. Fix its bit to the respective old/new optimum incidences; the cost edit is constant within each such fiber. For a label edit the old-label target shift is bounded by 2dB+1. Hence singly-exponential physical optimal recentering.
- The soft separable-concave edit theorem is in SINGLE-EXPONENTIAL-CONCAVE-MATROID-EDIT-SENSITIVITY.md, and can also use the old-membership subdivision to bypass lifting.
- The old shortest-transfer type-graph lemma is still a constructive primitive in the nearlinear graph algorithm. The present existence proof needs no such lemma.
- Proximity yields deterministic weighted FPT by count enumeration and weighted matroid intersection. The straightforward count enumeration is still exp((2B+1)^d poly(d,log B)), NOT a genuine polynomial(B) represented-matroid weighted optimization result. The latter remains an algorithmic challenge, comparable to weighted exact matching with binary costs.
- The independent Omega(B^d) lower construction in the previous singly-exponential proof note applies already to two-choice partition matroids and establishes the scale benchmark. The earlier Fibonacci all-subset-conformal obstruction is a limitation of that proof technique only.
- For bounded-width graphic matroids a small-distance DP around Q gives singly-exponential (in d,B with degree O(d^2)) parameter dependence; the general graph price-search and count-transfer one-log improvement are saved separately.
