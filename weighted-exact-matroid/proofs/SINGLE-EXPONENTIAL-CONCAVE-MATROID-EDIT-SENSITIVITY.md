# Singly-exponential one-edit sensitivity for separable concave global matroid utilities

This is a corollary of the strict-coarse-price and parametric-exchange technique of SINGLE-EXPONENTIAL-WEIGHTED-MATROID-PROXIMITY.md. It strengthens the earlier finite-normal proof for soft objectives.

## Theorem

Let M be any matroid of fixed rank. Each element has arbitrary real linear reward c(e), bounded integer vector label W(e) in [-B,B]^d, and the objective on an actual basis X is

    c(X) + sum_j psi_j(W_j(X)),

where each psi_j is an arbitrary discretely concave REAL-VALUED function of the integer resource over the attainable range. No bound on objective magnitudes or marginal values is imposed.

Given ANY old optimal basis Q, after one of the following local edits there exists a new optimal basis P with

    |P symmetric-difference Q| <= (1+dB)^{O(d)}.

Allowed edits:
1. Change one arbitrary real linear reward coefficient c(e).
2. Force or forbid one element's incidence, provided the new condition is attainable and basis rank does not change. More generally switch its old/new forced status, with both feasible.
3. Change one element's label column, remaining bounded by B.
4. Change one UNIT discrete marginal psi_j(h)-psi_j(h-1) of one global utility, with old and new marginal sequences both nonincreasing; every other unit marginal unchanged. Additive constants of utilities do not matter.

Exact constraints may be handled by the separate target-sensitivity theorem; this note assumes finite soft utilities. Changing an entire utility or a global affine slope arbitrarily is not a one-unit marginal edit.

## 1. Common type domain and price variables

For marginal-only edit use the ordinary type partition by distinct W labels. For an element edit refine by one bit b_e identifying that element (one singleton class). Thus common count vector labels v_i in Z^(d+1) are (old W_i, b_e), distinct. Let V denote the common label matrix, T its number of types, D'=d+1 (or d without bit), B'=max(B,1). The type optimum value F of the old additive costs is M-concave, and agrees at integer counts with its continuous concave extension, by the aggregation and integral-fiber facts in the exact sensitivity proof.

An element reward change is an additional linear utility on the bit, zero before and Delta c after. Availability can be realized by a bit reward/penalty of magnitude exceeding the total oscillation of the remaining finite objective across all bases; all optima then attain the stipulated bit if feasible. The singleton bit is always in {0,1}. A label edit has new effective labels W_new=W_old+Delta W * b_e, so keep the common type partition and regard the new utilities as separable in these NEW resource sums. The effective per-column labels remain bounded B. The possible reward bit utility is separable as well.

Thus each endpoint objective has the form F(x)+Psi_endpoint(U_endpoint x), where U_endpoint has bounded integer columns and at most D' rows. The old/new matrices agree on regular labels except for a possible singleton-column shift. Utility functions are linearly interpolated between integers and extended by endpoint slopes to the finite neighborhoods below (if the accessible domain is a singleton choose any finite slope), without changing any attainable objective.

Choose q, the counts of the prescribed old optimum Q, and p, the counts of a new maximum-objective basis closest in count-l1 to q. Restrict to their coordinate box C. As in the exact proof, replace F by f=F-eta||x-q||_1 (linear on C) with tiny positive eta preserving original strict rankings for BOTH finite endpoint objectives. Old q is then uniquely optimal on C for its endpoint objective, and new p is still optimal, with no equal-or-better new optimum closer to q.

Set

    D0 = ceil((max(1,2B') sqrt(D'+1))^(D'+1)),
    alpha = (D'+1) D0,
    M0=T(T-1)(alpha-1).

## 2. Strict coarse price with bounded slopes

We prove the key claim at either endpoint x (p or q), with its own effective matrix U and separable concave utility Psi. Put s=Ux. For each resource coordinate j let [l_j,u_j] contain all one-sided slopes of psi_j within [s_j-2B'alpha, s_j+2B'alpha], taking the smallest such closed finite interval. For the bit's linear utility this interval is a singleton. Let K=product_j [l_j,u_j]. If z is a resource increment in those windows then, by integrating the one-sided slopes,

    Psi(s+z)-Psi(s) >= min_{theta in K} theta·z.        (A)

For every feasible alpha-move x+alpha d_l in C (d_l=e_j-e_i), let g_l=f(x+alpha d_l)-f(x) and a_l=U d_l. We claim there exists theta in K such that

    g_l + alpha theta·a_l < 0 for ALL these moves.      (B)

If their list is empty this is automatic. Otherwise, if (B) fails, the finite bilinear minimax theorem for theta in the compact box K and lambda in the probability simplex gives lambda>=0, sum lambda=1, with

    sum lambda_l g_l + alpha min_{theta in K} theta·sum lambda_l a_l >=0.

Fix the sign pattern of the vector sum lambda_l a_l, choosing either inequality at a zero. On this region of the simplex, the expression above is LINEAR in lambda, since each coordinate's minimizing theta is its lower bound for positive sums and upper bound for negative sums. Maximize this linear expression over that closed sign region and take an extreme vertex. Support size k is at most D'+1: there is the simplex equation and at most D' independent active sign equations. Clear the positive determinant denominator of its k-dimensional basic system to get nonnegative integer h_l, sum h_l<=D0 and each h_l<=D0. Cramer's rule and Hadamard apply to rows of 1 or coefficients in [-2B',2B']; the sign equations have RHS zero. Homogeneity preserves the inequality:

    sum h_l g_l / alpha + min_{theta in K} theta·sum h_l a_l >=0.

For each supported l downsize the alpha-move to integer length k h_l<=alpha. The downsized point is attainable and its f-value is at least f(x)+(k h_l/alpha)g_l. Average the k points equally; the average x_hat=x+sum h_l d_l is integral and attainable, and has

    f(x_hat)-f(x) >= sum h_l g_l/alpha.

Its resource increment z=sum h_l a_l is in the chosen windows since sum h_l<=D0 and |a_l,j|<=2B'. By (A),

    f(x_hat)+Psi(Ux_hat) >= f(x)+Psi(Ux).

All moves from endpoint x are sign-conformal toward the opposite endpoint of box C, so x_hat!=x and strictly closer to opposite. At q this contradicts its UNIQUE old perturbed optimum. At p this contradicts the tie-preserving choice of closest new optimum. This proves (B).

Apply the elementary strict alpha-local proximity lemma from the exact proof to h_x=f+theta_x·U_endpoint. Any global maximizer of h_x in C is within M0 in count-l1 of x.

## 3. Price segment despite zero slopes

Let the two actual type-price vectors be pi_q=U_old^T theta_q and pi_p=U_new^T theta_p. They are linear in the common labels:
- no column edit: pi_p-pi_q=V^T r, where r=(theta_p-theta_q) on the common coordinates;
- column edit: r has regular components theta_p,j-theta_q,j, and bit component Delta W·theta_p (plus any linear bit-price difference if used).

The slope-box prices can be forced equal in some directions, so do NOT perturb them to genericity (could spoil sign control). Instead, AFTER choosing the strict systems (B), add an arbitrarily tiny generic linear TYPE objective tau·x to the common f. All strict inequalities persist, since finite in number. Choose tau avoiding finitely many hyperplanes so every count vector x in C has distinct intercept

    f(x)+tau·x+pi_q·x.

The original endpoint centers x=p,q need not remain optimum of the utility after this last analysis perturbation; only their already established strict coarse inequalities are used from now on.

Let q0,p0 maximize f+tau·x+pi_q·x and f+tau·x+pi_p·x respectively. They are within M0 of their respective endpoints by strict coarse proximity. Parametric interpolation from pi_q to pi_p has unique optimizer between breakpoints, since distinct intercepts mean distinct affine lines. At a breakpoint, maximizers form an M-convex set, so move from the minimum direction-slope optimum to maximum slope optimum using symmetric unit exchanges into the fixed max. Every step strictly increases the slope: a zero-slope optimal exchange at any t would have equal initial intercepts, impossible. Use same argument at starting/final faces, as in the exact proof. This constructs a path q0 to p0 of strictly positive r·V increments.

Choose integer vector u with same signs INCLUDING ZERO as r on all possible type-difference vectors and also on all coordinate unit vectors of the common label space. In the bounded-normal LP used in the exact proof, impose equality zero for zero products and signed product>=1 for every nonzero product. It is feasible after scaling r, and Cramer's rule bounds ||u||_infty<=D0 (if all products zero, use u=0 and the optimizer is constant). Each unit move increases u·V by at least 1. Hence number of path steps N satisfies

    N <= u·V(p0-q0)
       <= u·V(p-q)+2 D0 D' B' M0.                    (C)

## 4. Bound price displacement by concavity; large movements are harmless

Let regular original resource displacement d_j=(W_old p)_j-(W_old q)_j. We show for |d_j|>H=4B'alpha+2B'+4, the price difference r_j has sign NONPOSITIVE when d_j>H (and nonnegative when d_j<-H).

For an ordinary objective/availability edit, the regular utility is unchanged. For a column edit, the new resource center at p differs from its old-label center by Delta W_j times the singleton bit, absolute value<=2B. Thus d_j>H implies the entire old slope window around q lies strictly to the left of the entire new slope window around p with a gap of more than two integer units. Concavity then ensures every new slope in its window <= every old slope in its window when the utility is unchanged.

For a single-unit marginal edit, the old/new marginal sequences differ only at one index and both are nonincreasing. Between the two separated windows there is at least one integer marginal index not edited. Comparing each slope window to this intermediate unchanged marginal gives the same inequality: every slope in the later new window <= every slope in the earlier old window. Reverse the argument if the new center is far left. This proves the sign assertion for the REGULAR components theta_p-theta_q.

Because u agrees with r on each coordinate unit vector, for these large-displacement coordinates u_j d_j<=0. All other regular coordinates contribute at most D0 H each; a singleton bit has displacement at most 1, hence contributes at most D0 regardless of its price difference, which may be unbounded before integer sign compression. Therefore

    u·V(p-q) <= D0(d H+1).

Using (C), N <= D0(d H+1+2D'B'M0). Since each path step has l1 length 2 and endpoint distances are <=M0,

    ||p-q||_1 <= 2M0 + 2D0(d H+1+2D'B'M0)
                = (1+dB)^{O(d)}.

Finally, lift from the prescribed old count-optimal actual basis Q to an old-linear-objective-best actual basis at counts p, using the same adjacent-count one-transfer lemma (<=2(T+1) actual changes each) from SINGLE-EXPONENTIAL-WEIGHTED-MATROID-PROXIMITY.md. Q is old-linear-best at its counts, since all utility terms are fixed there. Likewise the lifted basis at p attains the new optimum, since all new resource sums and bit corrections are fixed by its common counts. Thus physical Hamming distance is at most (T+1)||p-q||_1, still singly exponential.

The proof supports arbitrary real coefficients, arbitrary concave discrete marginal shape, and no representation requirement. In bounded-width graphic-matroid applications, this gives singly-exponential recentering bound for the same soft global utility/edit model that previously needed the finite-normal cone proof. It does not by itself settle single-exponential algorithmic running time for arbitrary exact weighted matroid optimization.
