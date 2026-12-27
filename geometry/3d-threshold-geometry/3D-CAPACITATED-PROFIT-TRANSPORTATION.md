# Additive per-unit profit transportation with arbitrary real capacities

This short supplement strengthens 3D-CAPACITATED-TRANSPORTATION-FPTAS.md. It uses its exact maximal cheap-subgraph capacitated shipment primitive, nearlinear expected time, which in turn rests on the same one-sided common-radius geometric witness and Cheng–Mo–Ding crossed-chain geometry. The objective is maximum OPTIONAL shipment reward, not minimum-cost fulfillment of fixed demands.

## 1. Theorem

Given red and blue finite point sets in R^3, common Euclidean distance threshold r, arbitrary nonnegative real capacities b_v and arbitrary real per-unit vertex rewards p_v, define positive-profit eligible edge uv to be a true red-blue threshold edge with w_uv=p_u+p_v>0. A shipment X_e>=0 must load each vertex by at most b_v, and its objective is sum_e w_e X_e. Negative-profit edges can be discarded (and zero-profit edges need not be used) because shipping is optional and all constraints are upper bounds. There is a Las Vegas (1−epsilon)-approximation in expected Õ(n poly(1/epsilon)) strongly polynomial field/comparison operations, independent of both capacity and reward ratios. It also returns a feasible real dual y_v>=0, y_u+y_v>=w_uv on every genuine threshold edge, with objective sum_v b_v y_v within the same approximation gap of its shipment value. No extra edge weights beyond this additive reward structure are assumed.

Remove zero-capacity vertices for the primal computations. For a dual of the ORIGINAL instance they may later be assigned y_v=max(0,p_v+max opposite-side p), or the maximum possible positive edge reward over all opposite vertices, since their dual contribution b_v y_v=0 and this covers all edges incident to them. Other vertices satisfy y>=0. For simplicity treat n as original count >=1, and use positive-capacity active sets.

## 2. Compute an exact positive scale W in nearlinear time

Define

    W = max(0, max_{xy genuine threshold edge}
                    (p_x+p_y) min(b_x,b_y)),

where the maximum is over positive-capacity endpoints. Every single-edge shipment of its smaller endpoint capacity is feasible, so W<=OPT. If W=0, no positive-profit feasible edge exists; empty shipment is optimal and y_v=0 on all positive-capacity vertices is feasible. For W>0,

    OPT <= n W.

For example an optimal shipment can be chosen with at most n positive edges: use an LP extreme point with n vertex-capacity inequalities, whose positive-support columns must be linearly independent. Alternatively, in a bipartite support cycle alternate an equal tiny increase/decrease along successive edges; this preserves every incident load, and because reward is additive, it preserves total reward exactly. Choose the direction and step eliminating at least one positive support edge. Repeat until a forest; each positive edge profit times feasible amount is at most W. The feasible polytope is compact (finite positive capacities) and an optimum exists. This is an analysis argument, not an algorithm computing the optimum support.

We can compute W itself, exactly and without numeric bisection or scanning all pairs. For each red x consider its row maximum

    S_x=max(0, max_{y genuine neighbor} (p_x+p_y) min(b_x,b_y)).

Maintain a set of red rows that can still exceed the best score. Uniformly choose x in that set and scan all positive-capacity blues once to compute S_x exactly with a realizing pair if positive. Let s=S_x. To find all remaining rows having a strictly larger score, use one-sided common-threshold witnesses with extra scalar filters. Split the possible blue neighbors of each red z into two cases:

* b_y >= b_z: the condition score >s is exactly p_y > s/b_z - p_z. The two blue keys b_y,p_y and query-specific comparisons b_y>=b_z, p_y>s/b_z−p_z are orthogonal range filters.
* 0<b_y<b_z: the condition score >s is exactly p_y − s/b_y > −p_z. At this fixed s, precompute the blue scalar key p_y−s/b_y, and query the two cutoffs b_y<b_z, key>−p_z.

In either case combine with the original Euclidean radius. Decompose the two scalar-filter range predicates using canonical opposite-point range trees, with total membership Õ(n) over all red queries; at each product run exact one-sided threshold witness. Their union yields exactly the rows with S_z>s, since s>=0 and the maximizing row excludes negative rewards. Strict versus nonstrict cutoff ties are as written (split of b equality only assigned to first case). Rebuild these scalar keys and group structure for each pivot s at nearlinear cost. Retain only hit rows. On every iteration the pivot score is exactly a row's maximum, and if remaining rows are nonempty their scores strictly exceed all previously accepted lower scores. As usual random maximum selection, conditional expected remaining rows <=half the current row count (ties only accelerate). After expected O(log n) iterations, the retained set is empty and the last pivot value equals W; if it is positive preserve its pair. All classifications exact Las Vegas, total expected Õ(n), no dependence on capacity or reward spread.

## 3. Capacity- and reward-scaled initialization and early stopping

This avoids capacity clipping and avoids any need to bound the maximum raw positive per-unit reward.

Let eta=epsilon/20, L=ceil(log_2(n+2)), delta=2^{-ceil(20L/eta)} as in the previous proof. For every positive-capacity vertex v, initialize

    ell_v = delta * W/b_v,
    D = sum_v b_v ell_v.

If n_+ is the number of positive-capacity vertices, D0=n_+ delta W<=n delta W. For each positive-profit edge e=uv define c_e=ell_u+ell_v and ratio rho_e=c_e/w_e. Initially, the smaller-capacity endpoint v has ell_v=delta W/min(b_u,b_v)>=delta w_e by definition of W. Therefore every ratio is >=delta, independently of profit and capacity numbers. Keep all lengths positive and monotone.

Process successive geometric thresholds alpha_j=delta (1+eta)^j. For each phase repeatedly obtain a maximal feasible shipment in the cheap graph defined by genuine threshold edges and

    ell_u+ell_v <= alpha_j (p_u+p_v)
    iff (ell_u-alpha_j p_u)+(ell_v-alpha_j p_v)<=0.

Thus the exact cheap-edge capacitated maximal flow subroutine of the companion proof applies with transformed arbitrary real per-vertex prices q_v=ell_v−alpha_j p_v. The inequality automatically excludes zero/negative profits because lengths positive. The subroutine starts each round with fresh original b_v capacities, returns actual flows g_e with per-vertex load g_v<=b_v, and zero total flow iff the cheap graph is empty. No unit-capacity assumption.

Update accumulated shipment X_e+=g_e and simultaneously ell_v *= 1+eta g_v/b_v. Add to Z the accumulated positive profit sum_e w_e g_e. Test the stopping rule **after every nonempty round**: if D>=n W, terminate immediately (even if there still exist cheap edges). Otherwise if a round is empty, proceed to the next threshold alpha. This is the key difference from the unweighted clip construction: we do not have to reach min ratio>=1, and we prevent unbounded individual price growth relative to their own initial scales.

At any time before stopping D<n W. A single update multiplies each length by at most 1+eta, so even after the stopping round D<=(1+eta)n W. Therefore each vertex has

    ell_v / ell_v(initial) = b_v ell_v/(delta W)
                         <= (1+eta)n/delta.

Writing F_v = sum_round g_v/b_v, the concavity bound ln(1+eta a)>=a ln(1+eta) on a∈[0,1] yields

    F_v <= F_bound=ln((1+eta)n/delta)/ln(1+eta)
              =O(log(n+2)/eta²).

This bound uses no ratio of rewards, capacities, or lengths across vertices. In a phase an edge that remains cheap after t nonempty rounds was cheap in each earlier round; maximal shipment saturated at least one of its endpoints in each such round, charging its normalized load by 1 each time. Hence t<=F_u+F_v<=2F_bound. Every nonterminal phase ends after O(F_bound) rounds with no cheap edge (or the global D stop happens sooner).

Furthermore for the true optimum positive-profit shipment,

    OPT rho_min <= sum_e optimal_flow_e c_e <= D,

where rho_min is min_{positive-profit genuine edge} c_e/w_e. Before stopping, rho_min<=D/OPT<n W/OPT<=n. Thus when alpha reaches n, a genuine cheap edge exists as long as the D stop has not happened; that phase cannot end empty unless stop has occurred. Number of phases <=O(ln(n/delta)/ln(1+eta))=O(log n/eta²). Combined with the bound of O(F_bound) rounds per phase and expected Õ(n) maximal-flow invocation, total work Õ(n eta^(-4)), and accumulated support at most n positive transfers per maximal-flow invocation, giving the same conservative polynomial bound. This guarantees finite algorithms without making any assumptions about the spread of capacities or positive profits.

## 4. Value guarantee and weighted dual certificate

At phase start define L_0=delta, and L_j=alpha_(j−1) for j>0. Initial ratios are >=delta as proved. Every previous completed phase had no edge of ratio<=its threshold (maximal zero shipment), and lengths never decrease, hence throughout phase j each positive edge ratio >=L_j and every selected edge ratio <=alpha_j<=(1+eta)L_j <=(1+eta)rho_min. This approximate cheapest-ratio bound is still valid if the last phase stops early.

For one bulk round,

    D_new−D = eta sum_v ell_v g_v
            = eta sum_e c_e g_e
           <= eta(1+eta) rho_min sum_e w_e g_e
           <= eta(1+eta) D (round profit)/OPT.

All sums use pre-update lengths, so simultaneous updates sharing vertices do not require a sequential cheapest-edge argument. Multiplying, using 1+a<=exp(a), final D>=nW>=OPT and D0<=n delta W gives

    Z >= OPT ln(1/delta)/(eta(1+eta)).

Set F_actual=max_v F_v>0 and output shipment f_e=X_e/F_actual, which is feasible in the original capacities. Its profit Z/F_actual is at least

    OPT * [ln(1/delta)/ln((1+eta)n/delta)]
          * [ln(1+eta)/(eta(1+eta))]
      >= (1−2eta) OPT.

Here ln(1/delta)>=20 ln(n+2)/eta by construction, so the first bracket >=1−eta/10 and the second >=1−3eta/2. Both are analytic estimates, not computations of logarithms of input numbers.

For an explicit weighted dual, at each phase start save y_v=ell_v/L_j. Every positive edge satisfies y_u+y_v>=w_e; every nonpositive edge satisfies this since y>=0. Let U be the smallest of the dual objectives D_start/L_j and save its vector y. Certainly U>=OPT. In any round of its phase D>=D_start>=U L_j, so every selected edge has c_e<=(1+eta)L_j w_e and

    D_new−D <= eta(1+eta) D (round profit)/U.

Use this growth inequality to replace OPT by U in the previous lower bound on Z, leaving the Dstop/D0 ratio unchanged. The output profit P=Z/F_actual then satisfies

    (1−2eta)U <= P <= OPT <= U.

This is a real feasible potential/two-sided cover dual for the full graph, not a claim of an integral cover for arbitrary profits; edge prices w_e can be nonconstant. Zero-capacity vertices ignored initially may be assigned finite dual potentials as in Section 1 without changing objectives. All output shipments use real capacities and genuine eligible edges.

## 5. Operating model and limitations

Exact W is computed by sample-row rank selection and scalar filters; there is no search over arbitrarily large or small numeric scores. Initialization uses basic rational arithmetic W/b_v and delta generated by O(log n/eta) dyadic halvings, geometric thresholds multiply by 1+eta, and the stop compares D with nW. The algorithm uses field operations and exact comparisons on arbitrary reals and random bits; operation count polynomial in n and 1/epsilon, independent of reward/capacity ratios and coordinate spread. The multiplication and division by capacity are explicit; no unit-cost input-magnitude-dependent transcendental operation is required. The underlying geometric oracle still uses the original real-coordinate assumptions in the companion proof.

This theorem concerns optional maximum profit shipment with additive endpoint per-unit rewards, not arbitrary weighted arcs or exact fulfillment of prescribed demands. A negative reward edge is never required when shipping is optional, but could be necessary in a minimum-cost full-fulfillment problem. A Lagrange multiplier on total shipped mass alone would not automatically turn this approximate optional solver into an exact-demand feasible minimum-cost scheme, particularly if the required costs or profit gaps have unbounded numerical ratios; no such claim is made.
