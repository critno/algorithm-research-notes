# Signed real transit times and one-parameter difference-constraint feasibility

Private research supplement, 2026-12-27. This extends the original outer theorem of REAL-RATIO-CYCLE.md and its dynamic appendix DYNAMIC-REAL-RATIO.md (the first is a complete reduction under explicit fit-and-report interfaces; the second inherits candidate dynamic graph-decomposition lemmas). It does not assert that the underlying candidate was independently verified. All costs and transit coefficients may now be arbitrary signed real numbers, and no feasible parameter is supplied.

## 1. Problem and result

Let Bp on arc uv be p_u-p_v. Compute the full set I={lambda in R: c-Bp-lambda t >=0 for some p}. By the negative-cycle theorem, I is a closed interval, possibly empty, a singleton, a ray, or the whole line. We give a deterministic exact field-model reduction to the original fit, pure-point-direction, and message machinery, plus a real negative-cycle decision/witness engine. The bound remains N exp(O(log^(3/4)N (log log N)^(1/4))) under the same candidate dynamic implementation and the corresponding real SSSP engine. Rational inputs retain polynomial intermediate bit size.

If I is nonempty and has a finite upper endpoint lambda*, at least one simple directed cycle has positive t sum, and lambda* is the minimum c(C)/t(C) over such cycles. The converse holds: if I is nonempty and a positive-time cycle exists, the upper endpoint is finite. We protect every positive-time cycle tight at lambda*, not negative-time tight cycles. Infeasible instances are handled later, not silently included in the protection argument.

## 2. Interfaces

On the currently alive graph with positive weight vector w, use the norm ||z||=sum_e w_e |z_e|. The existing queries provide h=c-Bp-lambda t and Gamma, H=w.h with ||h||<=Gamma<=K inf_{x,mu}||c-Bx-mu t||; and point direction Bd/J of mass <=1, gain alpha=w.Bd/J>=0, such that |w.Bx|<=K alpha ||Bx|| for every x. Their pre-cancellation signal masses are bounded by Gamma and J.

Add a second independent instance of the existing dynamic price engine, with input first column t and second column zero. It returns q, T=t-Bq and L with ||T||<=L<=K rho, rho=inf_x||t-Bx||, and A=w.T. By DYNAMIC-REAL-RATIO §2.3 the zero second column gives ordinary single-column protection; §3.1, §3.3 and §4 therefore give precisely this weighted fit, implicit signed inner product, and pre-cancellation signal representation of mass <=L. It need not share the identical decomposition tree as the original price engine. Root weights/deletions are synchronized. The parallel union of the two report forests increases the root-leaf copies and per-query work by only a constant factor (if heights differ, sum the copy counts). Both messages are combined before any report/reset. For example, send h and a multiple of T, not a separate raw t signal: the latter could have much larger norm because t contains a large gradient. This is the reason for the extra fit.

Let K be a common loss factor, as in the original parameter selection. Assume 1<=K<=M, M>=2^16 a power of two covering N. Set
d_t=1/(100K^2), d_B=d_t/(100K), gamma=1/(20000K^4), eta=gamma/64.
We prove a uniform update with signed gain >=eta gamma, pre-cancellation mass <=eta, and nonpositive sum around each protected cycle.

## 3. One update

Assume the nonempty finite-upper-endpoint promise, and fix a potential p* at lambda*. Then r*=c-Bp*-lambda*t>=0. Put F=w.r*=||r*||. Gamma<=KF. If Gamma=0 stop. A protected positive-time cycle C implies L>0, since T(C)=t(C)>0. If alpha>=d_B/K, send Delta=eta Bd/J. Its gain is >=eta/(10000K^4)>eta gamma; every cycle sum is zero.

Otherwise let epsilon_B=K alpha<d_B, b=lambda*−lambda and D=B(p*−p+bq). The identity
 h=r*+D+bT
holds. By the definition of rho, |b|rho<=||h-r*||<=Gamma+F, including b=0 (in the nonzero case divide the gradient D by b). Hence
 |b|L<=K(Gamma+F),   ||D||<=Gamma+F+|b|L,
 |w.D|<=epsilon_B||D||.
Write V=H-bA=F+w.D.

Case A<=-d_t L. Send Delta=-eta T/L. Gain >=eta d_t, mass <=eta, and its sum on a protected positive-time cycle is strictly negative.

Case A>=d_t L. Since bA=H-V,
 ||D|| <= (1+1/d_t)Gamma+F+|V|/d_t.
Consequently
 V+(epsilon_B/d_t)|V| >= (1-epsilon_B)F-epsilon_B(1+1/d_t)Gamma.
Using Gamma<=KF and epsilon_B<=d_t/(100K), the right hand side exceeds 0.97F. This forces V positive and gives V>F/2>=Gamma/(2K). Define nu=(H-Gamma/(4K))/A. Because nu-b=(V-Gamma/(4K))/A>0, nu>b. Thus z=h-nu T has z(C)=(b-nu)t(C)<0 and weighted gain Gamma/(4K). The two separate signals have total mass <=Gamma+|nu|L<=(1+2/d_t)Gamma. Send Delta=eta z/((1+2/d_t)Gamma). Its gain is at least eta/(4K(1+2/d_t))>=eta gamma.

Case |A|<d_t L. The quotient bound gives
 |H-F| <= [epsilon_B(K+1)+d_t K](Gamma+F) = e(Gamma+F).
Here e<=0.012/K. Since |H|<=Gamma, F<=2Gamma, and since Gamma<=KF,
 H >= [1-e(1+K)]F >= F/2 >=Gamma/(2K).
Take nu=3K Gamma/L. Then |b|L<=K(Gamma+F)<=3K Gamma, so nu>=b. The two-component signal z=h-nu T has z(C)< =0 on protected C. Its gain is
 w.z >= Gamma/(2K)-3K Gamma d_t >=Gamma/(4K).
Mass <=(1+3K)Gamma. Send Delta=eta z/((1+3K)Gamma). Gain >=eta/(4K(1+3K))>=eta gamma.

These are all cases. In particular no division by a raw total signed transit is required. The only divisors are explicitly nonzero under the promise. The algorithm does not use lambda*, p*, F, rho, b, D or V; these are proof variables.

## 4. Potential and time bound

Use the exact same per-edge scale and report machinery as original REAL-RATIO-CYCLE §4, replacing delta by gamma and eta by gamma/64. For clarity, initialize s_e=1, w_e=1. Define a(s)=max(1/4,s) and f(s)=log a(s)+(s-a(s))/a(s). The potential Phi sums f(s) over original arcs, freezing a deleted arc's contribution. The algorithm never computes the logarithm. Send the complete increment and report on accumulated pre-cancellation mass. After a report, delete if s_e>M^4, otherwise reset w to floor(1/(M^-30 a(s_e))) M^-30. All frozen and unfrozen scales remain <=4M^4, since unreported displacement times w is <eta and the next update has mass <=eta; resets keep w>=M^-4/2. As in original §4,
 |1/a(s)-w| <= (gamma/8)w.
The only changed precision estimate is M^-26 << eta, now eta>=1/(1280000 M^4), still valid for M>=2^16. The Taylor bound
 f(s+x)-f(s)>=x/a(s)-2(x/a(s))^2
for |x|<=a(s)/2 gives Phi increase >=eta gamma/2 per step, using gain eta gamma and total weighted absolute increment <=eta. Thus Phi>=0. A nonnegative scale contributes at most 7 log_2 M, and a negative scale contributes at most -4|s|, so sum negative-scale magnitudes <=7M log_2(M)/4. A protected cycle's scale sum never exceeds its initial number of arcs (all updates have cycle sum <=0). At the first attempted deletion of any arc e on it, we obtain s_e<=n+7M log_2(M)/4<M^4, contradiction.

Therefore each protected cycle remains, and after at most
 Qmax=ceil(14 M log_2(M)/(eta gamma))+1 = O(M K^8 log M)
nonzero updates Gamma must be zero. At termination every surviving arc satisfies c=Bp+lambda t. Some original protected cycle survives, and its positive-time ratio is lambda*. Therefore lambda=lambda*. A positive-time surviving cycle, if required, is found by the real negative-cycle witness solver on weights -t. Validity of the returned endpoint is verified on the original graph using c-lambda t, not only the surviving graph.

The report forest and fixed short root grid are unchanged. At most 2Q true reports; leaf wakeups charged to total pre-cancellation absolute mass as before. Running the two query engines in parallel with the same root updates and combining signal forest leaf counts incurs constant factors rather than a new exponent. Original appendix §6 bounds the total by (M+Q+1) W^{O(1)} Z^{O(H)} B_0^{O((g_game+1)^2)}, where log K, log W = O(log M/H) and H=Theta((log M/log log M)^{1/4}). Replacing K^4 by K^8 preserves the exponent. Original appendix §7 bounds field bit sizes: the added engine's first column is original t, second zero; its fit and A use the same formulas. New scalar nu and normalization use only a constant number of such returned values and fixed grid weights; history messages remain linear operations in stored fixed coefficients. Therefore rational bit size remains polynomial. Exact message evaluation is sufficient; no approximation to H or A is invoked. Small-size asymptotic parameter checks can fall back to enumeration of simple cycles under a fixed size threshold.

## 5. Removing the feasible-interval promise

We only need exact negative-cycle decision on ordinary real weights for the following wrapper. First determine whether the graph has any positive-time simple cycle by a negative-cycle query for -t, and any negative-time simple cycle by a query for t. If neither exists, every cycle has t sum zero. Return the whole line if c has no negative cycle, and empty otherwise.

If positive-time cycles exist, attempt the upper-endpoint algorithm with a prescribed deterministic Qmax and the original finite graph-maintenance time bound (cap work as well if the dynamic implementation needs an explicit budget). Should a nontermination, division by zero, empty alive graph, invalid weight/grid condition or other failed invariant occur, return FAIL, not an arbitrary parameter. On every promised nonempty case the proof above prevents failure and ensures termination at lambda*. If a candidate lambda is returned, independently test that c-lambda t has no negative cycle in the original graph. If the test rejects, or FAIL occurred, the interval is empty: this is the contrapositive of the promised theorem. If the test accepts, the interval is nonempty and the promised theorem applies, so this value is its finite upper endpoint. No infeasibility certificate beyond this proof is needed for correctness; a certificate can be generated separately if demanded.

If the graph has no positive-time cycles, its nonempty feasible interval is unbounded above. If negative-time cycles exist, apply the same algorithm to -t; the finite upper endpoint of the mirrored problem is minus the finite lower endpoint of the original problem. Otherwise a feasible interval is unbounded below. If both sides finite, computing both gives the full interval, with equality recognized exactly. The verifier can produce a feasible potential at any returned finite endpoint via ordinary exact real SSSP to a common sink.

This wrapper never treats a general signed-time positive-cycle ratio optimization instance with no feasible parameter as solved. Such unrestricted simple-cycle optimization can be NP-hard. It solves the difference-constraint feasibility/interval problem, precisely because empty instances can be certified by a promise-sensitive bounded attempt and an independent feasibility test.

## 6. Simpler independent reduction if an interior feasible parameter is known

For comparison, suppose lambda0 is a known interior point of a nonempty feasible interval. Choose p0 and r=c-Bp0-lambda0 t>=0. All cycles in the zero-r subgraph have both t(C)=0 and r(C)=0: otherwise moving lambda slightly toward one side gives a negative cycle. Reweight t on this subgraph to T=t-Bq>=0 there, by exact real shortest distances (extend q to all vertices). Choose K0>max_{r_e>0}(-T_e/r_e), K0>0. Then t'=T+K0 r>=0 everywhere. For a positive-time cycle C with r(C)>0, transformed ratio r(C)/t'(C)=q/(1+K0 q) where q=r(C)/t(C)>=0. It is strictly increasing in q and <1/K0. Cycles of r=0 also have t=0 and hence t'=0; cycles of nonpositive t and positive t' have transformed ratio >=1/K0. The ordinary nonnegative-time ratio solver returns a transformed ratio x. If no cycle exists or x>=1/K0, upper endpoint is infinite. Otherwise upper endpoint is lambda0+x/(1-K0 x). This proof uses only the original ratio theorem and negative-cycle-free shortest path primitive. The unknown-anchor signed filter avoids needing such an interior point, including singleton intervals.
