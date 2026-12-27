# Exact real-cost flow with fixed bounded-integer feature rank

## Theorem (conditional on the integer-cost main algorithm)

Let a directed network of size N have arbitrary nonnegative finite real capacities and arbitrary real vertex balances. Write each real edge cost as
\[
c_e = \alpha^\top t_e + p_{\mathrm{tail}(e)}-p_{\mathrm{head}(e)},
\quad t_e\in\mathbb Z^d,quad \|t_e\|_\infty\le N^C,
\]
where C and d are fixed and the representation \(\alpha\in\mathbb R^d,t_e,p\) is provided. Given the deterministic exact strongly-polynomial N^{1+o(1)} algorithm for arbitrary real capacities/balances and bounded INTEGER costs described in DETERMINISTIC-DYNAMIC-ROUTING-HRG-DEBT.md and DUAL-TO-PRIMAL-CYCLE-KERNEL.md, this real-cost family admits the same time bound in field arithmetic/comparisons, returning both an exact primal optimum and exact original-cost dual (or infeasibility). No bound on alpha or potentials p is required. This does not handle unknown/arbitrary feature rank or an independent arbitrary real cost column.

## Proof

The gradient term has fixed total contribution \(p^\top b\) over every feasible flow, so first remove it and work with \(\bar c_e=\alpha^\top t_e\).

Use fixed-dimensional real-input Frank–Tardos sign compression (e.g. Fischer–Polak–Schmidt, arXiv:2610.10153v1, Corollary 3.3 and recursive construction) with integer test-vector bound \(M=4N^{C+1}\). It computes an integer vector \(a\in\mathbb Z^d\), \(\|a\|_\infty=N^{O_{C,d}(1)}\), such that
\[
\operatorname{sign}(\alpha^\top y)=\operatorname{sign}(a^\top y)
\quad\text{for all }y\in\mathbb Z^d,\ \|y\|_1\le d M.
\]
Select the standard FT parameter using this L1 bound (or choose a conservative larger bound). Sign includes zero. This uses fixed-d real field arithmetic (no claim of additive/comparison-only complexity); all integer coefficients have polynomial magnitude. Put integer proxy edge costs \(\widehat c_e=a^\top t_e\).

A residual path uses either original forward arc e or reverse copy with feature −t_e, cost −c_e. Every simple residual cycle has signed feature sum with L1 norm ≤dN^{C+1}; every difference of two simple residual paths has L1 norm ≤2dN^{C+1}. Accordingly both their cycle-cost signs and exact comparison/tie of their path costs are preserved by the proxy, regardless of which residual graph emerges. The same holds adding a zero-cost super-source.

A feasible flow is optimal precisely if its residual graph has no negative-cost directed cycle. Necessity is elementary augmentation; sufficiency follows by decomposing the sign-compatible difference to any other feasible flow into directed residual simple cycles. Because signs of every simple residual cycle are identical, a feasible flow is optimum under \(\widehat c\) iff optimum under \(\bar c\), and hence under c. Apply the main integer-cost algorithm to obtain an optimum x (or infeasibility). Capacities and balances remain exact real inputs.

For the original dual, form residual graph of x, omitting edges with zero residual capacity, and add a super-source to every original vertex at zero cost. Its proxy weights are polynomially bounded integers, and it has no negative cycles. Use deterministic near-linear negative SSSP for integer edge weights (*Deterministic Padded Decompositions and Negative-Weight Shortest Paths*, arXiv:2511.07859) and obtain a shortest-path tree with simple root-to-vertex paths. Since every true residual cycle has nonnegative cost, shortest distances over arbitrary walks are attained by simple paths. All simple-path comparisons and ties are preserved; hence the same tree paths are shortest under the true real weights \(\bar c\). Accumulate their true real sums to get distances D(v). From \(D(v)\le D(u)+\bar c_{uv}\) we obtain feasible reduced costs with price \(\bar q_v=-D(v)\) in the tail-plus incidence convention: \(\bar c_{uv}-(\bar q_u-\bar q_v)\ge0\) on all residual arcs. Restore original price \(q_v=\bar q_v+p_v\). For an original capacity edge with upper bound U, define upper-bound dual multiplier \(\mu_e=\max(0,q_{\mathrm{tail}}-q_{\mathrm{head}}-c_e)\). Forward residual arcs give reduced cost≥0 whenever x<U; reverse residual arcs give reduced cost≤0 whenever x>0. Consequently \(\mu_e(U_e-x_e)=0\), and \(x_e(c_e-(B^Tq)_e+\mu_e)=0\); the dual inequalities and complementary slackness hold including U=0. This gives exact original dual optimum and primal-dual equality. One can verify all conditions in linear work. No arbitrary-real negative shortest-path solver is needed.

Complexity: FT fixed-rank compression and proxy construction, one integer-cost MCF call, one deterministic integer negative SSSP, and linear real path reconstruction. All exact arithmetic/comparisons; no rounding of capacities, balances or real costs. If d grows, FT integer bound may exceed polynomial and the quoted integer solver dependence must be revisited. If the representation is unknown, finding it is outside this theorem. For d=2 or 3 this includes costs with a few independent real parameters and polynomial integer signed coefficients, not generic independent arc weights.
