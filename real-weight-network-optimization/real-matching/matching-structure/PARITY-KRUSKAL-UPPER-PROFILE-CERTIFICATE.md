# Universal parity-Kruskal error certificate for arbitrary upper profiles

## Theorem

Let G be critical on odd n vertices, costs arbitrary real. U(v)=minimum cost of perfect matching on G-v. Given any upper estimates p_v>=U(v), not necessarily obtainable as orders of a common polynomial or from a common matching, define lengths a_e=c_e+p_u+p_v.

Run ascending Kruskal on a_e. Count only merging two odd-cardinality connected components (odd+odd), and let A(p) be sum of their merging edge lengths. There are exactly (n−1)/2 counted merges in all; n odd connected. Ties do not affect A because equal-length events' total odd-count drop is invariant. Set

  Δ_odd(p) = Σ_v p_v − A(p).

Then

  max_v (p_v−U(v)) <= Δ_odd(p) <= Σ_v(p_v−U(v)).

In particular zero iff every p_v is exact. It is computable by one Kruskal sweep, O(m log m) comparisons, and yields a certified simultaneous additive error without any weighted or unweighted matching call (upper bound premise required). It differs from the ordinary MST-length error certificate in Karthik Gajulapalli, Minimum-Cost Matching in Catalytic Logspace, Hexagon 2612.08217v1 (Dec26 2026), Theorem4.2, https://hexagonmath.org/pdf/2612.08217v1: that theorem uses common Pfaffian orders and 2Σp−MSTlength, whereas ours is for *arbitrary* upper arrays, via parity-counted merge lengths. The underlying exact-profile blossom reconstruction is due to Gabow–Sankowski (arXiv:1304.6740, §5; expanded SJC 2021) and is recalled in KRUSKAL-CANONICAL-BLOSSOM-HIERARCHY.md, not claimed new here.

## Lower inequality via fixed-price completion

Choose K with 2K>=max_e a_e. Set y_v=K−p_v. Then residual demands r_e=max(0,y_u+y_v−c_e)=2K−a_e are nonnegative. Fixed-price laminar completion theorem proved in FIXED-VERTEX-PRICE-LAMINAR-COMPLETION.md gives minimum feasible internal odd-penalty C(y)=sum of r_e over descending Kruskal merges of two odd components. Descending r is ascending a, hence same odd+odd events. Starting all n singleton odd components, every odd+odd merge reduces odd count by two; odd+even and even+even leave count unchanged. Ending one odd component, exactly (n−1)/2 odd+odd merges. Therefore

  C(y) = (n−1)K − A(p).

For its realizing laminar feasible z, every near-perfect root lower bound is

  L_v = Σ_{u != v} y_u − C(y)
      = (n−1)K − Σ p + p_v − ((n−1)K − A(p))
      = p_v − Δ_odd(p).

As feasible dual bounds U(v) from below, p_v−U(v)<=Δ_odd. This part holds even if p not an upper array, but it then does not certify absolute error.

## Exact baseline and upper inequality

For p=U, true canonical structured family has h(B) as Kruskal merge height (after zero-layer collapse) and each nonroot multiplier h(parent)−h(B). Choose K at least max a_e/2 and shift the root gauge of exact critical-matching dual to y=K−U; the root price 2K−h(root)>=0. Its penalty attains every root optimum. Thus minimum fixed-y penalty yields L_v=U(v) (cannot exceed optimum), and preceding identity implies A(U)=Σ U.

Now for p≥U, all edge lengths a_e≥b_e=c_e+U(u)+U(v). For each real threshold t, the graph with a_e<=t is a subgraph of graph with b_e<=t. Adding edges can only merge components, and number of odd components cannot increase on any merge (parity cases above). Therefore odd component count at t for a is at least that for b. Equivalently cumulative number of odd+odd merge events through t, E(t)=(n−o(t))/2, is no greater for a than for b. This proves that each ranked odd+odd merge height for a is at least corresponding one for b, including simultaneous batches, even for negative lengths. Hence A(p)>=A(U)=ΣU, giving Δ_odd<=Σ(p−U).

For n=1 set A=0, U=0, Δ_odd=p_v, inequalities exact.

## Application to an approximate integer solver

Given arbitrary real costs c, round at some scale to bounded integers, and solve *minimum critical matching* (all-root version) on rounded graph, returning its structured blossom tree as in Gabow–Tarjan, Faster Scaling Algorithms for General Graph Matching Problems, §1.1. This is not merely one minimum perfect matching. The rounded blossom tree represents a feasible near-perfect matching M_v for each root v of the original graph. Compute p_v=c(M_v) in original costs, not rounded costs. It is an upper array automatically.

One need not materialize n witnesses. At each odd blossom B, its child quotient is a cycle with stored original endpoints. Suppose the actual-cost witness profiles F_child(u) were recursively computed for each possible missing port. For each cycle edge uv attach its actual original c_uv plus F_leftchild(u)+F_rightchild(v). For each omitted child j the alternating near-perfect cycle cost K_B(j) is uniquely prescribed by the stored cycle order; compute all these sums in linear cycle length using the recurrence on two-step rotation. Then F_B(v)=F_child(v)+K_B(child(v)), precisely the blossom tree recursive witness cost. Accumulate child range offsets on Euler leaf order and query only the two actual cycle-edge ports per child with Fenwick range add/point lookup. There are O(n) cycle records over tree; all p values at root computed O(n log n) exact arithmetic. Leaves 0, no infinity since structured tree supplies every port. Duplicate original parallel edge identities retained.

Compute Δ_odd. If zero, actual witness family is exact and no further refinement needed. If positive, maximum additive error certified by Δ_odd, so use epsilon=Δ_odd in APPROXIMATE-PROFILE-SAFE-BLOSSOM-FILTER.md to identify safe positive odd clusters and nonoptimal edges. This data-dependent precision can be much better than worst-case accumulation from rounding. Typical approximate weighted general matching results depend polynomially on inverse epsilon and do not automatically solve all-root; classical integer min-critical scaling solves all roots together in O(m sqrt(n alpha) log n log(nW)) (Gabow–Tarjan), so this is an implementable but not near-linear approximation strategy at large n.

## Scope and remaining direction

The certificate validates any supplied upper vector and supplies a matching-feasible lower vector p−Δ_odd by an explicit laminar completion. It is insufficient on its own to produce improved primal upper estimates. The current collective GE ascent theorem improves lower bounds without guaranteeing primal upper decreases until all quotients become critical. A near-linear sequence of monotone upper refinements or a batch edge/cut locking amortization is still open. No claim that arbitrary upper arrays satisfy Gajulapalli's ordinary full-MST deficit bound.
