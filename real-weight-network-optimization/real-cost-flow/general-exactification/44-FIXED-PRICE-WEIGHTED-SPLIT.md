# One fixed-price weighted exact split from approximate real MCF

Research note, December 27. This is a simpler local alternative to the capacity-normalized ghost potential. It requires the existing arbitrary-real ratio-cycle and guarded SCC relative-gain candidates, as specified in 41. It avoids arbitrary-spread dynamic affine fitting for THIS SINGLE stage. It does not bound total exact global stages.

## 1. Approximate primal plus actual feasible dual

Start any finite-capacity real min-cost flow instance, shift lower bounds to zero and let U_e be its true current widths. Supply b is fixed, feasible starting f0 given (e.g. a real feasibility maxflow). Let OPT be the exact unknown optimum, G0=c·f0−OPT.

For current feasible f form directed residual costs c_dir and positive residual capacities u_dir. Let

 D=max(0,max_C (−c_dir(C))/Σ_C 1/u_dir).

If D=0 no negative cycle remains, exact optimum. Otherwise conformal difference cycle decomposition gives D≤Δ≤nmD for Δ=c·f−OPT, exactly as in 41 with signs reversed. Hence guarded SCC relative-gain engine has polynomial bracket T=D,H=nmD, and O(log N) constant-gain rounds reduce Δ to at most G0/N^C for any fixed desired exponent C. Neither G0 nor OPT is queried; number rounds fixed by N and C.

Use final D and compute price p satisfying c_dir−B_dir^T p≥−D/u_dir for all available residual directions, possible because shifted residual costs c_dir+D/u_dir have no negative cycle. This is one signed real shortest-path feasibility computation or part of ratio engine.

For physical residual r_e=c_e−(B^T p)_e, true ordinary bounded-flow dual lower bound is

 d(p)=b^Tp+Σ_e U_e min(0,r_e).

Indeed c·x=b^Tp+Σ r_e x_e≥d(p) for all feasible x. In the cap-node paired formulation the two nonnegative slacks are max(r_e,0) and max(−r_e,0), obtained by choosing artificial-node price appropriately. Complementarity gap is

 G=c·f−d(p)
   =Σ_{r_e≥0} f_e r_e + Σ_{r_e<0}(U_e−f_e)(−r_e)
   ≤mD≤mΔ.

Each nonzero term is controlled by the appropriate reverse or forward residual constraint. Terms at a zero margin vanish. Importantly this is a TRUE feasible dual bound for the original objective, not a proxy shifted-cost dual.

## 2. Exact positive mates from one fixed price

For any true optimum x*, use the same physical gauge. It satisfies

 Σ_{r_e≥0} x*_e r_e + Σ_{r_e<0}(U_e−x*_e)(−r_e)
 =OPT−d(p)≤G.

Every summand is nonnegative, hence:

 - if r_e>0, x*_e≤G/r_e;
 - if r_e<0, U_e−x*_e≤G/|r_e|.

The computed approximate primal f itself satisfies these bounds too, since its total gap is G.

For a parameter Λ≥4, call e large if U_e |r_e|>ΛG. If positive r tighten its upper bound to 2G/r_e (or use any strict larger bound less than U_e); if negative r tighten its lower bound to U_e−2G/|r_e|. These exact real bounds preserve every true optimum, AND the current f is already feasible under all of them. The small remaining member of the cap pair is a ghost, with strict cap at most 2U_e/Λ. Its original complementary variable is truly positive, so can be contracted. Within a single cap node this is only merging q with one physical endpoint; its other residual/cost is retained exactly. If G=0, primal-dual optimality already known, no stage needed.

For a large record e the newly allowed objective variation is at most 2G; for every other record U_e|r_e|≤ΛG. Hence the objective range of the entire tightened feasible polytope is ≤mΛG, by summing edge-wise ranges in this gauge. Since G≤m G0/N^C, a sufficiently large C yields polynomial-factor shrink in range relative to initial gap.

If G0>0 and target shrink exceeds the mΛ factor, there must be some large record: otherwise c·f0−d(p)=Σ nonnegative cap-pair slack product at f0≤mΛG, while it is at least G0. Therefore stage yields at least one nontrivial tightening. If it occurs on an original unclassified pair, it yields a genuine original positive-mate contraction. If it occurs on an earlier ghost's tightened physical interval, it may only be another cap tightening.

No dynamic affine/CUT query, weight-scale normalization, or per-cap arbitrary-spread reporter is needed for this local split. All computations are exact arbitrary-real ratio, approximate primal gain, one true dual price, and an O(N) scan. The cap scale can be chosen individually using the actual slack.

## 3. Baseline and quotient interaction

The computed approximate primal f satisfies every new bound automatically. Hence the persistent correction-baseline quotient of 39 may start from f without a feasibility rerouting after this batch. Every newly ghosted cap is small relative to its original physical width, and baseline ghost departure from its preferred original bound is at most G/|r|. This avoids the large-Q obstruction for this batch. It does not guarantee f has two-sided abundant ambient residual margins. To obtain those one needs a center of the new capped domain or some other reserve argument. The static center of 36 and the stronger direct-center independent proof construction can supply such a center, at cost of a separate real feasibility/center computation.

## 4. Remaining exact global obstruction

Although each stage shrinks the feasible objective range by a chosen polynomial factor and every new original paired large record induces a real mate contraction, there is no bound on numeric spread of the remaining range. Old ghosts can be repeatedly narrowed; only their original mate contraction counts as structural progress. Even if every stage gives one genuine original contraction, O(N) full nearlinear approximate solves would still be quadratic. The result is a rigorous much simpler local split, and an exact weighted cap certificate without the heterogeneous cycle-error issue. A general exact strongly polynomial nearlinear or subquadratic solver needs amortized batch size, safe global rank progress, or dynamic local optimization of these tiny-price/tiny-cap cores. None is assumed here.

Candidate dependencies: guarded SCC arbitrary-real relative gain and exact arbitrary-real-time ratio cycle as listed in 41; if those engines are not established, this stage remains conditional. Approximate ratio bounds can be used with polynomial-adjusted bracket and feasible price, but exact candidate stated here suffices.


## Ratio bracket for the guarded construction
The bracket required in 11 is directly obtained from the shifted residual price: for minimization sign convention, each finite residual record satisfies r_dir >= -D/u_dir, so H = sum u_dir max(0,-r_dir) <= mD. Thus the supplied lower bound T=D and this feasible price meet the polynomial H/T guard hypothesis. For the maximizing convention negate costs. No arbitrary extra ratio between an unrelated H and D is assumed.
