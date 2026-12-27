# Static arbitrary-weight affine L1 fitting from strongly polynomial ratio-cycle and guarded gain

Research note, December 27. This is a reduction using two existing research candidates, not an unconditional new arbitrary-real MCF theorem. It removes arbitrary weight spread for STATIC ordinary affine fitting on general graphs. The clipped / protected-price and dynamic update versions remain separate.

## Statement

Let G have arbitrary fixed oriented physical edge records, net-outflow incidence B, arbitrary real costs c_e and arbitrary positive real weights a_e. Define

 F(p)=Σ_e a_e |c_e−(B^Tp)_e|, F*=inf_p F(p).

Assume the following two engines, in exact field model, for finite real residual capacities and signed costs.

1. Exact maximum positive cycle ratio D=max(0,max_C c(C)/Σ_{e∈C}1/u_e), where u_e>0 are residual direction capacities. Also a feasible shifted price is returned, or can be obtained by one signed real SSSP on costs D/u_e−c_e. The prior standalone candidate REAL-RATIO-CYCLE.md and DYNAMIC-REAL-RATIO.md claim deterministic strongly polynomial N·2^{O(log^{3/4}N (loglog N)^{1/4})} time. The theorem here is conditional on that precise candidate (or another exact arbitrary-real-time ratio engine), including no positive cycle handling.
2. The previously established guarded SCC approximate primal improvement: given feasible circulation, a bracket 0<T≤Δ≤H on its current optimum gap with H/T polynomial in input size, for a fixed constant η>0 find a feasible augmentation gaining at least (1−η)Δ, in nearlinear strongly polynomial work conditional on its existing real-cost bounded-integer/RHS and SCC routing ingredients. Use the exact version of that result with arbitrary real finite residual capacities; do not replace it by an integer-only gain primitive. This theorem's running time inherits all these candidate dependencies and is not an independent proof of them.

Then there is a deterministic static algorithm outputting p with F(p)≤2F* in O(log N) calls to each required engine, plus nearlinear arithmetic/record manipulation. Its complexity is independent of weight and cost spread. If F*=0 it returns an exact gradient price. An approximate ratio engine can also suffice if it supplies certified upper/lower factor bounds and a shifted feasible price, with appropriately more gain rounds.

## 1. Signed-box circulation dual

By ordinary LP duality,

 F* = max {c^T f : Bf=0, −a_e≤f_e≤a_e}.

The signed box can be converted to ordinary nonnegative finite-capacity variables by shifting the lower bound or representing both physical directions with bound a_e and antisymmetric costs. It is bounded and f=0 feasible. Antiparallel use cancels, preserving cost and balance. Work directly with signed f.

At current feasible f the positive residual directions are forward e with cap u^+=a_e−f_e (if positive), cost c_e, and reverse e with cap u^−=a_e+f_e (if positive), cost −c_e. Any feasible circulation correction can be represented sign-conformally on this residual graph.

## 2. A polynomial gap bracket

Let Δ=F*−c^T f≥0. Compute D as in engine 1. A directed simple positive cycle C of residual capacities u supports uniform augmentation min_C u. Since Σ_C1/u≥1/min_Cu, its gain is at least its ratio. Thus D≤Δ.

Conversely decompose an optimal difference f*−f conformally into at most m simple residual cycles (at each extraction some signed physical record disappears). For one cycle of mass α, α≤min_Cu and α c(C)≤D αΣ_C1/u≤nD. The bound also holds trivially if its cost is nonpositive. Hence Δ≤mnD. In fact an optimal difference can be chosen with nonnegative cycle costs, because deleting a negative cycle improves that optimum. This refinement is not needed. Loops count as length one, parallel edge identities retained.

If D=0, exact optimum is reached. Otherwise use T=D, H=mnD, meeting the guarded-gain engine's required polynomial ratio independently of numerical scales.

## 3. Fixed logarithmic number of gain rounds

Start f=0. Repeat the preceding ratio computation and guarded gain with η=1/2, or stop if D=0. Every completed gain step halves Δ. Initial gap is exactly F*. Therefore after ceil(log2(max(2,m)))+1 steps, Δ≤F*/m (with stronger factor if desired). Neither F* nor Δ is computed. No bit-length-dependent initial or final numeric bracket is used.

Compute D once more if needed. Then D≤Δ≤F*/m.

## 4. Extract a price, not just an approximate dual value

By definition of D, residual shifted gains c_direction−D/u_direction have no positive directed cycle. Let p be any feasible price satisfying

 c_direction−B_direction^T p ≤ D/u_direction

on every existing residual direction. One signed real shortest-path feasibility solve on negated shifted gains provides such p. This is the same feasible shift required by engine 1. No division by zero occurs: unavailable directions have no constraint.

Let r_e=c_e−(B^Tp)_e. Because Bf=0, c^T f=r^T f. On each physical edge,

 a_e |r_e|−r_e f_e = (a_e−f_e)r_e if r_e≥0,
                        (a_e+f_e)(−r_e) otherwise.

This is nonnegative. If its margin is zero, its value is zero regardless of residual price; otherwise the corresponding residual inequality bounds it by D. Summing yields

 F(p)−c^T f ≤ mD ≤ F*.

Since c^T f≤F*, the desired F(p)≤2F* follows. If F*=0, already D=0 and the same calculation gives F(p)=0.

This proof delivers a true price and exact magnitude certificate, not merely approximate circulation objective. The weights can have any positive real spread because they are finite box capacities; no unit expansion or dyadic numerical scan is needed.

## 5. Dynamic implications and explicit limitations

A current approximate dual f and price p are robust to all weights changing by at most a constant multiplicative factor: scale f down by that factor, while old p has at most its old objective times the factor. This does not give cheap updates when a small subset changes by a large factor, because its dual support may have to be repaired and the best objective may drop drastically. If weights shrink on a single physical record, clamping f violates conservation at two endpoints; their correction may use many original records. Nor does a single logarithmic-stage static gain invocation per update give a nearlinear TOTAL dynamic bound.

The useful precise interface is ordinary arbitrary-spread static affine fitting for any frozen graph, including a terminal quotient or weighted expander leaf. The existing protected price fitter demands comparison against a comparator after deleting k arbitrary exceptions; ordinary affine fitting alone does not imply that stronger property. It can be used as a component of a new robust/dynamic scheme, but that scheme must provide its own deletion stability, compact direction lift, and update accounting.


## Ratio bracket for the guarded construction
The bracket required in 11 is directly obtained from the shifted residual price: for minimization sign convention, each finite residual record satisfies r_dir >= -D/u_dir, so H = sum u_dir max(0,-r_dir) <= mD. Thus the supplied lower bound T=D and this feasible price meet the polynomial H/T guard hypothesis. For the maximizing convention negate costs. No arbitrary extra ratio between an unrelated H and D is assumed.
