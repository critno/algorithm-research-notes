# A margin-free dual support potential with ghosts: exact tiny-flow / low-price split

Research note, December 27. This is a genuine single near-linear deterministic stage for arbitrary real costs and balances, assuming the existing dynamic protected-price/direction interface from the Matoya 2/3 candidate (not a claim of a better exponent or a complete unrestricted min-cost flow algorithm). It combines Song–Yue-shaped potential with a new ghost continuation rule, producing exact safe caps AND an actual small residual-price range on every remaining nonexception arc. The original objective is retained exactly, including all expensive ghost variables.

## 1. Problem, normalization and invariant

Use incidence B net outflow. Given uncapacitated transshipment min c·x s.t. Bx=b,x≥0, nonempty bounded feasible set, arbitrary real c,b. Finite capacitated MCF reduces to this via standard arc-node q_a: for a=(u,v) capacity U_a, node q_a has supply U_a, arcs q_a→u (slack) with observed flow U_a−f_a and zero cost, and q_a→v (physical) with observed flow f_a and original cost c_a. Original b_u adjusted by subtracting Σ_{a out of u} U_a. This is the net-outflow form equivalent to Song–Yue §1.2 and §8.2, Hexagon 2612.06531v1. Every q_a pair satisfies x_left+x_right=U_a exactly. Ignore zero-capacity pairs. Normalize b by B_+=Σ positive b, so original feasible flows ≤1, and c by Cmax=max |c| so |c|≤1. All subsequent normalized quantities are restored by these two positive true-real multipliers. If B_+=0, bounded feasibility implies only zero flow. If Cmax=0, one feasibility flow solves. Bounded feasible set implies the original uncapacitated directed graph has no directed cycle (a nonnegative cycle could be added arbitrarily); therefore all feasible flows decompose into source-sink paths with total B_+, proving the upper bound before any contraction. We compare only projected ORIGINAL optima after contractions, not arbitrary flows of the potentially relaxed quotient.

Let N≥64 bound current and original graph size, including arc-nodes. Choose any original optimal dual y* with r*=c−B^T y*≥0 and r*_e≤Rmax=2N+3. Existence of this polynomial upper bound after normalization is elementary: take any original optimal x*, residual graph forward costs c and reverse −c on its positive edges; no negative directed cycle. Shortest distances from a zero-cost super-source are between −N and 0, so their negation gives the price, tight on all x*-positive edges and feasible everywhere. ANY original optimal primal x* is complementary to this SAME y*, i.e. x*·r*=0. We never compute these comparators in the split stage, and no positive lower bound on x* or r* is assumed.

Maintain a graph with two types of records:
 A active, with positive coordinate z_e and potential term;
 F ghosts, still present as original physical variables (not forced to zero), with a proven upper cap U_e on their flow in EVERY original optimum. Ghosts have fixed small control weight for gradient fitting, no support-coordinate update, and cannot trigger another event.

Whenever some edge is proved positive in every original optimum, select/extend a spanning contraction forest and use exact original cost offsets to contract it, aggregate b, update c on surviving original records. This is precisely Song–Yue Lemma 7.6 p.49 algebra: r* on survivors remains unchanged since contracted edge is truly tight; x* restricts to a feasible projected original optimum; all statements apply simultaneously to every original optimum. If a noncontracted physical arc becomes loop, c'_e=r*_e≥0; if >0 then original optimum x*_e=0, if zero can drop its quotient variable for dual progress (not asserting original flow zero). Preserve IDs for original primal recovery. Removing loop terms is safe; gradient uses none, their potential terms are nonnegative. A final solution must lift via exact original optimal dual and feasibility on tight graph, or by an independently justified canonical lex reconstruction; arbitrary quotient primal choices need not lift nonnegative. The present theorem is optimum-preserving decomposition, not the final solver.

## 2. Dynamic protected-price direction interface

Use the exact abstract joint interface already shown in the Matoya 2/3 proof, 05_封顶副本与动态转例外.md §§5–6 (see also 04_isolation/JOINT_PROGRESS): on a current graph, arbitrary real edge costs c, positive polynomial-range weights l and component-balanced vertex gain d, return a real price y, residual p=c−B^Ty and charge Γ≥L(p), with

    L(q)=Σ_e l_e|q_e|,
    Γ ≤ K L(c−B^T v)   for every vertex price v.

Also return gradient direction f_0=B^T v_0 and charge J_0≥L(f_0), with ρ_ans=|d·v_0|/J_0 (0 if degenerate). The simultaneous joint guarantee, absorbing numerical constants into K≥1, is

    |d·(v−y)|≤K ρ_ans L(c−B^T v)   for every v.

The original protected-price dynamic engine provides these values/compact directions and preserves true costs with exact arithmetic, plus lazy weighted reports. Let K be a fixed rounded-up subpolynomial factor and T(N) the subpolynomial work factor per structural, point-gain, query or significant edge-update/report unit from that engine. Existing 2/3 proof has K,T=2^{O(log^{2/3}N(loglog N)^{1/3})} for polynomial control weights and suitable numerical parameters. This note does NOT independently reprove that entire engine. One can instead use the exact abstract CUT/AFFINE ROUTE of the dual Song–Yue note 32, with factors A,K and the analogous inequalities. Only one price/direction joint interface is needed here; no new fully dynamic mincost flow call.

Choose τ=1/(8K), ρ=1/(64K), step η a sufficiently small fixed fraction of τ (e.g. τ/100 after control quantization). Every ghost e has weight l_e rounded UP to the next allowed positive control-grid value ≥U_e/ρ, at most twice that number. Thus for every original optimal x and every signed edge array h,

    |Σ_{F} x_e h_e| ≤ ρ Σ_F l_e |h_e|.

This is the exact ghost error budget, independent of ghost cost magnitude. Active weights depend on z as below. The gain is d=b−B_A l_A (ONLY active weights subtracted, unlike ordinary dual filter on all arcs). It is balanced in every current component because original projected optimum flow exists and edge gradient terms are balanced. On adding ghost, only two endpoint gains change (remove l_e from B_A l_A); updating its weight to l_F is one ordinary graph weight edit. Contracting known positive mate shifts costs/edges and aggregates b, update d accordingly.

## 3. Active potential and safe ghost events without primal margin

Choose polynomial M=N^C with a sufficiently large absolute constant C (take a power of two within factor two, C=40 more than enough below, with subpolynomial K eventually <N). δ=N^{-4}, z_min=δ/N³. For active records initialize z=δ and penalty

    ψ(z)=δ/z−1 for 0<z<δ;    ψ(z)=−ln(z/δ) for z≥δ,
    w(z)=max(1/z,δ/z²).

For each ORIGINAL optimal x* (projected as graph changes), define analysis potential

    Φ_x(z)=Σ_{e∈A}[ x*_e z_e+ψ(z_e)+ln(2M/δ)].

For z≤2M each summand is nonnegative. Initially Φ≤Φbar=16(C+5) N⌈log_2 N⌉, using x*_e≤1 and ln≤log₂ on numbers≥1, sufficient constants for rounded N,M. Keep l_e a relative approximation of w(z_e) with stale/refreshed tolerance as in Song–Yue Definition7.15 and Lemmas7.16,7.18–7.21: relative O(η) using short control grid for z∈[z_min,2M]. The original proof's scalar Taylor inequalities can directly be reused with x* in place of r; for clarity, w changes relatively O(η) on a step with |∆z_e|≤η/l_e, since l_e≈w(z_e) and zw(z)≥1, and |(ln w)'|≤2/z. Hence quadratic penalty error ≤O(Σ l_e² ∆z_e²)≤O(η²), and derivative staleness error ≤O(η)·Σ l_e|∆z_e|=O(η²). Pick a sufficiently small constant fraction eta of τ so these errors are < (τ/10)η. Guard z_min because ψ(z_min)=N³−1≫Φbar; no z can approach it in a decreasing-potential execution, even with one-step relative overshoot. Guard upper 2M by refreshing at threshold M, each step relative O(η). True x* term is linear, so no upper bound on derivatives beyond these polynomial controls is required.

When an active edge reaches exact z_e≥M, before removing coordinate the nonnegative summand satisfies Φ_x≥x*_e z_e for EVERY original optimum, so x*_e≤Φbar/M=:U_early. Declare e a ghost with EXACT preserved cap U_early (or strictly larger dyadic cap if desired). Remove its coordinate and term, leaving comparators unchanged and potential nonincreasing. Its ghost weight is within factor two of U_early/ρ, positive polynomial range. It remains in the graph with the original objective and true cap information but is ignored by future active updates. Thus no repeat threshold on an already classified variable.

If e belongs to an unclassified q_a capacity pair and U_a>U_early, the other arc's true flow is ≥U_a−U_early>0 in EVERY original optimum. Contract that mate exactly (add to true contraction forest); delete its active coordinate/term if present. If it was already ghost and its upper cap is less than this lower bound, impossible by comparators, otherwise contraction still valid from positivity. The pair now replaced by one small residual variable; actual original capacity/balance objective retained via recorded exact constraints and recovery. Do not contract an arbitrary tiny-positive slack approximation.

## 4. Descent accounting with fixed ghost edges, no comparator swap

At each query use d=b−B_A l_A and full graph l (active weights plus ghosts). For a gradient direction f=B^Tv we have EXACT identity

    (x*_A−l_A)·f_A = d·v − x*_F·f_F.

because B_A x*_A+B_F x*_F=b. This is why no approximate b substitution, rerouting proximity or recomputation of unknown x* is required when a ghost is created. Its contribution is bounded by ρ L(f). True-positive contractions preserve this identity by incidence aggregation and exact offsets.

If ρ_ans≥τ, orient returned gradient f_0 negatively and set mass D=J_0. Then (x*_A−l_A)·f_A≤−τ D +ρ L(f)≤−(τ−ρ)D.

Otherwise use affine residual p=c−B^T y as direction with mass D=Γ. Note p−r*=B^T(y*−y) is a gradient. Set H_actual=L_F(r*), H=(Rmax)Σ_F l_e (a known upper bound, using original normalized Rmax unchanged under true contractions). Complementarity and r*≥0 imply

 (x*_A−l_A)·p_A
   = −L_A(r*)+(x*_A−l_A)·(p_A−r*_A)
   = −L_A(r*)+d·(y*−y)−x*_F·(p_F−r*_F)
   ≤ −L_A(r*)+(1/8)L_full(r*)+ρ[L_full(p)+L_full(r*)]
   ≤ −(7/8−ρ−ρK)L_full(r*)+H
   ≤ −(3/4)L_full(r*)+H

for the stated K≥1, ρ=1/(64K). The second-to-last inequality uses L(p)≤Γ≤K L_full(r*). If Γ≥4K H and Γ>0, then H≤Γ/(4K)≤L_full(r*)/4, so active derivative≤−L_full(r*)/2≤−Γ/(2K), even stronger than gradient branch. Otherwise STOP with current real price y, charge Γ<4KH (allow equality / zero Γ using non-strict bound), whose actual active residual mass obeys L_A(p)≤Γ. The case H=0,Γ=0 is exact gradient (no ghosts).

For a valid descent direction, update ONLY active z_e←z_e+η f_e/D. Its weighted movement is ≤η since full L(f)≤D. The analysis linear decrease ≥η(τ−ρ) is universal for every original comparator, and the rounded/stale Taylor errors smaller than ητ/10 give strict Ω(ητ) descent. Thus the potential upper bound holds simultaneously for all original optima across all steps, not just one selected proxy. Each ghost or true contraction removes nonnegative terms. There are at most O(N K² log N) descent steps (C fixed) and O(N) ghosts/true contractions. Significant active weight refreshes charged to weighted movement O(total movement/η)=O(steps), as in SY. A dormant ghost need no further coordinate updates; the existing full-direction reporter can ignore its target signal or accumulate it without changing graph weight. Total full-direction weighted movement already≤η per step including ghosts; if a reporter still sends ghost notifications they can be charged same way, and exact stale controls matter only on active edges. Since all new ghost weights and active controls lie in polynomial range (U_early≈NlogN/M, ρ=N^{-o(1)}), this uses the previous dynamic interface without unbounded capacity copies. Physical contraction costs O(N log N) incidences via union-by-size and exact price offsets, same as SY Lemma7.9; change ghost weights and gains only at corresponding events. Therefore total stage work N·K^{O(1)} T(N) polylog N, i.e. the existing 2/3 deterministic subexponential overhead if that Matoya interface is taken as established. Arithmetic independent of b,c magnitudes; only normalization ratios are true real arithmetic. No claim about a new published implementation of the abstract interface.

## 5. Stronger final split: all remaining main costs truly small, not just weighted fit

At stopping, known ghost weights sum ≤2m U_early/ρ. Hence

    Γ≤4K H ≤ O(K Rmax N Φbar/(ρ M)).

Take a threshold T0=M^α for fixed 0<α<1, e.g. T0=√M (choose powers of two). Add every STILL active arc with exact z_e≥T0 to the final ghost set, using cap U_late=Φbar/T0. No more descent needed for this late batch. Safety again holds for EVERY true optimum since its nonnegative potential term ≥x*_e z_e. Now every remaining main arc has z_e<T0; its stale rounded l_e≥1/(2T0) (if z<δ use w=δ/z²≥1/z). The actual stop price on each such main edge satisfies

    |c'_e−(B^T y)_e| = |p_e| ≤2T0 Γ
                  ≤ O(K Rmax N Φbar T0/(ρ M))
                  = Rmax·poly(N,K) M^{α−1}.

This is a genuine uniform residual scale reduction on the MAIN graph, not the earlier false inference multiplying Γ by M. With C=40, α=1/2 and K=N^{o(1)}, the right-hand side is ≤N^{-10} in normalized initial units for large N (Rmax=O(N), Φbar=O(N log N), ρ^{-1}=64K). Total cap of ALL ghosts (early and late) is ≤N Φbar/T0=N^{-18+o(1)} here. Constants may be enlarged for small N / chosen α. Both scales are polynomial, magnitude-independent decreases.

If a late ghost belongs to an unclassified capacity pair with normalized U_a>2 U_late, its mate is positive ≥U_a−U_late>U_late in every original optimum. Potential then forces z_mate< T0 (since any active x*_mate z_mate≤Φbar), so it is a MAIN edge with small residual at stop price. If it was ghost already its known upper cap≤U_late contradicts positivity; if contracted earlier no further contraction needed. Contract all such true-positive mates simultaneously by selecting a forest. To make price y compatible with their exact real costs, add a correction potential integrated along this forest: residual differences on contracted edges ≤the main bound, so endpoint corrections ≤N times that bound, and every other main residual increases at most2N times bound. The resulting actual main cost range remains ≤N^{-9} (or choose larger C). Ghost costs may also shift by those exact offsets, but are retained exactly with their safe caps. No artificial reverse cost approximations or flow changes required.

Summary of one stage:
- exact safe caps on a ghost set F; Σ U_e≤N Φbar/M^α;
- all remaining main arc costs, after exact offset contraction plus one common true price gauge, have absolute magnitude ≤Rmax poly(N,K) M^{α−1};
- exact contractions of every proven positive capacity mate whose cap exceeds twice the ghost bound;
- objective and original optimal face attainable preserved exactly, including high true ghost costs times tiny real flows; no rounding of those costs and no forcing ghosts to zero.

If no ghosts and stop, Γ=0 and all remaining costs gradient, exact optimum found by feasibility as in 32. If active set vanishes, main graph empty, all remaining variables safely capped; handle all balances/costs in ghost residual exactly. Otherwise stage ends in a weighted H exception certificate converted into the above actual split. It is NOT a proof that one may simply discard ghosts or that a bounded numerical main scale suffices to solve exact costs without further work.

## 6. Global integration and the unresolved amortization

This stage allows exact support-safe progress with no discrete margin and no comparator demand perturbation, unlike simply guessing support arcs or restarting on a rounded RHS every small-cap event. But the output is a genuinely MIXED instance: potentially many tiny-cap high-price ghosts, plus many arbitrary-cap low-price main arcs. Both still contribute to the exact optimum. If ghost endpoints small and a separately certified residual backbone has all relevant finite residual capacities >total ghost correction mass, the exact terminal metric closure (or prior 08 abundant-distance-cover) can eliminate main ambient without scanning its costs repeatedly. The stage alone does not guarantee this capacity margin or small ghost count, especially for highly heterogeneous original capacities. It is also possible that only O(1) high-capacity mates really contract while many unpaired tiny vars or lower-cap pairs become ghosts. One cannot multiply a static O(N subpoly) stage by an unbounded number of global refinements and claim near-linearity.

Potential further avenue: introduce per-capacity normalization s_e=U_a z_e for initial capacity pairs, with penalty ψ(s_e) and l_e=U_a w(s_e). Then x_e/U_a≤1 and a threshold certifies relative tiny member x_e≤Φbar U_a/M for arbitrary U_a, hence every paired event yields opposite-positive contraction. However control weights l_e now have arbitrary scale spread tied to real U_a; the existing Matoya protected-price dynamic theorem requires polynomial range, so a scale-free norm/terminal-lifting generalization is essential. Also ghost budget Σ U_a r* may be huge and global output cost residual must be normalized carefully. Do not silently use per-pair normalization as an already solved algorithm.

The new stage can be combined with 34 all-scale cost/flow bridge and series-pattern certificates after any rounded cost solve to obtain additional exact contractions, and with the prior guarded SCC gap approximation to process tiny correction budgets. The remaining main research question is total mixed core volume / multiscale scheduling that retains exact ghost optimization, not correctness of the individual ghost continuation and final split.
