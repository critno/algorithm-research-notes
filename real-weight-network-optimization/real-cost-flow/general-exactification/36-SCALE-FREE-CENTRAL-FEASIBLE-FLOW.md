# Scale-free central feasible flow via weighted SCC thresholds

Private Dec 27. This is a self-contained deterministic theorem, conditional only on an exact real-capacity maxflow algorithm of the desired running time (Song–Yue Hexagon 2612.06531v1 Theorem8.1 candidate provides N^{1+o(1)}). It is independent of any arbitrary-real cost optimization. It gives simultaneous per-arc multiplicative approximation of feasible maxima AND feasible slack maxima on all arbitrary numerical scales. No minimum positive balance or capacity margin.

## Statement

Given directed graph with m physical arcs, n vertices, arbitrary finite real bounds L_e≤U_e, arbitrary real divergences b, find feasibility or return a feasible flow x^c such that for every feasible y and every physical e,

  x^c_e−L_e ≥ (y_e−L_e)/[(m+1)(2m+1)],
  U_e−x^c_e ≥ (U_e−y_e)/[(m+1)(2m+1)].

Time O(T_maxflow(N)+N log N) arithmetic/comparisons, plus input scan, using two exact feasibility/maxflow calls on O(N) graph size, N=n+m+2. Every positive feasible margin, even arbitrarily tiny, is positive at x^c. The ratio is O(m²); no claim to optimal constant. Parallel arcs and repeated endpoint pairs retain original IDs.

For uncapacitated nonnegative transshipment with nonempty bounded feasible set, let B_+=Σ positive b. Every feasible nonnegative flow has x_e≤B_+ because the support cannot include a directed cycle (otherwise feasible set unbounded), and path decomposition bounds each arc by total supplies. Impose upper B_+ exactly without excluding any feasible flow; then theorem applies. For an unbounded feasible set, the stated finite centrality against all feasible vectors may be impossible (feasible max infinite); a caller must impose a proven finite bound preserving the desired optimum or restrict to a bounded face. Arbitrary finite capacity MCF directly within scope.

## 1. Shift lower bounds, one initial witness

Subtract L from all variables and adjust b by B L. Work with 0≤x≤u, u=U−L. Feasibility is standard real maxflow after adding super-source/sink with capacities positive/negative demands; exact feasibility or a cut certificate. If m=0 or all capacities zero, trivial. Obtain ANY feasible witness x0.

For each physical e=(u,v), include residual forward direction e⁺=(u,v) with cap u_e−x0_e if positive, reverse e⁻=(v,u) with cap x0_e if positive. Distinct physical records remain distinct. A self-loop with finite bounds can be assigned midpoint directly (independent balance), so preprocess it; no negative-cost issue here because feasibility only. Define λ_a for each residual direction as largest positive threshold t≤cap(a) such that endpoints of a are in the same SCC of the directed graph consisting of all residual arcs with cap≥t, or zero if no positive threshold. An absent residual direction has λ=0.

All λ computable in O(N log N) by sorting positive capacities and offline incremental SCC merge hierarchy, inserting equal capacities atomically in descending order. At first mutual connectivity timestamp for endpoints, take its capacity threshold, then λ_a=min(cap(a), endpoint-connectivity threshold). A standard divide/contract recursion proves linear volume per threshold depth: at midpoint compute SCCs of arcs activated by then; internal edge records/query endpoints go only to earlier-time recursion within that SCC, crossing edges go only to later recursion on contracted quotient. An arc internal but activated after midpoint is irrelevant to earlier time and to later contracted graph, discard. Already-contracted loops/query pairs resolved at corresponding earlier timestamp. Drop isolated vertex slots without incident edge/query; initial n separately. Each record passes at most one time-half child per depth, O(log number of distinct capacities). This is the same offline SCC lemma as note 34 (and SWAT2026 Incremental Strongly Connected Components with Predictions, DOI 10.4230/LIPIcs.SWAT.2026.17, offline version). Equal-valued insertion groups never queried mid-group. True real capacities only sorted and compared.

## 2. Upper bounds on all feasible maxima from λ

For any feasible y, h=y−x0 is circulation in signed physical coordinates. Orient each nonzero h_e along its sign residual direction, attach magnitude |h_e|. This nonnegative circulation admits sign-conformal simple directed cycle decomposition by repeatedly subtracting the minimum remaining magnitude; after each cycle at least one nonzero physical record disappears, so at most m cycles. Every cycle augmentation amount θ is bounded by each participating original x0-residual capacity, because the total conformal change of that physical direction is within its cap. Hence every cycle containing residual arc a witnesses mutual reachability at threshold θ and cap(a)≥θ, so θ≤λ_a.

For forward e, summing cycles carrying e⁺ gives

  y_e ≤ x0_e + m λ_{e⁺} ≤ (m+1) max(x0_e, λ_{e⁺}).

If y_e≤x0_e already, same bound trivial; absent forward direction λ=0. Symmetrically

  u_e−y_e ≤ u_e−x0_e + m λ_{e⁻}
           ≤ (m+1) max(u_e−x0_e, λ_{e⁻}).

These are valid simultaneous upper estimates of all feasible maxima/slack maxima. They use no expensive all-pairs maxflow. Problem of trivial reverse/forward two-cycle may make λ overestimate true single-edge flexibility, but does NOT invalidate these upper bounds.

## 3. Individual witnesses and why trivial two-cycles do not spoil centrality

For every e there exists feasible x^(e,+) with

  x^(e,+)_e ≥ max(x0_e, λ_{e⁺}).

If λ_{e⁺}≤x0_e, choose x0 (no cycle needed). If λ_{e⁺}>x0_e, then at threshold λ the reverse mate of this SAME physical e has capacity x0_e<λ, so is ABSENT. Forward e⁺ is present and its endpoints are mutually reachable. Take a SIMPLE path v→u in that threshold graph; it cannot contain e⁺ itself (would visit u before final and repeat v), and cannot use its reverse mate because absent. Appending e⁺ forms a simple directed cycle whose every capacity≥λ. Augment exactly λ. The cycle cannot traverse both directions of another physical record unless it were a two-cycle of that record alone (incompatible with containing e⁺ of a distinct record); in any case cancellation of opposite traversals is safe. Thus new feasible x_e=x0_e+λ≥λ. Parallel physical arcs with opposite endpoint labels are not excluded, correctly: augmenting on them is a legitimate physical flow change.

Likewise for every e there is feasible x^(e,−) with slack at least max(u_e−x0_e, λ_{e⁻}). If λ_reverse>old slack, forward mate cap=u−x0 is below threshold and absent, so a conformal decreasing cycle exists; otherwise x0 suffices. This resolves the usual dynamic one-fault SCC complication: the problematic same-record two-cycle is harmless precisely when a known existing margin already dominates λ.

WE NEVER COMPUTE these witnesses individually. They prove simultaneous feasible bound intervals.

## 4. Averaging feasibility, second exact maxflow

Let a_e=max(x0_e,λ_{e⁺}), d_e=max(u_e−x0_e,λ_{e⁻}), D=2m+1. The mean of the 2m per-direction feasible witnesses plus x0 is feasible by convexity. Nonnegativity of flows and slacks shows simultaneously its f_e≥a_e/D and slack≥d_e/D. Consequently the following bound-constrained original flow problem is feasible:

  a_e/D ≤ x^c_e ≤ u_e−d_e/D,   Bx^c=b.

Invoke one ordinary exact real-capacity feasibility/maxflow (shift these new lower bounds and capacities). No witness enumeration. Combine §2:

  y_e ≤(m+1)a_e ≤(m+1)D x^c_e,
  u_e−y_e≤(m+1)d_e≤(m+1)D(u_e−x^c_e).

Restore original L. Every operation is true addition/division by integer/comparison and exact maxflow blackbox; no bit-length dependence beyond normal strong-poly rational intermediate guarantees (new bounds use input sums, divisions by O(m), and returned flows). This completes theorem.

## 5. Direct consequences for exact MCF stages

(1) Tighten feasible variable intervals immediately using §2: all y_e lie in

 [max(0,x0_e−mλ_{e⁻}), min(u_e,x0_e+mλ_{e⁺})].

This is genuine exact equivalence of feasible set, not approximate. If all feasible flow of one member of arc-node capacity pair is strictly below that pair's capacity, its opposite member is positive in every feasible flow, hence true-cost optimum, and can exact-tight-contract (use relevant positive-pair proof). One can detect this from central x^c: if K_c x^c_e<u_pair then every feasible x_e<u_pair, where K_c=(m+1)(2m+1). Analog for slack. If known lower bound on margin already positive, contract as appropriate. Remaining unresolved pairs have both center members at least u_pair/K_c (unless actual current transformation missing mate).

(2) If an optimal primal/dual x0,p0 for any objective is already available, restrict variables with strictly positive reduced cost to lower bound and strictly negative to upper bound; zero reduced costs retain bounds. This gives precisely the feasible optimal face (assuming any optimum, ordinary LP complementarity). Apply theorem to obtain a scale-free CENTRAL OPTIMUM, relative to all exact optimal flow/slack maxima. No arbitrary-real cost solve beyond given optimal price. This can replace prior dyadic central rewards in proximity predictors with an O(m²) multiplicative bound and no additive grid floor.

(3) For ghost-only proxy optimization in note 35, keep full feasible graph with ghost caps, choose center x^c once (no need choose an A-specific baseline). At total possible ghost correction mass Q, take threshold t≥2Q. Consider residual directions of zero-cost main A with capacity≥t (“abundant”), form their SCCs. Their zero-cost paths can be given unbounded capacity for a **ghost-only** correction of total path/cycle mass≤2Q: difference from center to any optimum decomposes conformally into cycles; remove A-only cycles since cost zero, each other cycle carries some ghost direction, aggregate mass bounded by sum absolute ghost changes≤2Q. Conversely a relaxed residual solution can be cancellation-cleaned and ambient-only cycles removed without changing ghost objective; this yields true capacities on abundant directions. Within abundant SCCs, contract/lift zero-cost paths, and project abundant zero-cost reachability between terminal endpoints of remaining finite residual arcs. This is the capacity-gap metric closure from the complementary analysis; the center makes scale-threshold choice simultaneous.

Any physical A variable with one of its residual directions <t at x^c has its corresponding feasible flow/slack margin universally ≤K_c t for ALL feasible flows of this capped full graph. So if a finite thin A direction belongs to an original capacity pair with u_a>2K_c t, complementary mate is truly positive in every original optimum. This gives actual contraction independent cost, not merely treating zero-cost ambient as tight in original objective. If all remaining pairs have large capacities, few such true contractions imply few finite thin core records and small terminal quotient. If many tiny/unpaired original variables already accumulated, core may remain large; their exact optimization still needed, do not recycle artificial capacity-pair nodes and count them as permanent progress.

The center is scale independent and valid for every threshold simultaneously. It uses a standard offline weighted SCC hierarchy plus maxflow, not full weighted strong-bridge maintenance. No global near-linear arbitrary-real min-cost flow algorithm is yet inferred.
