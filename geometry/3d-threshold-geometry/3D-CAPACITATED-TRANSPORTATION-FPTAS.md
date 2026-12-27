# Strongly polynomial near-linear FPTAS for capacitated bichromatic threshold transportation in R^3

## 1. Theorem, scope, and prerequisites

There are red supplies and blue demands, represented by finite point sets R,B in three-dimensional Euclidean space. Each vertex v has an arbitrary nonnegative REAL capacity b_v. A shipment f_xy>=0 is permitted only between a red x and blue y at distance <r (or <=r using the closed threshold predicate), for one common input radius r. Each vertex's total incident shipment must be <=b_v. The objective is to maximize the total shipped amount. This is maximum many-to-many feasible transportation / bipartite vertex-capacitated flow, NOT minimum-cost transportation and not a prescribed feasible shipment of all supplies.

For 0<epsilon<1, there is a Las Vegas algorithm with expected Õ(n poly(1/epsilon)) field/comparison operations and random bits, independent of all capacity ratios, coordinate spread and numerical bit sizes, which outputs a feasible shipment of total value >=(1−epsilon)OPT. The output uses Õ(n poly(1/epsilon)) actual threshold edges. In the same bound it gives an integral vertex set covering all true threshold edges, of total ORIGINAL capacity <=(1+epsilon)OPT, thereby giving a primal-dual certificate. Capacities may be arbitrary reals; shipments need not be integral. No deterministic or exact-optimum assertion is made for the general model. The expected arithmetic-operation count is strongly polynomial in n and 1/epsilon; logarithms of numerical capacity magnitudes are absent.

The prerequisites are the exact common-radius one-sided witness, ordered witness with canonical range restrictions, and geometric cheap-edge witness of the companion proofs:

  3D-ONE-SIDED-WITNESS-HAUSDORFF.md
  3D-ORDERED-WITNESS-MAXIMAL-MATCHING.md
  3D-THRESHOLD-MATCHING-FPTAS.md

Their geometric basis is Cheng–Mo–Ding, *Euclidean Minimum Spanning Trees in Three Dimensions in Near-Linear Time*, arXiv:2612.39536v1 (December 23, 2026), combined with the sparse-exception crossed-chain reporting extension in the companion proof. Their geometric results concern BCP/EMST; the new transportation flow reduction is separate. The packing length method is standard Garg–Könemann (FOCS 1998, SIAM J. Comput. 2007), here parallelized by a near-linear maximal REAL capacitated shipment oracle. Geometric Matching and Bottleneck Problems (SoCG 2024, https://doi.org/10.4230/LIPIcs.SoCG.2024.31) treats many-to-many geometric matching and arbitrary supplies/demands; in particular its stated 2D Euclidean exact arbitrary-capacity bound is superlinear. Our model is common-radius three-dimensional approximate maximum transport, not exact or minimum-cost. Focused literature check did not find the same near-linear theorem; no priority claim over unpublished work.

The one-sided witness oracle accepts per-vertex interval cutoffs on ordered opposite-side data. It may be combined with any fixed number of additional coordinate comparisons (such as a price or a degree bound) by a canonical range tree on these scalar keys, grouping equal canonical opposite-side subsets. For each group invoke the geometric one-sided witness, or ordered first witness. Total input memberships are Õ(n) for a constant number of key coordinates, with no dimension change to the geometric radius predicate. In particular one can find the first permitted neighbor in an arbitrary global cyclic order using individual starts, under additional price and degree-rank inequalities.

Zero capacity vertices may be removed. For zero radius, the strict case empty and the closed case equality grouping work separately; within a coordinate class greedily ship from one stack of supplies to one stack of demands, each positive transfer saturating at least one vertex. Coincident coordinates in general can be handled by coalescing each color's capacities at that position, then expanding selected shipments to original vertices by sequential residual capacities. Alternatively keep labels distinct: one-sided witness algorithms can return representatives and replicate across identical query points, and the ordering/capacity logic uses actual vertex IDs. For the proof below assume distinct sites within each color after coalescence.

## 2. Near-linear maximal capacitated shipment in a dense eligible graph

The first nontrivial primitive: given any positive residual capacity at each vertex, find a maximal feasible shipment in expected Õ(n), regardless of how many genuine edges the graph contains. Maximal means that after shipping, no edge connects two vertices of positive residual capacity. Also at most n positive transfers occur in its construction (each permanently exhausts some vertex). This primitive applies not only to the original fixed-radius graph but also to the cheap-edge subgraph with an additional endpoint-price-sum inequality q_x+q_y<=alpha, where prices are fixed real values during the maximal-shipment invocation. Thus geometry always uses the same common radius plus a constant number of scalar-key filters.

A naive adaptation of the cardinality proposal routine fails: one giant red capacity adjacent to many small blue capacities could choose and exhaust one blue per round. Instead orient every eligible edge from a lower estimated degree vertex to a higher estimated degree vertex, and use a weighted proposal charge. No shipments are sent along orientation except in the proposal stage; every positive shipment remains a real red-blue eligible edge.

### 2.1 Estimate all active degrees in near-linear time

Restrict to vertices whose current residual capacities are positive, and let H be the current implicit eligible graph induced by them. Let d_v be the ordinary graph degree (NOT sum of capacities). It lies between 0 and n. Set L=ceil(log_2(n+2)), H0 a power of two between n and 2n, and take t=1,2,4,...,H0.

For a fixed t, to estimate all red degrees sample the active blue set independently at probability 1/(2t), and run the already established exact one-sided witness on ALL active reds against this sampled set, retaining each red's hit indicator. Repeat M=Theta(L) times. Do the symmetric operation to estimate blue degrees. If the graph is cheap-price restricted, include for each query its individual opposite-price cutoff via canonical groups; this gives the same exact hit indicator and near-linear expected batch time.

For a vertex of degree d the hit probability is exactly 1−(1−1/(2t))^d. For t/2<=d<=t this is at least a fixed positive constant (e.g. the probability exactly one neighbor was selected is at least 1/8), and for d<t/128 it is at most d/(2t)<1/256. Thus a fixed hit-count threshold such as M/32 separates these ranges with failure <=n^{-A} for any chosen fixed A, by Chernoff bounds and increasing the constant in M. All queries in a trial use the same sampled opposite set; independence across vertices is not needed, because we use only union bound, while trials are independent. The exact witness routine introduces no detection error.

Let U_v be twice the largest scale marked high for v, clipped to H0, or 1 if there is no high scale. On the good estimation event, simultaneously for all vertices,

    max(1,d_v) <= U_v <= C max(1,d_v)

for an absolute constant C (e.g. 256). Indeed for d_v>0 the dyadic ceiling t∈[d_v,2d_v] is high, whereas any high t satisfies t<=128 d_v; d_v=0 never hits. Values U are positive powers of two <=H0 regardless of errors. Total estimation work is Õ(n): O(log^2 n) calls each of expected Õ(n), and exact sparse sampling is available as in the companion proofs (even scanning n elements per trial is fine here). There is no dependence on actual edge count.

### 2.2 Orient by estimates, and sample one outgoing proposal

Use the lexicographic order (U_v, color/vertex unique ID) and orient each edge from the smaller endpoint to the larger one. This is a complete orientation (exactly one direction per edge) even when estimates are imperfect. Each source v's permitted outgoing neighbors are those of threshold radius, meeting the optional price inequality, and with larger orientation key. These are at most a constant number of scalar-key cutoffs on opposite sites. Thus the ordered/interval witness oracle is available for these outgoing subsets at cost Õ(n) across all vertices, with canonical range groups in price, degree-rank, and permutation index. It handles either direction by swapping colors.

Choose independent uniform random permutations of the active vertices of the two colors. For each active vertex v independently choose a uniform cyclic start in the opposite permutation, and propose to its first PERMITTED outgoing neighbor, or make no proposal if none. For each color find cyclic first hits by the exact ordered witness algorithm with its individual price/degree-rank cutoffs. The cost of all proposals is expected Õ(n), even when many eligible edges exist.

Fix the active graph, the degree estimates, and both permutations. Let d_v^+ be the outdegree in the estimate orientation. A source with d_v^+>0 makes one proposal. Its probability p_vu of proposing to a particular permitted target u is the preceding cyclic gap of u among its d_v^+ outgoing-neighbor positions, divided by the opposite side size. As in the maximal matching proof, with probability >=1−n^{-A} over the permutations, all these probabilities obey

    p_vu <= C1 L/d_v^+.

For completeness: the outgoing neighbor positions for a fixed v are a uniformly random subset of d_v^+ positions; every cyclic interval of length ceil(C2 * opposite size * L/d_v^+) has probability <=exp(−C2 L) of being empty, unless that length exceeds the whole side (in which case the bound is trivial). Union bound over both colors, all vertices and all interval starts. Thus no preceding gap is larger than this bound up to one rounding step. Given the fixed permutations, choices of proposals for all different sources are independent because the cyclic starts are independent; the geometric routine computes the unique deterministic first permitted neighbor. This is not a claim of uniform independent outgoing neighbors.

### 2.3 Weighted proposal charge

For analysis only, give the proposal edge v→u weight d_v^+. The algorithm does not need to know d_v^+ exactly. There is one proposal from every source with positive outdegree. The sum of all proposal weights is

    sum_v d_v^+ = K = number of original active eligible edges.

Consider a target u with d_u>0. On the good degree-estimate event, if v→u is a permitted orientation then U_v<=U_u, so

    d_v^+ <= d_v <= U_v <= U_u <= C d_u.

Fix good estimates and good permutations. The independent contributions from possible source proposals to u have weights <=C d_u and expectations bounded by p_vu d_v^+<=C1 L. There are d_u possible incoming neighbors. Therefore the expected incoming proposal weight is at most C1 L d_u. Divide each contribution by C d_u to obtain independent random variables in [0,1] whose sum has expectation O(L). Standard Chernoff upper-tail for sums of bounded independent variables (the Bernoulli mgf inequality suffices) gives a constant C3 such that the total incoming weight is <=C3 L d_u with probability >=1−n^{-A}. Union bound over all vertices. An outgoing proposal of u weighs at most d_u, so on the joint good event every vertex u is incident to total proposal weights <=C4 L d_u. Vertices of degree zero have no proposals and weight zero.

Consequently for ANY vertex cover S of the proposal graph, even chosen adaptively after the proposals and capacities are known,

    K <= sum_{u in S} (incident proposal weight at u)
      <= C4 L sum_{u in S} d_u.

The first inequality double-counts some edges if both endpoints selected, which only helps. This universal inequality is why the eventual greedy saturation order can be arbitrary. It is also why we oriented from smaller estimated degree: no incoming proposal can have a source degree vastly larger than the target degree, allowing the concentration bound. Without orientation the one-red-many-blue giant-capacity star causes precisely the wrong charge.

### 2.4 Greedy shipment on proposals and edge contraction

Ignore orientation for actual shipment. Process the O(n) proposed edges in any fixed order. At an edge uv, send min(res_u,res_v) along it and decrement both residual capacities by that amount. If one residual is already zero, shipment is zero; a positive transfer exhausts at least one previously positive residual. At the end of the proposal list, every proposal edge has at least one exhausted endpoint. Thus the set S of exhausted vertices is a vertex cover of the proposal graph. Permanently remove S for the current maximal-shipment invocation. The previous inequality implies on the joint good event that the removed original eligible edge count is at least

    (1/2) sum_{u in S}d_u >= K/(2 C4 L).

Every round is feasible, and if H has an edge, there is some proposal because every edge has exactly one oriented source. At least one positive transfer then occurs from initially positive capacities, exhausting a vertex. If no proposals exist, no eligible edge between two positive residuals exists; the shipment is maximal. No approximate degree estimate can cause false termination, because the orientation still includes every eligible edge and first-neighbor searches are exact.

Conditional on any active graph and residual capacities, the estimation/permutation/load good event has probability >=1−n^{-A+O(1)}, by fresh randomness and the above bounds. On a bad event no edge is created and the edge count cannot increase. Thus for sufficiently large n the expected remaining edge count contracts by factor 1−c/L each nonempty round, unconditionally on which capacities cause exhaustion. Starting from at most n² edges, Markov tail sum gives O(L²) expected nonempty rounds (use E K_j<=n² exp(−cj/L)); one final no-proposal check suffices. Per-round conditional expected work Õ(n), because all estimation and witness calls have uniform exact Las Vegas expected bounds even on incorrectly estimated orientations. Every positive transfer exhausts a new endpoint, so total positive transfer count in the entire maximal invocation <=n, even on bad histories. Overall expected Õ(n) work. Correctness/termination actually holds for every completed sequence of geometric oracle calls (at most n nonempty rounds), and randomness only improves expected round count.

## 3. Normalize capacities without numerical ratio

Run this maximal primitive once on the original threshold graph and original capacities b_v. Denote its total shipped value by W. If W=0, the shipment is maximal with all initially positive vertices; therefore there is no permitted edge between positive capacities and OPT=0. Return empty shipment and an empty cover after removing zero-capacity objects (all zero-capacity vertices may be added to a cover at no cost).

Otherwise W>0. The exhausted vertices of the maximal shipment cover all genuine edges between positive capacities. Their total original capacity equals their respective loaded flow amounts; summing over exhausted vertices charges each shipped unit at most twice, so this cover capacity <=2W. Any feasible shipment is bounded by the summed capacities of any vertex cover (charge each shipment to a covered endpoint), hence

    W <= OPT <= 2W.

For primal-only approximation we could clip capacities to 2W. To obtain a valid approximation cover in ORIGINAL capacities, use the slightly larger cap

    b'_v=min(b_v,4W).

This does not remove an optimal shipment because any endpoint of such shipment loads at most OPT<=2W. Therefore clipped OPT=original OPT, and

    sum_v b'_v <=4n W <=4n OPT.

This is the only normalization needed. It does not use capacity ratios or exact numerical logarithms of W. At the end we will produce a cover in the clipped graph with capacity <4W, so it cannot include any vertex whose capacity was strictly reduced to 4W. Thus its cost in the original graph is exactly its clipped cost.

## 4. Bulk fractional packing

Set eta=epsilon/20, L as above, M=ceil(20L/eta), delta=2^{-M}. Determine L by doubling integers and M by arithmetic/counter iteration (there is no arbitrary-real floor requirement); compute delta by repeated rational halving or powering. Values depend only on n and eta. Initially let ell_v=delta for each positive-capacity vertex, and X_e=0 for accumulated (not necessarily feasible yet) shipment on each edge. Use clipped capacities b'_v throughout. The current price of edge uv is c_e=ell_u+ell_v.

Process thresholds alpha_j=2delta(1+eta)^j, starting j=0 and ending after completion of the first phase with alpha_j>=1. In a phase, repeatedly call the maximal capacitated shipment primitive of Section 2 on the graph of genuine threshold edges with c_e<=alpha_j, using a FRESH per-round capacity b'_v for every vertex (not the residual original capacity after previous packing rounds). If the primitive returns zero shipment, end this phase; maximality means no genuine cheap edge between positive capacities exists. Otherwise let g_e denote the round's shipment and g_v=sum_{e incident v}g_e<=b'_v. Update

    X_e <- X_e+g_e,
    ell_v <- ell_v (1+eta g_v/b'_v).

Maintain a sparse dictionary of edges with positive X_e, and the aggregate loads. All price tests and lengths use the values before this entire round; the update for each v is performed exactly once with its round's total g_v. No sequential processing of edges sharing a vertex is assumed in the packing accounting.

### 4.1 Finite rounds and normalized feasibility

Every incremented vertex belongs to some selected edge with price<=alpha_j. At all phases alpha_j<=1+eta (last phase is first >=1), so before increment its length<=1+eta and after<= (1+eta)^2. Its length is monotone increasing. Define cumulative normalized load

    F_v = (sum_{e incident v} X_e)/b'_v = sum_round g_v/b'_v.

For any a∈[0,1], ln(1+eta a)>=a ln(1+eta) by concavity. Applying to all rounds,

    F_v ln(1+eta) <= ln(ell_v/delta) <= ln((1+eta)^2/delta).

Hence F_v<=F_bound=O(log(n+2)/eta²), independent of ratios of b'_v. The bound is an analytic inequality, not an algorithmic computation of a real logarithm.

In a fixed phase, if an edge remains cheap after t nonempty packing rounds, then it was cheap at the start of every such round because prices only grow. Each round shipment is maximal under the round capacities, so at least one of its endpoints got full normalized load g_v/b'_v=1 in that round. Thus t<=F_u+F_v<=2F_bound. Every phase has at most O(F_bound) nonempty rounds plus one zero check. The number of geometric thresholds until alpha>=1 is O(log(n+2)/eta²). Each maximal shipment invocation costs conditional expected Õ(n), by Section 2. Thus total expected geometry/packing work Õ(n eta^(-4)), up to polylog n factors (and polynomial handling of eta). Since a maximal shipment invocation has at most n positive edge transfers, the accumulated support has at most O(n eta^(-4)log²(n+2)) positive occurrences; distinct edges no more. This is a slightly larger conservative support bound than the unit-cardinality case, because fractional loads need not count whole transfers. It remains near-linear polynomial in 1/epsilon.

Let F_actual=max_v F_v. Since there is at least one genuine edge with positive capacities, some nonempty cheap round occurs and at least one full capacity is exhausted, so F_actual>0. The final output shipment is f_e=X_e/F_actual. It is feasible in clipped capacities by definition, hence also original capacities. If the input graph was empty we already returned separately.

### 4.2 Value guarantee

Let D=sum_v b'_v ell_v, and let c_min be the current min price of any genuine edge with positive capacities. A fixed optimal shipment z_e has value OPT and feasible incident loads <=b'_v, so

    OPT c_min <= sum_e z_e c_e <= D.

Initially D_0=delta sum b'_v <=4n delta OPT. At phase j>0 start all genuine edge prices exceed alpha_(j−1), since previous phase ended with exact maximal shipment zero; prices never decrease. During that phase any selected price c_e<=alpha_j=(1+eta)alpha_(j−1)<=(1+eta)c_min. Initial phase has all min prices >=2delta and alpha_0=2delta, so the same approximate cheapest property holds.

For one bulk update, let Z_round=sum_e g_e be its shipment amount. By the simultaneous length update,

    D_new-D = eta sum_v ell_v g_v
            = eta sum_e g_e c_e
           <= eta(1+eta)c_min Z_round
           <= eta(1+eta) D Z_round/OPT.

This is a bound on the whole batch (no assumption of disjointness or sequential cost stability is required). Multiplying over all rounds and using 1+x<=exp(x), with Z=sum_e X_e=total accumulated shipment,

    D_final <= D_0 exp(eta(1+eta) Z/OPT).

At termination every genuine edge price exceeds 1, so D_final>=OPT by the first inequality above. Therefore

    Z >= OPT ln(1/(4n delta))/(eta(1+eta)).

The output value Z/F_actual is at least Z/F_bound. Write A=ln(1/delta)>=20 ln(n+2)/eta. Then

    Z/F_actual >= OPT * [(A−ln(4n))/(A+2ln(1+eta))]
                        * [ln(1+eta)/(eta(1+eta))].

The first bracket is >=1−eta/4 for n>=1 by the choice of A. The second is >=1−3eta/2, via ln(1+eta)>=eta−eta²/2. Hence value >=(1−2eta)OPT >=(1−epsilon)OPT. The proof applies to every sequence of exact maximal shipments; their randomness affects only their expected time. Output shipments are actual nonnegative amounts along genuine radius edges. No rounding to integer capacitated flow is asserted.

## 5. Near-optimal integral cover and certificate for ORIGINAL capacities

At phase j start, let L_j=alpha_(j−1) for j>0, and L_0=2delta. All true edge prices are >=L_j. Thus y_v=ell_v/L_j is a feasible fractional vertex cover of the WHOLE eligible geometric graph with objective D_start/L_j in clipped capacities b'. Save the lowest such objective U and an associated y vector. Its feasibility means OPT<=U by weak duality. Need not query anything extra; start of each phase known c_e>=L_j. Saving vectors costs O(n) per phase.

During any round of phase j, D>=D_start>=U L_j and selected edge prices<= (1+eta)L_j. Therefore

    D_new-D <= eta(1+eta) D Z_round/U.

Repeat the previous growth calculation with U in the exponent instead of OPT; initial D_0<=4n delta OPT and final D_final>=OPT are unchanged. Thus

    (1−2eta) U <= Z/F_actual <= OPT <= U.

This is a quantitative certificate. Choose t∈(0,1) and put red vertices with y_v>=t and blue vertices with y_v>1−t into a cover C. Every true edge is covered because its endpoint y-values sum to at least 1. For uniform t the expected clipped total capacity of C is <=sum b'_v y_v=U (clipping each inclusion probability at 1 only decreases). One may compute the best t deterministically by sorting all red thresholds y_v and blue thresholds 1−y_v in (0,1), and evaluating weighted covering cost between successive breakpoints; ordinary sums/comparisons and midpoint choices suffice. At least one open interval has objective <=its average U. This gives a concrete vertex cover C of clipped capacity <=U. Zero-capacity vertices removed at the outset may be included for free to cover any original edge incident to such a vertex.

Crucial original-capacity issue: since OPT<=2W and eta<1/20,

    U <= OPT/(1−2eta) < 4W.

Every vertex whose original b_v was clipped has b'_v=4W. Such a vertex CANNOT belong to C, whose entire clipped cost is <4W and capacities are nonnegative. Therefore the cover's cost measured in original capacities is exactly its clipped cost, <=U. This proves an actual near-minimum capacitated vertex cover of the original geometric threshold graph, not just a certificate for a modified problem. Max-flow min-cut for the bipartite source–red–blue–sink network (red and blue arc capacities b_v; intermediate arcs unlimited) identifies its optimal value with the minimum weighted vertex cover capacity: any cut of finite capacity corresponds to a cover. Equivalently the returned cover alone is already a direct upper certificate for every feasible original shipment.

The actual primal shipment value P=Z/F_actual and actual cover cost C_cost satisfy

    P <= OPT <= C_cost <= U <= P/(1−2eta).

Both sides are genuine feasible combinatorial objects. Thus a user may report or verify an explicit approximation gap in addition to the theorem's approximation guarantee. It is not necessary to clip capacities in the input/output description; clipping is only internal normalization.

## 6. Operation model and novelty boundary

All algorithmic scale parameters involve n, eta and small integer powers of two. Multiplications by 1+eta, division by positive b'_v, comparison and min of residual amounts, and fixed geometric threshold predicates are real field operations. Proposal degree estimates use dyadic sampling of vertices, not sampling proportional to arbitrary real capacities. No enumeration of capacity levels, no capacity ratio in runtime, no real-number logarithm or exponent computation with a capacity argument; the displayed real logarithms/exponentials are only analytic inequalities. If coordinates/amounts are rational, numerical encoding of operations follows the precise field model and source geometric predicates; no unit-cost arbitrary-bit assumption is claimed as a Turing bit-complexity theorem. The strongly polynomial statement is the arithmetic/comparison count independent of numerical input values. The algorithm outputs real fractional transportation as allowed by the input model and is random only in runtime.

The weighted proposal orientation/charge is essential to attain near-linear maximal fractional shipping with arbitrary capacities. Plain maximal matching does not guarantee efficient maximal flow, even on a star with one huge capacity. The degree-oriented proposal weights sum to the original active graph edge count; saturation covers all proposed edges, and all their incident weights are proportional to original degrees with high probability. This controls progress independently of how much each shipment consumes. The bulk packing then handles optimization and normalization without a capacity-size factor. All shipments are along threshold edges and all covers concern the full implicit graph; neither the FPTAS nor its dual result is limited to a sampled subgraph.

This result still does not compute exact maximum transportation or minimum-cost transportation. In particular it cannot by itself give exact maximum cardinality matching in near-linear time by setting arbitrary precision, nor does it resolve the dynamic geometric range-search obstacle in exact Hopcroft–Karp.
