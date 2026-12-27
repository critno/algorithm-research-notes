# Bicriteria minimum-cost transportation at a hard geometric radius

## 1. Statement and precise limitations

Let red and blue points of total size n lie in R^3, with arbitrary nonnegative real supply/demand capacities at each endpoint. Ships are allowed ONLY along genuine red-blue edges satisfying one input common strict or closed Euclidean distance threshold r. Let F>0 be a prescribed desired total shipment, and assume an exact shipment of total F is feasible. Define OPT as the minimum cost of a shipment of total EXACTLY F, subject to the endpoint capacities and allowed geometric edges. We give an exact-valid bicriteria solution: for 0<epsilon<1, expected Õ(n poly(1/epsilon)) field/comparison operations and random bits suffice to return a feasible shipment of mass in [(1−epsilon)F,F] and cost at most (1+epsilon)OPT. Both inequalities hold for every returned result (Las Vegas runtime). We address two cost forms:

(A) additive vertex costs c_xy=p_x+p_y, assumed nonnegative on all genuine geometric edges (individual p may be signed);

(B) c_xy=||x−y|| or c_xy=||x−y||², with the same HARD geometric radius constraint, including otherwise forbidden far edges.

Neither is an exact-fulfillment min-cost flow theorem: when F equals the total demanded mass, some total and individual demands may remain unfilled, bounded by the mass guarantee only. The algorithm assumes exact F feasible; it is not an exact feasibility decision when the promise fails. We do not claim an exact optimum or solve arbitrary edge costs. The cost comparison is against the exact F optimum of the HARD-constrained graph, not against a graph with a slightly inflated radius. Every used edge obeys the original radius. The model permits arbitrary real capacities and costs/coordinates, with arithmetic operation count independent of numerical ratios. In the norm (not squared) variant, we can output the shipments without numerically evaluating the final sum of square roots.

Prior boundary: unrestricted complete-graph geometric transportation with ordinary Euclidean cost, balanced supplies/demands and full fulfillment already has (1+epsilon) near-linear schemes, e.g. Fox and Lu SoCG2020, *A Near-Linear Time Approximation Scheme for Geometric Transportation with Arbitrary Supplies and Spread*, https://doi.org/10.4230/LIPIcs.SoCG.2020.45, and a deterministic near-linear result FOCS2023, https://ekfox.web.illinois.edu/publications/deterministic_transportation/. We do not claim improvement over these unrestricted full-transport results. Our substantive model is a hard forbidden-edge radius constraint with bicriteria shipment, which prevents blindly using spanner paths or unrestricted transport. The geometric basis remains Cheng–Mo–Ding arXiv:2612.39536v1 plus the companion threshold witness and arbitrary-capacity packing results; common-threshold matching and transportation extensions are separate contributions.

## 2. Preliminary exact witness and approximate flow interfaces

We use the companion exact one-sided ordered threshold witness, capable of imposing a constant number of per-query inequalities in scalar attributes of opposite vertices through canonical range decompositions. In particular a per-edge additive cost cutoff p_x+p_y<=L is just the opposite price prefix p_y<=L−p_x. The arbitrary-capacity maximum-shipment FPTAS remains applicable if such a fixed cutoff is included in the genuine edge predicate: in degree probes and cyclic outgoing witness, add this extra scalar key constraint; the number of canonical coordinates remains constant. The cap-max solver works for either common radius and applies to arbitrary positive real capacities.

We also use the weighted capacity packing framework with an additional GLOBAL total mass upper bound F. Here is the precise extension needed, including nonadditive reward levels below.

## 3. Global-cap optional-profit packing

Let permitted edges have nonnegative effective profits w_e in [0,1]. Zero profit edges are unnecessary. We suppose we can find a maximal capacitated shipment of the cheap graph

    e genuine, w_e>0, ell_x+ell_y+ell_0 <= alpha w_e

in expected Õ(n poly(1/epsilon)) time, with capacities b_v at endpoints and a common global cap F per invocation (where epsilon stands for the outer approximation parameters). The global constraint uses amount g_total=sum g_e, and ell_0 is its own price. We may first clip every vertex capacity to min(b_v,F), preserving feasibility with global cap F, and remove zero capacities. We will only invoke packing in situations where maximum OPTIONAL effective profit Z* under the global cap is known to be >=F/2 (proved below). This lower bound is analytic, the algorithm need not know Z*.

### 3.1 Maximal shipment primitive with cap

Modify the arbitrary-capacity maximal-flow primitive of the companion proof: proposals in a round are found exactly in the cheap graph using degree orientation and cyclic first witnesses. Process the O(n) proposals in any order, shipping min(res_x,res_y,res_global), then updating all three residual capacities. If global residual reaches zero stop that invocation immediately. All positive transfers either exhaust an endpoint or exhaust the global residual, so <=n+1 positive transfers per invocation. If cap is not exhausted, every processed proposal edge has an exhausted endpoint; thus the same weighted proposal-cover argument gives geometric progress on eligible edge count until no edges remain. If the global residual exhausts, the invocation is already maximal under the cap and no further progress is needed. Therefore expected near-linear work is preserved. Maximality means each still-present cheap edge either has an endpoint saturated by this per-round shipment or the global cap has been saturated. This holds independently of internal randomness.

### 3.2 Packing and the third constraint

Let theta in (0,1) be desired relative weighted-profit approximation accuracy, and choose eta=theta/20. Let L_n=ceil(log_2(n+2)), delta=2^{-ceil(20 L_n/eta)}; compute integer powers/counter loops, not arbitrary input-dependent logarithms. Initialize length delta on each positive-capacity vertex and on the global resource, b_0=F. Use thresholds alpha_j=3delta(1+eta)^j through the first phase with alpha_j>=1. Maintain accumulated shipments X_e and accumulated loads at every vertex, and at resource 0 total accumulated shipment.

At a phase repeatedly compute a maximal cheap shipment g with fresh capacities b_v and global cap F. If g is zero, phase complete (all capacities positive, so no eligible edge). Otherwise accumulate X_e+=g_e, determine g_i for each resource i, including g_0=sum_e g_e, and update simultaneously

    ell_i <- ell_i (1+eta g_i/b_i).

Every incremented resource lies on a chosen edge of price <=alpha<=1+eta, since w_e<=1. After increment ell_i<= (1+eta)^2. Define F_i=sum_round g_i/b_i. The same concavity inequality gives

    F_i <= F_bound=ln((1+eta)^2/delta)/ln(1+eta)
                  =O(log(n+2)/eta²).

If an edge remains cheap after t nonempty rounds in a fixed phase, monotonicity makes it eligible in each prior round. By maximality of each round, at least one of its two endpoints or resource0 was fully saturated in each round. Thus t<=F_x+F_y+F_0<=3F_bound. Hence O(log n/eta²) phases each O(log n/eta²) rounds. Every round support at most n+1 edges, but number of rounds polylog times polynomial in 1/eta. This is a genuine bound even when total capacities arbitrary reals. The final feasible output is f_e=X_e/F_actual where F_actual=max_i F_i (include global resource!), which ensures both endpoint and total mass upper constraints.

Let D=sum_i b_i ell_i. A fixed optimum weighted-profit shipment gives rho_min Z*<=D, where rho_min=min_e (ell_x+ell_y+ell0)/w_e over positive-profit genuine edges. Initially price per edge >=3delta; past phase completion clears every edge of cheap ratio/price cutoff, so every selected edge ratio <=(1+eta)rho_min. A bulk update gives

    D_new−D=eta sum_i ell_i g_i
           =eta sum_e (ell_x+ell_y+ell_0) g_e
          <=eta(1+eta) D (round profit)/Z*.

At termination rho_min>1 and hence D_final>=Z*. Initialization D0=delta (sum_v b_v + F)<=(n+1)delta F <=2(n+1)delta Z* using Z*>=F/2. Thus accumulated profit Z satisfies

    Z >= Z* ln(1/(2(n+1)delta))/(eta(1+eta)).

Divide by F_actual<=F_bound, use the same logarithm inequalities as in the previous packing proofs, and obtain feasible f with value >=(1−2eta)Z* >=(1−theta)Z*. No sequential edge disjointness is assumed; the equality for D_new−D includes the global resource's contribution exactly. The algorithm's support and operation count are near-linear poly(1/theta) times the cheap-witness complexity. All returned edges are genuine, and all capacity constraints hold exactly including F cap.

We must implement the cheap predicate for effective profits, separately for the two cost forms later. This section only proves the packing reduction, including the added cap. It does not assume full exact feasibility of shipping F under the effective profit graph.

## 4. Find a cheap almost-full feasible shipment by threshold search

Set tau=epsilon/8. For a cost cutoff L consider the graph of original permitted edges with c_e<=L. Use the optional unweighted maximum-shipment FPTAS with approximation parameter tau/4 (extra additive-cost filter for form A, or smaller radius for form B). Test succeeds if its returned shipment value is >=(1−tau)F, in which case keep the real shipment (trim any excess above F by decreasing positive edge amounts). Test fails otherwise.

Important gap guarantee: if the true max shipment at cutoff is >=(1−tau/2)F, then its returned value is >=(1−tau/4)(1−tau/2)F>(1−tau)F, so test certainly succeeds. Thus a failure CERTIFIES that cutoff cannot ship (1−tau/2)F. A success always comes with an actual legal shipment of at least (1−tau)F; it need not satisfy (1−tau/2)F. The test may be nonmonotone inside this gap and we do not assume monotonicity of approximate outputs. Every return is exact-valid by Las Vegas flow correctness.

By Markov, a fixed optimal EXACT-F shipment of cost OPT has at most tau F/2 mass on edges costing strictly more than

    T*=2 OPT/(tau F).

Deleting those expensive shipments leaves a feasible shipment of at least (1−tau/2)F among edges of cost <=T*. Therefore every cutoff >=T* is guaranteed to pass the gap test. We need to find a success cutoff L no more than a fixed constant times T*, without numerical bisection. Candidate generation differs in A/B.

### 4.1 Additive cost candidate search (form A)

All possible pair costs p_x+p_y (including geometrically forbidden pairs) form sorted rows once the blue p_y values are globally sorted. There are <=n² such labeled candidate entries, with ties allowed. The maximum candidate yields all permitted edges, so initial test succeeds by exact-F feasibility; keep this cutoff and its witness. Search other costs strictly below this accepted upper.

Maintain in every red row a contiguous candidate index interval, for all as-yet-undecided costs in this row. Initially exclude values at or above the upper. If there are no candidates, stop and return last accepted upper. Otherwise choose a uniformly random candidate pair among the union of all current row intervals: compute their integer lengths, choose an integer uniform index in their total length, find its corresponding row by prefix sums, then its position in that row. All uniform draws can use fair-bit rejection. Let L0 be that actual pair cost, and run the above gap test on permitted edges with c<=L0 (price condition p_y<=L0−p_x). If succeeds, replace accepted upper cutoff/witness by L0 and discard all remaining candidate values >=L0. If fails, discard all remaining values <=L0. Row intervals are updated by exact binary searches in sorted blue list, taking O(n log n) comparisons total per pivot; strictness handles repeated cost values. For upper update the new actual shipment is retained. No failure cutoff can reach T* (or any smaller cutoff that already allows (1−tau/2)F). Since at least one actual permitted-edge cost <=T* achieves the Markov mass (maximum cost used by this low-cost part), such a candidate may be removed only by an accepted upper no higher than it. Thus when candidate intervals become empty, last accepted L<=T*. This argument uses no monotonicity in the ambiguous region, only that all candidates at or above a guaranteed-success threshold never fail.

The random pivot is uniform in the remaining candidate set; either update removes a whole side of its rank including ties. Middle-half pivot rank has constant probability and reduces candidate count by a constant fraction irrespective of the approximate test's answer. Expected O(log n) pivots, always exact-valid result. Costs of all pivot tests and interval processing Õ(n poly(1/epsilon)), no dependence on value spread. Cost candidates can be negative for nonedges, but every permitted edge cost nonnegative; a negative test cutoff has no positive feasible shipment. Thus the final success cutoff L is >=0. If OPT=0, Markov threshold T*=0 guaranteed success, zero cost of a genuine used edge is itself a candidate, and the algorithm must return L=0.

### 4.2 Euclidean or squared-distance candidate search (form B)

Here c_xy=d(x,y)^p with p=1 or p=2. Use a standard constant-separation well-separated pair decomposition of the full point set (duplicates grouped for decomposition; zero distances handled separately). In fixed dimension it has O(n) pairs and construction cost O(n log n), e.g. Callahan–Kosaraju, JACM 1995, *A Decomposition of Multi-Dimensional Point Sets with Applications to k-Nearest-Neighbors and n-Matching*. Use sufficiently large constant separation so that for any pair (A,B), distances between a∈A,b∈B are within a fixed factor, e.g. [D/2,2D] for any chosen representatives at distance D. We may simply choose a separation constant making the upper bound 2D. Let w be the maximum absolute coordinate difference of the representatives, and set U_pair=4w. Then D<=sqrt(3)w, so all interset distances ≤2D<=4w=U_pair. Also any such positive distance is >=D/2>=w/2, hence U_pair<=8 times that distance. Every noncoincident red-blue point pair is in some WSPD pair. The candidate cost list consists of 0 and U_pair^p for all pairs. Its size O(n); no need to assume a near-linear TOTAL point membership in the WSPD, only O(n) pair objects/representative distances. Computing U_pair uses no square root.

For every edge in the Markov low-cost portion of the optimum, some candidate upper cost lies between that edge's cost and at most C0 times that cost (C0=8^p suffices). Consequently at least one candidate L*<=C0 T* includes all these edges (take maximum over corresponding candidate values). Zero-distance edges are included via candidate 0. That L* is guaranteed to pass the gap test. Sort the O(n) candidates; start at largest (includes all red-blue distances) with an actual successful witness. Binary search by discrete indices, keeping a successful upper on yes and rejecting below/equal a failed midpoint. All cutoffs >=L* are guaranteed yes, so this procedure returns a successful L<=L*. It does NOT estimate coordinate magnitudes or use numeric bisection. On an input threshold r, a test simply uses simultaneous original radius and the additional distance cutoff d<=U_pair; equivalently take min radius, enforcing strict inequality if the original radius is strict and equality cutoff coincides. For candidate cost 0 use coordinate equality, intersected with original radius. Each test invokes the capacitated FPTAS on the new common radius, and the number of tests is O(log n). All selected shipments are genuine original edges.

If OPT=0, only zero-distance shipments are needed and candidate0 guaranteed passes; resulting L=0 and return zero-cost shipment. In strictly zero original-radius case no positive F is feasible, outside our promise. Positive closed/strict original radius handles coincident points normally (coalesce or use equality groups).

At the end of either form, we have an actual f0 with mass in [(1−tau)F,F], supported on edges of cost <=L, with

    0<=L<=C0 * 2 OPT/(tau F),

where C0=1 for form A and C0=8^p for form B. Its cost is at most LF. If L=0, return f0 directly. Its cost zero and mass meets the desired guarantee even if OPT>0; in the OPT=0 case this handles the required zero-cost answer.

## 5. Turn the witnessed scale into bicriteria min-cost

Assume L>0. Set lambda=L/tau. Then

    lambda F <= 2 C0 OPT/tau².

Use normalized effective profit on each original permitted edge

    q_e=max(0,1−c_e/lambda).

Edges of cost>=lambda have zero effective profit and can be omitted. For form A no profit rounding is needed; for form B round q_e DOWN to a level multiple of gamma=1/J. Choose positive parameters theta,gamma (outer profit relative error and additive rounding error) with

    theta+gamma <= epsilon tau²/(4C0),

where J an integer of size O(C0/(epsilon tau²)) suffices and can be allocated by counter loops. For form A set gamma=0 and use the exact normalized profit. For form B use w_e=gamma floor(q_e/gamma), computed by searching the O(1/gamma) explicit level thresholds (no arbitrary-real floor operation necessary). The rounded reward w_e is between 0 and 1, and w_e>=q_e−gamma. Every positive-reward solution uses only edges of actual cost <lambda.

The witness shipment f0 has mass >=(1−tau)F and every cost<=L=tau lambda, hence its rounded optional profit is at least

    (1−tau)(1−tau−gamma)F >= (1−2tau−gamma)F >= F/2.

Thus the condition assumed in global-cap packing Section 3 holds: weighted optional profit optimum Z*>=F/2. Invoke that approximation with effective rewards w_e and global cap F to obtain f of mass <=F, profit P_round >=(1−theta)Z*. We next justify implementation and then derive final cost and mass.

### 5.1 Cheap-graph witness for A

The cheap eligibility condition for w_e>0,

    ell_x+ell_y+ell0 <= alpha (1−(p_x+p_y)/lambda),

is equivalent to

    (ell_x+alpha p_x/lambda)+(ell_y+alpha p_y/lambda)
       <= alpha−ell0.

This is an additive scalar-price cutoff plus original common-radius geometry. Since lengths positive, it automatically excludes nonpositive profit and therefore all edges of c>=lambda. Use the previous maximal cheap shipment routine with the global cap; price filters, degree orientation and cyclic permutation order are constant-many canonical scalar dimensions. The per-round geometric expected cost Õ(n).

### 5.2 Cheap-graph witness for B

For each strictly positive reward level w_j=j/J, j=1,...,J, consider the genuine original edges satisfying simultaneously

    c_e <= lambda(1−w_j),
    ell_x+ell_y+ell0 <= alpha w_j.

The intended cheap graph for rounded reward is EXACTLY the union of these J subgraphs. If a pair belongs to any, its actual rounded reward w_e>=w_j and it is cheap at the actual reward; conversely if it is cheap with w_e>0, its own level certifies membership. Each subgraph has a COMMON distance threshold (combine with original r, preserve original strictness) and a scalar price cutoff. For a degree-estimation trial on a fixed sample, invoke one-sided witness for each level on exactly the same sampled opposite set, OR the hit flags. This yields exact union-graph hit indicators, not approximate degree counts of the sum of level graphs. Similarly the cyclic-start ordered witness in oriented union graph is obtained as the earliest returned index across all levels, respecting degree orientation and price keys. The boolean existence and chosen first index are exact, so the entire maximal shipment proposal probability/degree analysis of the companion proof applies unchanged to the union graph. When a proposal transfers mass, compute its actual rounded reward once (checking level thresholds or binary search), not the possibly smaller witness level by which it was found. At most J=poly(1/epsilon) geometric calls per previously constant-many call, so per-round expected work Õ(n poly(1/epsilon)); global cap does not increase it.

Model detail: for p=1 each level radius lambda(1−w_j) is a known real field value. For p=2 we compare squared distances to T_j=lambda(1−w_j). If sqrt is not permitted by the field model, we already know the candidate L=U² from WSPD, hence T_j=U²(1−w_j)/tau with U a field-computed distance scale (constant times max coordinate difference). For j<J, 1−w_j=(J−j)/J is between 1/J and 1, not an arbitrarily tiny residual of a real rounding grid; tau depends only on epsilon. Choose a power of two z with z²<= (1−w_j)/tau <4z² by a dyadic scan starting at z=1, requiring O(log(J+1/tau)) steps, and use U*z as a constant-factor proxy for sqrt(T_j). This is enough for all small-cube partition geometry and neighbor enumeration in the threshold proof, while all actual distance predicates evaluate squared T_j exactly. j=J is the zero-threshold equality case. If original geometric radius r is smaller, use its known scale and exact predicate; if T_j=r² and original strictly excludes equality, preserve strict version. No loop depends on coordinate magnitudes. This handles arbitrary real epsilon without assuming any spacing between rounded levels other than gamma=1/J by construction.

### 5.3 Final mass and cost

Every output edge with positive rounded profit also has c_e<lambda, so the ACTUAL normalized profit of f satisfies

    P = |f| − cost(f)/lambda >= P_round.

Using the witness f0, P_round >=(1−theta)(1−2tau−gamma)F. Since costs nonnegative, P<=|f|, giving

    |f| >= (1−theta)(1−2tau−gamma)F >= (1−epsilon)F.

Global cap already ensures |f|<=F.

Now compare to an optimal EXACT-F flow f*. Its optional positive normalized objective sum max(0,1−c_e/lambda) f*_e is at least F−OPT/lambda, because ignoring negative profits only improves value. Rounding down may reduce this by at most gamma F; omit any zero rewards to obtain a feasible optional shipment in the rounded problem. Consequently Z* >= F−OPT/lambda−gamma F even when the right side is negative. The packing guarantee gives

    P >=(1−theta)(F−OPT/lambda−gamma F).

Therefore

    cost(f)=lambda(|f|−P)
           <=lambda(F−P)
           <=(1−theta)OPT+lambda F(theta+gamma)
           <=OPT+2C0 OPT(theta+gamma)/tau²
           <=(1+epsilon)OPT,

by the selected parameter constants. This proof requires nonnegative edge costs on genuine edges (used for P<=mass and Markov), but additive p at each vertex may have either sign if their sum on every actual allowed edge is nonnegative. For distance costs this condition is automatic.

All geometric and combinatorial oracle outputs are exact valid, the approximation inequalities are deterministic given these outputs, and every randomized search uses restart/record logic with conditional expected bounds. Overall running time is Õ(n poly(1/epsilon)); constants include fixed-power C0 and number of finite profit levels. Every shipment uses only actual hard radius edges and respects all vertex capacities exactly. The allowed missing mass is the only fulfillment relaxation. This does not settle exact F feasible min-cost transportation, even for additive costs under the graph's hard eligibility, and it does not settle arbitrary-real directed min-cost flow.
