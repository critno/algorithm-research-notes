# Dynamic exact arbitrary-real mincost transshipment with a fixed free base and sufficiently few priced terminals

## Theorem and scope

Let G_0 be a fixed capacitated directed network with zero cost on every physical arc and arbitrary finite nonnegative real capacities. Fix h terminal vertices K. All nonzero-cost or dynamically changing arcs lie between terminals; arbitrary new directed parallel arcs on K can be inserted, removed, or have real cost/capacity changed. A query supplies arbitrary real divergence b on K; other vertices require zero divergence. The goal is the exact minimum-cost feasible flow, or a cut certificate of infeasibility. This also handles prescribed-value s-t flow; optional maximum value is found first by the terminal cut oracle.

Preprocess G_0 by the companion single-exponential terminal witness oracle (O(h2^h T(N_0)) work and O(h2^h N_0) space for exact real-capacity maxflow T). Maintain each ordered terminal pair's changing arcs in a balanced search tree keyed by (real cost, physical ID), with subtree sums of capacity and capacity times cost, and total capacity. Individual insert/delete/cost/capacity update costs O(log(M+2)), M=current number of changing physical arcs, plus O(poly(h)) metadata if desired. For fixed h, an exact mincost value/implicit optimal flow query costs (log(M+2))^{O(h)} times a function of h alone, with no operation depending on the size of the fixed old graph. This is deterministic field arithmetic/comparison time, independent of numerical spreads, with finite capacities as stipulated. Return the old-network flow compressed by at most h greedy decompositions and O(h^2) transition witness references; an individual old arc's flow is recoverable in O(h log(h+2)) from indexed witness storage. An individual changing arc's flow is recoverable by one O(log M) prefix query after the optimum is fixed. Full flow expansion proportional to graph output times poly(h) is possible.

This does not claim a near-linear arbitrary-real mincost solver with unrestricted priced endpoints. The free terminal-divergence cut projection is classical (HKNR98) and also used in our related small-core transshipment results. The extra data-structure result here is polylogarithmic exact optimization after arbitrary changing priced arcs on a fixed terminal interface, together with compressed physical lifting and random-access optimal witness.

## 1. Projection and feasibility

Precompute the old-network terminal cut function f(S)=min cut capacity of G_0 pinned to terminal subset S, for every S subset K, and the nested-cut transition witnesses described in the companion terminal oracle. The feasible terminal divergences of G_0 are exactly B(f)={x:x(K)=0, x(S)<=f(S) all S}. Let changing arcs' aggregate cut function g(S) be sum of capacities leaving S in K. Feasible divergence in the combined network equals B(f+g), directly by ordinary cut feasibility, or the base-polytope greedy Minkowski identity. Check b(K)=0 and b(S)<=f(S)+g(S) for all subsets using per-pair aggregate capacities in O(h^2 2^h). Failure supplies a physical pinned old cut and the corresponding new arc cut; nonzero total divergence is immediately infeasible. Assume feasible henceforth.

Write y for changing-arc flows, A for their out-minus-in incidence map, and x for old-terminal divergence. The reduced primal LP is

min sum_e c_e y_e
subject to A y+x=b, 0<=y_e<=u_e, x in B(f).

All capacities finite and B(f) bounded; feasibility implies finite attained optimum. Its Lagrangian dual is maximizing

p dot b - sigma_f(p) - sum_e u_e max(p_tail-p_head-c_e,0),

where sigma_f(p)=max_{x in B(f)} p dot x. Thus minimize the convex piecewise-linear objective

F(p)=sigma_f(p)+sum_e u_e (p_tail-p_head-c_e)_+ - p dot b.

Sorting p in descending order and applying the submodular greedy rule evaluates sigma_f in O(h log h) plus table lookups. Per ordered pair (u,v), writing a=p_u-p_v, the hinge sum equals a*sum_{c<a}u - sum_{c<a}u c, obtainable by two prefix BST sums. We can also query capacity of the tie group c=a and capacity of any threshold range.

## 2. A bounded dual optimum exists without a capacity-dependent numerical bound

Let C=max(1,max_e |c_e|), obtainable from the per-pair cost trees. Some original physical mincost flow exists. Its residual graph has no strictly negative cycle. Put a zero-cost artificial source to all vertices, take shortest distances in this residual graph, and set vertex potential p=-distance. This gives nonnegative reduced costs on all residual arcs in the convention c_e-p_tail+p_head. Every simple shortest path uses at most h priced residual steps: each such step has distinct endpoints in K, and the path cannot repeat a terminal. All other residual arcs cost zero. Thus all distances lie in [-hC,0] and all p in [0,hC]. Restrict to K and shift a common additive constant so one fixed reference terminal potential is zero; all coordinates then lie in [-hC,hC]. The objective F is gauge invariant since b and every feasible divergence have total zero.

This restricted terminal p is dual-optimal for the projected problem. Complementary slackness implies each changing arc minimizes its reduced linear term over its capacity interval. Also the old flow's terminal divergence maximizes p dot x over B(f): any other old feasible flow differs by a conformal residual flow using only old zero-cost physical arcs; on each residual arc nonnegative reduced cost implies p_tail-p_head<=0, so the difference in the p-weighted divergence is nonpositive. Hence the old term and changing terms jointly attain the Lagrangian bound. No actual residual shortest paths or old optimum need be computed to obtain the bound; it is a proof of existence of an optimum in the explicitly known finite box.

Initialize domain D to p_ref=0 and all other p_i in [-hC,hC]. Its ambient affine dimension is at most h-1.

## 3. Exact fixed-dimensional median-hyperplane minimization

The only affine boundaries on which F can change linear piece are:
- p_u-p_v=c for every current distinct priced-arc cost at ordered pair (u,v);
- p_u=p_v for ordering the base-polytope greedy support function.

Thus there are O(h^2) directions, each with a sorted threshold list (and zero as needed). Maintain for each direction a closed permitted interval of its potential difference and a range of still-unresolved thresholds strictly inside its decided slabs. The domain is the intersection of a current affine subspace E, the initial box, and O(h^2) such slabs. All domain computations are fixed-dimensional real LPs with f(h) constraints. Exact vertex enumeration of constant-size affine systems is sufficient; no general approximate LP solver is required.

Recursive algorithm on affine dimension d=dim E:
1. Remove a direction from the unresolved lists if its normal is constant on E. If all lists are exhausted, F is affine upon D, and a minimizer is obtained by one tiny linear optimization. To obtain a valid affine coefficient, choose a relative-interior point of the bounded nonempty polytope D (e.g. average all vertices, enumerated in the fixed affine dimension). Any subgradient there restricted to the affine hull of D is the affine derivative, because all relevant hinge signs and greedy order are now fixed on D. Compute such a subgradient by sorting p and aggregating strictly active hinge capacities; at an equality hinge an arbitrary valid choice is fine if that hyperplane contains D. Optimize this linear form over D exactly.
2. Otherwise choose any unresolved direction a=e_u-e_v and a median threshold t in its currently retained sorted range (BST by order statistic; include the zero threshold if it is a separate unresolved ordering boundary).
3. If D intersect {a dot p=t} is empty, decide by a tiny feasibility/extremum LP which side contains the convex domain D. Keep that side and eliminate the other half of thresholds.
4. Otherwise recursively minimize F on D intersect {a dot p=t}. Since a is nonconstant on E, adding its equality reduces the ambient affine dimension by at least one. Let p* be the returned restricted minimizer.
5. Determine whether a feasible descent direction at p* exists in D, by the explicit small directional-derivative LP below. If none, p* is a global minimizer on D and finish. If a descent direction exists, its normal component a dot d is nonzero: a tangent descent would contradict restricted optimality. Keep the closed halfspace into which this direction points and discard all thresholds beyond the median on the opposite side, including the pivot threshold itself as unresolved.

Why is the halfspace decision correct? For a convex piecewise-linear function the directional derivative F'(p*;d) is convex and positively homogeneous in d. If any better point exists on the opposite side, the direction toward it is a feasible tangent direction with F'<0 by convexity. Combining its direction with the known descent direction to make a dot d=0 gives a feasible tangent direction with strictly negative directional derivative (the tangent cone of D is convex). This contradicts optimality on the hyperplane. Therefore all globally better points lie in the chosen halfspace. A boundary point is permitted, and a hinge threshold on that boundary can be considered resolved because either chosen affine branch agrees exactly at equality. Likewise base greedy order ties on boundaries are harmless.

Every iteration reduces by at least half the unresolved threshold count in one of O(h^2) directions, regardless of how many thresholds in other directions remain. So a level of dimension d makes O(h^2 log(M+2)) recursive calls of dimension d-1 plus local work. Depth <=h-1. For each pair, physical parallel arcs with identical cost can be treated as one boundary; a BST median among physical records also works because deciding the sign removes all copies at the pivot, and at least half records. A direction which is not constant on E but has D entirely in its median hyperplane still reduces ambient dimension on recursion and is subsequently resolved, so lower-dimensional domain degeneracy poses no issue. The recurrence yields (log(M+2))^{O(h)} times a function of h.

## 4. Exact descent test without scanning changing arcs

At a candidate p*, the directional derivative of the support term is

sigma_f'(p*;d)=max_{pi refining the weak order of p*} b_f^pi dot d.

Proof: for any finite set of greedy vertices, directional derivative of its support function is the maximum of d dot x over its p*-maximizing vertices. Equivalently sort vertices lexicographically by (p_i*,d_i), which for sufficiently small positive epsilon is a greedy maximizer of (p*+epsilon d) dot x. Its permutation refines the weak p* order. Thus it suffices to enumerate the at most h! refining permutations, using f table for each greedy vector; duplicates harmless.

For each ordered pair (u,v), use the BST queries at threshold a=p*_u-p*_v. Let U_< be summed capacity of arcs of cost strictly less than a, and U_= that of arcs with cost exactly a. Their hinge directional derivative is

U_< (d_u-d_v) + U_= max(d_u-d_v,0).

The remaining dual term contributes -b dot d. Hence formulate a constant-size LP to minimize

t_base + sum_pairs [U_< (d_u-d_v)+U_= t_pair] - b dot d,

subject to t_base>=b_f^pi dot d for all refining pi, t_pair>=0, t_pair>=d_u-d_v (omit if U_=0), and tangent feasibility of d in D. The latter means E's homogeneous equalities and a nonpositive derivative for every active domain inequality at p*. Add ||d||_infty<=1, allowed by homogeneity. Bound auxiliary t_pair by 2 and t_base in absolute value by max_pi ||b_f^pi||_1; these bounds preserve an optimal epigraph representation and give a bounded LP. If the minimum is strictly negative, the returned d is a genuine local feasible descent, because for sufficiently small positive step every formerly inactive inequality stays inactive and the piecewise-linear objective changes according to the directional derivative. If minimum is nonnegative, no better point in D exists: any segment toward a better point gives negative directional derivative by convexity. This implements the decision from Section 3 with only fixed-size arithmetic and O(h^2 log M) BST queries.

All optimization and equality/sign tests are exact field arithmetic; degeneracies, parallel thresholds, p-coordinate ties and unbounded original arc cost spread do not require numerical tolerances.

## 5. Recovering a compressed exact optimum and every physical arc

Let p* be the returned optimal dual. For each ordered pair, all arcs with c<p*_u-p*_v must be saturated, all arcs with c>p*_u-p*_v may be zero, and those with equal cost can have arbitrary feasible flow within their capacities. Set the first two classes accordingly; compute their aggregate divergence and exact cost via the pair BST prefix sums. Let b_res=b minus this saturated divergence.

The remaining variables y_tie are one total flow per ordered pair, with 0<=y_tie<=the pair's summed tie capacity. Let x=b_res-A y_tie. Solve the fixed-size feasibility LP

x(S)<=f(S) for every S subset K, x(K)=0,
p* dot x = sigma_f(p*),
and the tie-capacity interval constraints.

There are at most h^2 variables, 2^h+O(h^2) constraints, arbitrary real coefficients but fixed dimension, and bounded y_tie. Exact vertex enumeration is sufficient. Feasibility follows from primal/dual optimality and complementary slackness in the reduced LP. Every feasible choice here attains the same objective optimum because all selected changing-arc flows minimize their reduced costs and x lies in the exposed face of B(f). The exact objective is summed saturated cost plus tie-price times aggregate tie-flow on each pair; original free base cost zero.

To realize x physically in G_0, use the companion terminal cut oracle's tight-face greedy decomposition, which gives at most h weighted greedy vertices in O(h^2 2^h) operations. It also preserves the exposed face: every p*-prefix subset with strictly positive consecutive potential difference is tight at x, and the face-walk preserves every subset tight at the starting vector. Retrieve precomputed nested-cut transition witnesses for each returned permutation; their convex combination is the exact old flow.

For an old physical arc (u,v), and a given returned permutation pi, find each endpoint's block by binary searching membership in the h nested original pinned cuts A_{prefix}; their membership arrays are preprocessed. If same block, retrieve q_{S,i}(e) by physical arc ID; otherwise use full capacity if tail block earlier, zero in reverse. Sum over <=h weighted permutations. This is O(h log(h+2)) time with indexed storage and no scan of the old graph. For changing physical arcs, membership in strictly active/inactive cost classes gives immediately full capacity/zero. Equal-price tie arcs in each pair are assigned the computed aggregate y_tie in fixed ID prefix order: individual arc flow min(u_e,max(0,y_tie-capacity of preceding IDs of that equal-cost group)). BST prefix sums make this a logarithmic-time query. All choices can be deterministic, so arc queries refer to one consistent primal optimum.

## 6. Potential connection to prior small-core results

Projection onto terminal cut inequalities and static optimization of few priced terminal pairs already appear in companion small-core MCF investigations. The exact median-threshold/dimension-recursion argument exploits that the dual arrangement has only O(h^2) fixed directions, though arbitrary many real thresholds and capacities. Its maintained cost order statistics permit repeated arbitrary price/capacity updates without re-reading the fixed graph or all changing arcs. The preprocessed transition witnesses provide physical realizations without invoking another large maxflow. This is a restricted dynamic theorem and does not resolve unbounded priced endpoint dimension. Full literature priority on dynamic fixed-terminal mincost flow remains to be screened.
