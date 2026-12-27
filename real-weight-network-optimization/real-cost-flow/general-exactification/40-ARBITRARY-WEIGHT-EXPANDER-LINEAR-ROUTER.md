# Arbitrary-range weighted expander: a strongly polynomial linear congestion router

27 December 2026. This removes the weight-spread dependence of the ordinary affine L1 fitting primitive on a SUPPLIED weighted expander. It gives an exact linear map and its transpose, with one real-capacity maxflow preprocessing. It does not construct a general dynamic expander decomposition or a full protected-price oracle.

## Statement

Let G be an undirected weighted graph with positive arbitrary real capacities a_e, fixed orientations and incidence B (net outflow), n nonisolated vertices and m physical records. Write d_v=sum_{e incident v} a_e, W=sum_v d_v. Assume known conductance φ>0, i.e. a(δS)≥φ min(d(S),d(V−S)) on every cut. Then there is a deterministic strongly polynomial construction of a linear map R on balanced real vertex demands with

 B R b = b,
 |b_v|≤d_v for all v  ⇒  |(Rb)_e|≤K a_e for all e,

where K=O(φ^{-2} log(nm/φ)+φ^{-1}). The logarithm here depends only on the graph and conductance bound, not edge-weight ratios.

Preprocessing is one exact directed real-capacity maxflow of O(n+m) size, O((n+m)log n) flow-path decomposition work and maximum spanning forest construction. Applying R or its exact transpose costs O(m(K+log n)) arithmetic operations and O(m log n) preprocessed space. Inserting a zero-mean projection extends R linearly to all vertex arrays without changing balanced demands. With the Song–Yue deterministic strongly polynomial almost-linear real-capacity maxflow preprint (Hexagon 2612.06531v1) as backend, preprocessing is almost-linear for inverse-polylog conductance. A classical strongly polynomial maxflow backend also gives a scale-free version.

In particular for ANY arbitrary real oriented edge-cost vector c, p=R^T c has

 Σ_e a_e |c_e−(B^T p)_e| ≤ (1+K) inf_x Σ_e a_e |c_e−(B^T x)_e|.

For ANY balanced gain g, flow Rg either certifies all gradient ratios bounded, or gives an approximately maximizing gradient direction from one row of R (precise factors below). This is an ordinary weighted L1 fitting primitive, not the harder all-threshold clipped fitting theorem.

## 1. Light-to-heavy transport

If W=0 there is nothing to do. Set H={v:d_v≥W/(2n)} and L=V−H. Total light degree D_L is less than W/2, total heavy degree D_H≥D_L. Build a directed network with both directions of each physical undirected edge, capacity a_e/φ each. Supersource connects to each light vertex with capacity d_v; each heavy vertex connects to supersink with capacity d_v.

This network can route all D_L units. Indeed a cut's required amount through physical graph is at most d(S∩L)−d(S∩H). This quantity is ≤d(S). Also it equals D_L−D_H+d((V−S)∩H)−d((V−S)∩L)≤d(V−S). Conductance ensures physical capacity at least min(d(S),d(V−S)). This proves every cut sufficient, hence maxflow feasibility. Heavy vertices are permitted as transit; their total extracted mass is at most their sink capacities.

Take such a nonnegative maxflow and discard its circulation component. Decompose its source-to-sink portion into simple paths with masses α_j. Each begins at a light vertex v_j and terminates at a heavy vertex h_j. For a real signed array z supported on L, define linear routing Pz: along path j send signed amount α_j z_{v_j}/d_{v_j}. Its divergence is z−Ez, where Ez on heavy vertices is the sum of these signed path amounts ending there. Since the original path masses start with total d_v at light v and end with at most d_h at heavy h,

 |z_v|≤d_v ⇒ |(Pz)_e|≤2 a_e/φ and |(Ez)_h|≤d_h.

The factor 2 allows paths using both directed copies; cancellation between opposite directions only improves the bound. Also ||Ez||_1≤||z||_1, by triangle inequality and conservation per source. The map is exact linear.

The path decomposition need not expand long paths. One standard implementation maintains a selected-successor dynamic forest of positive residual flow edges. Follow the path from the supersource to its selected root; extend the root by an unselected positive arc or cancel a directed cycle if it returns into the tree. On reaching the supersink subtract the path bottleneck and emit that simple path. Each cycle/path subtraction saturates at least one positive record; cut zero records and discard remaining circulation after the source has no flow. With dynamic tree path minimum/subtraction and link/cut operations this is O((n+m)log n) amortized. Equivalently one may use standard efficient acyclic flow decomposition plus proportional splitting on the DAG. In the path implementation store immutable binary concatenation ropes for selected dynamic-tree paths; each local aggregation update creates O(1) new rope nodes. Snapshot the path rope at emission, exclude artificial endpoint arcs, and store source, sink and mass. Total rope size O(m log n). Applying the linear path map assigns a scalar to each emitted rope root and propagates sums through this DAG to physical edge leaves; its transpose reverses these linear additions. This avoids Θ(nm) expanded path length. All choices and coefficients are independent of the input demand z.

## 2. First move arbitrary bounded-density demand onto heavy vertices

For balanced b with |b_v|≤d_v, take its light part z=b|_L. Route Pz. Remaining demand b^H=b−BPz is supported on H and |b^H_v|≤2d_v. It remains balanced.

## 3. Weighted lazy mixing without a minimum-weight requirement

Let the lazy reversible random walk P_w have stationary distribution π_v=d_v/W. A signed mass array f corresponds to density f_v/d_v. One step's physical flow on oriented uv is (a_uv/2)(f_u/d_u−f_v/d_v); divergence equals old mass minus new mass. Since the random walk preserves the density sup bound, every step from b^H has per-edge absolute flow≤2a_e. The total flow of T steps is linear and has congestion≤2T.

For balanced f, lazy Cheeger gives spectral contraction (1−γ)^T on zero-mean L2(π), γ≥φ²/4. Initially density norm≤2. Thus the remaining mass b^T satisfies

 ||b^T||_1 ≤ 2W(1−γ)^T.

This is a TOTAL-mass bound. Unlike a pointwise mixing proof, it makes no use of π_min or of the smallest edge capacity.

## 4. Second light-to-heavy transfer, then one robust heavy tree

Apply P to the light part of b^T. Its density is still bounded by 2, so congestion≤4/φ and its remaining demand b^R is supported on H. Because E is l1-nonexpansive, ||b^R||_1≤||b^T||_1.

Every cut separating two heavy vertices has both side volumes at least W/(2n), so cut capacity at least φ W/(2n). Consequently some crossing edge has weight at least θ=φ W/(2nm). The graph of edges weight≥θ therefore connects all heavy vertices: otherwise the cut of one component would violate the preceding fact. Build a maximum spanning forest and retain the subtree connecting H; every edge on it has capacity≥θ. If |H|=1, the final balanced heavy residual is zero.

Choose T with 2W(1−γ)^T≤θ, e.g. T=O(φ^{-2} log(nm/φ)). This depends only on the known φ bound and graph sizes; an integer choice can be made by repeated doubling of a rational control or a standard integer logarithm bound, with no numeric spread search. Route b^R on the retained tree by subtree sums. Every edge's absolute flow is≤||b^R||_1≤θ, so the tree step congestion≤1.

Summing first light transfer, T walk steps, second light transfer and tree routing defines the exact linear R. Divergences telescope to b. Total congestion at most 6/φ+2T+1. Applying R and R^T uses the fixed path maps, repeated linear walk updates (transpose in reverse order), and fixed tree aggregation with adjoints. Extend it to unbalanced array by first subtracting (sum b)π. No dynamic or numerical inversion is required.

## 5. Ordinary affine fit and cut direction

For an edge array f with |f_e|≤a_e, the divergence b=Bf obeys |b_v|≤d_v. Thus ||R B||_{a,∞→a,∞}≤K. Let Q=I−R B; the adjoint Q^T=I−B^T R^T has weighted l1 norm≤1+K. For every price x, Q^T B^T x=0 because BR is identity on balanced demands and R is extended by the fixed mean removal. Therefore p=R^T c satisfies the displayed affine loss approximation by applying Q^T to c−B^T x and minimizing in x.

For a balanced gain g let t=max_e |(Rg)_e|/a_e. For any price v,

 |g·v|=|(Rg)·B^T v|≤t Σ a_e |(B^Tv)_e|.

If t>0 choose e maximizing it and define v=R^T sign((Rg)_e) 1_e/a_e. Then g·v=t and Σ a_e |(B^T v)_e|≤K, since B^TR^T is the adjoint of RB. This gives gradient ratio at least t/K, a K approximation to the optimum. The exact affine and CUT guarantees combine by triangle: |g·(v−p)|≤t(L(c−B^T v)+L(c−B^T p))≤K(2+K)ρ_answer L(c−B^T v). No separate joint-price proof is required on this supplied expander.

## 6. Scope

The earlier weighted expander fit required polynomial weight ratio to drive total residual below min_e a_e. The light/heavy transport fixes precisely that issue: residual is concentrated only on heavy vertices in two O(m polylog) linear maps; the final tree has a capacity threshold comparable to total volume divided by a polynomial in graph size. This works even on an exponentially weighted path of constant conductance, where pointwise mixing/all-vertex diameter would take many steps.

This is a local static construction. It does not show that the complete dynamic protected-price engine supports arbitrary weight scales. A dynamic splitter/expander hierarchy and amortized changes to its coefficients and path ropes are additional interfaces. It can however be used when a hierarchy block is rebuilt statically, with arbitrary real physical weights and exact linear transpose.
