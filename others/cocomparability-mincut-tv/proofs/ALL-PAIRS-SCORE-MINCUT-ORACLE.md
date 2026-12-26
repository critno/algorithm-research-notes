# Linear-preprocessing exact all-pairs edge connectivity of unit incomparability graphs

## Theorem

For any finite poset P on n vertices, let G be its undirected simple incomparability graph, each edge capacity1. Let p_v,q_v count strict predecessors/successors, d_v=n−1−p_v−q_v, w_v=n−1+p_v−q_v=d_v+2p_v, and x_v=w_v+1∈[1,2n−1]. Given these counts, we preprocess in O(n) time and space for exact s–t minimum-cut VALUES for all distinct vertices s,t, in O(1) time per query. An actual minimizing partition can be recovered in O(n) time per query. Explicitly define
 h(z)=z²+Σ_v min(0,x_v−2z),  z=0,...,n,
 g(x)=min_{0≤z≤n} (h(z)+|2z−x|),  x=0,...,2n.
Then
 λ(s,t)=min(d_s,d_t, min_{x∈[min(x_s,x_t),max(x_s,x_t)]∩Z} g(x)).
All values thus depend only on predecessor/successor counts, not the adjacency list. This is an exact all-pairs result, not a prefix-only cut claim: a separating ideal may differ from an unconstrained score prefix.

Also an O(n)-size weighted tree with at most 2n+1 auxiliary nodes represents all pair VALUES by path minimum edge weights. If an ordinary n-vertex value tree is desired, bucket Kruskal and DSU contract away auxiliary components in O(n α(n)) time (linear with disjoint-set unions along fixed tree edges, Gabow–Tarjan). This does not by itself guarantee that every fundamental tree partition is an actual minimum cut in G (the stronger Gomory–Hu cut-partition requirement), so call it a bottleneck VALUE tree unless separately establishing fundamental cuts. O(n) query-time actual witness recovery is independent.

For an implicit permutation graph (rank pairs i,π_i), x_v=i+π_i−1 in 1-based ranks, while degrees are inversion participation counts; obtain all in O(n log n) and then use linear preprocessing. More generally fixed-dimensional product-order counts by standard dominance queries. This includes dense G without listing edges. Scope unit internal capacities; arbitrary weighted incomparability graphs not claimed.

## 1. Structural lemma for local cuts

For any distinct s,t, either λ(s,t)=min(d_s,d_t), or some minimum s–t cut has one side a poset ideal. (Either orientation allowed.)

Assume first G connected and λ<min(d_s,d_t). Choose minimum cut S,T with s∈S,t∈T. Both induced sides connected: if a component of S lacks its terminal, moving it to T strictly decreases cut (it has no edge to other components of S, at least one edge outside by connectivity); similarly T.

There exists a vertex s0∈S with NO neighbor in T. In fact if every internal neighbor z of s has some edge to T, charge one crossing edge per such neighbor z and additionally all crossing edges incident to s. These are distinct by their S-side endpoints. Their total is d_s>λ, contradiction. Thus some internal neighbor of s has no crossing edge. Likewise obtain t0∈T.

If a vertex z is comparable to every vertex of a connected incomparability subgraph, comparability direction is uniform: opposite directions along an incomparability edge contradict transitivity, then propagate along its paths. Apply to s0 and t0: all of T comparable to s0; all of S comparable to t0. Exchange S,T (and their terminal names) if necessary so that s0<t0. Then s0<every vertex of T, and every vertex of S<t0.

Consider a poset inversion u∈T, v∈S with u<v. Every graph neighbor z of u that lies in T must have an edge to S: otherwise comparable uniformly with S; if below all S, z<s0<u, and if above all S, z>v>u, both contradict z incomparable u. Charge one crossing edge per such neighbor z plus all crossings incident to u. Distinct T-side endpoints give λ≥d_u. Symmetrically every internal S-neighbor z of v with no edge to T would be either below all T (z<u<v) or above all T (z>t0>v), contradicting incomparability; charge implies λ≥d_v.

Hence neither terminal can occur in an inversion. In particular the entire downset A={x:x≤s} is within S, and entire upset B={x:x≥t} is within T; they are disjoint. Now the pinned monotone unary lemma below shows some minimum cut respecting A selected and B omitted is a poset ideal. The existing optimum respects these stronger pins, so pinned optimum equals λ; therefore an ideal optimum exists.

Disconnected G: connected components of incomparability graph are totally ordered in the poset (uniform comparison along each component's paths). For s,t in different components, a component-order prefix separates them with cut0. For s,t in same component apply above there; extend an ideal in that component by including all earlier components and excluding later, with no extra crossing edges. Singleton degree unchanged.

## 2. Pinned monotone-unary ideal lemma (self-contained)

For a finite poset incomparability graph with unit edges, let c_v be any order-preserving real unary values. Some minimizer of
 J(S)=|δ_G(S)|+Σ_{v∈S}c_v
over arbitrary subsets is an ideal. Here is the short isotonic proof.

For any x∈[0,1]^n let y be Euclidean nearest point in closed convex antitone cone C={z:u<v ⇒ z_u≥z_v}. Coordinate clipping into [0,1] preserves C and cannot worsen distance to x, hence y∈[0,1]^n. Define E(y)=Σ_{uv edge}|y_u−y_v|+Σ c_v y_v. Choose subgradient G_v=Σ_{z adjacent v} sign(y_v−y_z)+c_v, sign(0)=0.

For comparable u<v with y_u=y_v, common neighbors cancel in G_u−G_v; a neighbor z of u not adjacent v is comparable to v and must satisfy z<v (v<z would imply u<z), so y_z≥y_v and its contribution to G_u is nonpositive. A neighbor of v not u must be above u, giving a nonpositive contribution to −G_v. Also c_u≤c_v. Thus G_u≤G_v for tight comparable constraints. Then y−εG lies in C for sufficiently small ε>0 (strict inequalities persist, tight ones maintained). Projection variational inequality ⟨x−y,z−y⟩≤0 for all z∈C yields ⟨x−y,G⟩≥0. Convexity gives E(x)≥E(y). Rounding by all thresholds y_v>θ with θ∈[0,1] produces ideals and exact coarea identity E(y)=∫J({v:y_v>θ})dθ. Taking x an optimum binary vector gives at least one ideal attaining optimum.

To enforce A downset selected and B upset omitted, disjoint, assign c_v=−K on A,+K on B,0 elsewhere with K>total ordinary edge capacity. These c are order-preserving; any violated pin increases unary by K relative to correct pins and cannot be compensated by any cut-capacity decrease; feasibility trivial (A itself). Therefore minimum pinned cut has an ideal representative. This is precisely the lemma used in Section 1.

## 3. Surrogate for arbitrary subsets; exact pair formula

For ANY subset S of r vertices, let inv(S)=#{(u,v):u<v,u outside S,v inside S}. Because internal comparable pairs count Σ_{v∈S}p_v−inv(S), its true cut is
 C(S)=Σ_{v∈S}w_v−r(r−1)−2inv(S).
Define surrogate H(S)=Σ_S w−r(r−1)≥C(S), equality iff S an ideal.

For a pair s,t, minimum H over separating subsets (either orientation) is ≥λ(s,t); if some minimum separating ideal exists, equality. Since singleton cuts always give upper bound min(d_s,d_t), Section1 proves exactly
 λ(s,t)=min(d_s,d_t, min_{S separating s,t} H(S)).
This is the reason one can optimize surrogate over ALL subsets with only terminal pins (no need to explicitly enforce predecessor/successor closure).

Concave integer tangent identity −r(r−1)=min_{z=0..n}[z²+(1−2z)r], equality at z=r. Exchange the finite minima over S,z. For fixed z, pointwise choose v iff x_v−2z<0, giving h(z). Force selection of s and exclusion of t: additional cost max(0,x_s−2z)+max(0,2z−x_t). If x_s≤x_t, this is pointwise no larger than reversed orientation, and equals distance from 2z to closed interval [x_s,x_t]. (Scores tied: either orientation.) Thus
 min_{S separating} H(S)=min_z[h(z)+dist(2z,[x_s,x_t])]
 =min_{x∈[x_s,x_t]∩Z} min_z[h(z)+|2z−x|].
Combined with degree terms gives announced λ formula. Even if the originally found optimum ideal oriented terminals differently by score, this minimum over surrogate orientations is exact by preceding inequalities.

## 4. Algorithm, actual cut query

Every x_v is bounded integer in [1,2n−1]. Bucket counts/sums of x_v compute all h(z) from cumulative counts/sums of x_v≤2z in O(n). Initialize array A[2z]=h(z), A[odd]=+∞, then perform left-to-right update A[x]←min(A[x],A[x−1]+1), and right-to-left symmetric update. Result A=g, one-dimensional absolute-distance transform, O(n). Carry originating z as witness under each min. Static range-min of g with argmin via Cartesian tree and linear-time RMQ preprocessing gives O(1) query. For each pair choose lowest among d_s,d_t, range min g over score interval.

If degree term is lowest, actual singleton cut. Otherwise let x* argmin range and z* originating transform minimizer. Orient terminals with lower score selected, higher omitted. Set S={v:x_v<2z*}, force in lower-score terminal, force out higher-score terminal, choose other zero-coefficient ties arbitrarily. This minimizes tangent for pair, whose value by choice equals λ. Actual cut ≤ H(S) ≤ tangent = λ, while S separates pair so actual≥λ; hence both equalities, S genuine minimum cut (indeed ideal as inv=0). This is robust even ties and narrow interval: minimizer z* need not correspond to unconstrained prefix cardinality, but equality forces correct constrained cardinality. O(n) to list partition. If desired represent witness compactly as global score-threshold plus at most one forced included and one forced excluded terminal, with zero ties determined by arbitrary fixed convention. No adjacency required.

## 5. Value tree

Build path on coordinates 0..2n with edge (x,x+1) capacity min(g(x),g(x+1)); attach original vertex v as leaf at x_v with capacity min(d_v,g(x_v)). The minimum along unique path between any two leaves is formula λ, including equal-coordinate leaves. Thus preprocess O(n) exact ALL-PAIRS values by a Steiner tree plus RMQ.

An ordinary weighted tree on only original vertices preserving bottleneck values follows by contracting away auxiliary nodes. For example process the tree's edges in descending bucket weight order (all nonnegative integers bounded O(n)), union their components maintaining an original representative if any. Whenever both components contain original representatives, output edge between representatives at current weight, then merge; otherwise merge without output. At every threshold, connectivity of originals equals that in processed original Steiner tree, so output bottleneck tree exactly preserves λ. Outputs n−1 edges. DSU O(n α(n)); static-tree known unions allow Gabow–Tarjan special linear union-find. Do NOT assert each resulting fundamental partition is an actual minimum cut; actual partition recoverable as above. A genuine fundamental-cut Gomory–Hu tree construction is an additional task.

## 6. Relationship to earlier results and limitations

Global score-order theorem is special case min over pairvalues, but earlier simple all-pairs prefix/rectangle claim was false: local ideal may differ from unconstrained score prefix, and range-distance penalty exactly handles hard terminal pins. Earlier explicit permutation counterexample [7,1,5,0,8,3,6,9,4,2], terminals 0 and9, unique min s-side {0,1,3}, is a poset ideal but NOT an unconditional score prefix or a simple southwest rectangle; formula here recovers it. No contradiction.
This solves full edge-connectivity VALUE oracle and per-query cut witness, a stronger result than previous global-only and two-monotone-terminal restricted subproblems. It does not establish arbitrary weighted version, which fails structural unit-degree charging. Novelty must still be screened in primary literature separately; this proof is self-contained.
