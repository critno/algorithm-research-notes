# Exact terminal capacity-update and graph attachment oracle with single-exponential witness preprocessing

## Result and model

Let G be a fixed directed graph on N vertices and M arcs, with arbitrary finite nonnegative real capacities. Fix a labelled terminal set K of h vertices. Preprocess G into a data structure of O(h 2^h (M+N)) space using O(h 2^h [T(M+N)+M+N]) operations, where T is the complexity of an exact real-capacity directed maxflow algorithm. Song and Yue's deterministic candidate https://hexagonmath.org/2612.06531v1 states T(s)=s^{1+o(1)}, in the field arithmetic/comparison model; the reduction itself works with any exact maxflow algorithm and is strongly polynomial independently of capacity encoding.

A query supplies any new arcs with endpoints in K and arbitrary finite nonnegative real capacities (including changing any preregistered arcs omitted from the fixed base), and s,t in K. Return exact maxflow value, a minimum cut represented by a reference to one precomputed base cut, explicit flow on all new arcs, and a compressed exact flow on the old graph. Time O(h^2 2^h + h M_new). The compressed old flow uses at most h nonnegative coefficients and permutations of K and at most h^2 references to precomputed local flow witnesses. It can be expanded in O(hM+h^2 N) operations. No dependence on M,N in the query unless explicitly expanding or reading a large new graph.

More generally the query may attach an arbitrary new directed graph H sharing exactly the terminal vertices K with G (private vertices of H are allowed). Take s,t in K, adding isolated copies in G if necessary; one can allow a source or sink in H private vertices by adjoining it to the fixed terminal labels as an isolated placeholder. With O(2^h T(|H|)+poly(h)2^h) work plus output, return exact value/cut, explicit flow on H and compressed flow on G. The same oracle accepts arbitrary terminal divergence b and checks feasibility, providing witnesses or a violating original cut. We use no general LP solver.

The cut-value projection f below is the classical terminal mincut / exact mimicking network object. The main constructive observation is that single-exponential many local flow witnesses suffice to lift every query; a separate old-graph flow per terminal permutation (h! possibilities) and double-exponential-size graph contraction are unnecessary.

## 1. Terminal cut projection

For each S subset K, define f(S)=min{u(delta^+(A)): A subset V, A intersect K=S}. Let A_S be the inclusion-minimal minimizer of this pinned cut problem, computed by the residual reachable source side of a maxflow after pinning S to an artificial source and K\S to a sink. Infinite pinning arcs may be replaced by 1+sum of all real capacities, so only finite real maxflow is required. Set A_empty=empty and A_K=V explicitly. Both are minimum cuts of value zero, and the endpoints will simplify the partition later.

Directed cut capacity is submodular. If S,T subset K, the intersection and union of their chosen cuts are feasible for S intersect T and S union T; thus f(S)+f(T)>=f(S intersect T)+f(S union T). If S subset T (with T != K), the intersection A_S intersect A_T and union A_S union A_T are feasible cuts for S and T respectively. Submodularity forces both optimal. Minimality of A_S implies A_S intersect A_T=A_S. Hence S subset T entails A_S subset A_T, also for our explicit endpoint choices. This proof handles ties; no unique minimum cut assumption is needed.

All f(S), A_S can be computed in O(2^h[T(M+N)+M+N]) operations and O(2^h N) space.

For a vector b on K (outflow minus inflow), define the base polytope B(f)={b: b(K)=f(K)=0, b(S)<=f(S) for all S subset K}. Exactly the b in B(f) can be realized by a feasible nonnegative flow on G preserving all capacities and with divergence zero at every nonterminal.

Necessity is the cut inequality. For sufficiency, extend b by zeros to V. For every A subset V it obeys b(A)=b(A intersect K)<=f(A intersect K)<=u(delta^+(A)). Add a supersource feeding positive b_v and a supersink taking negative b_v, with capacities |b_v|. These inequalities are precisely the condition that every supersource/sink cut has capacity at least total positive b. Maxflow gives a feasible realization. This also establishes a certificate for arbitrary b: any violated subset S gives a violated physical cut A_S.

## 2. Greedy vertices

For any permutation pi=(i_1,...,i_h), let S_j={i_1,...,i_j} and S_0=empty. Define b^pi(i_j)=f(S_j)-f(S_{j-1}). By the standard greedy argument for submodular functions, b^pi belongs to B(f): for any subset R, sum its marginal increments in permutation order. Diminishing returns bounds each increment above by the increment when only the preceding elements of R have been inserted; the sum is therefore <=f(R). The full sum telescopes to zero.

For any linear functional w, order pi by nonincreasing w_i. Then for any b in B(f),

w dot b = w_{i_h} b(K) + sum_{j<h} (w_{i_j}-w_{i_{j+1}}) b(S_j)
         <= sum_{j<h} (w_{i_j}-w_{i_{j+1}}) f(S_j) = w dot b^pi.

Equality holds because b^pi(S_j)=f(S_j). Thus greedy vertices maximize arbitrary w over B(f). In particular the convex hull of all greedy vectors equals B(f), by separation; below we give an explicit decomposition avoiding enumeration.

## 3. Single-exponential local flow witness preprocessing

For a greedy b^pi, every prefix terminal cut S_j is tight. The corresponding chosen physical cut A_{S_j} must be saturated in its outward direction and has zero incoming flow in every feasible realization of b^pi. Indeed net outflow equals f(S_j), which is the entire outward capacity; all flows nonnegative, so no inward flow and no unused outward capacity are possible.

By nesting, the prefix physical cuts partition V into h disjoint blocks B_j=A_{S_j}\A_{S_{j-1}}. Each contains exactly terminal i_j, even if it contains many nonterminals. Every physical arc between distinct blocks thus has a forced value: full capacity when its tail's block is earlier in pi than its head's block, zero in the reverse direction. This statement follows by inspecting any prefix cut separating its endpoints.

Consider a transition (S,i) with i not in S. Its block B=A_{S union {i}}\A_S depends only on S,i and not on the remaining order. The prescribed crossing flows are:

* arcs from A_S into B are saturated;
* arcs from B into V\A_{S union {i}} are saturated;
* arcs from B back into A_S and from later vertices into B are zero.

The only nonzero target original divergence in B is b_i=f(S union {i})-f(S). Subtract the known divergence of these crossing flows from this target at every vertex to define the internal balance vector for the induced graph G[B]. Its sum is zero: the difference of the two pinned cut capacities equals capacity(B->later) minus capacity(earlier->B), since earlier-to-later arcs cancel. It is feasible: choose any permutation having transition S,i. Its greedy vector belongs to B(f), so some global feasible flow exists by Section 1. Its crossing arcs at the two tight cuts have precisely the prescribed values, and its restriction to B is a witness of the internal balances.

Therefore preprocess one feasible flow q_{S,i} in G[B] for each of the h 2^{h-1} transitions, using one maxflow feasibility call on that induced graph. Store the flow values by physical arc ID. This does not require knowing any entire permutation realization or rerunning old-graph flows at query time. Total preprocessing bounds are as in the statement, by scanning the original graph and using at most one graph of size M+N per transition.

To realize any greedy b^pi later, retrieve its h transition witnesses. For an old physical arc whose endpoints lie in the same block, use the stored q_{S,i} there; otherwise use full capacity in the earlier-to-later direction and zero backwards. For every block, the local divergence plus crossing divergence is the required b_i at the terminal and zero elsewhere, so it is an exact realization.

## 4. Constructive decomposition in at most h greedy vectors

This is useful for an arbitrary submodular function F on K with F(empty)=F(K)=0, not just f. Given b in B(F), compute all tight subsets T={S:b(S)=F(S)}. Define w_i=number of sets S in T containing i, and take a greedy vertex v maximizing w dot x by Section 2.

The sum of all inequalities indexed by T says w dot x<=sum_{S in T} F(S), with equality at b. Hence v also attains equality, so every inequality in T is tight at v individually. In particular v lies in the current minimum face (intersection of all inequalities tight at b).

If b=v, finish. Otherwise set

t = min_{S: (b-v)(S)>0} [F(S)-b(S)] / [(b-v)(S)].

At least one denominator is positive since b-v is nonzero and its coordinate sum is zero (some singleton suffices). All such numerators are strictly positive, because any set already tight at b is also tight at v. Thus t>0 is a finite field value. Let b'=b+t(b-v). It remains in B(F) by the chosen minimum ratio, preserves every prior tight equality, and acquires at least one new tight inequality. The latter cuts the old face properly because b did not satisfy it tightly. The face dimension decreases by at least one. Moreover b=(t/(1+t))v + (1/(1+t))b'. Repeat on b', accumulating the coefficients by multiplication.

Dimension of B(F) at most h-1, so at most h greedy vectors are returned. All coefficients nonnegative and sum to one. Computing subset sums, tight sets, counts w, greedy vertices, and minimum ratios costs O(h 2^h) per iteration by direct subset enumeration; total O(h^2 2^h). No general LP, numerical tolerance, or factorial permutation enumeration is required. All equality tests are exact. This is a constructive face-walk version of Caratheodory specialized to base polytopes.

## 5. Query of new arcs on K

Let g(S) be the capacity of new arcs from S to K\S. Aggregate capacities of parallel new arcs (preserving individual records for output); evaluating all g(S) by direct h^2 scan per subset costs O(h^2 2^h + M_new). It is a submodular cut function with g(empty)=g(K)=0. The combined graph's pinned terminal cut value equals F_0(S)=f(S)+g(S) because the new arcs' cut incidence depends only on S, not on base vertices.

For s,t, the maximum value is

L = min_{S: s in S, t not in S} F_0(S).

A minimum physical cut is the chosen A_S (and the obvious terminal cut of the new edges). Define b*=L(e_s-e_t). Its subset sum is L for a separating S containing s not t, -L for the opposite separating S, and zero otherwise. Since F_0(S)>=0 everywhere and L is the stated minimum, b* belongs to B(F_0).

Decompose b* into at most h weighted greedy vectors of F_0 using Section 4. For any permutation pi, the greedy vector of f+g is exactly the sum of the greedy vectors of f and g, because every coordinate is a difference of prefix values. Use Section 3 to realize the f part. For the g part, saturate each new arc when its tail precedes its head in pi and give it zero flow otherwise. Its divergence is g(S_j)-g(S_{j-1}) at the j-th terminal because adding this terminal to the cut adds outward capacities to later terminals and removes inward capacities from earlier terminals. Thus this realizes the greedy g vector. Self-loops may be zero.

Combine all these flows with the computed nonnegative coefficients summing to one. This preserves all original and new capacity bounds by convexity and produces exactly b*, giving an exact maxflow. The stored cut is a certificate. To output new arc flows, sum at most h saturated-or-zero terms per arc. The old flow remains compressed as coefficients, permutations and transition references. To expand it, for each of the <=h permutations compute each original vertex's block by scanning its h nested cut memberships, O(hN) per permutation; then evaluate each physical arc once by its endpoints' block and, if needed, the appropriate q_{S,i} pointer. Accumulate across permutations. This costs O(h^2 N+hM) using indexed witness storage, or an extra logarithm if sparse dictionaries are used. The total query bound excluding old output is as claimed.

For arbitrary prescribed terminal divergence b, test b(K)=0 and all b(S)<=F_0(S); if satisfied run the same decomposition. Otherwise a violating physical cut of the base and new arcs certifies infeasibility (or a nonzero total divergence certifies infeasibility directly).

## 6. Arbitrary attached query graph

Let H be any directed graph with its own finite capacities and private vertices, and interface exactly K; the fixed graph and H may share only those vertex labels and no physical arcs. Compute g(S) as pinned terminal mincut of H, plus chosen cut witnesses, by 2^h maxflows. All gluing cut choices on either side are independent given the interface partition, so cut function of G union H = f+g. The preceding value and decomposition arguments still hold.

For every returned greedy permutation, realize its g vector by one feasible maxflow in H using added supply and demand arcs as in Section 1. At most h such calls. Combine those physical H flows explicitly. The old f part uses precomputed local witnesses as before. If an infeasible b is requested, use the union of the two pinned cut witnesses for its violated S. This is exact and single-exponential in h; it does not need an actual graph mimicking network of superexponential size. For an external s or t whose identity is not originally in the interface, an isolated placeholder terminal in the old graph can be reserved; this simply increases h by at most two.

## Scope

All capacities finite here; true infinite capacities can be handled by ordinary finite upper bounds when the queried maximum value is known finite, or by first detecting infinite-capacity source-to-sink paths. Infinite fixed capacities are deliberately excluded from the unconditional preprocessing statement because a uniform finite replacement may depend on arbitrary future query capacities. Fixed base cuts and their witnesses need no magnitude bound. Each base witness can be independently checked for balance and capacity feasibility.

The terminal cut function and base-polytope greedy theorem are classical; the discovery here is the local transition witness reuse together with explicit tight-face greedy decomposition, and using it as an old-graph flow-lifting oracle rather than merely cut-value preservation. Prior-work screening of flow mimicking networks remains separate.


## Prior work clarification

Hagerup, Katajainen, Nishimura, and Ragde, *Characterizing Multiterminal Flow Networks and Computing Flows in Networks of Small Treewidth*, JCSS 1998, https://www.sciencedirect.com/science/article/pii/S0022000098915926, already characterize external (single-commodity signed terminal-divergence) flows by 2^h+1 inequalities and an equivalent doubly exponential-size mimicking network, and obtain linear construction and flow recovery for fixed terminal count on bounded-treewidth graphs. Our Sections 1–2 are classical, not a claim to discover that projection. The intended additional result is the explicit single-exponential-in-h witness preprocessing and old-graph-independent compressed query on arbitrary directed graphs, avoiding enumeration of h! greedy vectors or an actual mimicking graph. Full historical novelty is not yet established.

This oracle preserves total signed terminal divergences for a SINGLE commodity. It does not preserve multicommodity demands with designated source-destination pairs. The latter differs fundamentally: Krauthgamer and Mosenzon, SODA 2023, https://arxiv.org/abs/2207.07363, prove exact multicommodity flow sparsifiers can require unbounded size even for six terminals. Our theorem does not contradict that result.
