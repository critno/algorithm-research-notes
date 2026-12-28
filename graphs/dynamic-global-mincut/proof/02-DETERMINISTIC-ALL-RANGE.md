# Fully dynamic global edge connectivity, deterministically in Õ(n^{12/13}) amortized update time

## Abstract

In an initially empty unweighted undirected simple graph on n fixed vertices, we maintain the exact global minimum cut value under arbitrary edge insertions and deletions in deterministic Õ(n^{12/13}) amortized update time and O(1) value-query time, in the ordinary word RAM. No explicit minimum-cut witness reporting is claimed. The update bound is amortized, not worst-case. Standard polynomial empty-graph initialization of the cited MSF and low-connectivity blackboxes is allowed, as in the usual dynamic-data-structure model; subsequent work is fully charged. The coarse-maintenance and micro-epoch components themselves do not need costly graph preprocessing on the empty graph.

Kenneth-Mordoch and Krauthgamer (July 2026, arXiv:2607.10689) previously reached the same exponent with randomized worst-case updates, and n^{1+o(1)} worst-case or Õ(n) amortized deterministically. We combine their short-lifetime exact mincut oracle with a **robust** (near-min cut preserving) dynamically maintained expander contraction, not their randomized star contraction. The technical points are that insertions are handled without losing contraction safety, vertex uncontractions have a cumulative volume bound, exact quotient snapshots can be copied without touching every original vertex, and a connectivity-capped forest packing has only two output-edge changes per input edit. A multiscale schedule uses these ingredients for all medium and large edge connectivities.

This proof does not use the weighted spectral sparsifier or Monge result in the separate high-connectivity proof 01. It uses standard dynamic MSF, deterministic expander decomposition, deterministic expander pruning, and the cited deterministic small-mincut and epoch-mincut algorithms. It relies essentially on simplicity of the input graph for the robust contraction. It does not establish the same bound for multigraphs, arbitrary weights, directed cuts, or worst-case update time.

## 1. Cited primitives and notation

For the graph X write λ(X) for its global edge connectivity (zero when disconnected), d_X(v) for the degree, and δ(X)=min_v d_X(v). A nontrivial cut S has both |S|≥2 and |V\S|≥2. All graph edits below are legal single-edge changes.

* **Deterministic static expander decomposition.** Chuzhoy, Gao, Li, Nanongkai, Peng and Saranurak, *A Deterministic Algorithm for Balanced Cut with Applications to Dynamic Connectivity, Flows, and Beyond*, arXiv:1910.08025, Corollary 7.7, https://arxiv.org/html/1910.08025 : for accuracy ε∈(0,1] and parameter r≥1, compute a partition into induced expanders of conductance Ω(ε/(log m)^{O(r²)}) with at most ε vol(X) intercluster edges in m^{1+O(1/r)+o(1)} log^{O(r²)}m deterministic time. In particular for any fixed ζ>0, fix a sufficiently large **constant** r. For a desired conductance φ=n^{-Ω(1)}, take ε=φ times a sufficiently large fixed polylog(n), giving a φ-expander partition with Õ(φ m) intercluster edges in Õ(m^{1+ζ}) time. This assertion holds for sufficiently large n and all m≤n² (handle smaller inputs directly and isolated vertices implicitly; the asymptotic o(1) is absorbed into ζ by choosing r with slack). The static routine in SW19 Theorem 1.2 is randomized and is **not** what we invoke.
* **Deterministic expander pruning.** Saranurak and Wang, *Expander Decomposition and Pruning: Faster, Stronger, and Simpler*, arXiv:1812.08958, Theorem 1.3, https://arxiv.org/html/1812.08958 : given a φ-expander on m' edges undergoing j≤φ m'/10 edge deletions, maintain a monotonically growing pruned set P, with initial volume ≤8j/φ, residual induced conductance ≥φ/6, and cumulative deterministic time O(j log m'/φ²). This primitive is deterministic even though their static expander decomposition is randomized.
* **Dynamic k-connectivity forest packing.** Kenneth-Mordoch–Krauthgamer, arXiv:2607.10689v1, Lemma 2.7 and Appendix B (based on dynamic MSF of Holm–de Lichtenberg–Thorup), https://arxiv.org/html/2607.10689v1 : maintain k sequential maximal spanning forests in deterministic Õ(k) amortized update time. Their union J has ≤k(n−1) edges and |∂_J S|≥min(k,|∂_X S|) for every cut S. We prove the additional output recourse bound below.
* **Short-lifetime mincut structure.** Same July work, Theorem 2.1, Lemmas 2.2–2.5: on a connected weighted undirected graph Q0, for sufficiently small universal c0>0, build in Õ(|E(Q0)|) a deterministic data structure allowing any sequence of at most c0 λ(Q0) single-unit edge edits. Updates take polylog(n) worst-case and exact global cut-value queries Õ(|V(Q0)|). Interpret parallel unweighted edge copies as integer weights; each original edit changes one such weight by at most one. Any single-unit insertion/deletion to a formerly absent or present pair is allowed.
* **Small mincut.** De Vos and Christiansen, *Tree-Packing Revisited: Faster Fully Dynamic Min-Cut and Arboricity*, Algorithmica 2026, arXiv:2405.09141v3 Theorem 5, https://arxiv.org/html/2405.09141v3 : exact deterministic Õ(√n K^{5.5}) worst-case update for unweighted graphs whose λ is always ≤K, maintaining the value. For disconnected states the ordinary dynamic connectivity algorithm can return zero. Their theorem and the July paper's use of it cover the thresholded graph.

The 2023 framework of Goranci et al. (arXiv:2302.05951v2, Section 4.2–4.3, https://arxiv.org/html/2302.05951) uses static expander decomposition, decremental pruning, trimming and shaving to maintain non-singleton mincut sparsifiers. We extend their contraction guarantee to near-min cuts and handle **arbitrary insertions in the current-degree test**, then use the July exact epoch oracle on the small snapshot. We do not assume their exact-mincut-only insertion argument automatically preserves arbitrary future near-min cuts.

## 2. Two-edge output recourse for sequential forest packing

Maintain F_1,...,F_k, where F_i is a spanning forest of the graph remaining after removing all earlier forests. For insertions choose the standard update rule which adds an inserted edge to the current forest only when its endpoints are in different forest components. Feed the new edge into layer 1, then layer 2, and so on until accepted into some forest or all reject. Thus no prior forest edge changes and at most one new edge enters J.

For a deletion, propagate one edge h through the layers. At layer i erase h from its residual graph. If h is not in F_i, no change to F_i and h remains the deleted edge for layer i+1. If h is in F_i, erase it from F_i and, if possible, replace it by a single edge g from the residual non-forest edges before this operation. Then the updated residual graph for i+1 is exactly its old residual graph with g instead of h removed. Continue propagation with h←g. If no replacement exists, the old and new residual graphs for i+1 are identical and we stop. Every intermediate replacement g already belonging to a later forest simply changes its layer. Precisely one deleted edge can propagate from each layer to the next. As a set the union loses at most the user-deleted edge (if it belonged to J) and gains at most one previously unused physical edge (the terminal replacement). Hence each input edit produces at most two output edits to J and Õ(k) amortized maintenance work. This uses the Appendix B update semantics with no gratuitous forest-edge exchanges on insertions. Keep an edge's current forest layer identifier (or unused marker) to report the set difference in O(k) total time. Use a deterministic balanced adjacency dictionary for J.

For every X, J is simple when X is simple. Its preservation inequality implies λ(J)≥min(λ(X),k), and J⊆X gives λ(J)≤λ(X). In particular, λ(X)≤k implies equality, and a value λ(J)<k certifies λ(X)=λ(J). Since |E(J)|≤k(n−1), the average degree is less than 2k, so λ(J)<2k for n≥2, even if λ(X)>k. We use the dVC bounded-connectivity algorithm with K=2k on the low-range packing; no extra vertices are needed. (It is not necessary or generally true that λ(J)≤k.) For medium bands the lower bound λ(J)≥min(λ(X),k) suffices at snapshot time. Exact equality with X is used only when λ(X)<k. All medium graphs remain simple.


## 3. Robust expander contraction under fully dynamic edits

We give a data structure for a simple graph X with at most M edges at all times, following the decremental-pruning framework but using stronger degree tests. Fix φ=n^{-Ω(1)} with 0<φ<1 and M≥φ^{-2}. It maintains a partition P_t of the current X_t and its **exact physical quotient** Q_t=X_t/P_t. Its guarantees are:

(a) At all times the quotient has Õ(φM) physical edges.

(b) Whenever δ_t≥100/φ, every nontrivial cut of size at most λ_t+.01δ_t is the union of classes of P_t, with its exact original size.

(c) Under arbitrary edge edits, amortized maintenance cost Õ(M^ζ/φ²), for any fixed ζ>0 (choosing the deterministic expander decomposition parameter accordingly). It can make an immutable snapshot of the quotient in time Õ(1+|E(Q_t)|) at any time with λ_t>0, keeping an original-vertex-to-snapshot-class map with O(log n) lookup. No n-vertex scan is needed for each snapshot.

Only (b) needs high minimum degree. Thus the structure can run before the connectivity becomes large, without a special initialization then.

### 3.1 Coarse phases; base graph and monotone degree counters

When a coarse phase starts, write X0 for the current input, m0=|E(X0)|, and d0(v)=deg_X0(v). Set phase length T=max(1,floor(φ²m0)), in edits to X. The *base graph* B_t consists of edges of X0 never deleted since phase start. It undergoes deletions only. Keep all other currently present edges separately (including a deleted base edge later reinserted); their count never exceeds T. Maintain the actual adjacency lists of X_t in addition to B_t.

Let I_t(v) count all insertions incident to v in the current phase, even those later deleted. Let D_t(v) count deletions of base edges incident to v. Set the monotonically nondecreasing reference degree
`
d*(v)=d0(v)+I_t(v) ≥ deg_Xt(v).
`
Also B_t⊆X_t⊆X0 plus the currently live inserted edges and, for any set of neighbors, the difference between the degree in X0 and B_t is at most D_t(v). The sum of the I_t counters and the sum of the D_t counters are each at most 2T.

Compute a deterministic φ-expander decomposition of X0. Denote its intercluster edge count by b0=Õ(φm0). For each original expander U0, maintain monotone pruning in the initial induced graph X0[U0]. Feed in deletions of its original edges. A safe upper limit is j_U≤φ |E(X0[U0])|/10; if the next deletion exceeds this limit, declare every vertex of U0 pruned. All pruned vertices are singleton, never unpruned during this phase. For a surviving cluster U=U0\P_U, the graph B_t[U] has conductance at least φ/6. We can avoid feeding edges after the cluster is completely pruned. A cluster of size one needs no pruning. Clusters of initially isolated vertices are implicit singletons.

Let P_all be the union of every vertex pruned by this mechanism (including fully dissolved clusters). For the current phase,
`
Σ_{v∈P_all} d0(v) = O(T/φ + b0).
`
Indeed within an initial cluster, the pruning theorem bounds the original internal volume by 8j_U/φ; if its deletion limit is exceeded the entire original internal volume 2m_U≤20j_U/φ is charged instead. Sum over j_U≤T, adding at most 2b0 original intercluster incidence to get the claimed original *total degree* bound (the pruning theorem itself bounds induced-cluster volume, not original total volume). The residual U still has its expansion under *base deletions only*. Ignoring insertions is intentional.

### 3.2 Trim and shave using d*

For every surviving U maintain a set W⊆U obtained by iterative deletions of a vertex v whenever
`
deg_{B_t[W]}(v) < .4 d*(v).
`
When a vertex is pruned out of U it also leaves W. This is called the trim. After processing all violations W satisfies the reverse, non-strict inequality at every member.

The contractible core is
`
R_U = {v∈W : deg_{B_t[W]}(v) ≥ .8 d*(v)}.
`
Every R_U is one partition class (skip empty ones), and every other original vertex is a singleton class. A core need not be connected; we contract it as an arbitrary vertex set, not necessarily as a forest. W may contain vertices outside R_U. There is no need for W or R_U to remain expanders themselves.

All tests are monotone under phase operations: internal base degrees only decrease as B loses edges or W shrinks, and d* only increases on insertion. Thus a vertex removed from W or R_U cannot become eligible again in this phase. At phase initialization compute W by the same degree-removal rule in X0, then R_U. Maintain degrees to W explicitly for members of initial clusters, and process a queue of violations after each edit. A base edge deletion changes two such counters, when applicable, and can also trigger pruning. A real insertion changes only the two d* counters relevant to the tests (the base graph is unchanged). When a vertex leaves W, scan its currently present base neighbors and adjust their degrees to W; check for both trim and core violations. A core-only removal does not change W and needs no cascading trim work. Monotonicity ensures previously removed vertices stay removed, even if a deletion later decreases the true current degree.

### 3.3 Size bound with insertion-aware charging

Here we charge all removals against the fixed graph X0.

Let A be the vertices removed from their original cluster's trim W by a failed trim test at any point from phase initialization to the current time, excluding removals caused by direct pruning (assign a vertex to the first removal reason). At the moment a vertex v∈A is removed, in X0 it has fewer than .4 d0(v)+.4 I_t(v)+D_t(v) neighbors in its cluster's still-surviving trim including itself. All other X0 neighbors are either outside its initial cluster, direct-pruned earlier, or trim-removed earlier. Therefore
`
.6 d0(v) ≤ (# such outside / earlier-removed neighbors in X0) + .4 I_t(v)+D_t(v).
`
Summing over A, each X0 edge between A vertices is counted at most once among the earlier-removed neighbors, at most vol_0(A)/2 in total. Edges to outside the original cluster contribute at most 2b0; edges to directly pruned vertices contribute at most vol_0(P_all). Hence
`
.1 vol_0(A) ≤ 2b0+vol_0(P_all)+O(T).
`
All vertices outside their original trim have volume
`
vol_0(P_all∪A)=O(b0+T/φ).
`

Now let Z be vertices that fail the core test (initially or later) while remaining trim members; exclude those already charged outside the final trim, so all Z are in their respective current W. At their failure moment, they had fewer than .8 d*(v) neighbors in the then-current trim in the base graph. Since trims only shrink, their original X0 degree to the *final* trim at the current time is at most .8 d0(v)+.8 I_t(v)+D_t(v). All other X0 neighbors are outside the original cluster or outside its final trim. Thus, summing the reverse inequality,
`
.2 vol_0(Z) ≤ 2b0+vol_0(P_all∪A)+O(T).
`
The total volume outside cores is Õ(φm0+T/φ), including initial non-core vertices. Every original edge crossing distinct core/singleton partition classes either crosses initial clusters, or has an endpoint outside the cores. Current non-base edges number at most T. Consequently the exact quotient has at most Õ(φm0+T/φ+T) physical edges. Since T≤φ²m0+1, this is Õ(φM+1/φ)=Õ(φM) by M≥φ^{-2}.

This size proof does **not** assume high degree, actual connectivity, or approximate cut preservation by an auxiliary graph. Its fixed reference degree prevents repeated insertion/deletion from causing trim membership to oscillate.

### 3.4 Strong near-minimum cut preservation

Now suppose δ=δ(X_t)≥100/φ. Let S be any nontrivial cut of X=X_t with c=|∂_X S|≤λ(X)+.01δ≤1.01δ. For every vertex v, let b(v) be the number of incident X-edges crossing S. Moving v to the other side is a nonempty proper cut (because S is nontrivial), of value c+d_X(v)−2b(v), hence at least λ(X). Therefore
`
b(v)≤.5(d_X(v)+c−λ(X))≤.505d_X(v),
`
using d_X(v)≥δ. We use this for the **true current graph**, not the deletion-only base.

Consider a surviving expander U. If S does not split U, its core is already safe. Otherwise choose the side Y of the restricted cut in U with smaller volume in the induced base graph B_t[U], breaking ties arbitrarily. Its volume is at most
`
vol_{B_t[U]}(Y) ≤ |∂_{B_t[U]}Y|/(φ/6) ≤ 6.06δ/φ,
`
since B_t⊆X. In Y∩W every vertex has base internal degree in W ≥.4d*(v)≥.4d_X(v)≥.4δ. Summing these degrees, all counted within U, shows |Y∩W|≤15.15/φ.

If a core vertex v lay on this side, its base degree to W would be ≥.8d*(v). At most b(v)≤.505d_X(v) of these neighbors lie across the global cut, since the base edges are actual current edges. It must then have at least
`
.8d*(v)−.505d_X(v)≥.295δ
`
neighbors in Y∩W on its own side. The input X is simple, so this requires at least .295δ distinct vertices there, contradicting |Y∩W|≤15.15/φ≤.1515δ. Thus no core vertex is on the smaller base-volume side. The core is entirely contained on the opposite global-cut side, simultaneously for every cluster. Every nontrivial near-minimum cut S is a union of classes and retains its exact current physical edge weight.

This proof is why we use a more conservative shave threshold .8 (rather than the exact-mincut threshold around .5). A larger constant threshold costs only a constant factor in the volume charge, and also leaves room for the .01δ near-minimum margin and arbitrary insertions. There is no assumption about future edits and no reliance on the sampled density lemma.

### 3.5 Maintain physical quotient and snapshot labels

Maintain a map f_t(v) from every original vertex to its present class ID. Give every original vertex a distinct singleton ID and every nonempty core its own separate ID during a phase. During a phase a change to the partition is a sequence of single-vertex extractions from a core (core-only deletion or trim/prune removal). For each such event scan the vertex's actual current incident edge list **once**, revise each crossing edge record's endpoint labels, add any newly crossing edge, and discard loops. We can maintain the physical quotient edge list in a deterministic dictionary keyed by original edge identity, with current labels stored; when a physical graph edit occurs, update its record directly. All scans for quotient extraction and trim together cost Õ(m0+T) over a coarse phase, because each vertex is scanned O(1) times and its maximum current degree is at most d0(v)+I_t(v); sum over all vertices. No full original edge list is read when a micro-epoch requests a snapshot.

Store f_t in a persistent balanced segment tree with original vertex index as key, using the identity singleton map as the implicit default. At coarse initialization set only core member labels, in Õ(m0) time (all non-isolated vertices number ≤2m0; other vertices need no explicit record). Each extracted vertex changes one key, O(log n) time and nodes. Keep immutable map roots for current and any active micro-epoch; old roots can be garbage-collected when no longer needed, with work proportional to created nodes. A new coarse-phase partition uses its own root, while previous micro-epoch roots survive until they expire. Quotient core labels are namespaced by coarse-phase ID, and each micro-epoch builds its own dense index for its class IDs. Consequently a graph update can be mapped in O(log n) to the correct frozen classes even after later pruning or a coarse rebuild. No need to copy the n-entry array at the micro-epoch boundary.

When λ(X_t)>0 and the quotient has at least two vertices, every nonempty class is a genuine nonempty proper set, hence has at least λ(X_t) outgoing physical edges. Thus all class IDs occur among quotient edge endpoints, and their count is at most 2|E(Q_t)|/λ(X_t). At snapshot time simply enumerate the actual quotient edge records, assign dense IDs to their endpoint labels (sort or deterministic dictionary), and aggregate parallel edges. If the edge list is empty, connectedness of X_t implies that exactly one class exists; take quotient mincut as +∞. This handles r=1 without enumerating original vertices. Only snapshots at positive connectivity are used below.

### 3.6 Coarse phase running time

A coarse phase includes deterministic expander decomposition in Õ(m0^{1+ζ}), all expander-pruner updates in O(T log n/φ²) (for clusters crossing their allowed deletion limit, dissolve and charge total scanning to m0; their pruner receives only the permitted deletion prefix), and all trim, degree, physical quotient and map work in Õ(m0+T). If m0=0, initialization is implicit and the first edit takes O(1). Isolated original vertices use implicit singleton labels; no n-vertex reset is included. When m0≥1,
`
T=max(1,floor(φ²m0)),  m0≤2T/φ².
`
Thus the total coarse-phase cost is Õ(T M^ζ/φ²). For amortization on an arbitrary prefix, charge initialization of each *new* phase to the preceding completed phase: its edge count m_new is at most m0+T≤2m0+1, so its static rebuild is already bounded by the same asymptotic charge. All incremental operations in a partial phase cost Õ(t/φ²+m0+t), where t is the number of edits so far; the m0 term can also be charged to the preceding completed phase. With an initially empty graph the first phase has no substantial initialization. This establishes (c), including sequences with changing m and intervals during which δ is too small for (b). The number of expensive micro-epoch snapshots is accounted for separately.


## 4. Frozen micro-epochs and exact current cut queries

Take any maintained graph X (either the original graph, or one of its connectivity certificates). Fix a scale L, a cap M≥m_X and choose φ≥200/L, M≥φ^{-2}. Suppose micro-epoch starts at original time t0, and λ(X_{t0})≥L/2. Keep its exact snapshot partition P and graph Q. If Q has ≥2 vertices it is connected, λ(Q)≥λ(X_{t0})≥L/2. Initialize the July oracle on Q in time Õ(|E(Q)|). Exact current mincut of X is the minimum of its current minimum degree and the frozen quotient oracle.

Let a micro-epoch consist of q=max(1,floor(c L)) original graph edits, where constant c>0 is sufficiently small. Each original edit makes at most two X edits if X is a connectivity certificate, or one if X is original. We use c≤.0005 and 2c≤c0/2 to respect the lifetime of the July structure (for the finitely small L, standard per-edit rebuilding is enough; all scales in the final asymptotic algorithm are polynomially large). Since any cut value and λ(X) change by at most one per X-update, for every nontrivial minimum cut S of a later X_t within the micro-epoch we have
`
|∂_{X_t0} S|≤λ(X_t)+2q≤λ(X_t0)+4q≤λ(X_t0)+.01δ(X_t0).
`
Therefore S was preserved by P at the snapshot, by Section 3.4. Project every intervening update to frozen class IDs using the immutable map root, ignoring loops. These edits maintain the **exact** graph X_t/P; they do not depend on the coarse partition's subsequent changes. A quotient cut is always a real cut of X_t. At time t the exact answer is
`
λ(X_t)=min(δ(X_t), λ(X_t/P)).
`
Indeed singleton original cuts are detected by δ and every nontrivial minimizing cut was preserved. If Q consists of one class, its mincut is +∞ at every frozen time, and the equality still follows from the same argument. The quotient remains connected during the oracle lifetime, since λ(X_t) stays positive. The minimum-degree heap is maintained directly on X_t (isolated original vertices contribute zero even if stored implicitly), independently of the quotient.

By Section 3, Q has Õ(φM) edges and, when it has ≥2 vertices, Õ(φM/L) vertices. Rebuilding once per q original updates costs amortized Õ(φM/L). Quotient updates and map lookups are polylogarithmic per original edit; querying after every edit costs Õ(φM/L), after which the answer is simply stored for O(1) public queries. No random query or stale approximation is used. The size and snapshot-cost bounds hold even if the original coarse phase is rebuilt partway through a micro-epoch; the frozen map and oracle live independently of that event.

Combining Sections 3–4 gives cost
`
Õ(M^ζ/φ² + φM/L)
`
per original edit (in addition to maintaining X if it is a forest packing). This cost includes returning exact X cut values throughout any micro-epoch started with λ(X_t0)≥L/2. Coarse maintenance itself does not assume λ(X_t0)≥L/2. We next state precisely how such micro-epochs are selected without extra restarts or knowing future values.

## 5. All scales simultaneously

We use Θ(log n) independent instances with fixed scale parameters. Small n (where the following powers times fixed constants are not yet useful) can be handled by direct deterministic recomputation, affecting only constants.

Let T0=ceil(n^{1/13}) and H=ceil(n^{4/5}). Maintain the exact original value λ_t after each update; initially λ_0=0 for the initially empty graph (n≥2).

**Low instance:** maintain a k=4T0 sequential maximal forest packing J_low of the original graph and apply dVC Tree-Packing Revisited Theorem 5 with parameter 2k to its union, whose actual edge connectivity is always <2k by its edge count. Each original update makes at most two union edits by Section 2, so the value λ(J_low) costs Õ(√n (2k)^{5.5})=Õ(n^{12/13}) per original update. Whenever original λ≤k this value equals original λ. It also certifies that λ≥k if its value is at least k. The graph can be disconnected; maintain such states with the specified deterministic connectivity/low-range interface.

**Medium instances:** for every dyadic L=2^j T0 between T0 and 2H (include the first scale above H), maintain the union J_L of k_L=ceil(8L) maximal spanning forests of the original graph; if k_L≥n, simply take the original graph. This choice can be made once at initialization, though asymptotically the medium scales satisfy k_L<n. Set M_L=8nL+n, so |E(J_L)|≤M_L at all times. Choose
`
φ_L=max(200/L,n^{-1/3}).
`
All medium coarse structures from Section 3 run continuously from the empty graph, even when true connectivity is too low for their safe contraction guarantee. These structures do not need to know λ. Each original insertion/deletion induces at most two edits to each J_L (or one if we directly use original), costing Õ(L) by the packing primitive. At a medium micro-epoch grid boundary t0 (multiples of q_L=max(1,floor(cL))), activate its frozen oracle **if and only if** the already-known exact original λ_{t0}≥L/2; otherwise skip that entire grid cell. When active, λ(J_{L,t0})≥min(λ_{t0},k_L)≥L/2, so Section 4 is valid even if the original graph has connectivity above k_L during that whole cell. The frozen oracle returns λ(J_{L,t}) throughout the cell, which equals true λ_t whenever λ_t≤k_L. An activation uses the already maintained exact quotient and label map, and does not restart any coarse data structure.

If an update at time t needs a medium instance because λ_{t-1}∈[L,2L+1], then λ_{t0}≥λ_{t-1}−q_L≥L−q_L≥L/2, so the current grid cell was necessarily active. Also λ_t≤2L+2≤8L=k_L, so its resulting value is exact. Thus we can choose a medium band based on *the last stored exact value*, not on a guess about the new value.

For each medium instance the amortized cost, including an exact value computation after each active edit and all coarse/NI work while inactive, is
`
Õ(L + M_L^ζ/φ_L² + φ_L n).
`
Since L≤2H=O(n^{4/5}), M_L=O(n^{9/5}), φ_L≥n^{-1/3}, and φ_L n=max(200n/L,n^{2/3}), this is at most
`
Õ(n^{4/5} + n^{2/3+2ζ} + n/L + n^{2/3}).
`
With L≥T0 and ζ=1/100, it is Õ(n^{12/13}).

**High instance:** maintain Section 3 directly on the original graph, with M=n² and φ=n^{-2/5}; use grid scale L=H. For sufficiently large n, φ≥200/H. It has no NI or DCS cost. At high grid boundary t0 activate its frozen oracle if and only if λ_{t0}≥H/2, otherwise skip. Whenever the previous exact value is at least H, the current cell was active (same one-Lipschitz argument). Section 4 then returns the original exact λ_t. The cost is
`
Õ(n^{4/5+2ζ} + n^{4/5}).
`
Here the second term is φ n²/H=n^{4/5}; this is strictly below n^{12/13} for ζ=1/100.

**Selection rule and order of events.** At each original grid boundary evaluate activation using the exact value already stored for that graph state, before processing the next edge update. Feed each real update to all instances. To compute the new exact value, choose low if λ_{t−1}<T0, high if λ_{t−1}≥H, and otherwise the unique dyadic medium L≤λ_{t−1}<2L. The chosen algorithm returns exact λ_t by the preceding cases, because a single edit changes λ by at most one; the low case remains λ_t≤T0<k. Computing every active instance's query in addition is optional (it already fits the cost); no instance reads λ_t before the selected algorithm has actually obtained it. Store the selected value for the next operation. At grid boundaries coinciding with a coarse-phase rebuild, use the current state after all past edits, either before or after the coarse rebuild (both give valid exact contraction / snapshots when the degree premise holds). The micro-epoch oracle lifetime counts only graph edits mapped to its frozen quotient, not the number of internal coarse partition changes, thus extensive split/rebuild events do not consume oracle lifetime.

This deterministic procedure is correct by induction from the empty graph. Every active snapshot is one of the predetermined grid boundaries, separated by Θ(L) real updates. In the initial empty state no medium/high snapshot is constructed; the first expensive activation must already have had a preceding grid cell's worth of true updates by the same connectivity increment argument. Charge its snapshot rebuilding to that preceding disjoint grid interval. For every subsequent snapshot in an instance, charge the immediately preceding grid interval (whether it was active or not). Inactive intervals create no cost beyond continuous coarse/NI updates. The total cost on an arbitrary prefix is the sum of the low bound, O(log n) medium bounds, and the high bound; polylogarithmic factors absorb the number of instances. Apart from standard polynomial empty-state initialization of the cited dynamic blackboxes, no large graph-dependent preprocessing is hidden in the update charging, and repeated crossings of connectivity thresholds do not trigger special initialization.

We obtain deterministic amortized Õ(n^{12/13}) per update, followed by O(1) query. The deterministic algorithms accept an arbitrary sequence chosen adaptively even from their internal state. Arithmetic uses standard word-sized integer counters, comparisons, forest structures, expander decomposition/pruning, and the cited unweighted/weighted integer cut routines. Ordinary storage is polynomial in n (one may retain full graph copies in the sequential forest packing); no near-linear-space guarantee is asserted.

## 6. Where the improvement comes from; what remains

Existing deterministic GHN23 contraction followed by a fresh static mincut every update has a cost proportional to its whole Õ(φm) quotient per update. We preserve every nontrivial near-min cut at a snapshot, which makes the exact July mincut oracle valid for Θ(λ) original edits on the **same** contraction; a fresh quotient is needed only once per grid cell. The strong trim/shave degree criterion is explicit, and it is not a sampled star-contraction statement. For medium λ a low-recourse NI sparsifier gives m=O(nλ), leading to per-update quotient overhead Õ(φn) rather than Õ(φm). Deterministic expander decomposition and pruning are maintained continuously and are not charged to a separate re-read of the entire graph every small epoch.

The low-medium crossover still occurs when √n L^{5.5}=n/L, i.e. L=n^{1/13}. For λ well above this scale, the result is deterministic Õ(n/λ+n^{2/3+2ζ}+λ) in the medium range (using a matching band) and Õ(n^{4/5+2ζ}) in the highest range under the fixed global schedule. The low λ primitive still controls the general exponent. Improving its polynomial dependence on λ, or obtaining smaller effective contraction size at φ below 1/λ, could lower the exponent. This proof derandomizes the July exponent with an amortized, not worst-case, bound; it does not yet improve its numerical exponent or worst-case guarantee. The December 2026 randomized small-λ result with n^{O(√ε)} for λ≤n^ε does not directly give a smaller crossover exponent because the hidden constant is not specified to the needed precision.
