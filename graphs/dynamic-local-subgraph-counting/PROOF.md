# Dynamic weighted common neighborhoods in sub-m^(2/3) worst-case time

Research note, 2026-12-31. A standalone primitive for dynamic weighted intersections; the proof does not rely on the separate 4-cycle or 4-clique algorithms. See [dependencies and scope](DEPENDENCIES.md).

## 1. Statement

Maintain an initially empty simple undirected graph with fixed vertex universe and a weight W_w at each vertex. Operations: arbitrary legal edge insert/delete, vertex-weight assignment/addition, and query
\[
C(p,q)=\sum_w W_w A(p,w)A(q,w),
\]
for any two vertex labels (including p=q). Weights may be signed integers of polynomial magnitude on word RAM, or exact signed real scalars in the real arithmetic model. Initially weights are zero (or supplied by a stored array). If the input weights are arbitrary, their initial read/storage costs O(n), separate from the graph operation bounds.

There is a deterministic worst-case O~((m+1)^.570) bound per operation, with m the current edge count. The bound is uniform over adversarial update/query orders, including weight-only operations and arbitrarily long inactivity of any individual vertex. Polynomial space, with O~(n+M^(2x)) live records for the stated x=.570 and current scale M=Theta(m+1). For unweighted common-neighbor counts (all weights fixed 1), the same construction without matrix products gives O~(sqrt(m+1)) worst-case updates/queries and O~(m+1) graph storage (plus any explicitly supplied vertex array).

The elementary static-degree split for this primitive would scan a low query endpoint, use a table of high/high pairs, and handle a weight update by an outer product on its high neighbors. With threshold M^a its worst bound is max(M^a,M^(2-2a)), i.e. M^(2/3). The improvement here batches the actual outer products while dynamically admitting labels without synchronizing their birth times.

Literature context (not a field-wide priority claim): [HHH, Fully Dynamic Four-Vertex Subgraph Counting](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.SAND.2022.18) (SAND 2022) and [Hanauer–Heck–Henzinger–Sidl, From Theory to Practice and Back Again](https://arxiv.org/abs/2610.29776) (2026, ALENEX 2027) concern unweighted subgraph counts. [Kara et al., Counting Triangles under Updates in Worst-Case Optimal Time](https://arxiv.org/abs/1804.02780) studies the triangle-count setting. A weight change in our primitive changes the contributions of all two-paths having that middle vertex; it is not one edge-weight or relation-tuple edit. The known OMv lower bound for dynamic triangle counting is consistent with our exponent above 1/2.

## 2. Finite-scale service: monotone labels

Let M>=1, positive integer threshold T=ceil(M^x), with x>=1/2, and consider a service starting on an immutable base graph/weight snapshot of O(M) edges, receiving O(M) subsequent UPDATE operations (queries do not advance jobs). Edges and weights are stored in deterministic persistent dictionaries, allowing frozen roots to be saved in O(1) references and membership/weight/degree reads in polylog n. Use graph-size sparse storage, no scan of all isolated vertex labels.

At initialization admit all vertices of degree >T as active heavy labels, with distinct deterministic IDs. Later, if a nonadmitted vertex reaches degree 2T by an insertion, admit it permanently with a new ID, freeze that specific time's graph/weight roots, and launch its row-baseline job. It is not active until its next T incident edge edits have occurred. Weight changes do not count as incident edge edits. No admitted label is dropped or reused during the service. The bound H=O(M/T) on ALL admitted labels, including pending ones, follows because initially O(M/T) vertices have degree >T, and each later admission requires at least T net degree increases since the base snapshot. All such increases can be charged to distinct incident insertion units (one graph insertion provides two), and the service has O(M) updates. A vertex not yet active has current degree <=3T (includes pending vertices with at most T incident edits after its 2T birth), even if unrelated global updates are arbitrarily numerous.

For a pair of admitted labels i,j let beta(i,j) be the time at which both have become admitted (the later birth), with initial labels born together at service start. We maintain its baseline C_beta, plus exact corrections from operations AFTER beta. This baseline might not yet be computed for a pending label, but corrections will accrue immediately regardless. No pair's baseline is ever reset during the service.

### 2.1 Initial baseline and birth jobs

For every initial pair i,j, including the diagonal, precompute the weighted intersection at the base snapshot. Iterate every nonisolated middle vertex w, form its initial heavy-neighbor list, enumerate unordered pairs (including diagonal) from this list and add W_w. The cost of scanning graph and enumerating is O~(M+sum_w deg_H(w)^2)=O~(M H), since deg_H(w)<=H. Store absent entries as zero.

When a new label i is born, the graph at birth has deg(i)=2T. Its job computes baseline C_beta(i,j) for every earlier label j (including pending), and its diagonal. Use the saved birth snapshot and saved earlier-label prefix: for each j scan the birth neighbors of i, check adjacency to j at the exact same birth snapshot, and sum the birth weight. Cost O~(T H) = O~(M). Pause the deterministic job and execute a sufficient fixed O~(M/T) instruction slice on each of the next T incident edge edits at i. At the T-th such edit activate i; the complete row is necessarily ready. It is not active early. The next edit after its birth supplies first slice. No work is required if i isn't touched, and its degree remains <=3T while pending. At each edge update at most two existing owner jobs advance. Creating a job saves roots, earlier-label prefix, and initializes one correction row in O~(H) work; it does not copy the graph.

If both queried labels are active, the pair's baseline exists: for two initial labels it's from setup; otherwise the later-created active label finished its job, independently of when the earlier label's job finished. A later label's initialization only reads immutable birth state, never relies on an older pending computed row.

### 2.2 Adjacency corrections

Maintain a separate symmetric table E(i,j) of adjacency-induced changes since beta(i,j), initialized to zero at pair creation. For a legal edge edit {u,v} with sign sigma=+1 insert/-1 delete, first keep vertex weights fixed at their OLD values. If u is admitted (active or pending), iterate all currently admitted j!=u and add
  sigma W_v A(j,v)
to E(u,j) using BEFORE-edit adjacency; on E(u,u) add sigma W_v. Likewise if v is admitted iterate j!=v and add sigma W_u A(j,u), diagonal sigma W_u. Use the pre-edit graph for all these reads. If both u,v are admitted, their pair (u,v) receives two zero contributions due to zero diagonal; the changes occur at distinct middle coordinates and no cross term is missing. Every other potentially affected pair has exactly one changed endpoint (or is a diagonal), so these formulas account for its entire adjacency change. Pairs not yet born receive no correction. Actual graph adjacency is then changed. Progress/activation of existing jobs and new label births occur after the actual edit, so new baselines include this edit and their corrections exclude it. This costs O~(H+M/T+1) per edit (two job slices and <=2 births). Adjacency is maintained for all vertices so pending-label memberships are real.

### 2.3 Weight corrections as actual time-stamped rank-one columns

For a weight update W_w += delta, with adjacency held fixed, compute actual membership column v_w of all admitted labels:
\[
(v_w)_i=\begin{cases}
A(i,w),&i\text{ has been admitted},\\
0,&i\text{ is a future label}.
\end{cases}
\]
The weight-induced pair change is delta v_w v_w^T. Save this column as a bitvector or sparse map with implicit future-zero entries and the signed delta. Constructing it requires O~(H) real membership reads, independent of deg(w). Commit actual weight change in the persistent weight map. Weight assignments are differences from the current value. Since future IDs are zero, the pair (i,j) gets exactly the weight corrections from after its birth, even if computed much later. Repeated weight updates and edge/weight interleaving retain exact individual signed events. We never replace event-time membership by current membership.

Partition UPDATE operations within the service into chunks of length K=ceil(M^x) (queries are not counted). Each chunk has <=K weight events. Keep one accumulating chunk and at most one previously completed chunk whose matrix product is being built. At a chunk boundary freeze its event list and the admitted-ID prefix at that time. Pack columns into X of shape h×K (zero padded, h<=H), and a second matrix with rows delta_e times the corresponding column-transposes. Multiply them, obtaining the total signed outer product for the chunk. Work O~(MM(H,K,H)+HK+H²). This is resumable over the NEXT K real update operations with a fixed per-operation budget; the output is complete by the next boundary. It contains zero contributions to pairs not yet born at each individual recorded event, automatically.

Maintain cumulative weight correction matrix B for all committed chunks. Build the next B as old B plus the newly completed product in that job; publish by whole pointer swap only after both product and addition finish. Use two reusable dense tables with a stored prefix length of represented label IDs (unrepresented rows/columns are interpreted as zero). A label born after the product's end prefix has zero committed contribution from that chunk; its own baseline contains all earlier weights. New columns still accumulate in the current chunk. This avoids racing live adjacency increments (which are in E, not B) or new births, and requires no scan at pointer swap.

For any active-pair query sum baseline + E + committed B plus the contribution from every uncommitted weight column (two chunks, at most 2K events), reading the pair of bits for its two labels and multiplying by signed delta. Missing future-label bits are zero. This costs O~(K+1). The decomposition is exact for every prefix, including the instant before/after a commit and births or activations mid-chunk.

If either endpoint isn't active, instead scan its <=3T current neighbors and use actual adjacency/weight membership. For diagonal queries the same rule applies (common neighborhood of vertex with itself is its neighborhood); weighted diagonal above is consistent.

Total service bounds (excluding initial setup):
  Update O~(H + M/T + [MM(H,K,H)+HK+H²]/K + 1)
  Query  O~(T+K).
There is no assumption about how many edits affect a particular vertex, and no amortized label deletion. In particular births created simultaneously are ordered by label ID, share the same post-edit graph snapshot, and create pair correction entries only once (later birth owns the pair).

For fixed weight W=1 omit all weight columns/products and B. Set T=ceil(sqrt M) and observe H=O(sqrt M), obtaining sqrt-M worst-case operation with O~(M) live graph/table storage. This will also serve as ordinary triangle count via the number of common neighbors on each actual edge edit.

## 3. Macro schedule for true current m

Start a macro phase with M=max(M_min, current edge count+1), where M_min is a sufficiently large fixed constant; use even length P=2 floor(M/16) (or fixed small constant for exceptional tiny scale), so P=Theta(M) and P<=M/4. Only updates advance phase time. As in the service proof, use T=K=ceil(M^x).

Maintain a public service and a private one. At phase start freeze the actual current graph and weight roots and create private setup job. In the first P/2 updates execute the O~(MH) setup in deterministic bounded instruction slices, appending actual updates to a queue. In second half append each arriving update and replay TWO oldest queued updates to the private service, in order, using exactly the real service update algorithm, including birth jobs, weight columns, chunk clocks and actual graph/weight changes. This catches up exactly at phase end. Public service meanwhile handles each real update once and supplies all queries. Then atomically switch whole current service to private. Both represent the same logical graph/weights at switch, but label IDs, pending jobs and correction tables may be different. No pair-table reconciliation or all-label copying is used. Setup and replay are entirely independent of future operations; arithmetic work can be paused by storing PC/stack and actual mutable workspaces.

A service sees its construction phase and the following public phase, so O(M) updates and O(M) edges over its lifetime, since adjacent macro scales are within constant factors (each graph edit changes m by at most one; weight edits change none). For any moment M=Theta(m+1), including shrinking graphs and no-edge stretches. The initial service on the empty graph and given weight storage is trivial. Each real update executes at most one public update plus one setup slice or two actual private replay updates. Static setup slice O~(M H/P)=O~(H) is included. Queries never advance phases and read one public state.

## 4. Exact exponents and space

T=K=M^x, H=O(M^(1-x)). Need x>=1/2 and
\[
\omega(1-x,x,1-x)\le 2x.
\]
Here omega(a,b,c) is the arithmetic exponent for M^a by M^b by M^c matrix multiplication, so no ambiguity with degree threshold.

[Alman–Duan–Vassilevska Williams–Xu–Xu–Zhou (SODA 2025), Table 1](https://arxiv.org/html/2404.16349v2) gives omega(1,1,1)<=2.371339 and omega(1,1.5,1)<=2.794633. Under tensor-product interpolation/block padding,
  omega(1,r,1) <= 1.524751 + .846588 r,  1<=r<=1.5.
For x in [.5,.6], r=x/(1-x) is in that interval. Thus it suffices that
  1.524751(1-x)+.846588x <=2x,
i.e. x >= 1.524751/2.678163 = .5693271843424...
At x=.570, matrix exponent 1.13819809 < 1.140, positive slack for fixed arbitrarily small matrix-multiplication epsilon. Also HK=M, H²<=M, all included. This proves the numerical theorem; any fixed x slightly above limiting .569327... is attainable.

As an optional separate premise, [Uznański, arXiv:2610.10494v2](https://arxiv.org/html/2610.10494v2), Cor.1.2 gives omega(1,r,1)<=1+r+1/(4r) for r>=1/2; then the condition is 1+(1-x)^2/(4x)<=2x, i.e. 7x²-2x-1>=0 or x>=(1+2sqrt2)/7=.546918... . The .570 theorem does not depend on that later preprint.

Space (live records, not a bound on historical maximum address):
- At most H permanent IDs and O(H²) pair cells for initial/new baseline, adjacency corrections, committed and next weight matrices. Pair cells are initialized at birth only for earlier IDs, O(H), or interpreted by zero default/prefix. A job's baseline row is built directly into its own reserved cells; no other pending job writes that pair. Matrices use two reusable buffers, with represented prefix lengths. Each product scratch workspace can be an arena of size equal to its deterministic instruction bound O~(M^(2x)), rewound and reused once complete (no need bulk zeroing; explicitly initialize operands).
- At most two weight-event chunks O(KH)=O(M) memberships and O(K) deltas.
- Frozen graph/weight versions share path-copy dictionary nodes: base graph O(M) and O(M) updates, each copying O(polylog n) cells. Saved birth rows are shared roots of these actual versions, not graph copies. All service-created dictionary cells O~(M). A supplied weight array or sparse map on the entire universe can cost O(n), required independently of current graph size.
- Two live services and at most one retired service scheduled for disposal; their M scales are comparable. A service color/birth table arena and scratch can be freed/recycled one bounded slice per subsequent update; O~(M^(2x)/P+1)=O~(M^(2x-1)+1) <=O~(M^x). Persistent sharing uses reference counts/queued releases; immutable initial-weight nodes that remain in the current weight map aren't freed, and paths unique to retiring versions consist of O(M polylog n) cells since they differ from current versions by O(M) edits. No whole-array clear or GC spike is assumed. Thus graph-related live+retiring record bound O~(M^(2x)) and total O~(n+M^(2x)); polynomial peak space suffices for the theorem.

Arithmetic: the graph operations, weighted pair sums and weight-event contributions are exact additive/multiplicative operations. For signed integer weights of polynomial magnitude in n, all accumulated per-service sums and individual matrix product entries are bounded by a fixed polynomial in n (O(M) events, at most M vertices per neighborhood). Use a constant-size rational rank algorithm for each chosen exponent+slack, recursively powered, choose an odd prime not dividing its finite coefficient denominators once, and reduce all bilinear identities over Z/p^b Z with p^b exceeding twice a polynomial bound on signed integer outputs. Inverse denominators are units. The exact output is recovered by signed residues; O(log n)-bit word operations with polylog overhead. This is the standard fixed-block rational arithmetic realization of these characteristic-zero tensor bounds, not randomized prime search or approximate floating point. Equivalently the same algorithm is valid in the exact real arithmetic field model with rank algorithms over rational coefficients.

## 5. Summary and limits

The important idea is a *birth-time pair baseline plus future-only corrections*: inverse-like synchronization of high labels is unnecessary. A label can be born at any time; old weight columns have zero in its coordinate, and new columns are the actual membership at the moment of change. Since a nonactive endpoint has degree O(T), pending initialization can run on owner edits without forcing the global timeline. This gives sub-2/3 weighted intersections for arbitrary graphs (not just bounded degree, static set incidence, or insert-only).

The stated result uses dense pair matrices, so no claim of linear space for weighted variant or of sub-sqrt update. No broad bibliographic priority claim. [The accompanying tests](test_weighted.py) use exact integer schoolbook products and logical copied snapshots to verify the correction identities and asynchronous scheduling; complexity follows from the proof and quoted FMM bounds, not from small-instance timing.
