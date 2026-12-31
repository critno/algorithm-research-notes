# Fully dynamic exact 4-clique counts below linear update time

2026-12-31. This is the original row-snapshot proof, giving exponent 0.954. The [separate-pivot refinement](PIVOT-SPLIT-ADDENDUM.md) improves the exponent to 0.940 with the same query and update protocol. This problem counts 4-cliques, not 4-cycles.

## 1. Theorem and prior context

In an undirected simple graph on a fixed vertex universe, starting empty, support arbitrary legal single-edge insertions/deletions online and maintain the total number of (unordered) 4-cliques. There is a deterministic worst-case algorithm taking `O((m+1)^0.954 polylog n)` per update and O(1) count query, where m is the current edge count and n bounds vertex identifiers. The bound holds for arbitrary adversarial operation sequences; no expectation or amortization. It uses standard exact arithmetic matrix multiplication and polynomial space (in the maximum number of edges during execution). No O(n) initialization is required.

More generally, put r=omega(2,1,1)=omega(1,2,1), the exponent for H^2 by H by H matrix multiplication (cyclic tensor symmetry). With the established SODA 2025 bound r<=3.250035 and omega<2.371339, the limiting exponent of the construction is x*=(2r+1)/(1.5r+3)~=0.952382, i.e. any fixed x>x* sufficiently close to it is achievable. A conservative square-only variant gets x<=0.963.

Prior sources: Hanauer, Henzinger, Hua, [Fully Dynamic Four-Vertex Subgraph Counting](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.SAND.2022.18) (SAND 2022), give the O(m) algorithm and an m^(1-epsilon) lower bound **only for combinatorial algorithms** conditional on the static combinatorial 4-clique conjecture. Assadi-Shah [An Improved Fully Dynamic Algorithm for Counting 4-Cycles in General Graphs using Fast Matrix Multiplication](https://arxiv.org/abs/2504.10748) (2025), explicitly discuss algebraic 4-clique improvement as a possibility. Recent Hanauer et al. [From Theory to Practice and Back Again](https://arxiv.org/abs/2610.29776) (2026) still describes O(m) worst-case for 4-cliques. The algebraic algorithm here does not break their combinatorial conjecture. No global priority/novelty claim beyond these checked primary sources.

Numerical matrix premise: Alman–Duan–Vassilevska Williams–Xu–Xu–Zhou, [More Asymmetry Yields Faster Matrix Multiplication](https://arxiv.org/html/2404.16349v2), Table 1 (SODA 2025), k=2 gives 3.250035 and k=1 gives 2.371339. All exponents below allow fixed arbitrarily small positive slack for these arithmetic algorithms.

## 2. Query identity

Let A be current symmetric 0/1 adjacency matrix, zero diagonal. Given distinct vertices u,v, define
  x(w)=A(u,w) A(v,w).
Define Q_A(x)=sum over unordered edges {a,b} of x(a)x(b)=x^T A x/2.
This is exactly the number of edges inside the common neighborhood of u and v. If uv is inserted or deleted, Q_A(x) is the number of 4-cliques created or destroyed. (The edge uv itself cannot affect x, and x(u)=x(v)=0.)

Take a fixed snapshot A0 and maintain a recent sequence of signed edge edits E_delta. A=A0+sum_e sigma_e symmetric elementary edge matrix; repeated edits are kept with their actual signs. At each vertex u take an immutable *row* reference U, set-valued adjacency at its own earlier time, and similarly V for v. Set
  z(w)=U(w)V(w), d=x-z.
If the two reference rows have each had at most 2L incident edits since being saved, the support of d is contained in the union of their endpoint-edit suffixes of length at most 4L. No assumption that U,V have the same time or degree tag.

For each available reference pair define
  Q(U,V)=sum_{ab in E0} z(a) z(b)
  R(U,V;y)=sum_w A0(y,w) z(w).
Then exactly
  Q_A(x)
  = Q(U,V) + sum_{y in supp(d)} d(y) R(U,V;y)
    + sum_{a<b in supp(d)} d(a)d(b) A0(a,b)
    + sum_{(a,b,sigma) in E_delta} sigma x(a)x(b).      (1)

Compute d using the union of actual incident edit suffixes, deduplicating labels and reading current/reference membership (so repeated insert/delete cancellations are exact). The two reference rows are distinct endpoints' rows; they always lack their own endpoint, so z and d are zero at u,v too. Every individual membership/lookup costs polylog n in deterministic sparse dictionaries. The support is not given by an oracle.

## 3. Finite-scale service

Let M be a scale for a snapshot and its O(K) subsequent operations, with A0 edge count O(M), and choose thresholds T=ceil(M^a), L=ceil(M^ell), K=Theta(M^k). Define a fixed base-heavy label set H of vertices having base degree >T. Write h=|H|=O(M/T). The complement is base-light, including vertices absent in the base graph. We use no changing high/low labels inside this service.

Store Q(U,V) for the pairs that can become active. Store R(U,V;y) only for y in H. For base-light y, obtain R by enumerating the at most T edges incident to y in A0 and testing the two reference memberships. The active reference of each vertex initially is its base row; newly created references will be described below.

### 3.1 Base table construction

Construct Q and R for every pair u,v in H (base rows U=A0[u,*] and V=A0[v,*]). Time O~(M T^2 + h^(r+epsilon)), space at most work, no scans over isolated universe labels.

For R, split the summation variable w into base-light and base-heavy.
- For each base-light w enumerate ordered triples u,v,y from N0(w) intersect H; add 1 to R(u,v;y). Cost sum_{w light} deg0(w)^3 <= 2MT^2.
- For heavy w create Z_{(u,v),w}=A0(u,w)A0(v,w) for u,v,w in H. The product Z A0[H,H] (h^2 by h by h) is exactly the rest of R, in O(h^(r+epsilon)). Cyclic tensor symmetry makes r=omega(1,2,1). Z construction, product output, and zero initialization cost O(h^3), included.

For Q, partition E0 by whether both internal endpoints are heavy.
- For each edge {a,b} with at least one base-light endpoint choose a to be the light endpoint; if both light choose by fixed label order. Enumerate ordered pairs u,v in N0(a) intersect H. If u,v both adjacent to b, increase Q(u,v) by 1. Each qualifying edge contributes precisely once, and cost O(M T^2).
- For both endpoints heavy, take the dot product of each row of Z with its already computed row of Z A0[H,H], divided by 2. Cost O(h^3). (Use the high-middle product itself, not R which also contains light contributions.)

This construction computes the tables even for pairs uv not currently edges. Only distinct endpoint pairs are needed; diagonal pairs may harmlessly be computed.

### 3.2 Build one immutable row snapshot

Let U be a row saved at an arbitrary time in this service. Build Q(U,A0[v,*]) and R(U,A0[v,*];y) for every base-heavy v,y in time O~(MT+h^(omega+epsilon)). U is not required to be a base row or a high-degree row.

For R light w: if U(w)=1, enumerate ordered pairs v,y from N0(w) intersect H; cost sum deg0(w)^2 <= 2MT. For heavy w use Z'_{v,w}=U(w)A0(v,w) and multiply Z' A0[H,H], square h by h. For Q light internal edge {a,b}, with light endpoint a assigned canonically as above, require U(a)=U(b)=1; enumerate v in N0(a) intersect H and test A0(v,b). Cost O(MT). For Q heavy internal edge use rowwise dot product of Z' with its high-middle product, divided by 2. The same correctness and initialization account as in 3.1 apply.

For two arbitrary saved rows U,V, construct their pair Q and all h values R(U,V;y) in O~(M) time: scan every base edge {a,b}; increment Q iff U,V both contain both endpoints; add U(b)V(b) to R(a) if a in H and U(a)V(a) to R(b) if b in H. (Initialize h counters to zero.) This uses only actual edges, not an n-vector scan. Both rows can be frozen roots with O(log n) membership reads.

### 3.3 Refresh protocol (including simultaneous and out-of-order completions)

Count actual incident edge edits for each vertex within the service. At each positive multiple of L incident edits, after that edit has been applied, save the current adjacency row as a new immutable version with a globally ordered creation ID. If the two endpoints both create on the same operation, use a deterministic label order. The vertex's earlier active reference stays active.

For this new version U, its job builds:
(i) the base-heavy tables of 3.2;
(ii) the pair tables of 3.2, last paragraph, with **every earlier-created nonbase version**, whether active, building, outdated, same owner, or not.
Keep the earlier version prefix and all its rows accessible (no type/status filter). No future version is needed. There are at most O(K/L) nonbase versions in a service with O(K) actual edge edits, because each creation requires L incident edits since its previous creation and one edge edit is incident to just two vertices. The full job cost is therefore
  W=O~(MT + h^(omega+epsilon) + M K/L).
Pause the deterministic job at elementary instructions and run a fixed sufficient budget ceil(W_bound/L) on each of the NEXT L incident edits of its owner. Activate its whole result only at the L-th subsequent edit, when the job must be done. At that edit also create the next version if required. A job whose owner is not edited gets no deadline pressure and can remain pending; all its roots are still finite and immutable. At most one pending job per owner.

The total incident edits since the active reference was saved are at most 2L at any time, including before the first activation. Active reference initially base until the first job at L ends at 2L. Subsequently the new reference age is L at activation and never exceeds 2L before the next activation.

All pairs of current active references that involve a nonbase version and another nonbase version are available: the pair was assigned to the version created *later* and built before that version's own activation. Both earlier and later versions might have completed in either order, but the later-created version is now active, so the pair is already completely computed. If one active version is base-heavy and the other nonbase, its job also computed the needed base-heavy row. Base-heavy/base-heavy pairs are present from setup. Thus no assumption of synchronized refresh or equal tags is used. A future reference never relies on an incomplete computed table, only on immutable earlier row contents.

If at least one queried endpoint is base-light and still uses its base reference, skip (1) and directly enumerate unordered pairs in its current common-neighbor list: its current degree is at most T+2L, and current graph adjacency membership gives the answer in O~((T+L)^2). This covers all cases lacking a base-light pair table. Otherwise both active references are in one of the table cases above and (1) applies.

### 3.4 Service queries and updates

Keep the exact current adjacency dictionary, base snapshot, ordered signed edit log, and local incident edit histories. Query capacity O(K) total updates per service. The direct low case costs O~((T+L)^2). In (1), suffix union and d formation O~(L); high-y response O(1) lookup (or polylog dictionary), low-y response O~(T) each; quadratic support term O~(L^2); actual signed correction O~(K). Thus every query has worst-case cost O~((T+L)^2+K). The actual edge edit only touches two rows and histories plus at most two owner-job slices; pointer activation and creation are constant/polylog, not full row copying or a high-vertex sweep. Total per-service edit cost
  O~((MT+h^(omega+epsilon)+MK/L)/L + 1).
This excludes global frozen setup, accounted separately next.

## 4. True online worst-case rebuild with current m

Persistent sparse adjacency/dictionary roots can be pinned in O(1) words; updates copy O(polylog n) search-path cells (or use deterministic persistent balanced trees), independent of the vertex universe size. Degree enumeration at construction scans only the O(M) active base edges/vertices. Each saved adjacency row likewise pins one persistent root. Program work for static FMM and enumerations is resumable by a PC/stack and work counter, bounded by its ordinary deterministic instruction count; each slice stops at that bound. No full array zeroing is performed at job creation.

Partition updates into even-length phases P determined at their start: M=max(M_min,current edge count+1) with fixed constant M_min chosen large enough that P=2 max(1,floor(c M^k/2))<=M/8, for k<1 and constant c; P=Theta(M^k). K is comparable to P. Adjacent scales are within constant factors because graph edges change by at most 1 per update and P<=M/8. First active service is empty with constant-size trivial base; no n initialization.

At the start of a phase create a fresh private service on the current immutable graph snapshot and a fresh empty edit queue. The previous public service continues processing all real operations and answering queries. In the first half execute the entire setup (3.1) in scheduled equal bounded slices spread across P/2 real operations, queueing every new real edit. In the second half process exactly two queued edits (including the newest appended one where appropriate) per arriving real edit, in chronological order, each one via the true service update (3.3/3.4). This consumes precisely P queued edits by phase end. No future edits are read early. Public state and private state after replay represent the same current graph, but internal reference rows/thresholds may differ. At the end choose the fresh whole private service as public. The exact global clique count is maintained only by the public queries (before each actual edge edit); private replay does not double-change it. Both services apply legal edits to identical logical prefixes.

Each activated service sees the edits from its creation phase and the immediately following public phase, at most O(K) because adjacent scales are comparable. Its input snapshots and all live earlier-created versions meet the actual O(K/L) bound used above. Each real edit therefore performs at most one public query/update, plus one background setup slice or two actual private replay updates; no hidden all-vertex work. The per-edit setup slice is O~((M T^2+h^(r+epsilon))/K). All jobs use deterministic upper bounds with fixed constants and can be padded/idle; deadlines hold even if the same endpoint changes repeatedly.

Current edge count m throughout the live phases satisfies M=Theta(m+1) with constants depending on M_min. Thus the worst-case total bound is
  O~( (T+L)^2 + K + (M T^2+h^(r+epsilon))/K
       + (MT+h^(omega+epsilon)+MK/L)/L ).              (2)

Storage: each setup/job instruction allocates at most a constant/polylog number of words. A service's total instruction work over its O(K) edits, including setup, is O~(K M^x) whenever (2) is O~(M^x), so all its tables and pending workspaces together have that many words. The current graph and frozen rows use persistent dictionaries. There are at most two nonretired services and their immutable roots. Old service memory can be reclaimed by traversing its allocation list over the next comparable-length phase, rather than destroying a whole table at cutover. Persistent structural sharing can be reference counted: dropping version roots queues releases; each unreachable cell is released only once, and the retained graphs/rows at any time have at most O(M + M K/L) words even if one counts their reachable cells separately. Release work is covered by the next phase's existing O(K M^x) budget; keep at most one retiring service. A reusable memory allocator can release fixed-size records without bulk clearing. This proves polynomial space in the maximum edge count, and O~(K M^x) current live+retiring allocated records; it makes no claim about the highest-ever address or linear space. (For the main parameters K M^x <= M^1.862.)

Exact arithmetic: adjacency/counters/results are polynomially bounded integers, and word size O(log(n+M)). For each fixed exponent slack use constant-size rational bilinear matrix-rank algorithms and recursive blocker/tensor powering (standard meaning of the quoted arithmetic exponents); choose once an odd prime not dividing their finitely many denominators. Their exact polynomial identities reduce over Z/p^b Z for b=O(log M) and remain valid because denominators are units. Compute products modulo p^b > a sufficiently large fixed polynomial in M, reconstruct nonnegative integer product entries, then take ordinary exact integer sums/dot products. Unit ring operations cost polylog n on word RAM; choose b by repeated multiplication of the fixed prime. This avoids a magnitude-dependent rational coefficient or fresh prime search inside every update. The rank bounds used are characteristic-zero exact arithmetic bounds, attainable with rational rank algorithms via the usual fixed-size degenerations/interpolation; alternatively the proof can be stated first in the exact arithmetic operation model. No Monte Carlo/random succinct sketch occurs.

## 5. Exponents

Let T=M^a,L=M^ell,K=M^k, h=O(M^(1-a)). Ignore ceilings/constant factors. Sufficient inequalities for target x (with positive slack on FMM terms) are
  max(2a,2ell,a+ell,k,
      1+2a-k, r(1-a)-k,
      1+a-ell, omega(1-a)-ell, 1+k-2ell) <= x.
Use exact rational choices:
  a=0.4305, ell=0.4768, k=0.9074, x=0.954.
Then 2ell=.9536; k=.9074; 1+2a-k=.9536;
r(1-a)-k=.9434949325;
1+a-ell=.9537; omega(1-a)-ell=.8736775605;
1+k-2ell=.9538. (Minor rounding of displayed decimals is immaterial; use exact calculation in tests.)
There is positive margin for fixed multiplication slack. So (2) is O~(M^.954).

Limiting x for this choice family: set ell=x/2, k=2x-1, a=1.5x-1. Then the low setup, low refresh and pair refresh balances all equal x. The high setup condition is r(2-1.5x)<=3x-1, or x>=(2r+1)/(1.5r+3). The high refresh condition omega(2-1.5x)<=1.5x is weaker under the cited r,omega. Query k<=x for x<=1, a<=ell. For any x slightly above the threshold make tiny parameter perturbations for strict slack. For square-only blocking r=1+omega<3.371339 this yields ~.96098 (choose .963).

## 6. Remarks and limits

- The method is local row snapshots at asynchronous creation times, not a global batch of all queried pairs. A row can become hot repeatedly; every future version stores data to all earlier versions using frozen row contents. This is why arbitrary online interleaving is safe.
- Sparse-graph applicability is genuine even when n >> m: low-middle combinatorial sums replace the products over the entire vertex universe. The expensive multiplication is only on H labels.
- This is about non-induced K4 count; induced K4 coincides with non-induced. The reduction to total count includes edge insertions/deletions with no promise about degree, arboricity or density.
- No claim that .954 is optimal. There may be room in the large high triple tables, all-version pair jobs, and the L^2 residual term. The known combinatorial lower bound does not apply, and we provide no lower bound for algebraic dynamic K4.
- Companion tests check the exact decompositions, repeated signed edits, reference pairs, delayed activation order, and global double-buffer replay. They use schoolbook integer loops in place of FMM and logical snapshot objects in place of a low-level persistent allocator; tests are sanity evidence, not asymptotic verification.
