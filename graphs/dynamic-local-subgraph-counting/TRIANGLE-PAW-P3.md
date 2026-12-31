# Arbitrary-vertex triangle counts, paw counts, and 3-path counts

Companion to [the weighted common-neighbor proof](PROOF.md), 2026-12-31. These are mathematical research notes, with exact small-instance checks.

## A. Three theorems

On an initially empty general simple undirected graph, legal arbitrary fully dynamic edge insertions/deletions:

1. Maintain exact unweighted total triangle count and arbitrary common-neighbor count queries in deterministic O~(sqrt(m+1)) worst-case time, using O~(m+1) graph storage. This is the unweighted case of PROOF.md, matching known polynomial exponent (not a claimed improvement to triangle-counting frontiers). OMv reductions rule out m^(1/2-epsilon) total triangle maintenance under the usual polynomial preprocessing/constant-query regime.

2. Maintain arbitrary-vertex triangle count t(u) (triangles containing u) in deterministic O~((m+1)^.603) worst-case update AND query time. Consequently maintain the exact total number of **non-induced paws** (triangle plus one pendant edge on four distinct vertices) in O~((m+1)^.603) worst-case update time and O(1) count query. The exponent .603 uses only the SODA 2025 matrix multiplication bound. If the later named primary preprint arXiv:2610.10494v2 Cor. 1.2 is used as a literature premise, the same proof gives .589 for both; this is not needed for the .603 result. Graph-related live+retiring records O~(M^(2x)) for target exponent x and M=Theta(m+1), polynomial space.

3. Exact total number of non-induced simple 3-edge paths (unoriented) in O~(sqrt(m+1)) deterministic worst-case update time, O(1) count query, O~(m+1) graph storage.

Prior context: [HHH, SAND 2022](https://arxiv.org/abs/2106.15524) report amortized sqrt-m for 3-paths and m^(2/3) for paws. [Hanauer et al., ALENEX 2027](https://arxiv.org/abs/2610.29776), Table A.2, state their late rebalancing worst-case bounds sqrt-m for triangles, m^(2/3) for paws, and m for 3-paths (as well as C4 and diamonds); we give a separate simpler worst-case derivation for the 3-path bound and a polynomial paw improvement relative to those bounds. The statements here are about arbitrary **non-induced** subgraphs, except triangles which coincide with their induced version. No novelty priority beyond checked sources. [Assadi–Shah, 2025](https://arxiv.org/abs/2504.10748) discuss OMv lower bound for triangle count sqrt exponent. We do not claim to break that.

## B. Total triangles and true common-neighbor queries

Use PROOF.md with W=1, T=ceil(sqrt M), omit all rank-one chunks and matrices associated with weight updates. Initial heavy-pair counts O(MH) spread over macro phase Theta(M). New high births at degree 2T have row baseline computed in O(M), spread over their next T incident edits, adjacency corrections immediately accrued from pair birth. While pending, degree <=3T, so any queried nonactive endpoint can be scanned. All labels remain admitted in each macro service, at most H=O(M/T). Query for two active labels is pair baseline + adjacency correction. Actual global double buffer gives current-m worst-case sqrt exponent and persistent O~(M) storage.

For an edge edit (u,v,sigma), the total triangle count changes by sigma * C(u,v), using BEFORE-edit graph. (Common neighbor set is unchanged by the edit.) Maintain a total scalar. This also yields the actual number c_e of triangles containing each edge just before removal or just after insertion. We will use the **true publicly computed** c_e as one extra scalar field in an edit's private-replay record; it depends on the same logical graph prefix and is not a guessed oracle.

## C. Arbitrary-vertex triangle counts by batch diagonal products

### C.1 Scale, thresholds and exact edit formulas

Use target x>.5 and fix macro service scale M, expected lifetime O(M) UPDATE operations as in PROOF.md §3. Let
  T=ceil(M^x), D=ceil(M^(x/2)), K=ceil(M^x).
Use TWO monotone label sets, distinct in function:
- High labels H: all base vertices deg>T at service start; later admit immediately upon reaching 2T, with unique ID. Never delete a label. Count O(M/T). An unadmitted vertex has degree <=2T.
- Tracked centers R: all base vertices deg>D at service start; later admit immediately upon reaching 2D. Never delete; count O(M/D). Untracked vertex degree <=2D; compute t(u) by direct unordered pairs of its neighbors in O~(D²)=O~(M^x). When newly tracked, initialize its explicit t counter to the actual t(u) of the POST-edit graph, by this same brute procedure (degree exactly 2D). Save its birth time. Do not retroactively charge any deferred event at or before its birth. No costly active-set migration.

Both counts follow by charging each later admission to net degree rises of at least the relevant threshold, disjoint at each vertex; at most two incidence units per edit, O(M) total. The initial sets need only scan nonisolated labels and degrees.

Initial t(u) for all tracked centers computed in O~(M^(3/2)) time and O~(M) space: orient every base edge by nondecreasing (degree,label). Each outdegree is O(sqrt M): low-degree vertices trivially, high-degree ones because there are O(sqrt M) higher-degree vertices. For each vertex enumerate unordered pairs of its outgoing neighbors, test whether they are adjacent, and increment each of the three vertices' triangle counters on each found triangle (each triangle enumerated once from its minimum endpoint). Total pair checks <= maximum outdegree times sum outdegree = O(M^1.5). We store only sparse adjacency/orientation lists and counters, never a triangle list. Each scan/check can be paused. Isolated vertices need no counters.

For each actual edge edit (a,b,sigma), acquire c=C(a,b) from the ordinary common-neighbor service in B BEFORE the edit. It is supplied with the replay record. For each already-tracked endpoint a,b add sigma*c to its explicit t counter. For a third vertex u, the triangle count changes exactly by
  sigma A_before(u,a) A_before(u,b).                  (3)
We split edits by the current pre-edit high labels:
- **Easy:** at least one endpoint unadmitted high, hence deg<=2T. Enumerate the true common neighbor list of a,b by its adjacency; for each common neighbor already tracked add sigma to its explicit t counter. This costs O~(T); no untracked counter changes are required.
- **Hard:** both endpoints high. Save (a,b,sigma,time,immutable PRE-edit adjacency root) in a deferred event sequence. Don't enumerate common centers. Still perform explicit endpoint deltas from c.
Apply actual edge edit and high/center admissions AFTER processing the above changes. For a newly tracked center, initialize from its true post-edit graph. Formula (3) gives zero for u=a or b, due zero diagonal, so endpoint deltas and deferred changes never double count.

All explicit counters are maintained immediately (and a new center's initial t includes prior deferred changes in its own current neighborhood). This is why later deferred contributions are always restricted strictly after its birth time.

### C.2 Correcting a completed chunk

Partition real SERVICE updates into consecutive K-update chunks, independent of macro phase boundaries. Keep current chunk and at most one completed chunk whose deferred contribution vector is being constructed. At chunk start freeze graph adjacency A0 and the prefix of centers already tracked. At completion freeze high-label prefix at end and all hard events in this exact chunk. Let r=O(M/D) and h=O(M/T) bound center and high labels. Denote actual number of centers at start by r0 and actual high-label count at end by h1.

For each tracked-at-start center u form row X0(u,w)=A0(u,w) for every high label w in the END prefix. This includes high labels that were not yet admitted at chunk start; their actual adjacency at A0 is still queryable. Make B of shape h1×h1 with
  B(a,b)=B(b,a) incremented by sigma for each hard event (a,b,sigma).
All hard-event endpoints are in end-prefix; repeated/inverse operations are included with signs. Use rectangular product Y=X0 B and compute rowwise
  F0(u) = (sum_w X0(u,w)Y(u,w))/2.
It equals sum over all hard events sigma*A0(u,a)*A0(u,b). These are the deferred counts IF u's row were frozen for the whole chunk. Construction O~(r h+h²+K); matrix cost MM(r,h,h); row dots O(rh).

For any center tracked at start whose adjacency row changed during the chunk, correct F0(u) by scanning the actual hard events, comparing formula (3) with frozen A0 product, using the saved pre-edit graph root per event. There are at most 2K distinct changed vertex rows, identified by collecting actual endpoints of all edits in the chunk (not by scanning all vertices). Time O~(K²). Other tracked-at-start rows have unchanged neighborhood membership and need no correction, even if high-label admission order changed.

For every center newly tracked within the chunk, compute only the sum of formula (3) over hard events strictly after its birth, scanning the same frozen event list. There are at most 2K such new centers (enumerate the new-ID suffix and birth times). Time O~(K²). It has no F0(u) row and its initial explicit count already includes ALL changes through its birth. New center births are handled exactly once, including one born on the same edge edit as a hard event (exclude equal timestamp).

The result vector F(u) for all end-prefix tracked centers is the precise deferred contribution from this chunk not already in its explicit initial/birth count. No future queries or unknown adjacency changes enter the computation.

### C.3 True worst-case chunks, queries, and macro replay

Execute the entire chunk job in equal deterministic instruction slices spread over the NEXT K service updates. Keep committed deferred vector Bcum separate from live explicit t counters. Build new cumulative vector as old Bcum + F for end-prefix (unrepresented new keys default zero), then publish its root/pointer atomically at the next chunk boundary. Current explicit t counter updates and later center births are independent of this cumulative vector. Two reusable vectors/prefix lengths suffice; no bulk work at pointer switch. At most one chunk build is pending and one accumulates (if service stops before chunk complete, queries still scan outstanding events correctly).

A tracked center query returns explicit counter (initial t or birth t plus all explicit easy/endpoint deltas) + committed Bcum + exact sum of (3) over hard events in uncommitted chunks with time > own birth, using historical graph roots. At most 2K such events, so O~(K) per query. This is valid at every prefix, even in middle of setup/commit or immediately at a center's birth. Untracked center query is brute degree-bound O~(D²). Actual graph adjacency held in deterministic persistent dictionaries, so immutable root reference and each membership query are O(1) or polylog n as appropriate. Each event record stores a constant number of references.

Per service update costs O~(T+D²+1) for easy enumeration, center initialization, degree/label maintenance, graph/edit recording, plus a chunk-job slice
  O~([MM(M/D,M/T,M/T)+(M/D)(M/T)+(M/T)^2 + K²]/K).
Common-neighbor c_e is computed truly once in the separate sqrt-m service of B for the real edit stream, and recorded in each t-service update queue entry. Private replay is chronological on the same logical graph prefix, so this scalar is the correct c_e at replay time as well. There is no oracle for unknown future edits.

Use exact macro double buffering as PROOF.md §3: at phase start freeze graph, private setup (orientation and t counts) spread over first half of P=Theta(M) edits, queue actual edit records including c_e; second half replay two queued real edits per arrival into private using its own high/center labels and chunks. Switch whole state at phase end. Public service supplies every query, independently from private internals. Static setup slice O~(M^.5) is within target x. Degree/scale M comparable to actual m through both live phases, even when many deletions. No n-array initialization (only live nonisolated dictionary keys). Space O~(M^(2x)) graph-related live+retiring records: initial triangle counting O~(M) space; high/center IDs and counters <=O(M); saved graph roots over macro share O(M polylog n) path-copy cells from actual edits; two chunks and one FMM workspace of at most its deterministic O~(M^(2x)) work; cumulative and next vectors reusable; old service reclamation spread as in PROOF.md. No triangle enumeration output list or all historical graph copies.

### C.4 Numerical exponents

Need x>=.5, K=T=M^x, D=M^(x/2), and
  omega(1-x/2,1-x,1-x) <= 2x.
Every non-MM term is within target if x>=4/7: (M/D)(M/T)=M^(2-1.5x)<=M^(2x); H² and K² included. Degree brute and setup costs included.

[Alman et al., SODA 2025](https://arxiv.org/html/2404.16349v2), Table1 gives omega(1,1.5,1)<=2.794633 and omega(1,2,1)<=3.250035. Interpolate omega(1,r,1)<=1.428427+.910804 r for r in [1.5,2]. Put a=1-x/2, h=1-x, r=a/h in this interval for relevant x. Cyclic symmetry yields
  omega(a,h,h) <= 1.428427 h + .910804 a
                  =2.339231 - 1.883829 x.
So x>2.339231/3.883829=.602300204... suffices. At x=.603 there is strict positive margin. This proves arbitrary-vertex t queries and updates in O~(M^.603).

If using the named newer [Uznański arXiv:2610.10494v2](https://arxiv.org/html/2610.10494v2), Cor.1.2 omega(1,r,1)<=1+r+1/(4r), the condition becomes a+h+h²/(4a)<=2x, equivalently 8x²-20x+9<=0, lower root (5-sqrt7)/4=.588562172... . At x=.589 there is strict margin; .589 relies on that preprint, whereas .603 is independent of it. This improves a parameterized theorem, not a claim that the newer external matrix bound was independently established here.

## D. Paw count via an exact combinatorial identity

A **non-induced paw** consists of a triangle and one pendant edge to a fourth distinct vertex. The fourth vertex may have further edges in the host graph; each embedding of the designated paw pattern counts once. Every paw has a unique designated triangle and the triangle vertex incident to its pendant edge (within the chosen pattern). Therefore
\[
P(G)=\sum_{\{u,v,w\}\text{ a triangle}}\bigl((d_u-2)+(d_v-2)+(d_w-2)\bigr).
\]
For insertion of missing uv, let all queried values refer to BEFORE-insertion graph, c=C_1(u,v), s=C_d(u,v)=sum_{w common} d_w, and t_u,t_v arbitrary-vertex triangle counts. Every old triangle through u or v gains one possible pendant edge; no old triangle contains both u,v since uv absent. New triangles uvw contribute d_u+1+d_v+1+d_w-6=d_u+d_v+d_w-4 each. Thus
\[
\Delta_{\mathrm{insert}}P=t_u+t_v+(d_u+d_v-4)c+s.
\tag{4}
\]
For deletion apply (4) to AFTER-deletion graph and negate, which exactly inverts insertion. Query timing matters: t_u,t_v and d_u,d_v in this formula use an absent uv graph. The common neighbor set is the same before and after the edge edit but endpoint triangle/degree counts are not.

Maintain three real sparse structures:
- ordinary unweighted common-neighbor DS from B, for actual c_e at every edge edit and replay scalar;
- arbitrary-vertex t service from C, fed actual edit + c_e;
- weighted common-neighbor DS of PROOF.md, with W_w always set to current degree at the end of each logical edge operation. On edge update, execute one graph edit followed by the two signed weight changes at its endpoints. These are three elementary operation calls of that DS; it works with arbitrary intermediate weights, and no external logical graph query is made until all three finish. Its independent macro/label state may switch between elementary steps; each state remains exact. No cross-engine label equality assumption.

For insertion compute (4) in all old public states, apply exact edge event to all three structures (with the c_e record), update degree weights, then add Delta to global scalar. For deletion get c_e from old graph for t replay, apply edge update and both weight changes, then evaluate (4) on the new absent-edge public states and subtract it. The scalar starts zero. Query count returns it in O(1), and a logical operation costs only a constant number of the proved subroutine operations. Weighted DS exponent .570 is below even .589, unweighted sqrt below both. So the worst-case paw bound inherits .603 (or conditional newer .589), with all current-m scales comparable across a single logical edge edit. This is independent of the separate C4 algorithm.

## E. Total simple 3-edge paths in sqrt-m worst-case time

Let d_u=degree(u), triangle count Tri. The number L3 of unoriented simple length-three paths (non-induced) is
\[
L_3=F-3\mathrm{Tri},\qquad F=\sum_{\{u,v\}\in E}(d_u-1)(d_v-1).
\]
Proof: each length-three path has a unique middle unoriented edge. Choose one other neighbor of each endpoint. If the two outer chosen neighbors coincide, the walk forms a triangle, not a path; each triangle yields exactly one invalid choice for each of its 3 edges. No other vertex collision possible in a simple graph with endpoints' other neighbor choices excluding the middle edge.

Maintain weighted-degree neighbor sum
  S(u)=sum_{w in N(u)}(d_w-1).
At insertion missing uv, old sums/degrees give
  F_new - F_old = S(u)+S(v)+d_u d_v.
Only old incident edges' endpoint factors change by +1, and new middle edge's factors are the old degrees d_u,d_v. At deletion evaluate same formula on AFTER-deletion graph and negate (inverse operation). This avoids overcounting triangle witnesses on endpoints. Maintain Tri with the unweighted sqrt-m structure in B.

For S queries/updates, in an independent macro service of scale M take T=ceil(sqrt M). Cache S(h) for all vertices with CURRENT degree >T, not permanent label set. Others can scan degree<=T. At each edge edit:
1. At old weights d_w-1, add sigma(d_v-1) to cached S(u) if u cached, add sigma(d_u-1) to cached S(v) if v cached. These are adjacency shifts only.
2. Change adjacency and degrees, then for each previously cached high vertex h add sigma times the number of its new neighbors among {u,v}; this accounts for both changed weights under new adjacency. Number cached O(M/T).
3. If either endpoint just crossed up through T, construct its exact S by scanning its new degree T+1. Drop any endpoint crossing down. Only endpoints can cross. Thus no costly global label migration and every update O~(T+M/T), every query O~(T). Start cache computed by a single base edge scan O~(M), spread over macro first half; second half actual two-edit replay. Public cache and triangle service are independent, logical graph equal at every completed real edit; macros need not align. Initial S and F zero. Store only O~(M) adjacency, cached sums, and bounded queued snapshot work, with same current-m reasoning as PROOF.md.

For insertion compute F increase from before-query S and degree, and Tri update from true common count; for deletion apply edge edit to all structures then evaluate formula on post-graph and subtract it. Return L3 scalar in O(1). This establishes deterministic true worst-case sqrt-m per logical update, without relying on amortized degree-partition changes. Claims no polynomial improvement to known OMv lower bound.

## F. Sanity checks and scope

[The companion tests](test_motifs.py) check actual weighted and unweighted row-birth correction identities, deferred per-center counts with old/new/changed rows, event-prefix replay, total paw formula, and exact 3-path formula. Schoolbook integer products and logical copied graph snapshots substitute for FMM/persistent dictionaries only in these small checks. Asymptotic worst-case statements follow from the preceding explicit budgets and standard arithmetic multiplication bounds; tests are not Lean, proofs of priority, or asymptotic timing evidence. No claim of induced paw count (that requires K4 and other motifs) or improved diamond count.
