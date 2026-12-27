# Dynamic exact full arborescence cost on arbitrary tree metrics via boundary aggregates

## Statement

Fix a host tree with nonnegative symmetric lengths, candidate selected set S of n vertices all always required (extra noncandidate junctions allowed), arbitrary signed endpoint fees a_u,b_v, complete logical arc W_uv=a_u+b_v+d_T(u,v) for u!=v. No degree constraints, arbitrary root query. There is a deterministic exact O(sqrt(n) log^3(n+2)) worst-case update data structure for changes of a_v or nonnegative host edge length, O(1) b_v updates, O(1) optimal arborescence cost queries for any root, O(n log n) space after host compression, and physical optimal tree on demand O(n). Fixed host topology and fixed selected set. This is sublinear fully dynamic cost, not explicit maintenance of every changed parent. General optional Steiner dynamic not claimed.

Reduction (proved in nearlinear tree-metric Steiner/cut-balance files): for n>=2 fixed S, active minimal host subtree H spanning S is fixed by topology (prune all outside branches; suppress noncandidate degree2 junctions summing edge lengths; split high-degree into zero junctions of maxdegree3). For each host node v in H put epsilon_v=1 if candidate in S else0, fixed nonnegative demand w_v=deg_H(v)+epsilon_v-2. Noncandidate leaves pruned so every w>=0. Let
 lambda_v = min_(u in S)(a_u + d_T(u,v)).
Then optimum for root r in S
   cost_r = length(H)+sum_(u in S)b_u + a_r-b_r + sum_(v in H) w_v lambda_v.
This is the exact simultaneous-cut-saturation and compulsory-root-token formula (all unrooted demand weights fixed, sum w=n-2). A root change only adjusts a_r-b_r. n=1 root-alone tree cost0. Unary selection fee if all S fixed adds constant. Static solve and actual tree recovery: compute all nearest lambda/argmin IDs by two-pass tree minima; assign w_v tokens to nearest, plus one token at root forced to root, yielding degrees; bottom-up stub forest realizes minimum (linear). Dynamic task reduces to maintaining weighted aggregate of additively weighted nearest facility values across host nodes, not dynamic Steiner optimization.

## 1. Fixed small clusters

Use a fixed balanced binary top-tree cluster hierarchy of host tree edges, O(n) nodes, height O(log(n+2)), each cluster connected edge subtree with <=2 boundary host vertices (standard rake/compress/top-tree theorem, Alstrup–Holm–de Lichtenberg–Thorup arXiv:cs/0310065). Static host degree can be reduced to3 by zero junctions; all candidate ownership and demand counts fixed accordingly. New zero noncandidate junctions redistribute w at identical locations: sum of deg-2 weights at original split point unchanged. If some suppressed junction on path originally demand deg2-2=0, safe removal. Host length updates on suppressed chains update corresponding summed length.

Choose threshold B≈sqrt n. Select maximal clusters by inclusion whose size (host edge count) <=B; they are edge-disjoint and partition all host edges (if whole tree <=B one cluster, no boundary). Number O((n/B)log(n+2)): in cluster hierarchy minimal large nodes of size>B contain disjoint >B edge sets, hence O(n/B); every large node ancestor of one, height O(log n), so O((n/B)log n) large nodes; each maximal small cluster is child of a large node, at most two per parent. Tighter levelled topology-tree base cluster theorem can reduce to O(n/B), not needed for stated bound. Every block has O(B) vertices; total edge sizes n, shared boundary occurrences O(number clusters). Assign each candidate facility and each demand physical host vertex to ONE incident block as unique owner (can choose same for candidate and demand if both). Each owned vertex appears in block. No duplication of weighted demand; facilities at shared boundaries may be assigned either side. All updates to candidate a affect only its owner block data; edge length affects only owning edge block because internal distances in another connected subtree never traverse outside edge. Fixed topology ensures partition, ownership and demands unchanged.

For each block C compute its INTERNAL nearest price m_v for each owned demand vertex v:
 m_v=min over facilities owned by C (a_u+d_C(u,v)),
where d_C unique tree path inside C. If no owned facilities m_v=+infinity. Compute using two-pass tree minima with sources at owned candidates; O(B). For one/two boundary nodes p,q compute d_p(v)=d_C(p,v), d_q(v)=d_C(q,v) by tree walk O(B). If no boundary C is whole tree, internal m is global. Demand weights w fixed. Record (w,m,d_p,d_q) for each owned demand.

## 2. Query block sum using global prices at boundaries

Let x=lambda_p, y=lambda_q be actual GLOBAL weighted nearest prices at boundary nodes. For any owned demand v inside C,
 lambda_v = min(m_v, x+d_p(v), y+d_q(v))
(two-boundary case; omit absent boundary term). Proof: any outside-owned facility reaches v along unique host path entering C at a boundary p or q; choosing global boundary nearest gives no higher than that candidate's route. Conversely m_v is actual available facility price or infinity, and a cone x+d(p,v) from a global nearest at p is no less than that facility's direct cost to v by triangle inequality; same for q. Thus min equals true global λ. This remains true if global nearest at boundary is INTERNALLY owned; no special exclude-C query needed. A facility physically on shared boundary but owned outside covered by same argument. All distances nonnegative metric.

Precompute finite key triples for each owned demand:
 P_v=m_v-d_p(v), Q_v=m_v-d_q(v), Delta_v=d_p(v)-d_q(v).
Infinity keys permitted symbolically if no internal facility. Partition demand vertices into exactly three winning types (ties inside first, then left):
 - internal: P<=x and Q<=y;
 - left cone: P>x and Delta<=y-x;
 - right cone: Q>y and Delta>y-x.
Exhaustive: if internal not <=both cones, compare the cones by Delta<=y-x; corresponding winning cone strictly beats internal. Disjoint by opposite Delta tests and internal-vs-cone strictness. Aggregate weighted sum:
 sum_internal w*m + x sum_left w + sum_left w*d_p + y sum_right w + sum_right w*d_q.
Construct three static two-dimensional orthogonal range trees on (P,Q), (P,Delta), (Q,Delta), storing appropriate weighted counts and sums. Each query is quadrant/dominance with chosen strict/non-strict boundaries, O(log²(B+2)) time by standard range tree, O(Blog B) storage and O(Blog²B) construction with elementary sorting; can do O(BlogB) construction via merges. For m=+infinity, omit record from inside (never qualifies), retain infinite P/Q in cone structures with symbolic ordering; stored cone sums finite. Zero/one boundary case simpler: zero boundary sum w*m fixed; one boundary p partition internal P<=x or external P>x and answer with sorted prefix/suffix aggregates O(log B). Negative m prices allowed, keys still ordered real. All demand weights fixed nonnegative; formula also algebraically works signed weights but nearest-demand arbo reduction uses nonnegative fixed w.

## 3. Dynamic boundary nearest minima

Maintain a separate static top-tree summary hierarchy on same compressed host, independently from chosen block partition; no need restructure blocks on queries. Assign each active facility to exactly one anchor owning leaf, store per cluster boundary node z minimum a_u+d_C(u,z) over assigned facilities in cluster, plus signed/symmetric path distances between its two boundary nodes, infinite if no facilities. Merge adjacent child clusters at shared boundary q: for parent boundary x in one child, candidate from other child has min M_other(q)+d_child(x,q); take min with own child endpoint minimum. Unique host path passes q, all distances exact. Store fixed gadget/anchor ownership if needed; height O(log n). Fee update changes one facility anchor; host edge length update one traversal leaf distance, recompute ancestors O(log n). This is standard weighted nearest endpoint top-tree aggregate (not new dynamic tree machinery).

Query global nearest at arbitrary boundary host p in O(log n): mark p as additionally retained boundary along its incident leaf-cluster ancestor paths and recompute summaries retaining p (at most degree3/4 incidents after split/anchor; constant dimension). Or standard top-tree expose(p), then root boundary min. Fixed topology and separate hierarchy ensure block partition unaffected. Candidate global nearest always finite in connected host because S nonempty. Negative a fine. If using temporary mark, no topology edits, restore summaries O(log n). Can cache values from queries but not required.

## 4. Update and total cost

Initialize all block tables O(nlog²n) time/O(nlog n) space, top-tree nearest summary O(n) or O(nlog n) preprocessing. Evaluate global lambda at each block boundary using Section3 and block weighted sum with Section2. Store total weighted aggregate as sum of unique-owned demand contributions.

On a_v change: update global nearest summary O(log n), rebuild owner block's internal m/d arrays + 2D tables O(Blog²B); then reevaluate ALL blocks using updated boundary prices. On host edge length change: update global summary, rebuild one edge-owner block table (other block internal paths avoid that edge), update length(H) by change, reevaluate all blocks. Rebuild retains ownership and demand weights. For edge of suppressed degree2 chain, update its summed compressed gap, same. Zero-length virtual split edges fixed zero, original edge changes remain nonnegative. A b_v change only changes sum b and queried root's adjustment; no profile rebuild. Root query uses formula from Section1 with maintained total weighted sum O(1); root choice does not influence selected set or w_v.

Total worst-case update
 O(B log²B + (n/B)log(n+2) * [log(n+2)+log²(B+2)])
 = O(sqrt(n) log³(n+2)).
Total block storage O(nlog n) (sum owned vertices n, each O(logB), plus shared boundaries/edge copies total O(n)), global nearest top tree O(n). Reevaluate contributions sequentially and store sum; no expensive persistent profile changes. Edge sign restriction essential for metric triangle and arbo transport equivalence (dynamic tree-path SSSP allows signed traversals but different objective). For line host, simpler prefix/suffix persistent cone caps yield O(log²n) update in DYNAMIC-LINE-METRIC-ARBORESCENCE-COST.md.

## Scope

This is exact cost data structure for all-selected linear-degree-price arborescences, reducing to dynamic weighted nearest aggregation. No claim to maintain actual optimal outgoing degree assignment or tree edges in sublinear output time; on demand compute static O(n) witness. Optional facility/Steiner choices, degree caps, and topology changes alter fixed active hull demands/ownership and are excluded from this dynamic aggregate theorem. Standard top-tree and orthogonal range aggregate primitives reused; the specific two-boundary min-of-three partition reduces dynamic tree metric arbo cost to block queries.
