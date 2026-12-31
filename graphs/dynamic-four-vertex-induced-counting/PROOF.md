# Dynamic diamond counts: a true worst-case two-thirds bound

Research note, 2026-12-31. Mathematical algorithm proof. See [dependencies and scope](DEPENDENCIES.md) and the [induced-pattern corollary](INDUCED-FOUR-VERTEX.md).

## 1. Result and literature

For any general undirected simple graph, initially empty, maintain the exact number of non-induced diamonds (two triangles sharing one designated edge, with four distinct vertices, or equivalently K4 minus one edge). Arbitrary legal online single-edge insertion/deletion. There is a deterministic algorithm with worst-case update time O~((m+1)^(2/3)), query of the global count in O(1), and graph-related live+retiring storage O~((m+1)^(5/3)), where m is the CURRENT edge count. A query for the number of diamonds containing a given existing edge also takes O~((m+1)^(2/3)) worst-case time. No matrix multiplication, randomization, or fixed-degree assumption is needed.

The relevant previous bound is NOT a new exponent improvement to amortized time: [Hanauer, Henzinger, Hua, Fully Dynamic Four-Vertex Subgraph Counting](https://arxiv.org/html/2106.15524), SAND 2022, Lemmas 16–17, gives O(m^(2/3)) **amortized** update and O(m^(2/3)) edge-local query. The recent [Hanauer–Heck–Henzinger–Sidl, From Theory to Practice and Back Again](https://eprints.cs.univie.ac.at/8829/1/Fully_Dynamic_Triangle_ALENEX2027.pdf), Appendix A.9, Table A.2 and Corollary A.9, gives O(m) worst-case update for diamond in its late-rebalancing HHH variant (cubic low-degree table migration). The result here is a true worst-case deamortization of the classical exponent via port-level local changes, independent label births, and double buffering. No claim of a lower bound for algebraic algorithms or of global literature priority. The OMv conditional lower bound discussed in HHH leaves a gap to sqrt m.

## 2. Counting identity

For symmetric adjacency A (zero diagonal), define for u!=v
\[
c(u,v)=\sum_w A_{wu}A_{wv},\qquad Q(u,v)=\sum_{w,z}A_{wu}A_{wv}A_{wz}A_{zu}.
\]
Here w is a common neighbor, z is any neighbor of both u and w. In general Q counts repeated vertex z=v if uv is an existing edge; nothing else is repeated in such a term because self-loops are absent.

If uv is absent, inserting it creates precisely
\[
\binom{c(u,v)}{2}+Q(u,v)+Q(v,u).\tag{1}
\]
new diamonds. For the first term the new edge is the shared central edge; choose two distinct common neighbors. For the second/third it is a noncentral edge, and the central edge is u-w / v-w, respectively. The common neighbor w and fourth vertex z are uniquely determined in each designated subgraph because one triangle includes the designated uv edge, the other does not. Since uv is absent, z=v is impossible in Q(u,v), and z=u impossible in Q(v,u); all four vertices are distinct. Host graph may contain extra edges (non-induced count). Deletion evaluates (1) in the post-deletion graph and subtracts, by inverse operation. Maintain global exact scalar starting 0.

For an existing uv, the number of diamonds that contain it is (1) with an extra subtraction 2c(u,v), excluding z=v (or u) in the two Q sums. This provides arbitrary edge-local query.

Thus it suffices to maintain Q and c under actual graph edits.

## 3. Finite-scale service: ports and admitted labels

Fix a service scale M, with O(M) edges and O(M) subsequent updates for its entire lifetime. Choose positive integer D=ceil(M^(1/3)), cap P=3D. Each directed incident port w->z independently is tagged light or heavy, yielding 0/1 matrices L,B with L(w,z)+B(w,z)=A(w,z). Tags at opposite ends of an undirected edge need not agree. Each row w has exactly min(P,deg(w)) light ports. Store all sparse adjacency/tag rows in deterministic persistent dictionaries, O(polylog n) exact membership and path-copy updates.

For insertion at a row w put new port light if room, otherwise heavy. On deletion remove the tag; if a light port is deleted and a heavy port exists, promote one arbitrary heavy port (deterministically selected) to light. At most one promotion per endpoint; thus a real graph edit is two directed A-bit toggles and O(1) L/B-bit toggles. Process them one at a time with the table corrections below. Intermediate A,L,B need not be symmetric or form a partition; all table definitions are polynomials in these independent bits and are maintained exactly under independent toggles, and the correct relation is restored by the end of the real edit. Light row lengths always <=P (or P+1 if insertion order chosen differently; we use remove-before-promote).

In addition admit heavy LABELS with a unique increasing ID:
- All initial vertices with degree>D are admitted active.
- Later admit a nonadmitted vertex when its degree reaches 2D by an insertion. Complete its baseline job over its next D incident graph edits, then activate. It is never removed during this service. This job is specified in §4.
- All admitted labels, pending or active, are O(M/D), since each later admission needs at least D net degree growth from its base degree<=D, and there are only O(M) total endpoint-insertion units.

A vertex not active has degree <=3D at completed graph prefixes, because a nonadmitted vertex is below 2D and pending lasts D incident edits after admission at 2D. In particular every vertex with any heavy port B=1 (degree>P) is active. Crucially, crossing the degree threshold never entails removing a whole row of triples: the actual light port set can move one port at a time.

## 4. True high-label intersection tables

For each pair of admitted labels keep
  C(u,w)=sum_z A(u,z)A(w,z),
  J(u,w)=sum_z A(u,z)B(w,z).
C is symmetric; J is ordered. Include diagonal entries if convenient. At query for two ACTIVE labels these values are exact.

Use a later-birth baseline plus explicit bit corrections (the unweighted, tagged specialization of the dynamic weighted common-neighbor primitive). This is spelled out here so there is no callback assumption.

Initially construct both full admitted-pair baseline tables in O~(M H), H=O(M/D) the admitted-label upper bound: scan each nonisolated coordinate z, gather admitted row labels having A(i,z) and B(i,z) respectively, and enumerate pairs of the appropriate lists; each list length <=H, total incidence length <=O(M). For C use symmetric pair keys (enumerate unordered pairs including diagonal), for J ordered pairs. Zero entries may be absent.

When a new label i is admitted at degree 2D after a real edge edit, freeze the exact current A,B roots and earlier-label prefix, and assign every new pair's baseline to these post-edit values. Build C(i,j), J(i,j), J(j,i) for all earlier j, and diagonals, by scanning row i's A-neighbors or B-neighbors at that exact snapshot and checking membership at j. Cost O~(D H)=O~(M). Allocate zero correction cells for these pairs in O~(H). Run the immutable baseline job over the next D incident edge edits, each with fixed O~(M/D) instruction slice, activating only when it finishes at the D-th incident edit. At most two owner slices/real edit. A pending label requires no progress under unrelated updates and stays below degree 3D. At any query with two active labels their later-born owner necessarily finished that baseline; it did not need earlier owners' computed results, only their actual snapshot rows.

Maintain an independent correction table for each of C and J from the pair's birth time. It receives every actual bit toggle after both labels are admitted, EVEN if pending:
- A(p,q) changes by s, p admitted: for each earlier/current other admitted j update C(p,j) by s A(j,q) (symmetric key), and diagonal C(p,p) by s as A(p,q) was a bit. For J(p,j) add s B(j,q) for all admitted j including p. Use pre-toggle reads and each independent directed bit toggle. If p not admitted, none of these entries exist yet.
- B(p,q) changes by s, p admitted: for each admitted j add s A(j,q) to J(j,p).
- L toggles require no correction here unless separately accompanied by B/A toggles (which apply their own rules).

These are exact row-product differentials: only the changed row bit matters, and sequential operations account all cross terms. The graph edit completes all port and adjacency toggles, then processes pending-job slices/activations and new admissions in deterministic order. Two labels born on the same operation see the same post-edit state; their earlier/later ID ordering fixes one baseline owner. Thus a pair born after an edit has that edit in the baseline, excludes it from its corrections. When both labels become active, C and J equal baseline plus corrections without any reconciliation, regardless of activation order. Per graph edit (including baseline job slices and new admissions) cost O~(H+M/D). Storage O(H²) plus persistent graph/tag versions.

To query c(u,v)=C(u,v), if both endpoints active use pair table, otherwise scan the <=3D neighbors of a nonactive endpoint and test adjacency to other. This supports actual c at every completed prefix.

## 5. Three explicit light-port tables

Store sparse exact nonnegative integer tables for ordered labels, with zero default:
  T(a,b,c)=sum_w L(w,a)L(w,b)L(w,c),
  V(a,b,c)=sum_w L(w,a)L(w,b)L(w,c) B(c,w),
  R(a,b)=sum_{w,z} L(w,a)L(w,b)L(w,z)L(z,w)L(z,a).
(T and V allow repeated labels; R may also include a=b although our queries have distinct endpoints.) These polynomials represent light ports, not low vertices, and V additionally selects a heavy opposite port. They do not depend on the admitted-label set.

### 5.1 Initialization and size

For T,V enumerate ordered triples of light neighbors of each w (including repetitions), add 1 to T and condition B(c,w) to V. Count <=sum_w deg_L(w)^3 <= O(M P²).
For R enumerate all ordered directed mutual-light edges w,z (L(w,z)=L(z,w)=1), then ordered pairs a,b of light neighbors of w; add 1 iff L(z,a). Cost O(M P²). Every term corresponds to the indicated tuple exactly once. Nonzero table entries bounded by the total number of witness tuples, O(M P²). Use sparse deterministic dictionary with point adds and optional removal of zero. Setup is O~(MP²).

### 5.2 Atomic L-toggle differential for T and V

Suppose L(p,q) changes one bit, and all others are held fixed. Only terms with w=p and one or more of a,b,c equal q can change. Let Nplus be the union of row p's light neighbors before/after the toggle, length <=P+1. Enumerate the set of ordered triples from Nplus with at least one q by choosing which position is q and iterating the other two positions. Deduplicate explicitly (or use first occurrence of q). O(P²) candidates. For each evaluate old/new product for w=p, add difference to T(a,b,c), and the same difference times fixed B(c,p) to V. Repeated labels (including q appearing twice/three times) are processed ONE time; this is actual before/after product difference, not an invalid single-factor derivative when factors duplicate.

### 5.3 Atomic B-toggle differential for V

If B(p,q) changes by s, only terms with c=p,w=q change. If L(q,p)=1, enumerate ordered pairs a,b from light row q and add s to V(a,b,p). If L(q,p)=0, none. O(P²). T,R unchanged.

### 5.4 Atomic L-toggle differential for R

Suppose L(p,q) toggles. Candidate witness quadruples (a,b,w,z) must contain that port in at least one of R's five factors. Generate a UNION of five lists:
1. Changed factor L(w,a): w=p,a=q. Choose b,z in row p light-neighbor union, O(P²).
2. Changed L(w,b): w=p,b=q. Choose a,z in row p union, O(P²).
3. Changed L(w,z): w=p,z=q. Choose a,b in row p union, O(P²).
4. Changed L(z,w): z=p,w=q. Choose a in row p union and b in row q union, O(P²).
5. Changed L(z,a): z=p,a=q. Choose w in row p union, b in row w union, O(P²).

Here each row union is its before/after light-neighbor union, with only row p modified. Every nonzero witness changing in either direction appears: at least one factor must be the modified bit, and all other required ports lie in these listed row unions. Conversely lists may include invalid tuples, which are harmless. Deduplicate ALL quadruples by deterministic sparse set of size O(P²), then for each evaluate product of the five indicated bits before and after, add difference to R(a,b). This handles z=b, a=b or any other coinciding roles exactly (e.g. L(w,b)=L(w,z) when b=z). Invalid loops give zero. No reliance on distinctness within the auxiliary sum; the absent-edge counting identity handles graph-pattern distinctness at actual query.

Therefore any independent L or B bit toggle takes O~(P²) work in the three light tables. A real undirected graph edit causes O(1) toggles, including port promotion, with no cubic row migration. Dictionaries can use exact signed point updates, but the represented polynomials stay nonnegative at every intermediate bit state.

## 6. Query for Q by disjoint first-dirty tests

Restate Q(u,v)=sum_{w,z} A(w,u)A(w,v)A(w,z)A(z,u). Since adjacency is symmetric at a completed graph prefix, the factor A(w,z) also equals A(z,w). Partition each contributing pair (w,z) in lexicographic priority of which internal vertex has a dirty (heavy) needed port.

**Case I: w has a heavy port among w->u, w->v, w->z.**
For each w with A(w,u)=A(w,v)=1:
- If B(w,u)=1 OR B(w,v)=1, ALL possible z contribute (no further restriction). Add C(u,w).
- Else both w->u,w->v are light. Only z with B(w,z)=1 belongs to this case. Add J(u,w).
These branches are disjoint and exhaust Case I. A w contributing a nonzero term must be an active label (has a needed heavy port). If u active, iterate O(H) active labels w, read the actual adjacency/tag tests and C/J by table. (May skip inactive-heavy impossible, and extra active labels with B empty contribute zero.) If u not active, scan its <=3D neighbors w; require adjacency to v; then calculate C or J by scanning u's <=3D neighbors z and testing the relevant A/B row of w. Time O(D²), no need any unready table. Thus Case I cost O~(H+D²) uniformly.

**Case II: all three required ports at w are light, but z has a heavy needed port z->u or z->w.**
Every contributing z is active. Iterate active z:
- If B(z,u)=1, add T(u,v,z). The light-port conditions at w already imply w adjacent to u,v,z, and z->u heavy makes every such witness qualify regardless of z->w tag.
- Else if L(z,u)=1, add V(u,v,z), which selects B(z,w)=1.
- Otherwise add zero (A(z,u)=0).
Again disjoint branches. The actual z->w edge equals w->z by graph undirectedness, and its light/dirty directional tag is tested only at z in V. Cost O~(H), no nested enumeration.

**Case III: all needed ports at both internal vertices are light.**
Precisely R(u,v): the five directional flags encode w->u,w->v,w->z,z->w,z->u. One lookup.

Sum the three cases. Every Q witness is assigned exactly once, even if z=v (existing uv) or both possible heavy ports occur. No artificial edge or tag-equality hypothesis on opposite ports.

## 7. Macro worst-case scheduling, current m, and space

The finite-scale service has initial setup O~(M P²+M H), per real graph edit O~(P²+H) (tag updates, high table corrections and birth-job slices), per Q query O~(P²+H), common-neighbor query cheaper. Start on empty graph with trivial service.

Use fixed even macro phase length Theta(M), with M=max(M_min,current edge count+1) at phase start and length <=M/4, e.g. 2 floor(M/16) outside constant-scale exceptions. During first half build a fresh PRIVATE service on the exact current immutable graph snapshot taken at phase start. Its D, port tags, admitted labels and all auxiliary tables are computed independently in O~(M P²+M H) resumable work, scheduled across that half. The real graph public service stays live, queues each actual graph edit. During second half process two queued edits per new real edit, including chronological port changes and independent baseline jobs. This catches up exactly at phase end. Switch whole service pointer; old and new tags/label memberships may differ, but both represent the same real graph. The total diamond scalar is updated only using public (1) before insertion or after deletion, private replay updates auxiliary tables only.

Each service sees at most O(M) edits over its creation and next public phase. Adjacent scales remain comparable, and M=Theta(m+1) at every operation since edge count changes by one and each phase length is <=M/4. Setup slice O~((M P²+M H)/M)=O~(P²+H) is within same bound. Each real edit executes constant many public query/update and private replay/slice operations. With D=ceil(M^(1/3)), P=3D, H=O(M/D), both O(P²+H)=O(M^(2/3)). No vertex migration or full table clearing is hidden in the bound. No queries to future updates. All sums are polynomially bounded integers (counts on at most four graph labels; corrections aggregate over O(M) edits), O(log n)-bit operations with polylog dictionary overhead. Uses no fast matrix multiplication.

Graph storage: pair baselines/corrections O(H²)=O(M^(4/3)), three light tables support O(M P²)=O(M^(5/3)); even allocating every candidate record per edit over an O(M)-length service costs O~(M P²). Graph/tag snapshots share persistent path-copy cells (constant actual directional changes per edit), O~(M) service-created cells; birth jobs freeze only references and fill allocated pair rows. Keep two live services, at most one retiring service. Dispose old dictionaries/arena records in bounded slices spread over the following comparable-length macro phase, O~(M P²/M+H²/M) per update; persistent shared-reference releases count only cells actually unreachable and each once. Distinct retired versions of graph/tag paths differ by O(M) actual edits, so release cost O~(M) apart from table arenas. This gives live+retiring O~(M^(5/3)) records, polynomial space, no reliance on highest-ever address. No explicit n-array initialization is required.

## 8. Why this does not yet beat the amortized exponent

This method eliminates the cubic vertex-promotion cost, not the quadratic one-port table changes. Explicit triple-table differential can genuinely touch Omega(P²) distinct records: take a center w with P distinct light neighbors and toggle one of them, holding all others; the ordered triples containing that label and two other distinct neighbors change. This remains true even if those neighbors have high degrees via unrelated edges. Thus simply choosing larger P and hoping to charge these explicit writes to the number of actual diamonds is insufficient. Likewise high-label C/J corrections and first-dirty scans use O(M/D) directions. The balance of these two specified operations is D² versus M/D. This is a barrier of this explicit table method only, not a general lower bound.

A possible algebraic next step: batch all-edge triangle corrections via sparse matrix products with one recent relation, then process the weighted Hadamard adjacency A⊙A². Static high-high sparse products can often be formed below a full M H scan, but the pending query correction from a changed outer center requires a sum of historical triple intersections (one repeated outer row); batching only the ordinary A² terms does not account for it. No claimed sub-(2/3) exponent until that term is addressed.

[The companion tests](test_diamond.py) use exact small integer graphs, candidate deduplication, actual atomic port toggles and asynchronous row jobs. They verify auxiliary identities after changes, full count updates, and macro replay. They are not machine-checked asymptotic proofs.
