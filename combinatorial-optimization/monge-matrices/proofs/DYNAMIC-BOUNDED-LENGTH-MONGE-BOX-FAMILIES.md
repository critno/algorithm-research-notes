# General bounded-length Monge chains: recursive constrained-profile families and fully online arbitrary rewards

Private research, Dec 26 2026 afternoon. This supersedes the length-three/four online box methods as the most general, simpler theorem (those remain useful independent proofs). The key is that an ORDERED family of persistent profiles is itself a core-sparse anti-Monge matrix: extract core from monotone jump changes, then apply core-sensitive product with one canonical restriction, recursively. No tuple enumeration and no multirow activity guides are needed.

## 1. Main theorem and parameters

Layers 0,...,k have d_i>=1 states in one order per layer. Fixed transition matrices A_i, dimensions d_{i-1} x d_i, are finite real anti-Monge (max-plus convention), given by one border row/col plus nonzero adjacent mixed differences (core). Write

    S=2+k+sum_i d_i+sum_i delta(A_i),    D=2+ceil(log2(S+2)).

Every state has editable finite real reward w_i(s). Query specifies one contiguous allowed interval I_i of states in EACH layer (or in the queried contiguous layer subrange), asks exact maximum of

    sum_i current w_i(u_i) + sum_i A_i(u_{i-1},u_i)

over its selected state path. Nonempty intervals imply existence because matrices finite; empty -> no path. Negation gives min-plus Monge. Individual reward edits arbitrary signed and fully ONLINE; no future edit identities/values known. Input static matrices/dimensions/layer count fixed.

For fixed entire chain layers 0..k, there is deterministic exact comparison/real arithmetic RAM data structure with:
- preprocessing and storage S*(C D)^{O(k)} (ordinary polylog can be included; absolute constants throughout);
- worst-case query (E+1)*(C D)^{O(k)} after at most E edits in an epoch;
- amortized individual edit S/E*(C D)^{O(k)} + polylog S.
Choose E=ceil sqrt(S). For every fixed k: nearlinear polylog prep/space and ~O(sqrt S) update/query. If k=o(log S/loglog S), prep/space S^{1+o(1)}, update/query S^{1/2+o(1)} (word IDs O(log S)). Explicit exponent bound at arbitrary k, potentially large; no unrestricted length-independent claim. Arbitrary contiguous subrange queries can build separate tables for all O(k^2) start/end or build all starting layers' forward prefix families, extra polynomial-in-k factor absorbed; query uses the appropriate start table. Static box query with E=0 in (C D)^{O(k)} time. All claims exact; no APSP/etc conjecture.

This is broader than three/four-layer note and than arbitrary-long chain event method (the latter yields S^{1/2+o(1)} independent of k but only monotone increases online or signed edits with offline-known dirty IDs). Here arbitrary online signed edits possible for all fixed k because restricted intermediate histories are explicitly represented in compressed families.

## 2. Persistent profile representation and family core lemma

A profile f over ordered states x=0,...,d-1 is represented by exact scalar base f(0), and persistent fixed-layout balanced binary tree of jump vector J_f, with J_f(0)=0 dummy and J_f(x)=f(x)-f(x-1) for x>=1. Store subtree jump sum and maximum NONEMPTY prefix sum (and position attaining it if witness desired). Uniform scalar shift changes base only. A leaf edit costs O(log(d+2)) new internal nodes and at most one new leaf value at its absolute coordinate. Keep absolute-coordinate normalized jump labels and canonical exact interning if convenient; core extraction below only needs masses, not hashing. Range maximum of f on [l,r] = base + sum jumps before l + maximum nonempty prefix over jumps l..r, ordinary segment tree monoid, polylog. Entry evaluation by prefix sum. Real all arbitrary signed.

Define ordered-difference family: finite profiles f_j(x), j=0,...,p-1, such that f_{j'}-f_j is nondecreasing in x when j<j'. Equivalently matrix H(x,j)=f_j(x) is anti-Monge. Then each J_{f_j}(x) is nondecreasing in j at each x>=1. Thus every positive core difference

    Delta_H(x-1,j)=J_{f_{j+1}}(x)-J_{f_j}(x)>0

can be charged injectively to NEW (absolute position x, real jump value J_{f_{j+1}}(x)) in this ordered family. If all profiles made from an initial jump-root pool with L distinct absolute leaf values plus K fresh leaf creations, then core(H)<=L+K, independently of numerical values and internal node count. Reused aligned subtrees cannot move leaf to a different absolute position. This is same elementary accounting as weighted range-LIS core proof, now used as recursive compression theorem for families.

Extract condensed H: border first row f_j(0) from bases, first col by traversing first jump root O(d). For consecutive j roots compare subtree masses; all individual leaf differences nonnegative, hence equal total mass iff NO core change in that interval; if unequal descend to emit actual positive leaf differences. Cost O((d+p+core(H))log(d+2)) plus storage of persistent roots already counted. No scan d*p. Anti-Monge orientation not reversed at any step.

## 3. Static profile families to be represented

Index forward starting at layer0. Fix baseline weights w^0. For each l>=0, and tuple of CANONICAL intervals J_0,...,J_{l-1} (from complete padded balanced tree over each state's layer, nonempty), define profile on layer l:

    F_{J_0,...,J_{l-1}}(u_l)
    = max over u_i in J_i, i<l, of [sum_{i=0}^l w_i^0(u_i)+sum_{i=1}^l A_i(u_{i-1},u_i)].

Last state u_l free in domain, no restriction yet. For l=0 this is simply w_0^0(u_0). For each fixed DEPTH VECTOR of canonical interval choices, store a family of profiles in reverse chronological lexicographic order of tuple (J_{l-1},J_{l-2},...,J_0). We may COLLAPSE many consecutive tuples into one item: actual F_tuple = stored profile of its item + real scalar offset computable at query; scalar varies tuple, normalized shape identical. Mapping tuple->item monotone in lex order; preimage of each item consecutive. Families include only actual nonempty canonical intervals at depth (last padding clipped). Number of depth combinations <=D^l, not number of tuples.

Goal build all such families for fixed k in S(CD)^{O(k)}, maintain persistent roots and condensed core of each family H matrix, and tuple lookup polylog per step, no enumeration of all products of layer sizes.

Base l=0: one family with one profile w_0^0, actual item0 and offset0, ordered property vacuous, root/border built O(d0). Family scalar profile may be arbitrary, not monotone in state (jumps signed).

## 4. Recursive prepend/transfer with canonical restriction

Suppose a previous family H(t,j) on layer l-1 already stored condensed, ordered-difference and mapping. Let M(u,t)=A_l(t,u)+w_l^0(u), transpose plus new row reward, dimensions d_l x d_{l-1}. Anti-Monge. We need for each canonical J on previous-state layer t,

    P_J(u,j) = max_{t in J} [M(u,t)+H(t,j)].

Then actual new tuple profile equals P_J(:,old_item)+old_tuple_offset. We will store compressed representative columns of P_J and offset-recovery map.

### 4.1 Constant-difference groups

For one J, t0=first J. Let delta_M,J count core entries of M whose two adjacent t cols both within J; delta_H,J count core of H whose two adjacent t rows both within J. Partition u rows by boundaries with any M core entry between those rows and adjacent cols inside J. R_J<=1+delta_M,J row groups, first representative rho_g. For every u in row group:

    M(u,t)=M(rho_g,t)+M(u,t0)-M(rho_g,t0), all t in J.

Partition old item j columns by boundaries with H cores between adjacent items and adjacent t rows inside J. K_J<=1+delta_H,J column groups, first representative gamma_h. For j in group h:

    H(t,j)=H(t,gamma_h)+H(t0,j)-H(t0,gamma_h), all t in J.

Proof: vanishing mixed differences telescope across each adjacent row/col boundary and all t in J; sum across group. J singleton gives one group both sides. Thus exact product reconstruction

    P_J(u,j)=Q_J(g,h)+M(u,t0)-M(rho_g,t0)
                        +H(t0,j)-H(t0,gamma_h),

where Q_J is compressed max-plus product M[rho,J] * H[J,gamma]. Restricting to row/col subsequences preserves anti-Monge; core count at most corresponding old local delta (disjoint density rectangles), output core <=O(delta_M,J+delta_H,J) by GGK pairwise core-sparse product theorem, arXiv:2408.04613v2 ESA2025. Compute factors' compressed borders by original condensed prefix sums/roots and aggregate retained density rectangles, then product in ~O(R_J+|J|+K_J+delta_M,J+delta_H,J) operations. All group scans use sorted internal density events + endpoints; no iteration over all original u or item j if no break. Core group maps stored as interval boundary predecessor queries with representative and compressed index.

### 4.2 Expand representative columns with shared absolute profile leaves

Prebuild all M columns over ORIGINAL u once by sweeping condensed mixed differences; add row reward w_l^0 to first profile's jumps and base, subsequent density updates only. Initial d_l leaves plus delta(M) changes; O((d_l+d_{l-1}+delta(M))polylog) work, absolute leaf VALUE pool O(d_l+delta(M)), reused across all old families/J. For new P_J representative gamma_h, actual profile over u:

    profile_h(u)= Q_J(g,h)+M(u,t0)-M(rho_g,t0).

It differs from common M(:,t0) by one constant per row group. First representative column root: set base from Q_J first representative (rho0=first original row 0), adjust jump at each group start by difference of adjacent group offsets. At most R_J-1 new leaves plus polylog copied internal nodes; all interiors reused absolute locations. For subsequent h, the jump at row group start changes by exactly adjacent mixed difference of Q_J at that compressed row boundary and column step. Interiors unchanged (common M profile), base from first compressed row value. Sweep all Q_J columns; O(K_J+R_J+core(Q_J))polylog work/storage, only O(R_J+core(Q_J)) FRESH absolute leaf values. This is important: do not expand K_J*d_l or K_J*R_J, nor count log-internal nodes as additional leaf values.

Store each actual representative profile root (arbitrary base retained). For arbitrary old tuple with mapped old item j and scalar offset alpha, find col group h containing j; new actual profile = stored profile_h + [alpha+H(t0,j)-H(t0,gamma_h)]. Evaluate H at t0 via old roots (polylog; available); map j->group via predecessor. This offset formula handles all old collapsed tuples correctly. Store J-specific col group boundaries, new family's item segment offset for this J, and reference to old family. Mapping recursion h≤k steps, no per-tuple table. No need row representative recover in mapping because expanded profile lives on ORIGINAL u.

### 4.3 Concatenate new ordered families and re-extract cores

For fixed depth of canonical J, intervals J disjoint sorted. For each previous family (fixed previous depth vector), create ONE new family by concatenating in J increasing order the representative profiles for that J in increasing old item-group order. Actual tuple order reverse lex J first then old, and col groups collapse consecutive old items; old mapping monotone by induction, so each new item's tuple preimage consecutive. All new families cover full set of depth vectors (multiply count by at most D).

Ordered-difference claim:
- within same J, product of finite anti-Monge matrices (restriction + offsets) is anti-Monge, so representative columns ordered-diff. Expanded row-group offsets are common per u; representative compression and expansion preserve monotone difference (constant on each group for comparison).
- distinct J<J': later profile equals max_{t in J'} [M(u,t)+some fixed H(t,j')], earlier equals max_{t in J} with arbitrary other H; all t of later higher. For u<u', choose maximizer t' in J' at u and t in J at u'. Anti-Monge M gives difference later-minus-earlier at u' >= that at u (same ordered-group envelope proof). Independent of suffix/prefix tuples and scalar offsets. Thus entire new family ordered-difference. If profiles differ by scalar shifts from represented tuples, monotonicity unchanged.

Extract its condensed matrix using §2 core lemma. For one fixed old family and one J depth, all J disjoint, so
 sum_J delta_M,J <= delta(M), sum_J delta_H,J <= core(H),
 sum_J |J| <= d_{l-1}, #J<=d_{l-1}.
Sum temporary compressed input/output core, dimensions and fresh leaves O(delta(M)+core(H)+d_{l-1}), plus common full M leaf pool O(d_l+delta(M)). Therefore new family has #items sum K_J <=core(H)+d_{l-1} and core cardinality O(delta(M)+core(H)+d_l+d_{l-1}). Crucially leaf charging has NO extra log factor per generation for core size. Its total condensed size bounded by an absolute constant times (old family size + input factor dimensions/core). Internal nodes, build time and mapping boundaries acquire only polylog overhead. This establishes recursive size control even when one old family represented exponentially many actual tuples.

### 4.4 Uniform bound

Let N_l number of families at stage l<=D^l. Let T_l total condensed size (rows+cols+core) across families. At most D new depth families per old, with constant C0 as above:

    T_l <= C0 D (T_{l-1}+N_{l-1}*(d_l+d_{l-1}+delta(A_l))).

T_0=O(d0). By induction T_l<=S(C1 D)^l for appropriate absolute constant C1 (or add harmless l factor, absorbed). Each generation time/memory O(T_l+DT_{l-1}+D N_{l-1} size(A_l)) times polylog(total items+S), using exact border/density prefix queries, sorting, persistent subtree allocation and core extraction. Retaining all stages sums S(CD)^{O(k)}. Indexing word lengths logarithm of that size; for fixed k or k=o(log S/loglog S), O(log S). Baseline common prebuilt M column roots included in S polylog. Thus nearlinear polylog in S for fixed k, subpolynomial extra when k=o(log S/loglog S). No hidden n^{O(k)} from depth tuple enumeration: only depth vectors D^k, not actual interval choices.

To lookup any tuple, start base family/item0 offset0. For each J_i use stored depth-vector family, J-specific predecessor map and correction in §4.2, move to next family item and accumulate scalar. O(k polylog(total size)) time. Return persistent actual root + scalar. Empty padding intervals excluded; every valid canonical tuple maps.

## 5. Online arbitrary reward updates via run propagation

At epoch start rebuild all static constrained-profile families at snapshot w^0. Maintain actual reward arrays and distinct dirty state sets per layer (<=E total). For any query, perform sparse propagation with current weights/ranges. Invariant at layer l: actual DP value over allowed states u in I_l (sum current rewards through layer l, best path within prior allowed intervals) represented by a run list of contiguous intervals X partitioning I_l, each tagged with a baseline profile tuple J_0,...,J_{l-1} and scalar correction alpha, such that actual DP(u)=F_tuple(u)+alpha for every u in X. The tuple imposes PRIOR layers each canonical restriction inside its query interval. The scalar corrections account for all earlier dirty state changes along selected piece ancestry; exactness invariant enough.

Initial layer0: partition allowed I0 around dirty states; baseline profile empty tuple w_0^0, scalar0 on clean intervals and w_0-w_0^0 at dirty singleton. At most 2e0+1 runs.

Transfer step from l-1 to l:
1. For each run X decompose into O(D) canonical intervals J. Each J lies wholly inside X, so actual previous DP on it equals fixed constrained baseline profile F_old+alpha (including current previous-state weights). The image contributed by this J to layer l BEFORE applying current-vs-baseline weight correction at layer l is

    max_{t in J} [A_l(t,u)+DP(t)] + w_l^0(u)
      = F_{oldtuple,J}(u)+alpha.

Fetch root and scalar via static recursive mapping §4.2; component already exact, no constructing new full-layer profile.
2. All source J intervals disjoint and ordered in t. Their image profiles, INCLUDING arbitrary scalar shifts and different earlier tuples, have ordered-difference property in u because A_l transpose anti-Monge and each source interval has arbitrary fixed DP offsets inside; same disjoint group lemma as §4.3. Therefore winner component (smallest source interval in tie) nondecreasing in u; upper envelope has at most #source J runs, each tagged by one existing baseline profile tuple and scalar shift. Build run-list max by balanced ordered merges scanning overlapping runs, binary-search single crossing of two fixed shifted stored profiles using O(polylog) prefix evaluations. Every merge output O(#members), total ~O(#components) work (tuple lookup also polylog*k). No new large profile roots necessary. The envelope is exactly current best DP after this factor including w_l^0.
3. Restrict to allowed current range I_l; split intervals at each dirty point in it, make singleton and add signed residual w_l-w_l^0 to its scalar correction. A dirty state has one current best DP value; adding its reward after max is exact for all paths reaching it. Clean pieces unchanged. Splitting at e_l dirty points adds at most 2e_l runs. This restores invariant with current weights. No monotonicity assumption on signs; no ignored dirty vertex, because every path pays weight exactly once through DP. At most one tuple tag and scalar per run.

Run count R_l <= 2D R_{l-1}+2e_l (canonical interval decomposition <=2D), R_0<=2e0+1. Thus throughout

    R_l <= (2D)^l (2E+1).

Total tuple lookups, run merge operations and scratch O((E+1)(CD)^{O(k)}). Number depth families and table size same parameter. At final layer k, use persistent jump-tree range maximum separately on each run X of actual tagged profile F_tuple+alpha, take maximum. This also permits fixed endpoint state queries (singleton interval), arbitrary allowed box, any weights signs. No path inconsistency from group aggregation: every propagation uses full exact maximum over actual PREVIOUS states from that interval, and profiles encode precisely the restricted earlier tuple, unlike pairwise group-product approximate projection. No need SMAWK or dynamic guide at all.

Static box query can run same propagation with E=0, bounded by (CD)^{O(k)}; alternatively enumerate canonical depth tuples from each allowed interval (O(D)^k) and lookup plus final range max. Neither enumerates all layers' states/dense transitions.

## 6. Rebuild, witness, variants

After E individual edits rebuild snapshot tables in S(CD)^{O(k)}; dirty set only grows in epoch even if edited value returns baseline (allowed skip optimization). Each scalar edit updates table and dirty set polylog plus amortized rebuild. Query worst time above. Temporary query lists released, no new persistent root needed by queries. Memory S(CD)^{O(k)} (E<=S, if E>S choose S). E=ceil sqrt S balance. No hidden future knowledge or monotone updates. Fully online arbitrary signed proven.

For reconstructing one optimal path: final max finds chosen state u_k, winning tag tuple J_0..J_{k-1}, scalar corrections constant for each chosen J_i lineage (a dirty point is singleton, other pieces contain no updated state or a uniform residual). Thus any optimal baseline path with these restrictions and u_k realizes the actual score as well. Trace previous state in J_{k-1}: split its canonical interval into children, lookup constrained profile for same prefix tuple but last J replaced by each child, at u_k; choose maximizing child, repeat to leaf. Then recursively recover predecessor for earlier factor using prefix tuple and chosen state. O(k^2 polylog(total size)) lookups after value, one state per layer output. Correct endpoint scalar differences included via actual profile lookup. J_i restrictions fixed during trace; dirty residual sums constant because tuples built from run pieces whose scalar corrections were carried through entire image. Alternatively maximize with deterministic tie perturb if needed.

If query spans arbitrary contiguous layer interval rather than whole chain, precompute one forward family hierarchy for each starting layer (no need all pairs separately), ending at every later layer as normal; multiply complexity by k+1, absorbed in bound. Query reward includes specified starting layer w, convention adjustable by subtract/add known endpoint if singleton. Fixed source/sink and arbitrary number original layers but only few EDITABLE layers: collapse disjoint static intermediate blocks by direct whole-chain core theorem MONGE-DIRECT-WHOLE-PRODUCT.md (pairwise sequential product growth avoided), absorbing noneditable rewards; keep editable layer state dimensions and fixed input/output endpoints. Sum collapsed core size nearlinear polylog of original S. Then apply bounded-length theorem with k = #editable-layer gaps even if original number factors huge, for queries restricting only those retained layers and fixed endpoints. Arbitrary dynamic changes in collapsed blocks NOT supported by this corollary.

The theorem also admits per-edit contiguous RANGE ADD of reward within a state layer: instead of dirty points split run list at each edited range endpoint, carry exact piecewise-constant cumulative residual. At most 2E boundaries across all layers, and each resulting subrun has uniform residual. Construct residual interval maps by ordered difference events per layer, intersect during Step3 (and initial layer) in ~O(run count + #events), arbitrary sign. Update residual event dictionary polylog per range. At epoch rebuild apply accumulated residual to actual array by scanning once per layer O(S). All profiles restricted J entirely inside one correction piece, same proof. Range assignment to a constant (not add) does not generally yield piecewise-constant residual relative to snapshot and is NOT claimed. This range-add extension includes ordinary single-point replacement via delta computed from current weight (point query prefix residual). It can be stated as stronger main theorem if desired.

## 7. Prior work and new content

Use GGK, "Core-Sparse Monge Matrix Multiplication: Improved Algorithm and Applications" ESA2025, arXiv:2408.04613v2 for pair product core bound and algorithm. Standard Monge max-plus closure and ordered single-crossing envelopes, prior weighted-Monge-core note's absolute jump leaf accounting, direct whole product note's redundant group offsets. This proof's new combination: recursive constrained-profile families with tuple lookup scalar corrections; each ordered family converted to condensed matrix by monotone leaf accounting; nearlinear depth-vector transfer by canonical interval-restricted products; fully-online signed reward updates via ordered run propagation. Unlike direct interval-entry oracle, no Akiba activity guides used, no right-profile precomputation per source-target pair. No dense or unrestricted-length claim. Need targeted primary novelty check of bounded-length Monge box paths with range reward edits. No fine-grained lower bound asserted.


Focused small sanity (Dec 26): 400 random finite signed anti-Monge chains, up to seven state layers, dimensions 1..4, recursively built representative profile families and scalar mapping in explicit small arrays. 7,587 generated families passed anti-Monge, new core<=leaf-creation bound and item-count bound; 52,863 compressed expanded entries with collapsed-old-item offsets matched brute restricted products; 12,000 arbitrary canonical tuple lookups matched direct DP; 1,600 arbitrary signed multi-layer reward changes and arbitrary query boxes, run propagation exact against independent full layer DP. Zero mismatches. This verifies algebraic compression/mapping and piece transfer, not a performance test of persistent trees or nearlinear implementation. Primary search found GGK ESA2025 (arXiv:2408.04613), bounded weighted dynamic edit distance ESA2025 and static Monge submatrix maxima SODA2012/ICALP2014; no direct constrained-family theorem found in focused searches. Novelty remains preliminary.

## 8. Worst-case deamortization (same asymptotic space)

The epoch theorem strengthens amortized updates to worst-case. Maintain actual rewards in a persistent range-add tree over concatenated layer coordinates (point replacement uses current point read and additive delta). Keep recent additive edit log. A checkpoint is one immutable root pointer. At startup build first full static constrained-family snapshot. After E edits capture current reward root, and incrementally build its immutable static families over the NEXT E edits, performing O(S(CD)^{O(k)}/E) scheduled RAM operations each edit (explicit eventual upper bound on static build work; deterministic algorithms are interruptible). Captured rewards read by traversing immutable tree or polylog point reads, included. The active older snapshot continues to answer using residual edits since its capture, at most 2E. Every query sorts per-layer range difference events from this log and intersects with run lists exactly as before; no lookahead. At builder completion switch active pointer to captured snapshot, discard log prefix up to capture (keep E intervening edits), capture present root and start next builder. No replay into new snapshot: frozen weights + residuals exact. Worst-case edit polylog actual tree change plus scheduled construction, query (2E+1)(CD)^{O(k)}. Recent persistent roots share old tree; O(S+E log S) nodes across few live captures/current roots, plus constant many snapshot arenas. Retired arena/nodes may logically free immediately or reclaim incrementally over following E edits at same work budget; at most one retired arena in flight. Initial build separate. E=sqrt S gives both worst-case S^{1/2}(CD)^{O(k)} update and query including query after edit. Model unchanged; this is stronger than initial amortized theorem.

Constant-dimensional lex tuple extension: GGK core bound/algorithm stated real scalar, but tuple additive comparisons valid. For any finite input/product candidates and finite algorithm execution choose sufficiently large conceptual bases T, embed (p,q)->Tp+q (nested for more components), preserving sign of every involved finite tuple combination, antiMonge input densities, argmax and output density support. Therefore real proof/runtime and core bound transfer. Run tuple +/-/compare directly; no numeric large-M dependence on future magnitudes. GGK ESA2025 Thm1.1 core<=2(sum cores), Thm1.2 condensed product complexity DOI10.4230/LIPIcs.ESA.2025.74.
