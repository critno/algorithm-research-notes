# Frozen-phase batching for shortest regular paths

## Result and scope

Goldberg--Karzanov's shortest regular path algorithm (SRA) in a skew-symmetric digraph with nonnegative symmetric real arc lengths runs with O(m) structural work and O(m) priority queue events. A regular path uses no arc and its mate; the source and sink are mates. We give a new EXACT static batching of two kinds of stretches of this algorithm, based respectively on ordinary SSSP and the strictly causal AND-hypergraph shortest derivation theorem in STRICT-CAUSAL-AND-HYPERGRAPH-BMSSP.md.

In a stretch with only vertex discoveries (light events) and no bud trimming, find the full strict prefix to the first heavy event by one ordinary SSSP. In a stretch with only heavy events and no discovery, freeze the alternating tree and find the full strict prefix to the first discovery or regular augment by one static AND-hypergraph shortest derivation. The final reduced graph of either stretch, including all effective slacks and absolute search time, can be reconstructed without enumerating the interior events in sorted order. This gives an adaptive real-weight shortest regular PATH algorithm. Sections 1--5 first establish the scalar optimum; Section 7 provides a direct witness reconstruction without reintroducing sorting. If it has P stretches, its time is

  O(sum_i (m_i+n_i log*(n_i+2)) log^{2/3}(n_i+2)),

where n_i,m_i are the sizes of the current skew graphs (remaining vertices/arcs). In particular, for sparse graphs and O(1) alternations it is o(n log n). The ordinary SRA can be raced with this algorithm for its classical O(m log n) worst-case bound. We do not yet remove dependence on the number of alternations. Section 7 proves linear path witness reconstruction per frozen phase, bypassing the chronological nested bud transcript.

Reference for all SRA structural facts and slack updates: A. Goldberg and A. Karzanov, *Path Problems in Skew-Symmetric Graphs*, https://alexander-karzanov.net/Publications/93_path_probl_skew.pdf, Sections 2.2--2.4 and 3.3--3.6. In particular §2.3 discovers a bud by merging two tree suffixes from the last shared ancestor. Section 3.5 maintains two light/heavy event queues. We use its correctness theorem; all proposed batching arguments below are new reductions of its event dynamics.

## 1. Current search state

Let A be the current exposed/reached sides of mate pairs, A'=sigma(A) their anti-sides, M the as-yet unreached mate pairs (disjoint union). T is a rooted directed tree on A, with root s, and its mate tree on A'. Previous buds are already trimmed to a base in A and anti-base in A'. Let D0 be current absolute search time, defined in §3.5 so the current sink potential equals 2D0. Let s0(e) >=0 be the current reduced slack of any surviving arc.

In SRA, light arcs from A to M lose one unit of slack per unit D, and heavy arcs from A to A' lose two. At a light zero event, add its head to A and the arc to T; at a heavy zero event from x in A to y' in A', concatenate tree paths s->x, the heavy arc, and y'->s'. If the two root-to-x and root-to-y paths share no arc (equivalently their LCA is s), this path is regular and the algorithm terminates with optimal length 2D. Otherwise they share the prefix through b=LCA(x,y) different from s; trim the elementary bud consisting of the two suffix paths from b to x and y, the heavy arc and their mates. This merges all tree nodes on the undirected T-path x..y into a new base at b. All non-tree arcs internal to the bud vanish; the parent tree edge entering b and its mate remain; other outside incident arcs are redirected to the base as tail and anti-base as head. Surviving arcs retain their instantaneous slack at the trimming operation.

We distinguish true tree arcs and their mates (which, if not contracted, stay unit-time zero slack in SRA) from non-tree arcs. A non-tree identity never becomes a tree arc until a light discovery chooses it; throughout a heavy-only stretch it can only be redirected or deleted.

For non-tree arcs, the effective slopes of reduced slack can be treated as separable contributions of tail and head endpoints:
- an outer side A contributes slope 0 as tail and 0 as head;
- an anti-side A' contributes +2 as tail and -2 as head;
- a middle node M contributes +1 as tail and -1 as head;
- after bud trimming, ANY non-tree outgoing incidence of a trimmed node behaves as a tail in A (0), and ANY incoming incidence behaves as a head in A' (-2).

These follow directly from §3.5's potential formula p(A) fixed, p(A')=2D-p(A-mate), p(M)=D. For a base/anti-base of a maximal fragment the changing fragment length cancels its additional potential in exactly the way needed to keep outgoing/incoming slopes 0/-2. The base arcs themselves are excluded from this non-tree accounting and remain zero. The §3.4 proof explicitly states slack preservation for surviving arcs at trimming. Thus it suffices to integrate these slopes using the times when each endpoint changes type.

All formulas below use elapsed time x=D-D0>=0. If a phase boundary occurs at zero elapsed time, execute ordinary zero-slack closure in the current graph; no priority sorting is needed while D is fixed. At a finite predicted positive boundary we process the STRICT prefix, reconstruct state at the boundary, and then execute zero-slack events there. This handles ties without pretending a unique chronological order of equal-cost events.

## 2. Maximal light-only strict prefix by ordinary SSSP

Freeze the current trimmed graph until a first heavy event. Construct an ordinary directed graph on A union M, excluding A', with arc lengths s0(e) (nonnegative), and a virtual source with zero arcs to every A node. Let x(z) be its ordinary distance to z, so all A labels are zero. For every finite M pair choose one representative b attaining the smaller x among b,b'; in ties use the shortest-path hop count and then fixed ID as a deterministic order. Call the chosen representatives, together with old A, SELECTED. Unreachable pairs are ignored.

For every arc a from a selected u to the mate v' of a selected v (including old A positions), form

  theta(a) = (s0(a)+x(u)+x(v))/2.

Here x(u)=0 for old A. Let theta be the minimum over finite such candidates, infinity if none. The ordinary graph need not contain the arc to old A'; its s0 value is known from the current skew graph.

### The candidate cannot precede the hypothetical arrivals

For a newly selected v from M, its mate v' was an ordinary distance vertex. The arc u->v' gives x(v')<=x(u)+s0(a), and x(v)<=x(v'). Hence x(v)<=x(u)+s0(a). If v is old A the inequality is trivial. Applying the symmetric arc v->u' gives x(u)<=x(v)+s0(a) by the same argument (or u old). Thus theta(a)>=max(x(u),x(v)).

### No second orientation appears below the minimum heavy time

Suppose some nonselected member of an M pair is ordinarily reachable at distance <theta. Choose the earliest such nonselected member w in shortest-path order (primary distance, shortest-path hop count, ID). In its ordinary shortest-path witness the predecessor u is strictly earlier in that order (nonnegative arc cost, hop count increases on the path). It therefore is old A or a selected M node. Let v=w' be the selected mate, so x(v)<=x(w). The last edge a=u->w is a candidate heavy arc with

  theta(a) <= (s0(a)+x(u)+x(w))/2 = x(w)<theta,

contradiction. Thus every ordinary M arrival below theta is its selected orientation. Its whole shortest-path tree route likewise consists of these selected arrivals and A.

### Exact simulation

Before a heavy event, a light arc into M becomes tight at elapsed time x(u)+s0(e), where x(u) is zero for old A or the discovery time of its selected M tail; this follows by integrating its slope (M--M has initial slope zero; after tail discovery the light slack decreases at rate one). Hence ordinary shortest-path arrivals below theta exactly implement the possible SRA light events, ordered by distance with tree-parent ties chosen first. A heavy arc between two discovered orientations u and v has time
(s0+x(u)+x(v))/2 by integrating rate zero before either discovery, -1 after one, -2 after both (old A positions have discovery delay zero). Thus no heavy event precedes theta.

If theta is finite, an arc attaining the minimum has both selected delays <=theta. If its selected ordinary witness routes at equality theta can be realized without first using a nonselected orientation, the heavy event is eligible after those zero-time light discoveries. Otherwise an earliest nonselected witness prefix at time theta gives, by the preceding duplicate argument, a heavy event no later than theta. In either case after the strict light prefix, ordinary zero-slack scanning at D0+theta can reach a heavy event (or terminate with a regular path). If theta=infinity, the duplicate argument excludes every nonselected finite M arrival, all reachable M pairs are selected at finite delays, and no heavy event is available. After those discoveries no light candidate remains (ordinary unreachable), so SRA correctly reports infeasibility.

We can construct a valid tree after the strict prefix simply by adding all selected nodes x<theta along their ordinary shortest-path witness forest. A chronological order exists and gives the same parent choices (one can order equal labels by shortest-path hop count); no need to sort the vertices. To reconstruct slack at elapsed theta, integrate slope changes at discovered-node times x: an M tail contributes +1 before x and then 0 if selected A or +2 if its mate A'; an M head contributes -1 before x, then 0 or -2 correspondingly. Preexisting A/A' endpoints have fixed effective slopes unless a later trim is executed (none in this strict prefix). Existing T arcs and newly chosen tree arcs, and their mates, are zero. This is O(m+n) reconstruction after one ordinary nonnegative SSSP.

## 3. Frozen-heavy phase as a static causal hypergraph

Now freeze T and the set of reached mate pairs until the first light discovery or regular augment. Treat each node x of the phase-initial T as an atom representing its current pair x,x'. For a singleton atom let r_x be its first elapsed time of inclusion in a newly trimmed bud, infinity if never in the stretch. For an already trimmed atom set r_x=0 (its non-tree incidence routing is already active); source atom s is never trimmed, so a release requiring s is unavailable. The phase tree after any number of trims is T with connected tree-path contractions. Old root branches cannot be merged: a heavy event connecting two different root branches is a regular augment. Therefore this condition on endpoints is static in the original phase tree.

### Heavy event formula remains valid through contractions

For a non-tree arc a joining atoms x,y of the initial tree, let beta_x=1 if its tail is on the atom's initial anti-side x', else 0; beta_y=1 if its head is on the initial outer side y, else 0. Only those bad endpoint orientations need to wait for release before the arc becomes a heavy A->A' candidate. If the corresponding atomic pair was already a bud, there are no non-tree incidences of this bad type; tree base arcs were excluded. For beta=0 no release is required. As long as the arc survives (distinct endpoint components), its integrated slack at elapsed D is

  s(D)=s0(a)-2D + 2 beta_x min(D,r_x) + 2 beta_y min(D,r_y).

Derivation: ideal heavy slopes are 0 at the tail and -2 at the head; each bad initially reversed endpoint adds +2 to its contribution until the first trim flips its effective routing. Later nested trims preserve that routing and instantaneous slack for an external surviving arc. Thus, once all required releases have occurred, its zero event is at

  h_a = s0(a)/2 + beta_x r_x + beta_y r_y.                 (H)

All release delays and initial slacks are nonnegative, so h_a>=every required release time. A repeated required atom (if any) just gives coefficient 2. All tree arcs are excluded; a surviving tree arc between components is exactly a base arc entering the higher-most node of a component, with its mate, and remains zero. A non-tree arc cannot become a tree or base arc during this phase.

If x,y are in different initial root branches (or LCA=s, including source incidents), h_a is a terminal augment event; no contraction across root is permitted. Otherwise this event contracts the path x..y of T, or its current quotient path. All atoms on that ORIGINAL tree path are then released no later than h_a. If the arc is already internal/deleted by earlier contractions, its original tree path is contained wholly in one existing component; hence every singleton on that path has already been released, so applying the same static propagation is harmless. This also covers a heavy arc whose two endpoints are the same singleton atom: it may trigger a two-node bud, and the path has one node and zero tree edges.

For a non-tree arc a from an initial reached atom x to an initial middle node M, let beta=1 if its tail is initially the anti-side. Its slack is

  s(D)=s0(a)-D+2 beta min(D,r_x),

so the light terminal event is at

  l_a=s0(a)+2 beta r_x.                                 (L)

When beta=0 it is initially eligible. The middle endpoint is fixed in a heavy-only stretch. Such an arc cannot disappear by internal contraction, since its middle endpoint has not yet joined the tree. Its symmetric counterpart is covered by the same test.

### A static AND-OR hypergraph computes the releases

Create a release label node for each singleton atom, fixed source label 0 for preexisting buds; never make the root source atom releasable. For each candidate heavy arc a, create an event node whose value is (H), with as tails precisely the release labels indicated by nonzero betas. If there are no tails it is a fixed finite source event. For same-root-branch edges propagate this event value by min to each releasable singleton atom along T-path x..y. For cross-root heavy arcs propagate it instead to a global terminal AUGEVENT by a min identity arc. Similarly (L) makes a light terminal candidate to LITEVENT. Ignore any candidate requiring unavailable release of s. Use a single final OR node for the earlier of the two types.

These are bounded-arity additive rules and min choices. The path-to-all-label propagation is compressed using a static tree-path block DAG, in the Alon--Schieber form used by Liu, https://hexagonmath.org/pdf/2611.00665v1 Section 4: either O(n) shared blocks and O(alpha(n)) query blocks per path, or O(n log* n) shared blocks and O(1) query count. Each block has O(1) arcs to its sub-blocks; singleton original tree-edge atoms at leaves can send the same value to both endpoints. This covers every T-path vertex, including an explicit atom for a singleton path (x=y). Equivalently use node-path blocks. All copies propagate identity, with static topological rank along the block DAG; omit arcs to already fixed-source releases. Bounded tail-incidence is obtained with binary copy trees. Thus the static hypergraph has O(m+n log* n) size.

The additive primary event functions are coordinatewise strictly increasing in their REQUIRED release tails and causal >= maximum (not necessarily strict). Make them strictly causal using an ordered lexicographic pair (primary real delay, secondary nonnegative derivation-count), adding +1 to the secondary coordinate of every heavy event and light terminal event, and multiplying by the same positive integer coefficients as appropriate. Constant event sources have secondary 1; preexisting releases 0. An event value is lexicographically greater than every required input, with strict coordinate monotonicity on pairs. Identity block/copy arcs use an additional fixed topological rank, as in the AND-hypergraph theorem. The proof of that theorem uses only totally ordered labels with strict monotonicity/causality and O(1) evaluator operations, so applies verbatim to these ordered pairs. We count addition, halving of real slack, and comparison in the real arithmetic model, including pair coordinates of potentially large (but finitely represented) secondary value; no packed-code or integer bit operations are used. This is not a bounded-word integer time claim. The primary optimum is unchanged: every finite derivation has its original primary sum, and lex minimization still minimizes that primary value, then a finite secondary refinement. One can also state the theorem over ordered reals with infinitesimals.

### Why the resulting primary times are exact until the first terminal event

Let actual SRA run from this phase-initial state but stop before its first light discovery or regular augment. Every actual nonzero/zero-time heavy contraction follows a candidate (H) with the releases already realized at its endpoints, and releases the initial tree path atoms. Thus every actual release has a finite hypergraph derivation of the same primary time (a chronology order gives a finite derivation, even with tied primary times), so computed release <= actual.

Conversely consider a finite derivation of release/terminal time T in the static hypergraph. Its rules are causal in primary time; in refined lex time the derivation is finite and strictly ordered. Induct from its tails. If actual SRA has not had a terminal event by time T, all required releases with times <=T have occurred by the induction premise WHEN the corresponding eligible zero events have been processed. For a same-branch event with still-distinct components, the formula says it becomes tight by T (earlier actual releases can only make its event earlier). Standard SRA will continue processing such tight heavy events before increasing D, provided no terminal event interrupts. Its contraction then releases the indicated original tree path. If its endpoints already belong to one bud, the tree path lies wholly inside that connected component, with all its atoms released, so the output derivation is already valid. This proves that no hypergraph release can be strictly earlier than the actual release in the uninterrupted heavy stretch. For a terminal derivation, its heavy edge across root branches remains external and yields a regular path, or its light edge remains external to M and can discover a new pair; thus interruption occurs no later than that derived time.

Formally compare strict times less than the minimum predicted terminal time Theta: if actual terminated at a smaller time, the actual chronology gives a terminal derivation no greater than that time, contradiction. Therefore all computed releases <Theta are realized by actual SRA; the preceding induction and chronology establish equality of the primary release labels in that prefix. At Theta the finite terminal derivation guarantees interruption somewhere in the zero-time closure (occupying the same phase even if some equal-time heavy events are first). If Theta=infinity, all finite heavy events can finish with no available terminating arc, and SRA's infeasibility case applies. We do not require uniqueness of equal primary event times, and do not claim that the secondary derivation order is the exact SRA tie order.

## 4. State reconstruction without ordering all heavy events

Suppose Theta finite. Retain only events (H) with computed primary time STRICTLY below Theta and same-root-branch endpoints. Group the initial T atoms into their connected components under union of the original tree paths of these events. This equals actual SRA's components just before Theta: every actual trim adds precisely its original path to this union; conversely each eligible derived event is either processed before Theta or was already internal, in which case its path was already included in earlier trims. No chronological sorting is needed.

Compute the union offline by tree differences: for each path x..y add +1 to both endpoints and -2 to their LCA, then postorder sum. A tree edge lies in the union iff the associated subtree sum is positive. Compute connected components and each top-most ancestor, the new bud base. A singleton component whose release label is <Theta is a singleton new bud (possible with a heavy mate-parallel arc); a singleton preexisting bud remains a bud. Every component containing a union edge is a bud. The root is never merged. LCA queries with linear preprocessing and constant query time, the difference scan over arcs, and the component construction are all linear.

For each surviving non-tree arc with endpoints in distinct resulting components (or M), redirect endpoints exactly as a trim would: all outgoing incidences of a bud go to its base, all incoming incidences to its anti-base. Delete every internal arc of a newly formed bud. Tree arcs connecting distinct components remain as parent/base arcs or mates, with zero slack; inner tree arcs disappear. Components are connected subtrees, so the highest endpoint has the unique surviving parent tree edge. No non-tree arc changes to a tree arc in a heavy-only phase.

For every remaining non-tree arc calculate its exact current slack at elapsed Theta by integrating its two endpoint slopes from §1. An initial A' tail, if released, follows slope +2 until r_x and zero after; an initial A head follows slope 0 until r_x and -2 after; other reached orientations stay at slope 0 or -2; M slopes remain +1/-1. Release delays >=Theta or infinity mean no change before this reconstruction. Formulas (H),(L) are special cases of this integration. All these costs equal actual SRA slacks before its first terminal event (at its numeric time). They are nonnegative, including zeros. The entire reduced state is thus reconstructed in O(m+n) time after solving the static hypergraph.

No information about the exact nested historical order of trims is needed to continue SRA's search for the LENGTH. Indeed its next eligible arc, its zero-path/tree operations, and its dual adjustment slopes are all determined by the current trimmed graph, current reduced slack function, and the outer/middle/anti partition with tree; the absolute time D is updated by each adjustment. The theorem of Goldberg--Karzanov ensures that the state corresponding to some genuine SRA execution remains sufficient. The final shortest regular path length is twice the final D, initialized at zero. The historical dual/fragment bookkeeping is necessary to expand the final path back into the original graph, but not to determine the next event or this scalar optimum. We do NOT assert that this history has been recovered by the unordered component calculation.

### Ties at the boundary

At finite Theta advance the absolute time to D0+Theta and run ordinary SRA structural steps while an eligible arc has zero slack, using a queue rather than sorting. If a zero heavy causes a trim, surviving slacks are preserved; if a zero light causes discovery, no numeric adjustment is needed. An augment ends the whole algorithm. The finite terminal derivation in §3 ensures that this closure either contains at least one light discovery or an augment before time can advance; a light arc to a middle vertex cannot be lost due to a heavy contraction unless that middle vertex is already discovered by another light. A cross-root regular augment candidate cannot be destroyed by an internal trim. In the light-only batching of §2, the corresponding finite boundary ensures at least one heavy event during the closure. Reinitialize the next stretch from the resulting actual state. This is standard structural SRA work at fixed numeric time; including one linear scan at each reconstructed boundary is sufficient for the adaptive bound.

## 5. Adaptive length algorithm

Start with SRA's initial state. At a state after processing all zero events, compare the minimum light slack with half the minimum heavy slack (a linear scan), as in the original algorithm. If next event type is light, perform §2 until the first heavy interruption; if heavy, perform §§3--4 until the first light/augment interruption. Reconstruct strict prefixes and process zero closure at each boundary. If no finite next event remains, report no regular path. If a regular zero path is found, return 2D. By the above phase arguments the states are identical in reduced graph, slacks and absolute time to valid SRA states under some tie choices, so Goldberg--Karzanov's optimality proof applies.

A light phase costs one ordinary SSSP O(m_i log^{2/3}(n_i+2)) plus linear work. A heavy phase costs one static AND-hypergraph solve on O(m_i+n_i log* n_i) size plus linear work. Boundary zero closure and state construction are O(m_i+n_i) structurally (use the original linear-time incremental-tree union implementation, or inverse-Ackermann variant which is lower order here). Consequently the adaptive bound is the displayed sum.

A constant number of stretches on sparse graphs gives o(n log n). More generally the bound improves if the sum of current graph volumes across positive-time stretches is sufficiently small. There is no uniform sub-sorting guarantee across arbitrarily many alternations. One can run the original SRA and the adaptive length algorithm in race to get the better of their length runtimes; this does not speed up path reconstruction automatically.

## 6. Genuine remaining gaps for unrestricted SRA

(1) The tree used for the heavy AND-hypergraph is static only during a freeze. A light discovery adds an alternating-tree leaf; its parent depends on precise earlier regular-path events. Applying the static solver across these insertions without justification is invalid. Speculative derivations might use incompatible mate orientations or paths of a tree that will change.

(2) Expressing full release times in one static derivation system with unknown first-arrival labels t_x yields an opposite label such as 2r_x-t_x. The negative dependence on t_x is not coordinate-increasing. One needs correlated tree-path witnesses or a different positive rule. The static AND-hypergraph theorem alone does not treat this circumvention.

(3) The unordered union of heavy contraction paths suffices for the NEXT reduced graph, but not obviously for constructing the entire chronological nested bud hierarchy. That hierarchy can itself encode a sorted order (e.g. a star with successive leaves absorbed). A shorter witness reconstruction from just selected path events would be valuable; no such general bound is proved. Use this note as an adaptive LENGTH theorem only.

The first two gaps are deliberate boundaries, not omitted routine implementation details. The third concern is resolved for actual path output by Section 7 (without reconstructing the sorted transcript).
\n

## 7. Linear reverse witness recovery for a frozen-heavy phase

The length-only caveat in the initial statement above can be removed for the frozen-phase algorithm itself. We now give a compressed history and direct reverse expansion with no sorted contraction transcript. This does NOT remove the dependence on alternations in Section 5.

### Record and lex event interpretation

Compute the static heavy hypergraph labels in refined order (primary delay, positive additive secondary derivation count). For each newly released singleton atom x, store one inducing heavy arc a_x attaining its refined release label rho_x, whose original frozen T-path contains x. This witness is recovered via a chosen optimal hyperarc at each label and identity-block propagation; follow the block DAG witnesses to the inducing event, or propagate an event ID from its block source through min attaining arcs, in O(size of the compressed graph). The BAD endpoint releases required by a_x have refined keys strictly smaller than rho_x. Store rho_x, its inducing original arc and the frozen tree/parent arcs; the primary part is r_x.

It is helpful to interpret the static labels with a canonical event schedule ordered by (primary,secondary,arbitrary tie ID), processing only heavy events in the strict primary prefix. The secondary order respects all release prerequisites. The induction of Section 3 applies just as before to this refined chronology: an event whose needed earlier releases exist is eligible at its primary time; if its endpoints have become internal, its original path is already within one previous component and its release propagation is redundant. Thus the connected components at each refined threshold are exactly the unions of paths of events up to that threshold. Equal-refined-key events can all be included together; no dependence uses the same refined key, so the order within a plateau is immaterial to prerequisite structure.

In this argument, the event sequence is only a proof of existence/structure, not computed. For an atom x, let C_x denote the component containing x just AFTER the entire plateau of its FIRST refined release key rho_x. It is a connected subtree of the phase-initial T; it contains the original path of a_x and all earlier components that path joins. If event a_x happens to be redundant within its plateau because another same-key event released x first, the union after the plateau still has these properties. Any component of a STRICTLY earlier refined key cannot contain x unless x has already been released, contradicting its first label. In particular, each bad endpoint release of a_x belongs to an earlier component that does not contain x. These properties follow from the union-of-paths characterization and strictly earlier dependencies; we do not need to build the C_x or query their top-most nodes.

### Release-route lemma

For every newly released atom x and any original T ancestor b of the highest vertex of C_x, there is a regular directed path Q(b,x') in the phase-initial graph from outer b to anti-side x', of initial reduced slack cost EXACTLY 2 r_x. It can be constructed using only the stored inducing arcs, refined release labels and T parent paths, in time linear in the emitted path length. Moreover outside C_x its vertices/arcs form a prefix of the ordinary zero-slack T path from b to the highest vertex of C_x; everything else lies inside the two orientations of C_x.

Proof is by increasing refined first release keys. Orient a_x or its symmetric mate so that its effective endpoint atoms are u on the outgoing side, y on the incoming side, and x is an ancestor of y in the frozen tree. This is always possible since x lies on the original path u..y: one of its two branches from their LCA contains x (if x is the LCA, either orientation works). The original directed arc's tail is either u or u', its head is either y' or y. Its slack is s0(a_x), unchanged by orienting to the symmetric mate.

Build the path as follows.

LEFT:
- If its original tail is u, take the ordinary frozen T path from b to u (zero initial slack).
- If its original tail is u', use Q(b,u') recursively, costing 2 r_u. This required bad-tail release is strictly earlier. Its component C_u is contained in C_x (the event joins u's component to the path containing x), so b is an admissible ancestor for it.

MIDDLE: traverse the original inducing arc a_x.

RIGHT:
- If its original head is y', take the mate of the ordinary frozen tree path from x to y, giving a path y'->x' of zero initial slack.
- If its original head is y, use the mate of Q(x,y') recursively, costing 2 r_y and going from y to x'. Its bad-head release is strictly earlier. Since x is FIRST released at the later refined key and is an ancestor of y, the connected earlier component C_y cannot contain x or any ancestor of x; its highest vertex is strictly below x. Thus x is an admissible ancestor for this recursive invocation.

Total cost is

  s0(a_x)+2 beta_u r_u+2 beta_y r_y = 2 r_x,

exactly by the event formula. Every tree arc used has zero PHASE-INITIAL reduced slack, not merely zero at the later event. All recursive pieces are within earlier components, plus the stated top-to-component tree prefix. Since those components and the original path belong to C_x, this proves the containment property for the constructed route.

Regularity and no repeated directed vertex: the right piece is contained in the strict y-side subtree below x, except its final node x'. If x is the LCA of u,y, this means the particular branch containing y (unless y=x, in which case the good-head right piece is empty). The earlier component of y, if required, cannot contain x and cannot leave that branch, since it is connected in T and x was not yet released. If x is below the LCA on the y branch, the same property holds for the subtree below x. The left piece lies on the ancestor path toward u and (if recursive) within C_u, which cannot contain x either and hence cannot enter that y-side branch. Therefore the two pieces are disjoint on original atom pairs, except that the left piece may pass through outer x when x is the LCA or u=x, and the right ends at x'. Tree path edges above x are never used on the right, which stops at x'; there is no symmetric arc conflict at this endpoint. If u=x is a bad endpoint the required earlier release would contradict x's first release, so the only such tail is the good outer x. The same applies at y=x.

The inducing arc and its mate cannot occur within either earlier component route, since its endpoint components strictly before rho_x are distinct (or a singleton-same-atom event with no bad dependencies); otherwise the entire u..y path, including x, would already be released. It is non-tree, so also cannot lie on either ordinary tree prefix. Thus joining the two already regular pieces through this arc remains regular and vertex-simple. In the singleton case u=y=x, the route is b->x followed by the arc x->x', which is regular as well. This completes the induction.

The construction uses refined keys only to guarantee strict recursion: if primary delays are tied, the generating event's positive secondary increment still places required releases strictly earlier, so no recursion loop arises. It does not use secondary coordinates as edge costs or claim any secondary optimal path property.

For implementation, emit sequences via a task stack: a task is an ordinary T path (or mate), one original arc, or the recursive Q call (or mate, which reverses order and mates every arc). Each Q call contributes its own explicit heavy arc, and the above disjointness proof gives a simple regular output route. Hence the number of Q calls is at most output length, each ordinary tree segment can be enumerated by parent pointers in time proportional to the emitted segment length, and reversal can be done by pushing tasks in reverse order. No repeated whole-string concatenations. This is linear total work in the output, with linear temporary storage.

### Expanding a final reduced regular path through an entire frozen stretch

Fix the phase cutoff C (elapsed real time), with components formed by events strictly before C. Each resulting maximal new bud has base b, anti-base b', a unique entering base tree arc and unique outgoing anti-base mate arc. A regular path from s to s' in the phase-final graph visits at most one of b,b': otherwise it contains both base arc and anti-base arc, which are mates (s,s' are outside all buds). Thus there is at most one expansion per component.

If the path visits base b, inspect the next outgoing arc's ORIGINAL tail orientation inside the component in the phase-initial graph. If outer x, insert the zero T path b->x. If inner x', insert Q(b,x'), whose prerequisites were released strictly before cutoff and whose component C_x is contained in this final component, so b admissible. If the path visits anti-base, inspect the ORIGINAL head orientation of its preceding incoming arc. For inner x', insert the mate of the zero T path; for outer x, insert the mate of Q(b,x'). This goes to the anti-base before the unique outgoing anti-base arc. A surviving parent/base tree arc has good orientation as needed, so its internal routing uses the zero tree path. Previously existing trimmed buds are atoms at this phase's granularity and are not expanded until their own older phase. Distinct final components are disjoint in original atoms, so replacing these segments preserves global regularity and simplicity.

To verify the exact cost, define effective elapsed potential increase Delta(z)=0 for final outer A atoms, 2C for anti-side A', and C for middle M. For each surviving non-tree arc a, the integrated slope formula of Section 1 gives

  final_slack(a)=s0(a)+Delta(tail)-Delta(head)
                 +2 r_x [original tail x' was redirected to a bud outer base]
                 +2 r_y [original head y was redirected to a bud anti-base].

Here the extra contributions occur exactly for the bad orientation of an atom released in this phase; previously trimmed atoms are already routed in good orientations. Surviving tree arcs have initial and final slack zero and equal endpoint effective potential increments (both outer or both anti). The expansion routes above have total initial slack exactly equal to those extra contributions. For the full reduced s->s' path, the potential differences telescope to Delta(s)-Delta(s')=-2C. Therefore

  initial reduced slack of expanded path
      = final reduced slack of reduced path + 2C.

This verifies cost equality through the frozen-heavy stretch, using only release labels and the unordered final components. No explicit laminar dual or sorted bud order is necessary.

### Recovery through the whole adaptive algorithm

Save each phase's frozen graph/tree arc identities, final-component mapping, and heavy release witnesses. Space O(sum_i current graph sizes); this is bounded by the phase computation bound. A light-only prefix involves no trimming; its reduced-slack changes are pure effective potential differences on the current graph (newly discovered outer node increment equals its discovery delay, its mate 2C minus that delay, still-middle increment C, previous reached sides 0/2C). Hence any regular path uses the same arc sequence and its initial slack is its final slack plus 2C. Zero-time boundary closures use the ordinary elementary bud witnesses of Goldberg--Karzanov, stored in chronological order only for the zero-time closure itself; no sorting is involved and their standard reverse expansion has linear structural cost.

When a regular augment is detected, its zero-slack path in the final graph is found along the two current tree routes and the heavy arc. Reverse all saved stretches and boundary closures. In each heavy phase the direct expansions above visit each final bud at most once and emit a simple regular path in that phase's initial graph, so cost O(m_i+n_i) per phase; in light phases no expansion is needed. The reconstructed original path is regular, and the telescoping identities give original length 2D_final, which optimality of SRA establishes as minimum. This upgrades the adaptive LENGTH theorem to a full shortest regular PATH theorem with the same asymptotic per-phase time sum and storage bounded by that sum.

The unresolved general bottleneck is now the number and aggregate graph volume of alternating light-only and heavy-only stretches, NOT historical witness materialization for a fixed stretch. In particular, the earlier Section 6(3) warning explains why reconstructing a full sorted laminar transcript would be unnecessarily expensive; the direct release-route lemma avoids that transcript altogether.
