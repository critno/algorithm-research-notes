# Breaking the sorting barrier for strictly causal AND--OR shortest derivations

# Attribution and scope

Knuth's 1977 paper *A generalization of Dijkstra's algorithm* (Information Processing Letters 6(1), 1--5; https://web.engr.oregonstate.edu/~huanlian/papers/knuth77.pdf) already introduced the generalized shortest-derivation model through superior functions: monotone rules whose value is at least each argument. The new claim here is a sub-sorting algorithm for the stricter class below, by extending the 2025 BMSSP recursion; neither the AND--OR model itself nor the Dijkstra-type baseline is new.

## Theorem (static hypergraph shortest derivations)

Let H be a finite directed hypergraph on n nodes, with designated sources of prescribed real labels and hyperarcs h=(T_h,v_h), where 1<=|T_h|<=r for a fixed constant r. A source is a fixed leaf (we may simply disallow incoming hyperarcs to sources). Each hyperarc has a function F_h of its tail values, computable in O(1) real-arithmetic operations, satisfying:

1. Strict coordinate monotonicity: increasing any one finite argument while fixing the others strictly increases the finite output. The finite domains are ordered intervals, and F_h is defined on the finite labels and estimates used by the algorithm. A missing/infinite tail means the conjunction is unavailable, with output infinity.
2. Strict causality: the value/key of the head returned by F_h is strictly greater than every tail key. Initially one may assume F_h(x)>max x for all finite arguments. More generally compare the pair (real label, fixed node tie rank with a vertex-ID tiebreaker), and permit equality of primary labels only when the head has greater fixed rank than every equal-label tail. Thus ordinary identity-copy arcs along a fixed acyclic copy tree are allowed. Coordinate monotonicity is a requirement on the primary values.
3. Bounded tail-incidence: each node occurs as a tail in at most a fixed constant number of hyperarcs. Head indegree is unrestricted. This condition can be removed, using the identity-copy tree reduction at the end.

A derivation of v is a rooted finite tree using source values at the leaves and a hyperarc function at each internal node, with one subtree per tail. Its value is the composition of the functions. For each v let d(v) be the minimum value of a derivation, or infinity if none exists.

Then all d(v) can be computed deterministically in O((n+m) log^{2/3}(n+2)) time in the real evaluation/comparison model, where m is the number of hyperarcs (or total incidences, equivalent for constant r). A chosen optimal hyperarc for every finite non-source label can be recovered in a final O(n+m) scan, providing a compact optimal derivation DAG. This is a generalization of the 2025 Duan--Mao--Mao--Shu--Yin directed SSSP algorithm (arXiv:2504.17033v2), not a new ordinary SSSP bound.

For example, on a nonnegative domain an AND hyperarc may compute sum of tail labels plus a positive weight, or any strictly increasing causal function of constant arity. The theorem does NOT apply directly to arbitrary max/min hyperarcs with non-strict coordinate monotonicity, nor to arbitrary dynamic event systems. This distinction is essential below.

## 1. Basic facts and notation

If a derivation repeats the same node along a root-to-leaf branch, strict key causality means the deeper occurrence has strictly smaller real value (same fixed node rank). Replace the higher occurrence's subtree by that deeper subtree. Strict coordinate monotonicity decreases all affected ancestors' real values. Repeating eliminates branch repetitions, so every reachable node has an optimum among derivations of depth<=n; this is a finite set. The exact optimality equation is

  d(v)=min_{h:v_h=v} F_h((d(u))_{u in T_h})

for non-source v with finite derivation. Indeed any hyperarc with all finite optimal tail derivations yields a candidate, and replacing subderivations by optimal ones never hurts. Let a hyperarc be **tight** if it attains the finite optimum. Let G* be the directed dependency graph with an ordinary arc u->v for every tail u of every tight hyperarc into v. All arcs strictly increase the true key, so G* is acyclic. We use true key order everywhere below, with infinity last. For a set S and threshold B, define

  R_B(S) = {v: d-key(v)<B and some node of S reaches v in G*},

where reachability is reflexive. This set is mathematical notation; the algorithm does not need to construct G* in advance.

Maintain sound estimates dhat(v)>=d(v), initialized to source labels and infinity elsewhere. Call v exact (or complete) if equality holds. Relaxation of h computes F_h on current estimates, and updates the head when this candidate is <= its estimate (including equality as an activity event). All estimates remain sound and nonincreasing. The central replacement for the ordinary-edge invariant is:

**Exact-head observation.** If a relaxation candidate equals the finite d(v), then h is tight and EVERY tail estimate at that relaxation was exact. Otherwise strict coordinate monotonicity would give F_h(d(tails))<d(v), impossible.

This observation fails for generic monotone functions like max of tail values. Ordinary shortest paths are the one-tail case.

The following subroutine uses the same partial sorting queue as Duan et al. Lemma 3.3: with at most Q inserted key/value records, block pull size M, bounded keys, it supports insert/update at amortized O(max(1,log(Q/M))), batch prepend of H records whose keys all precede surviving keys at amortized O(H max(1,log(H/M))), and pull of up to M smallest entries with separating boundary at amortized O(number pulled). Its implementation is unchanged. This is the only non-elementary data structure imported from the SSSP paper.

## 2. Exact activation and pivot lemma

The bounded recursive call has a bound B, and initial set S of vertices with finite estimate-key<B. The standing hypothesis is

  (H) every incomplete vertex v with d-key(v)<B belongs to R_B(S_exact),

where S_exact is the subset of S initially exact. Even vertices in R_B(S) that are already exact have an optimal dependency path from an exact member of S: a path starting in an incomplete member of S can be prefixed by the path promised by (H).

### Synchronous activation algorithm

Set W_0=S and W=S. For rounds i=1..k scan all hyperarcs incident as a tail to a vertex in W_{i-1}. Use the estimates at the beginning of the round to evaluate each scanned hyperarc. Update head estimates to the best nonincreasing candidate at the end of the round; any head with a valid relaxation (<= previous estimate, including equality) and updated key<B belongs to W_i. (If a hyperarc ties the selected best updated label it is also a valid event.) Update W by union. Relaxations with finite candidate >=B may still improve global estimates, but do not activate the head in this call. Candidates at infinity are ignored.

For every active vertex record the earliest round in which its CURRENT label was active (replace its timestamp on strict decrease; keep on equality), and for a label first activated after round zero, a hyperarc responsible for that first activation. Choose it among those attaining the round's selected best candidate. Each round can be synchronous using arrays of touched heads and temporary candidate values, reset only at touched vertices.

If |W|>k|S| at any round, stop and let P=S. Since tail arity and tail-incidence are bounded, still |W|=O(k|S|). Otherwise after k rounds form a forest on W: for a vertex with recorded stamp r0>=1, if its recorded hyperarc has a tail with recorded stamp exactly r0-1, choose one as its parent. If no such tail exists, leave it a root. Stamp-zero vertices are roots. Only roots belonging to S will be used. Let P consist of the roots in S whose tree contains >=k vertices. This forest is defined by integer timestamps, not by guessing completeness. A nonexact W vertex can be a spurious root or have irrelevant parent, but all edges decrease stamp by one when followed backwards.

### Why the forest captures exact dependencies

Imagine running synchronous activation indefinitely with no early stopping. Every vertex v in R_B(S) eventually becomes exact AND active. Proof by induction on true key: a root initially exact in S is active at zero. For any other v, choose the last tight dependency arc u->v on an optimal dependency path from an initially exact S root, corresponding to h with tail u. By induction u eventually becomes exact active, since its key is smaller. Each other tail x is either initially exact (already has correct label), or was incomplete initially and has key below B, hence belongs to R_B(S) by (H) and is eventually exact active by the same induction. At the last of these necessary activation rounds, some required tail triggers h; at the next round it activates v exactly. Tail keys truly smaller than v and strict causality ensure these events stay below B. Exact tails initially known need not be activated if another tail triggers h.

Suppose an exact vertex first became active at its final exact value at round r0>0. Let h be a responsible hyperarc recorded for this first activation. By the exact-head observation, all its tails were exact when evaluated. At least one tail was scanned from W_{r0-1}. If that tail had first exact activation earlier than r0-1 and every initially inexact tail of h also had first exact activation earlier than r0-1, then at the latest of those earlier necessary activations all tail estimates would already be exact and h would be scanned; the head would have been active exact before r0, contradiction. Hence some exact active tail of h has first exact activation stamp r0-1. (An initially exact tail scanned earlier has been active at its exact label; an initially inexact tail can only first obtain its finite exact estimate below B via an active update in a round.) Consequently, for an exact vertex the forest parent rule above always finds an exact tight predecessor with the immediately preceding stamp.

All vertices visited in W belong to R_B(S). If a vertex was incomplete at entry, its true key<B follows from the finite activation bound, and (H) gives membership. If initially exact, any successful activation must be exact already, so the exact-head observation makes the scanned tail a tight predecessor; induction over rounds gives membership. The initial S also is included reflexively.

Now every v in R_B(S) either is exact active by k rounds, or in the infinite process its exact activity stamp exceeds k. For the latter, trace backward repeatedly choosing an exact parent of preceding stamp. Choose the forest parents already fixed for truncated W whenever the stamp is <=k, and extend to higher stamps in the infinite process arbitrarily using the same rule. This yields a tight dependency path whose prefix of stamps 0,1,...,k consists of exact vertices in the actual truncated W forest. Its root lies in S and is initially exact. The corresponding tree has at least k+1 vertices, so this root is a pivot. In particular v has an exact pivot ancestor. If early stopping was used instead, P=S and the same property for all R_B(S) is immediate.

We have proved the exact activation analogue of Duan et al.'s FindPivots lemma:

  W subset R_B(S), |W|=O(min(k|S|,|R_B(S)|)),
  |P|<=|W|/k,
  every v in R_B(S) either is exact in W or has an exact ancestor in P.

Running time O(k|W|), including forest construction, since rounds scan O(|W_i|) incidences and all active labels belong to W. The case S empty is immediate. The proof uses the strongest dependency closure, not a single arbitrary optimal branch; the "last needed tail" is what fixes the AND condition.

## 3. Recursive bounded-subroutine

Set k=max(1,floor(log^{1/3}(n+2))) and t=max(1,floor(log^{2/3}(n+2))) and L=ceil(log_2(n+1)/t). For a call BH(l,B,S) with |S|<=2^{lt} and hypothesis (H), the intended return is a boundary B'<=B and EXACT set

  U=R_{B'}(S).

If B'<B, the call has returned >=k 2^{lt} vertices (except level-zero cap k). In all cases |U|=O(k 2^{lt}). We follow the established BMSSP algorithm, changing only ordinary relaxations to incident hyperarc relaxations.

At l=0 there is at most one source x in S. If S empty return B,empty; otherwise x is exact because otherwise (H) applied to x would contradict the singleton S. Run mini Dijkstra from active x, evaluating all hyperarcs incident to each extracted exact node against current estimates of ALL tails, pushing valid head estimates <B (including equal). Stop if heap exhausted or after k+1 vertices extracted. In the latter case return the last key as B', and the first k vertices. If exhausted with <=k, return B and the extracted set.

Base correctness: whenever there is an unextracted vertex of R_B(S), take the one j of minimum true key. Along any tight dependency path from x to j, all preceding vertices are in R_B(S) and smaller, hence extracted (unless j=x). Pick the last tight hyperarc h into j on that path. Every other tail is smaller; if it was incomplete at entry it too belongs to R_B(S) by (H) and has already been extracted, while a tail initially exact has stayed exact. Thus h is scanned when the last necessary extracted tail is processed (if all other tails initially exact, the path predecessor's scan suffices), giving j an exact heap key. Any vertex inserted by a successful finite relaxation belongs to R_B(S): if it was incomplete at entry use (H), otherwise the exact-head observation and scanned predecessor give membership. Therefore extracting the smallest heap key always chooses the minimum true-key unextracted target, as in Dijkstra. Strict key causality prevents re-insertion below the last processed key. The small heap operations cost O(log(k+2)) per active node; return count O(k).

At l>0:

  (i) FindPivots(B,S) -> P,W.
  (ii) Initialize partial-sorting queue D with pull size M=2^{(l-1)t}, and insert P by current estimate keys. Maintain U_child empty. Let b be minus infinity, or the minimum initial record key.
  (iii) While D nonempty and |U_child|<k 2^{lt}:
       Pull up to M smallest stored records with separating upper bound B_i<=B.
       Drop stale records whose current estimate key<b. The remaining vertex set is S_i. If empty, skip this iteration and do NOT change b.
       Recurse BH(l-1,B_i,S_i), obtaining exact U_i and bound b'=B_i'.
       Add U_i to U_child.
       Scan every hyperarc h having some tail in U_i (can scan once per such tail, constant-factor). Compute the candidate from CURRENT estimates of all tails. If valid, update head and:
          if candidate key in [B_i,B), insert/update in D;
          if candidate key in [b',B_i), record for BatchPrepend;
          otherwise no queue record.
       Also prepend each remaining S_i record whose current estimate key is in [b',B_i).
       Perform BatchPrepend (min key per head if duplicated); set b=b'.
  (iv) If queue empty, return B as B'; otherwise return last b (<B unless already successful). Return U_child union {w in W: current estimate-key(w)<B'}.

We may let queue keys lag behind decreased estimates obtained at a lower recursive level, exactly as needed for amortization. Every stored record key is at least its vertex's current estimate. Insert/update uses a valid candidate (<=estimate), and stale already returned records are filtered lazily as above. This needs no arbitrary delete and no separate marked-set dictionary. We prove that every stale record removed by the comparison is already output in this call.

## 4. Full correctness: the AND-tail issue and stale keys

Fix a call with P,W computed. Let R=R_B(P). By the pivot lemma, every incomplete vertex below B now belongs to R and has an exact P ancestor. Every vertex of R also has an exact P ancestor: a path starting at an incomplete P vertex can be prefixed with the property just stated. This remains true regardless of later label improvements.

We maintain at the beginning of each nonempty iteration the following invariant. "Live" means not already in U_child (the physical queue can retain stale records).

  A. U_child consists exactly of the nodes of R with true key<b.
  B. Every remaining vertex v in R has a dependency path from a live exact vertex y in D whose STORED key equals its true key.
  C. Every live record x belongs to R and has true key>=b.

At initialization U_child is empty, and each v in R has an exact ancestor among P. With b the minimum initial queue key, no v can have true key<b by strict causality and that exact ancestor key. (For P empty, R empty, the whole call is handled by W.) Stored keys are all initialized correctly; A--C hold. Since all incomplete vertices below B belong to R, B in particular implies the standing hypothesis for the next call.

A stale record has a vertex already in U_child; its current estimate key is its true key<b because output vertices are exact. Conversely if ANY record has estimate-key<b, soundness gives true key<b, and A applies (all records are in R), so it is stale. Thus the filtering rule is exact. A pull containing no live vertex can be discarded without changing b; no exact ancestor of an unreturned target is removed.

### Child subproblem and prefix

Every missing v in R with true key<B_i has a live exact ancestor with stored key<=d-key(v)<B_i. The pull contains that record, because B_i separates pulled and retained STORED keys. It survives stale filtering. Thus such v belongs to R_{B_i}(S_i), and in particular every incomplete node with key<B_i has the required exact ancestor. Conversely all S_i lie in R, and all their dependency descendants with true key <B belong to R. By induction the child returns exactly U_i=R_{b'}(S_i), all exact. C implies every member of U_i has true key>=b. The exact ancestor argument also shows every v in R of true key in [b,b') is returned by the child. Therefore

  U_i = {v in R: b<=true key(v)<b'},

and b' cannot be smaller than b (in the base partial case the last key is >=b; recursively the same holds, or note that a nonempty partial output must include at least one vertex of key>=b). This establishes A for the next cutoff. It also yields pairwise disjoint sibling outputs.

### Valid inserted records

Consider a hyperarc scanned from an exact returned tail u in U_i. If a valid evaluated candidate has finite key in [b',B), then its head lies in R. If the head was incomplete just before relaxation, it belongs to R because all incomplete vertices below B have belonged to R since the pivot step; soundness makes its true key<B. If already exact, the relaxation is equality, h is tight, and it is a descendant of u in R. If an inserted head had true key<b', it would by A be already returned and exact, contradicting candidate key>=b' for a valid relaxation. Thus new records satisfy C. Any previously live retained record of true key<b' has become stale by A and remains harmless until pulled. Prepended S_i records have the prescribed key range; all retained stored keys are >=B_i, so the BatchPrepend requirement is met.

### The exact-ancestor invariant after a child

This is the essential proof step not supplied by merely treating hyperarcs as edges.

Assume some remaining v in R after the child and parent rescans has no live exact ancestor with its exact STORED key in D. Choose such a bad v of minimum true key. Before the child v had an exact ancestor y with an exact record by B. If its record was not pulled, it still exists at the same key: a true optimum cannot decrease. If pulled but not returned, its true key is in [b',B_i), so the prepend restores its exact record. Consequently the bad case requires y in U_i.

Follow any tight dependency path y->...->v. It strictly increases keys. If an intermediate node z on the path is still unreturned, z has smaller true key than bad v, belongs to R, and by minimality is covered by a live exact ancestor in D. Following that ancestor through z to v is a contradiction. Thus all path vertices except v are already returned. In particular the immediate predecessor u of v on this path lies in U_i (it follows y on the path, so its key is >=b, whereas previous returned nodes have smaller key). Let h be the tight hyperarc with tail u and head v providing that arc.

For every other tail x of h, its true key is strictly smaller than v's. We claim it was already exact when the parent rescanned h after the child. There are only two possible obstructions:

* If x is still incomplete after ALL rescans, then x has key<B and belongs to R by the original incomplete-vertex property. Thus x is a smaller remaining vertex, not bad, with a live exact ancestor. The tight dependency x->v transfers that ancestor to v, contradiction.
* If x was incomplete at some point in the parent post-rescan loop and became exact later in the loop, it did so via a valid exact relaxation scanned from a returned U_i tail. The exact-head observation makes that hyperarc tight, so x lies in R. It cannot be among already returned vertices (which were exact before the loop). Hence its true key is in [b',B) by prefix A. Its exact relaxation necessarily inserted or prepended an exact-record x. It remains live at the end of the loop and is an exact ancestor of v, contradiction. If the vertex became exact INSIDE the recursive child, it was already exact before all parent rescans and poses no obstruction.

These cases exhaust the possibilities because estimates are nonincreasing and sound. Thus h has all exact tails at the time of its scan from u in the parent. Its candidate equals d(v). Since v remains unreturned its key lies in [b',B), so the loop inserts/prepends an exact record for v itself, the final contradiction. This proves B.

Note why it is important to choose the minimum bad vertex over the ENTIRE missing tight descendant set R, not one guessed hypergraph derivation branch: an unresolved side tail may have a different optimal ancestor. The proof above transfers that ancestor directly to the bad head. It also explains why a hypothetical scan from only one predecessor without checking all tail labels would be invalid.

### Return and induction close

If no live D remains, B implies no unreturned node of R, so the call can finish successfully at B. (The physical queue may need to discard only stale records first.) If the workload cap is reached, prefix A at the last b gives all R nodes of key<b exact and returned.

By the pivot lemma every v in R_B(S) either belongs to R by an exact pivot ancestor, or is already exact in W. Hence the returned union of U_child with W entries of current key<B' is exactly R_{B'}(S), all exact. To see that an incomplete W entry cannot slip through: if such an entry has estimate-key<B', its true key<B'; the pivot lemma puts it in R and A says it is already exact. The reverse inclusion is immediate since W subset R_B(S).

This closes the induction, including the empty frontier case and arbitrary exact vertices among tentative S. All sibling outputs are disjoint ordered prefixes, and every descendant output is a subset of its ancestor's returned set. A full depth of the recursion therefore outputs at most n vertices.

## 5. Running time: mutable side tails do NOT invalidate the insertion accounting

With bounded tail incidence Delta, FindPivots visits O(k|S|) vertices (the early stopping threshold can overshoot by at most a factor Delta+1). In a successful call |W|<=|U|, because all desired vertices are returned. In a partial call the child-output workload cap ensures |U|>=k 2^{lt}>=k|S|, so |W|=O(|U|). Thus O(k|U|) time per pivot procedure and |P|=O(|U|/k) in both cases.

Inductively |U|<=C k 2^{lt} for a sufficiently large constant C depending on Delta. At the last child, previous child output was <k2^{lt}, the final child contributes <=C k2^{(l-1)t} (at most half this scale for t>=1), and W contributes at most (Delta+1)k2^{lt}. Choose C>=2(Delta+2), with the level-zero case trivial. A nonempty partial call meets the workload lower bound. For each nonempty child |S_i|<=|U_i|: every S_i lies in its target set for a successful child, and a partial child outputs at least its workload cap >=|S_i|.

The partial sorting queue in a call has at most Q=O(k 2^{lt}) insert/prepend records, by bounded tail incidence and disjoint child outputs. Batch prepend receives O(|U_i|) records and M=2^{(l-1)t}, so cost per such record O(log(k+2)). Every live pulled vertex costs O(1), charged to |U_i|; stale pulled records are each charged once to their earlier insertion, including all-stale batches. Queue initialization inserts P at amortized O(t+log k) per entry.

For ordinary SSSP, a direct (non-prepend) insertion from a complete tail edge can occur at only one level, since its candidate distance is fixed. A hyperarc candidate evaluated from a complete scanned tail may still change as OTHER tails improve. Nevertheless the same charge holds, for a different reason:

Fix a tail--hyperarc incidence (u,h). The output sets containing u occur only along one ancestor chain, because sibling outputs are disjoint. Thus its post-child scans occur on that chain in chronological order from deeper to shallower. All estimates are nonincreasing over time, and F_h is monotone, so the evaluated candidate keys are nonincreasing along this chain. If this incidence gives a direct insertion at a deeper call x, its candidate key is strictly less than that call's upper bound B_x. For an ancestor scan of the same incidence, the corresponding child upper bound B_i contains the deeper call, hence B_i>=B_x. The ancestor's later candidate key is <= the deeper one, thus strictly <B_i. It CANNOT be a direct insertion there. Therefore each incidence contributes a direct insertion at most once globally, even though not every scan is exact on its other operands. This is the second key generalization.

The total cost over L levels is consequently:

  pivot scans:       O(n k L),
  pivot insertions:  O(n (t+log k) L/k),
  direct inserts:    O(m (t+log k)),
  prepend + pulls:   O(m L log(k+2)) plus lower-order counts,
  mini Dijkstra:     O(n log(k+2)).

Here m denotes constant-arity hyperarcs/incidences. With k=floor(log^{1/3}n) and t=floor(log^{2/3}n), L=O(log^{1/3}n), this is O((n+m) log^{2/3}(n+2)). No large-integer encoding of derivations is used; fixed vertex IDs break ties in keys, and all actual function evaluations/comparisons operate on real values.

At the top use BH(L,infinity,all fixed sources). Every finite vertex has a tight derivation and therefore a tight dependency path from an exact source, so (H) holds. The number of finite nodes is <=n<k2^{Lt} (take k>=2 for sufficiently large n, or choose one extra harmless level). Thus the root cannot end partially below infinity. It returns all finite nodes exact. Infinite nodes never obtain a finite estimate since every finite estimate is a valid derivation. A final scan tests which hyperarcs are tight and records one for each non-source finite head. Strict key causality guarantees this witness system is acyclic; the unrolled derivation tree may be exponentially large but this DAG is a linear-sized optimal certificate.

## 6. Removing the bounded-incidence assumption

For a node u used as tail p times, create a binary rooted copy tree with root u and p leaves, all copy arcs unary with identity function F(x)=x. Each original incidence uses its own leaf instead of u. Label copy nodes by fixed rank increasing with their depth, root rank zero. Compare labels by (primary real value, fixed rank, unique ID). Every copy arc is strictly key-causal and strictly increasing as a primary function. Every original hyperarc satisfies strict PRIMARY causality, so replacing tails by copies preserves its strict key order independent of the copy ranks. Original nodes may have arbitrarily many incoming hyperarcs; this is irrelevant to scanning, which uses tail incidence only. Each copy node has out-incidence <=2 plus at most one assigned leaf incidence, and each original node at most two copy children. The construction uses O(n+total incidences) nodes and hyperarcs. It preserves all primary optimal values (including unreachable nodes) by expanding or contracting copy arcs in derivations.

Thus any bounded-arity static hypergraph with strictly primary-causal, strictly coordinate-increasing evaluators admits the stated bound in its input size. More generally already key-causal inputs are supported directly when their tail-incidence is bounded; additional rank-compatible copy expansion is possible if equality arcs have suitable acyclic rank constraints, but not claimed in full arbitrary combinations.

## 7. Relevance to weighted blossoms and scope

Goldberg--Karzanov, *Path Problems in Skew-Symmetric Graphs* (1993/1996), https://alexander-karzanov.net/Publications/93_path_probl_skew.pdf, Section 3.5, reduces its nonnegative symmetric shortest regular path search to O(m) structural work and O(m) priority queue operations on light and heavy arcs. A heavy-only phase with fixed alternating tree may suggest a static release-time hypergraph: a heavy event trims connected tree paths, releases reverse-side arcs, and later heavy events can depend on one or two previously released endpoints, with shifted sums. On a fixed tree, an event propagating its value along an entire path can be represented using shared Alon--Schieber path blocks and identity-copy arcs rather than enumerating all path vertices. This is a motivation, not a complete reduction.

The actual shortest-regular-path algorithm has light expansion events that alter the tree and bud bases, and trim semantics that delete/redirect arcs. Those active hyperarcs need not be static, and shifted event functions need not satisfy strict global key causality on the whole tentative domain without further argument. We do not claim a faster blossom algorithm or general matching bound from the static theorem alone. Its independent contribution is the explicit AND-dependency extension of BMSSP, with a rigorous pivot forest, side-tail correctness, and mutable-candidate accounting.

Reference: Ran Duan, Jiayi Mao, Xiao Mao, Xinkai Shu, Longhui Yin, *Breaking the Sorting Barrier for Directed Single-Source Shortest Paths*, arXiv:2504.17033v2, https://arxiv.org/html/2504.17033v2, Lemmas 3.1--3.3 and Algorithms 1--3, Sections 3.2--3.4. We use their partial sorting data structure and recursive framework. The strict-causal hypergraph model and the extension proofs above are the additional results.
