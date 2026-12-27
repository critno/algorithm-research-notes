# Incremental strictly causal AND--OR shortest derivations

This is an output-sensitive extension of STRICT-CAUSAL-AND-HYPERGRAPH-BMSSP.md. It uses the same comparison/real-evaluation model, the same strict coordinate-monotonicity and strict ordered-key causality, fixed source-leaf convention, and the same partial-sorting data structure.

## Theorem

Maintain exact labels and a compact optimal derivation DAG in a finite strictly causal AND--OR hypergraph. An update batch inserts hyperarcs/nodes, decreases existing hyperarc functions pointwise, or decreases designated source labels. The changed functions must retain all original theorem assumptions; existing node tie ranks and rule identities are preserved. New nodes initially have old label infinity.

Let a be the total size of the explicit edit batch (arity bounded by a fixed constant). Let C = {v : d_new(v) < d_old(v)} and I_C be the sum of tail incidences of the changed vertices in the resulting graph. With the existing adjacency and label arrays, exact new labels and updated optimal rule pointers are recoverable deterministically in

    O(a + (|C| + I_C) log^{2/3}(N+2))

time and linear total space, under the bounded-incidence hypothesis. Here N is the current number of nodes; the stated affected incidence term allows the corresponding identity-copy reduction for unbounded incidence. The bound does not require scanning the unchanged graph. A batch is allowed to be empty or to have no actual label changes.

No deletion, source increase, function increase, or reorientation changing an existing node's fixed tie rank is claimed.

## 1. Exact sources of progress

Regard the pre-update label array as frozen d0, with infinity on newly created nodes. The post-update optimum d is componentwise at most d0: all old derivations remain available and cost no more than before. In particular d0 is a sound initial upper estimate.

Apply the edited source labels, and evaluate each inserted/decreased rule exactly once on the frozen old tail values. For a non-source head v, seed it if an evaluated finite value is strictly less than d0(v), taking the smallest of these candidates. A lowered source is also a seed. This takes O(a), deduplicating by touched vertex timestamps. Let S be these distinct seeds. Every seed belongs to C.

Let G* be the post-update tight dependency DAG, as in the static theorem. Its restriction to C has an exact-seed ancestry property: for every v in C, there exists a path in G*[C] from a seed whose initial estimate already equals d.

Proof: choose a tight rule into v, or stop at a lowered/inserted source. If a tail u has decreased, recurse to u; its true key is strictly smaller than v's, and u->v is a tight dependency in G*[C]. Otherwise all tails have unchanged exact old labels. Such a tight rule must be inserted or decreased, since an unedited rule would give the old problem a candidate of value d(v)<d0(v), a contradiction. Its initial evaluation on the old labels equals d(v), so v is an exact seed. The recursion terminates by finite strict causality. This also proves that if S is empty then C is empty.

## 2. Gated bounded recursion

Run the static BMSSP recursion with its estimates initialized as above, bound infinity, and initial frontier S (not all old sources). Use precisely its ordinary finite relaxation condition candidate <= current estimate, including equality activity, with one additional gate:

    candidate < frozen d0(head).

The comparison is of primary labels, since each head's rank is fixed. Unchanged vertices therefore never enter any frontier, active set, queue, or output. They nevertheless retain their finite exact labels (or infinity) and are available as side tails whenever a rule is evaluated. Only outgoing tail incidences of active/returned vertices are scanned. In particular the algorithm does NOT restrict a rule to have all its tails in C.

Here is why this is a legitimate use of every static proof invariant, despite C being unknown. Conceptually restrict the tight dependency DAG for reachability to G*[C], and restrict the universe of vertices that can be active to C. At the root, the exact-ancestor hypothesis follows from Section 1. Every previously unchanged tail is exact, hence simply an already exact side argument. Any incomplete tail is in C. An optimal candidate of a vertex of C is always less than d0 at that head, so it is never forbidden by the new gate. The exact-head observation holds unchanged by strict monotonicity, including all side tails outside C.

The gated relaxations therefore satisfy the static activation proof, with the following explicit substitutions. Every active head is in C by soundness and the gate. Any initially incomplete vertex below the bound has an exact frontier ancestor in the restricted tight DAG. An initially exact activated head is reached by a tight dependency from its scanned active tail in C. For a necessary side tail not active initially, if it is already exact its correct value is available; if it is incomplete it belongs to C and has a frontier ancestor, exactly as required by the last-necessary-tail argument. The same reasoning proves the pivot forest captures all restricted target vertices.

The base mini-Dijkstra takes the smallest true-key unextracted restricted target; all incomplete prerequisite tails with smaller keys belong to the restricted target universe, and all outside-universe tails are already exact. For a recursive queue child, its exact-ancestor hypothesis and the smallest-bad-head argument use only paths of the restricted DAG. Every tight candidate invoked in these proofs is the actual d(v) of some changed head v and passes the gate, including equality activity at a now exact changed head. Thus the child/output, boundary and stale-record proofs hold verbatim with the restricted universe. No knowledge, list or membership test of C is needed by the implementation.

At the root, R_infinity(S)=C by the exact-seed ancestry property; all changed vertices have finite new labels. The root returns exactly C with exact new values. Vertices not returned retain d0. For bookkeeping, record an old label lazily at the first strict decrease in this batch; if absent, the current estimate is still the old label. Existing per-node arrays and generation counters avoid initializing O(N) scratch space per batch.

## 3. Affected work and witnesses

With bounded outgoing tail incidence and constant arity, the static proof charges activated vertices to disjoint recursive output sets and direct insertions to scanned incidences (once per ancestor chain). It now counts only affected vertices and their incidences. Fixed recursion depth O(log^{1/3}(N+2)), with partial queue sizes chosen from N, suffices even though the affected set is initially unknown. Empty-frontier handling takes constant time. This gives the claimed bound plus O(a) for edits and seeding. The same proof charges the underlying rule evaluations to I_C, with bounded-incidence identity-copy trees used if necessary.

For unbounded tail incidence the copy-tree construction can be maintained under insertion: split an available terminal port into a copy vertex plus new port, retaining the old outgoing adjacency and adding at most two copy children. Original rule identities and their tail endpoints need not change. Copy ranks must permit equality along the growing tree (e.g. depth in an identity-copy tree attached to a fixed original rank). This is immediate for strictly primary-causal original rules; when original rules use fixed-rank equal-primary arcs, choose the initial topological tie ranks with room for subordinate copy-depth and retain their relative order. Copy nodes newly added receive old label infinity; affected original nodes account for all their copy ports, since a decreased original label decreases every pre-existing copy descendant. Thus the affected count in the reduced graph is O(a+|C|+I_C), where I_C counts original tail incidences. As usual linear total graph space is measured in its current size.

For witness maintenance record a rule attaining each strict estimate improvement, including during seeding. The final pointer at a changed non-source head v attains its exact value; strict coordinate monotonicity implies its tails at that last strict improvement were already exact for the new problem. The rule is tight now. An unchanged head keeps its old optimal rule pointer: evaluated on the new labels and function, its old rule yields a candidate at most d0(v)=d(v), hence exactly d(v) by optimality. Old exact sources likewise retain their labels unless explicitly lowered. The compact witness DAG remains acyclic by strict true-key causality. No whole-incoming-adjacency rescan is required (important for unbounded head indegree).

## 4. Limitations

This is an affected-output bound, not a uniform total time bound for arbitrary incremental sequences: a single insertion can lower all labels, and many consecutive insertions can each lower many labels. For example, source-to-root repeated decreasing edge costs can change the whole downstream chain each time. It also does not replace a separate chronological event queue when the application needs events in sorted order, rather than just the vector of optimum labels. In particular it does not yet imply a worst-case sub-sorting bound for interleaved weighted blossom or shortest-regular-path events.

For a dynamic application requiring non-strict max/min rules or changing tie ranks, the hypotheses must be proved again or an appropriate transformation supplied; the strict exact-head implication cannot be silently dropped.
