# Offline planar vertex updates below the square-root barrier

## Result and positioning

Let \(G=(V,E)\) be a fixed directed planar host graph, with \(N=|V|+|E|\). The initial instance is determined by arbitrary active vertices and, optionally, active arcs. An event toggles a single vertex regardless of its degree, toggles a single arc of the fixed host, or asks if one specified active vertex reaches another through currently active vertices and arcs. All events are given offline. With \(T\) events, a deterministic algorithm answers every query in
\[
 \widetilde O(N+T N^{24/49})
\]
total time. This statement includes both directions of vertex updates, not only monotone activation.

The algorithm builds on, and inherits the exponent of, Karczmarz and Włodarczyk, *Breaking Two Barriers for Dynamic Planar Reachability*, arXiv:2610.13473v1 (October 9, 2026), https://arxiv.org/html/2610.13473v1. That work proves the displayed exponent for offline planar edge updates. Here we extend the faithful-emulator interface to split terminals, which makes a high-degree vertex toggle a single logical bridge. This is not a reduction by physical degree splitting, and does not assume that logical copies admit a planar embedding. No novel VC-dimension or stabbing-number theorem is needed. Literature searched so far did not locate the same arbitrary-degree vertex-update extension explicitly; this is not an exhaustive novelty claim.

We assume a standard word RAM and a combinatorial representation of the fixed planar embedding. The original planar algorithm's assumptions on graph representation and deterministic arithmetic apply. Parallel arcs can be deduplicated in the static pieces, retaining separately the at most one per event exceptional arc identifiers. Unweighted reachability ignores duplicate arcs.

## 1. Black boxes and a small extension of the first

Write \(\operatorname{Reach}_D(v,B)\) for the elements of \(B\) reachable from \(v\) in a digraph \(D\), including \(v\) itself when it is in \(B\). We use three facts from the cited paper.

1. Lemma 20 and Claims 23–27: given a planar digraph \(D\) and \(k\) distinguished terminals \(B\), one constructs a faithful emulator \(H\) in \(O(N\log(k+2))\) time. It has \(O(k\log(k+2))\) vertices, each an actual vertex of \(D\), and \(O(k\log^2(k+2))\) arcs. Every emulator arc corresponds to reachability in \(D\), and every emulator vertex \(v\) satisfies \(\operatorname{Reach}_H(v,B)=\operatorname{Reach}_D(v,B)\).
2. Lemma 9 and the reversal observation (Lemma 7): the primal and dual VC dimensions of the planar directed reachability set family on any terminal ground set are at most three. Subfamilies and restrictions of the ground set inherit these bounds.
3. Lemma 31 with \(d=3\): given an acyclic graph \(D\) and a terminal ground set \(B\), \(b=|B|\), whose reachability family has both VC dimensions at most three, compute an ordering of \(B\) and all nodes' reachable terminal sets, represented as unions of \(\widetilde O(b^{2/3})\) intervals, in \(\widetilde O(|D|(b+1)^{2/3}+(b+1)^9)\) time. This is an all-node output. SCC contraction permits use on a general digraph; in our use the targets are separate sinks and never merge with other vertices.

We need the following simple strengthening of fact 1.

**Projection lemma.** Keep the emulator \(H\) from fact 1. For *every* physical vertex \(v\) of \(D\), one can store a list \(J(v)\subseteq V(H)\) of \(O(\log(k+2))\) entries such that each \(z\in J(v)\) is reachable from \(v\) in \(D\), and
\[
 \operatorname{Reach}_D(v,B)
 =\bigcup_{z\in J(v)} \operatorname{Reach}_H(z,B).
\]
All such lists can be computed in \(\widetilde O(N)\) additional time and space, without introducing more emulator nodes. Empty terminal sets give empty lists.

Proof. The construction in Lemma 20 recurses on graph components after selecting three ancestor-descendant separator paths in a specially layered tree. Each such path is decomposed into directed layer segments. A segment marks the last vertex able to reach each terminal, whenever it exists. Only marked vertices appear in the emulator, linked in path order, with arcs to their corresponding terminals.

For an arbitrary physical vertex \(v\) in a current recursion component, Claims 21 and 22 compute its earliest reachable position on each relevant separator segment; at most nine such positions exist at that recursion node. Replace each position by the first marked vertex at or after that position. Whenever there is such a marker, add it to \(J(v)\). This is exactly the arc rule used by the original algorithm for emulator vertices, now recorded for all physical vertices instead. Computation of first positions and successor relevant markers is linear in the graph size at that recursion node. Add the following base-case projections: a component with no terminals contributes no entries; for a component with one terminal \(x\), compute all vertices reaching \(x\) in that component by a single reverse traversal, and include \(x\) in their lists. A vertex is in at most one component per recursion depth, and the depth is \(O(\log(k+2))\). Thus the lists have the required size and total construction cost.

Every list entry is reachable in the original graph by construction. If \(v\) reaches \(x\in B\), take a physical path and consider recursively the first separator it intersects. If such a separator exists, the earliest reachable marker on the corresponding segment precedes its last marker reaching \(x\), so the path is emulated via the former marker. If no separator is met, the whole path remains in one child component at each level and eventually reaches a singleton terminal leaf. This is the original reachability proof with an arbitrary start, rather than only starts already in the emulator. The result follows. \(\square\)

Importantly, the projection does not need to identify arbitrary \(v\) as an existing emulator vertex, and does not require rerunning the construction with a larger terminal set.

## 2. Terminal-separated faithful emulator

Let \(F\) be an arbitrary fixed subgraph of the planar host and \(X\) a distinguished vertex set of size \(k\). We require that vertices of \(X\) be allowed as entry and exit terminals, but cannot be used internally unless later enabled. For every \(x\in X\), introduce two *logical* names \(x^+\) and \(x^-\) (outgoing and incoming respectively). For a physical path with distinct terminal endpoints, terminal-separated means that no interior vertex belongs to \(X\).

**Lemma 1.** In \(\widetilde O(N)\) deterministic time one constructs a directed graph \(K\) with \(\widetilde O(k+1)\) vertices and arcs, such that:

- The two logical copies of each terminal belong to \(K\). Every other vertex of \(K\) is a copy of a specific physical nonterminal. Distinct copies of a physical nonterminal need not be identified.
- Each \(x^+\) has no incoming arcs, and each \(x^-\) has no outgoing arcs.
- For distinct \(x,y\in X\), \(x^+\) reaches \(y^-\) in \(K\) iff \(F\) has a terminal-separated path from \(x\) to \(y\).
- For every nonterminal copy \(v\in V(K)\), \(v\) reaches \(y^-\) in \(K\) iff the physical vertex represented by \(v\) has a path to \(y\) in \(F\) whose vertices preceding \(y\) avoid \(X\).

No assertion about the relation \(x^+\to x^-\) is needed, because an active terminal's own bridge supplies reflexive reachability of the original vertex.

Proof. First construct the all-sink planar graph \(D_0\) from \(F\) by deleting every arc whose tail is in \(X\). Keep all \(X\) terminals, including isolated ones. Use fact 1 to construct emulator \(H_0\) for all of \(X\) and compute projection lists \(J_0(v)\) from the projection lemma. Map each terminal in \(H_0\) to \(x^-\). All other nodes preserve their physical representatives. Delete emulator self-loops. Since every arc preserves a physical reachability statement in \(D_0\), each \(x^-\) is a sink. \(H_0\) correctly preserves all terminal-separated physical paths initiated at its nonterminal copies, including those ending immediately at a terminal.

Give the \(k\) elements of \(X\) distinct bit strings of length \(\lceil\log_2(k+1)\rceil\). For every bit position and each orientation, partition \(X\) into a source part \(A\) (one bit value) and sink part \(B\) (other bit value). Construct the planar subgraph \(D_{A,B}\) by deleting every arc entering \(A\) and every arc leaving \(B\); retain all other arcs of \(F\). In this graph, no distinguished terminal can occur internally on a path with distinct endpoints. Use fact 1 to construct \(H_{A,B}\) for all of \(X\), rename every source terminal \(x\in A\) as \(x^+\) and every sink terminal \(x\in B\) as \(x^-\), and keep separate copies of nonterminals. Remove all self-loops. Source terminals now have no incoming arcs and sink terminals no outgoing arcs, again by soundness of emulator arcs.

Take the union of all bit emulators and \(H_0\), identifying only logical terminal names. Create all \(2k\) logical vertices even if a partition happens to be empty. Add arcs from each nonterminal copy \(v\) in each bit emulator to each element of \(J_0(u)\) in \(H_0\), where \(u\) is the physical vertex represented by \(v\). No arcs from any \(x^+\) to \(H_0\) are required; no arcs leave \(H_0\) except its own internal arcs. These extra arcs are sound physical reachability statements avoiding internal distinguished vertices, because their entire witness path is in the all-sink graph \(D_0\).

Every bit emulator has sound arcs, and all logical terminal copies are pure sources or sinks. Therefore a logical path joining a nonterminal or outgoing terminal to an incoming terminal concatenates physical paths with no distinguished internal vertex; if a physical vertex repeats, cycle removal produces a valid path with the same property.

Conversely, any terminal-separated path from distinct \(x\) to \(y\) lies entirely in the bit graph with \(x\in A,y\in B\), for at least one of the two orientations of a differing bit. Its reachability is retained by that emulator. For a path from a physical nonterminal \(u\) to \(y\) avoiding other terminals, the entire path belongs to \(D_0\). If a copy \(v\) is in \(H_0\), faithfulness gives the result directly; otherwise the list \(J_0(u)\) contains a suitable projection entry reaching \(y\). This last step is necessary: using bit emulators alone does not establish faithfulness for all their Steiner vertices.

There are \(O(\log(k+2))\) planar bit graphs, plus \(D_0\). All original faithful-emulator constructions cost \(\widetilde O(N)\). The lists are precomputed once on \(D_0\), and the number of bit-emulator Steiner nodes times list length is \(O(k\log^3(k+2))\); total edge count is of that order. Vertex count is \(O(k\log^2(k+2))\). If \(k=0\), return the empty graph and if \(k=1\) there are no distinct-pair obligations. \(\square\)

The construction never attempts to physically split an arbitrary-degree vertex into adjacent source and sink copies while preserving planarity, a step that may fail if incoming and outgoing incidences alternate. Instead every black-box planar construction operates on an edge-deleted subgraph of the original host, and only the final abstract emulator has split terminals.

## 3. Large blocks and small blocks

Let \(t,s\ge1\) be block lengths with \(s\le t\). Split the given event sequence into consecutive large blocks of at most \(t\) events. We describe processing of one large block; current global vertex and arc status bits are maintained by simply executing the updates in sequence.

Let \(X\) contain every vertex mentioned in a vertex toggle or a pair query in this block, and both endpoints of every arc toggle in this block. Then \(|X|\le2t\). Every vertex outside \(X\) has fixed activity over the block. Every arc toggled during the block belongs to an exceptional set \(E_X\) of size at most \(t\) and has both endpoints in \(X\).

Form \(F\) by deleting all inactive vertices outside \(X\), overlaid with deletion of every currently inactive nonexceptional arc and every exceptional arc regardless of initial state. Retain all vertices of \(X\), regardless of state at the start of the block, and every nonexceptional active host arc between retained vertices. This is a planar subgraph. Construct \(K\) for \(F,X\) by Lemma 1. Its intended usage is to add the bridge \(x^-\to x^+\) precisely when \(x\) is active; each active exceptional arc \((x,y)\) is added logically as \(x^+\to y^-\).

For any active query endpoints \(u,v\in X\), the original reachability question equals logical reachability \(u^+\to v^-\) in this graph, with the convenient special case \(u=v\) answered immediately. To prove the equivalence, split an original path at all occurrences of \(X\) and all exceptional arcs. The intervening paths belong to \(F\) and avoid other \(X\) terminals internally; join their emulations with active bridges and exceptional arcs. Conversely traverse an emulator path and expand each section excluding bridges and exceptional arcs into a physical path. Every internal terminal in the resulting walk must have a bridge, hence is active. Endpoints are prechecked active. Repeated vertices can be removed. Direct terminal exceptional arcs have the same soundness; a self-loop can be ignored. This argument remains valid when some terminal copies have no bridge.

Next split the large block into consecutive small blocks of at most \(s\) events. For one such block let \(Y\subseteq X\) consist of the vertices appearing in any of its events, using the same convention; write \(b=|Y|\le2s\). The set \(Z\) of exceptional arcs toggled in this small block has size at most \(s\) and endpoints in \(Y\).

Compute a temporary logical graph \(L\) as follows, each operation starting from the immutable large-block emulator \(K\):

- For \(x\in X\setminus Y\), if it is inactive, delete both logical copies of \(x\); if it is active, add its bridge \(x^-\to x^+\). These states are fixed throughout the small block.
- Add the arc \(x^+\to y^-\) for each active exceptional arc \((x,y)\in E_X\setminus Z\), if both its logical endpoints remain. These arc activity states are fixed throughout the small block.
- Keep all logical copies of \(Y\), but add no bridges for them and no arc from \(Z\).

The graph \(L\) contains only \(\widetilde O(t+1)\) nodes and edges. Each \(y^+\), \(y\in Y\), has indegree zero. Each \(y^-\) is a sink. These facts remain true despite the fixed exceptional arcs: they enter only incoming copies, leave only outgoing copies, and do not add any bridge for \(Y\).

The goal at the start of the small block is to compute its terminal-separated matrix
\[
 M_{xy}=[\,x^+\leadsto y^-\text{ in }L\,]\qquad (x,y\in Y).
\]
The source copies are not all faithfully represented by physical vertices of a single planar graph with \(Y\) made sinks, so we handle them separately.

## 4. All-node faithfulness and VC inheritance

Delete every \(y^+\), \(y\in Y\), from \(L\) and call the remaining graph \(D\). Let \(P\) be the actual planar graph obtained from the host by the following changes: delete every inactive vertex not in \(Y\); delete all inactive arcs outside \(Z\) and all arcs in \(Z\); retain all \(Y\) vertices independent of their activity; delete every arc whose tail belongs to \(Y\). Thus \(Y\) are actual physical sinks of \(P\).

There is a mapping \(\phi:V(D)\to V(P)\) sending a nonterminal copy to its physical representative and a remaining terminal copy to its physical vertex. We claim the exact all-node identity
\[
 \operatorname{Reach}_{D}(a,Y^-)
 =\{y^-:y\in \operatorname{Reach}_{P}(\phi(a),Y)\}.
 \tag{1}
\]

For a nonterminal copy \(a\), any original path from \(\phi(a)\) to \(y\in Y\) can be split at the first terminal \(x\in X\) it meets, and then at all subsequent terminals. The initial path segment lies in \(F\) and avoids \(X\) internally; by the all-Steiner guarantee of Lemma 1 it can be emulated from this *specific* copy \(a\) to \(x^-\). Since the physical path uses only active \(X\setminus Y\) terminals internally, all subsequent needed bridges are present. Every subsequent pair segment can be emulated by the corresponding bit emulator or by a fixed exceptional arc. No outgoing copy of \(Y\) is needed because \(Y\) are physical sinks. This proves completeness. If \(a\) is a copy of an active terminal \(x\in X\setminus Y\), begin at \(x^+\), using its bridge first if \(a=x^-\), and apply the same terminal decomposition. If \(a=y^-\), it reaches only itself in both graphs. Soundness for all cases follows by expanding physical path witnesses; every internal distinguished vertex must use a present bridge, and no outgoing copy of \(Y\) exists.

The important point is that (1) holds for every Steiner copy in every bit emulator and every remaining terminal copy, not merely for designated logical terminals. Hence \(\operatorname{ReachSystem}(D,Y^-)\), after identifying the ground set with \(Y\), is a *subfamily* of the planar reachability family on \(P,Y\). Both primal and dual VC dimensions are at most three. Duplicate copies do not add distinct sets, and a subfamily cannot increase the dual dimension either.

Contract SCCs of \(D\) in linear time. The \(Y^-\) vertices are separate sinks and remain singleton SCCs. All vertices within an SCC have identical reaches; contracting distinct SCCs therefore preserves the family and its VC bounds. Apply fact 3 to this DAG. We obtain all nodes' reachable target sets as interval unions in some final common ordering of the \(b\) targets in time
\[
 \widetilde O(t(b+1)^{2/3}+(b+1)^9).
\]

Now restore each \(x^+\) for the sole purpose of evaluating its terminal reachability. It was an indegree-zero vertex of \(L\), so no nonempty path from it can travel through another removed source copy. Its set of reachable targets in \(L\) is simply the union of all reachable-target sets belonging to its outneighbors in \(D\). Read the precomputed interval sets of those neighbors, sort endpoints and merge. Each neighbor set has \(\widetilde O((b+1)^{2/3})\) intervals. Summing this over all removed source arcs costs \(\widetilde O(t(b+1)^{2/3})\), even with nonuniform outdegrees. Expand the merged sets into explicit rows of the Boolean matrix in \(O((b+1)^2)\) additional time. No VC assertion is made for the removed source-copy sets.

Consequently the entire small-block matrix \(M\) can be constructed in
\[
 \widetilde O(t(s+1)^{2/3}+(s+1)^9).
\]

## 5. Answering the events

Build the graph \(J\) on \(2b\) logical copies of \(Y\), with arc \(x^+\to y^-\) whenever \(M_{xy}=1\). During the small block, add/remove bridges for \(Y\) according to the actual activity bits and add/remove each arc in \(Z\) according to its actual activity. For each query, first reject inactive endpoints; answer that equal active endpoints reach themselves. For distinct active endpoints, run DFS from the source outgoing copy to the target incoming copy. Each event costs \(O((s+1)^2)\) worst-case once the matrix has been constructed.

Correctness again follows by path decomposition, now into segments of \(L\) avoiding \(Y\) internally and exceptional/bridge arcs associated with small-block updates. Indeed no outgoing copy of \(Y\) had an incoming arc in \(L\), and no incoming copy had an outgoing arc. Thus every maximal nonbridge segment starting at an outgoing copy, ending at an incoming copy, is represented by exactly a matrix edge. Expanding edges of \(J\) goes back to \(L\), and expanding \(L\) goes back to the original host, preserving activity of every internal distinguished vertex.

The final small-block status bits are recorded for building the next graph \(L\). These status changes take time linear in the events, independent of degrees of toggled vertices.

## 6. Complexity

For one large block, constructing the base faithful emulator costs \(\widetilde O(N)\). For at most \(\lceil t/s\rceil\) small blocks the matrix computation costs
\[
 \widetilde O\!\left((t/s+1)(t(s+1)^{2/3}+(s+1)^9)\right).
\]
Sequential queries/update processing within the large block costs \(O(t(s+1)^2)\). The last incomplete block can use the same upper bounds.

For full blocks, amortized time per event is
\[
 \widetilde O\!\left(N/t+t/s^{1/3}+s^8+s^2\right)
\]
for \(t\ge s\ge1\). Set
\[
 t=\lceil N^{25/49}\rceil,\quad s=\lceil N^{3/49}\rceil.
\]
The first three terms are \(\widetilde O(N^{24/49})\); the final term is \(O(N^{6/49})\). One full large block costs \(\widetilde O(N)\). The total across \(T\) events is \(\widetilde O(N+T N^{24/49})\), including a final incomplete block.

The live graph representations have \(\widetilde O(N)\) size. The stated all-node interval-set algorithm uses at most its own computation time in words, which is \(\widetilde O(N)\) for the selected parameters (per small block \(t s^{2/3}=\widetilde O(N^{27/49})\), \(s^9=\widetilde O(N^{27/49})\)). A matrix is of size \(O(s^2)\), and only one small-block matrix need be live at any time, besides the immutable large-block emulator. The given events and their answers may be streamed in block order, allowing \(\widetilde O(N)\) working space excluding input/output.

## 7. Boundaries and distinctions

- The result assumes a fixed planar directed host, with arbitrary initial active subset and mixed vertex/arc toggles. It works for any embedding of that host and does not need a physical planar embedding of split logical terminals.
- If the union of all time-varying edges is itself planar, it can be supplied as the host. We do not claim this extension for edge-update sequences whose individual states are planar but whose union is nonplanar, unless the original edge-only framework is used.
- Arbitrary-degree updates are counted as single events. Merely replacing a vertex by a physical collection of ports and toggling their incident edges would pay its degree and would not prove this theorem.
- The time bound is offline and amortized over events. It does not give an online sub-square-root planar algorithm.
- This is a planar theorem. The proof depends on planar faithful emulators and planar VC-dimension bounds and makes no claim about the general sparse DAG reachability problem.
- The key extra structure is the all-sink projection emulator. Bit-orientation emulators alone supply pairwise terminal avoidance but can lose all-Steiner faithfulness and therefore cannot directly establish the needed VC bound after enabling arbitrary subsets of terminal bridges.
