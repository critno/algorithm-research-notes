# Polylogarithmic dynamic reachability when updates and queries are cofacial

## Theorem

Let \(G\) be a fixed directed plane multigraph, with \(N=|V|+|E|\), and let \(F\) be one designated face. The available operations are:

- activate or deactivate any vertex incident to \(F\), regardless of its degree;
- activate or deactivate any arc incident to \(F\) (at least one side of that embedded arc is \(F\));
- ask whether one specified vertex incident to \(F\) reaches another, using only active vertices and arcs.

All non-designated vertices and arcs have fixed statuses, which may be installed before preprocessing. There is a deterministic data structure with \(\widetilde O(N)\) preprocessing and space, and \(O(\log^2(N+2))\) worst-case time per update or query. We return false if an endpoint is inactive, and true for equal active endpoints. Operations are online.

The graph may have articulation vertices, bridges, repeated face-boundary occurrences, and arbitrary degree. Bidirectional primal edges can be represented as separate embedded directed arcs; an arc-toggle applies only to an arc incident to the designated face. Vertex toggles remove all incident arcs including chords and any interior arcs incident to that boundary vertex.

The proof uses planar directed cut/cycle duality, a static multiple-source shortest-path oracle, Monge matrix searching, and an elementary interval range data structure. Unlike the general offline \(N^{24/49}\) theorem, this result is specific to cofacial queries and updates and does not require VC theory.

Relevant primary building blocks: Klein, *Multiple-source shortest paths in planar graphs in O(n log n) time*, SODA 2005; alternatively the deterministic simple MSSP construction in *A Simple Algorithm for Multiple-Source Shortest Paths in Planar Digraphs*, SOSA 2022, https://arxiv.org/abs/2111.07360. Both provide near-linear construction and logarithmic boundary distance queries on nonnegative lengths. Monge row searching is Aggarwal, Klawe, Moran, Shor and Wilber, *Geometric applications of a matrix-searching algorithm*, Algorithmica 1987. See also the SODA 2027 general planar dynamic reachability work by Karczmarz and Włodarczyk (arXiv:2610.13473v1); their problem allows general edge updates and offers subpolynomial exponents rather than polylogarithmic time. The restricted cofacial result here did not appear explicitly in our initial targeted literature search; no exhaustive novelty claim is made.

## 1. Directed dual observation and articulation/bridge gates

Install fixed inactive noncofacial vertices and fixed inactive noncofacial arcs by deleting them in preprocessing. Retain all possible dynamically active vertices and arcs in the resulting host. Deletions can only merge actual faces, so the surviving designated terminals remain incident to a common face containing their original incidence. If the host is disconnected, preprocess its weak components separately and answer no across components. We henceforth assume the underlying embedded graph is connected and denote its designated face by \(F\). On the plane versus sphere, it is harmless to choose \(F\) as the outer face.

Ignore primal self-loops, which do not affect reachability. Regard each directed arc as one oriented geometric edge. Distinct parallel arcs are represented by distinct geometric edges in the embedding.

For a directed plane graph \(H\), orient every dual arc from the primal arc's left face to its right face. An oriented primal arc \(a\) lies on a directed cycle if and only if its dual arc \(a^*\) does **not** lie on a directed cycle. This is the standard directed planar cut/cycle alternative: an arc not on any directed cycle belongs to a directed cut (take the vertices reachable from its head, without its tail), and the dual of a directed cut decomposes into directed dual circuits. Conversely, a directed dual cycle corresponds to a directed primal cut, possibly choosing the dual cycle as a simple constituent, and a primal directed cycle cannot use an arc of that cut. These statements include the case of a dual loop for a primal bridge. Equivalently, to test a primal directed \(s\leadsto t\) path with distinct active endpoints, add a new directed arc \(a=t\to s\) inside their common face. Then
\[
 s\leadsto t
 \quad\Longleftrightarrow\quad
 a^* \text{ has no directed return path from its head to its tail}.
 \tag{1}
\]
Deleting a primal edge corresponds to contracting its underlying dual edge; contracting a dual loop merely removes it. Deleting a primal vertex means deleting all its incident edges and then any isolated point, which does not further alter the plane dual's faces.

For later handling of repeated occurrences, use a standard block-cut tree of the undirected host, with a node for every original vertex and every biconnected block, and an edge between a vertex and each block containing it. In the connected case this is a tree; bridges are two-endpoint blocks with their unique geometric edge. Multigraph parallel edges are not bridges.

Maintain two simple tree gates by heavy-light path queries and segment trees:

- Mark each inactive original vertex. If the tree path from \(s\) to \(t\) includes an inactive original vertex, reject. Apart from the endpoints, such a vertex is an articulation that separates the two query vertices even in the fully active undirected host.
- For a bridge block corresponding to a sole primal oriented arc \(u\to v\), allow traversal \(u\to B\to v\) exactly when the arc is active, and disallow the opposite traversal. Nonbridge block incidences impose no directional gate. Maintain upward/downward unavailable-edge counts on the rooted tree. If the ordered tree path from \(s\) to \(t\) fails any gate, reject.

A vertex update changes one tree mark; a bridge-arc update changes a constant number of tree edge direction flags. Each query costs \(O(\log^2(N+2))\). These are necessary graph-theoretic conditions; they are not asserted sufficient within the blocks.

We will use the following exact topological consequences when both gates pass.

**Lemma 1 (repeated occurrences).** Fix distinct cofacial query vertices \(s,t\) and any one face corner occurrence of each. Add \(a=t\to s\) inside \(F\), splitting \(F\) into two faces \(L,R\), respectively the left and right face of \(a\). If a different vertex \(v\) incident to the old face has corner occurrences on both of the split faces, then \(v\) separates \(s,t\) in the underlying undirected host. The converse holds as well.

Indeed delete \(v\) in the augmented embedded graph. All edges incident to \(v\) are deleted, so the dual faces incident to \(v\), in cyclic order, form a connected collection of edges that are contracted. Consequently the two outer split faces \(L,R\) merge if and only if both were incident to \(v\). They merge precisely when \(a^*\) becomes a loop. An undirected primal edge has dual loop exactly when it is a bridge. Since \(a\) connects \(s\) and \(t\), \(a\) is a bridge after deleting \(v\) exactly when the underlying host with \(v\) removed has no \(s\)-to-\(t\) path. This proves the equivalence. Note that a deleted vertex can have many occurrences in a single split face; all its incident dual faces still belong to that one contraction component.

Therefore, once the vertex tree gate passes, every inactive cofacial vertex has all its original face occurrences on exactly one side of the query split.

**Lemma 2 (primal bridges).** A primal bridge originally incident to \(F\) on both sides has a dual loop at the original outside face. When \(a=t\to s\) is added, its two incidences lie on different split outside faces iff the bridge separates \(s,t\) in the undirected host. This follows because adding \(a\) makes that bridge nonbridge exactly when the bridge was on the unique block-cut path between \(s,t\). If the bridge gate passes and the bridge separates \(s,t\), its dual is oriented from \(L\) to \(R\), the *non-obstructing* direction in (1). For example, contracting the weak components left after deleting this bridge yields two primal vertices with arcs \(s\)-side to \(t\)-side across the bridge and \(t\)-side to \(s\)-side across \(a\); the arcs form a directed cycle, so their dual arcs form the consistently directed cut, both from \(L\) to \(R\). Inactive bridges separating \(s,t\) were already rejected. A bridge not separating \(s,t\) stays a dual loop on one side after adding \(a\), and can be discarded regardless of status.

Thus, when both gates pass, all original primal bridges may be omitted from the dual obstruction test: a non-obstructing \(L\to R\) arc cannot participate in any simple return path \(R\to L\), and loops do not matter. Other primal edges incident to \(F\) have exactly one \(F\)-incidence each (an edge with both sides incident to the same face is a bridge).

## 2. Static inner-dual tokens

Let \(Q\) be the original dual vertex for \(F\). Let \(D\) be the static directed inner dual, retaining all other dual vertices (called inner faces) and the dual arcs between them. In particular, an inner-dual arc associated with a chord or other edge incident to a cofacial vertex remains in \(D\), regardless of that primal vertex's current activity. We need not dynamically update \(D\).

Create the following logical tokens, each with a set \(I(p)\) of incident inner-dual faces and two activity flags \(\sigma(p)\) (usable as a source) and \(\theta(p)\) (usable as a sink).

1. For every nonbridge primal arc \(e\) incident to \(F\), create a boundary-arc token \(p_e\), with \(I(p_e)=\{f\}\) where \(f\ne F\) is its other incident face. If \(e\) is active, set \(\sigma(p_e)=1,\theta(p_e)=0\) when \(e^*\) is originally \(Q\to f\), and set \(\sigma(p_e)=0,\theta(p_e)=1\) if it is \(f\to Q\). If \(e\) is inactive, set both flags equal to one. This last case represents contraction of \(Q\) and \(f\). Boundary arcs with immutable activity can be handled by fixed flags.
2. For every boundary vertex \(v\), create a single vertex token \(p_v\) whose incident set \(I(p_v)\) consists of all inner faces incident to \(v\). Set both flags to one precisely when \(v\) is inactive, otherwise both to zero. This represents contraction across *all* primal edges incident to \(v\), not just boundary edges. The token is one item even for a vertex with many incidences or repeated boundary occurrences.

We define a static directed token relation \(p\to q\), for distinct tokens, if some \(f\in I(p)\) reaches some \(g\in I(q)\) in the static inner dual \(D\), including the zero-length path \(f=g\). The flags do not enter the relation itself.

The relation has a plane representation with tokens all on one simple auxiliary face. First work in the underlying plane dual before removing \(Q\). For each nonbridge boundary arc, subdivide its dual edge incident to \(Q\), creating \(p_e\). For each primal boundary vertex \(v\), place \(p_v\) in the dual face corresponding to \(v\); connect it by an embedded star to every inner-face vertex incident to that face, respecting boundary occurrences. Also add artificial spokes between \(p_v\) and \(Q\), one in each corner occurrence of the designated primal face at \(v\). Different such stars lie in distinct dual faces. The usual face-star augmentation is possible even with repeated boundary vertices, by drawing the star to the corresponding boundary corners inside the face. Parallel geometric edges can be used if necessary.

Now delete \(Q\) and all edges incident to it. Keep every inner-dual arc unchanged in its original directed orientation. Make every token-to-inner-face incidence usable in both directions (two parallel arcs in a narrow strip suffice). For an edge token, this is just its remaining link to its single inner face. Directed paths between tokens with no internal token now express exactly the static relation defined above.

For the cyclic order of the token set, choose one of the former \(Q\)-spokes for each \(p_v\) and retain the unique former \(Q\)-incidence of each \(p_e\). Order the tokens by the cyclic rotation of these selected incidences around the deleted \(Q\). The selected spokes originally formed a simple embedded star with distinct token leaves. All the tokens lie on one common face after deleting that center. We may draw a simple auxiliary cycle visiting tokens in that selected order, in a sufficiently narrow former star neighborhood, meeting other embedded edges only at its token vertices. This is a planar augmentation, even if a token has other occurrences on the merged face boundary. Taking the sphere's outer face on this auxiliary cycle's empty side makes the distinct token cycle the simple outer boundary of the augmented graph. The order is precisely the old designated primal face-walk order of the chosen corner and edge occurrences (choose the orientation with \(F\) on the walk's left).

Give every token-departure arc length one, and every inner-dual arc and inner-face-to-token arc length zero. Set the auxiliary cycle's directed arcs, consistently oriented, to length three. If needed for a strongly connected formulation of MSSP, add missing reverse arcs of length three to every geometric edge, in narrow parallel strips; retain all existing arcs as before. Discard any weak component not connected to the auxiliary cycle. This produces a fixed plane graph with nonnegative small integer lengths and finite distances between the tokens. For distinct tokens,
\[
 p\to q\text{ in the static relation}
 \quad\Longleftrightarrow\quad
 \operatorname{dist}(p,q)=1.
 \tag{2}
\]
A valid relation path pays one for its source departure, zero for every remaining allowed step. A path using an additional token internally pays at least two; a path using an auxiliary arc or a newly added expensive reverse arc pays at least three. A path of length one therefore gives exactly the desired relation. Distances between distinct tokens can never be zero.

The total size of this augmented graph is \(O(N)\). Each incidence used for stars is an original vertex-face corner or boundary edge incidence, and their total number is linear in the size of the embedding. In particular, the preprocessing may inspect all high-degree vertex incidences once, whereas an activity toggle will not inspect them.

## 3. The query becomes an active directed cut in the static token relation

Fix distinct query endpoints and suppose both tree gates pass. Use their selected corner occurrences when adding the artificial primal arc \(a=t\to s\) in \(F\). In the face-walk order with the designated face on its left, the interval from \(s\) to \(t\) (including its intervening edge incidences, excluding endpoint corner tokens) belongs to the left face \(L\) of the new arc. The complementary interval belongs to its right face \(R\). This convention can be seen by drawing the new arc in the face near the walk from \(s\) to \(t\) but traversing it in the opposite direction. In a non-simple face boundary the same corner-order convention specifies the split. The endpoint tokens are inactive as *dual tokens*, because the physical query vertices passed the activity gate, so their assignment to either interval is immaterial. We therefore obtain a cyclic partition of the selected token order into interval \(I=L\) and complement \(\overline I=R\).

By Lemma 1, all the face occurrences of any inactive primal boundary vertex lie on one query side, so assigning its single enabled token by its chosen occurrence is exact. All active primal vertices' tokens have both flags zero, even when their other occurrences straddle the split; this is harmless. Every nonbridge boundary-arc token's occurrence is unique and assigned to the correct side.

Let
\[
 S_R=\bigcup_{p\in\overline I,\ \sigma(p)=1} I(p),\qquad
 T_L=\bigcup_{q\in I,\ \theta(q)=1} I(q).
\]
We claim that the reverse dual obstruction in (1) exists if and only if the static \(D\) contains a path from \(S_R\) to \(T_L\).

First identify contraction sets after the primal deletions in the augmented graph. Deleting an inactive nonbridge boundary edge on one side merges its single inner face with that split outer face. Deleting all edges incident to an inactive boundary vertex merges every incident inner face with its chosen split outer face, because the contracted dual edges run around the complete vertex-face boundary; this remains true with repeated appearances of the *same* outer side. All deleted edges, other than harmless loops, have both of their dual endpoints in one side's declared contraction set. No third contraction component is created, since every deleted primal edge either is an inactive boundary arc or touches an inactive boundary vertex. Such additional deleted edges may be internal in the embedding (e.g. chords), but their dual endpoints are both incident to the same removed boundary vertex. If the two declared sets of inner faces overlap then the split outer faces merge. Otherwise there are two disjoint contraction components, each consisting of its outside face and its declared incident inner faces; all other inner faces remain individual dual vertices.

If the two outer faces merge, a common inner face lies in both declared unions, so it is simultaneously in \(S_R\) and \(T_L\). (A direct merging through a separating deleted primal bridge was already rejected by the tree gate, and a deleted vertex with both outside face incidences was also rejected.) The zero-length inner-dual path certifies the equivalence in this case.

Otherwise, take a simple directed return path from \(R\) to \(L\) in the contracted dual without the artificial arc \(a^*\). By Lemma 2, ignore bridge arcs. Its first step can leave \(R\) either via an original boundary edge with \(R\to f\) orientation, or via an original inner-dual arc leaving a face merged into \(R\). The first case supplies \(f\in S_R\) through its source-role boundary token; the second supplies its merged inner face through a deletion token. Similarly the last step either uses an original boundary arc \(g\to L\) or enters a face merged into \(L\) through an inner-dual arc. This gives \(g\in T_L\). All intermediate dual vertices away from \(R,L\) are single original inner faces, so lifting the intermediate arcs yields a path from \(f\) to \(g\) in the static inner dual. A path of two boundary arcs via one face corresponds to \(f=g\).

Conversely, take a static \(D\) path from a face in \(S_R\) to one in \(T_L\). Each static original inner-dual arc either remains in the contracted dual or becomes a contracted loop, giving a walk after contraction; hence traversability never fails when using the static arcs in this direction. For the start face, its enabled source token either supplies a boundary arc from \(R\) or identifies the start face with \(R\) by a deletion. The target token similarly reaches or identifies with \(L\). Thus there is a directed walk \(R\to L\) in the actual contracted dual, and hence the obstruction. This argument also covers a boundary edge token whose physical arc was removed due to an inactive endpoint but whose own arc-status bit says active: its original directed incidence is simply contracted and the resulting step is still sound; completeness already sees that face through the enabled vertex deletion token.

By definition of the token relation, the obstruction can now be written as
\[
 \exists p\in\overline I,\ q\in I:
 \quad \sigma(p)=1,\quad \theta(q)=1,\quad [p\to q].
 \tag{3}
\]
The two tokens are always distinct because their query sides are disjoint. The query answer is **no** precisely if (3) holds, following (1). Thus we have reduced the online graph problem to a fixed directed relation on a cyclic token order, with independent Boolean source and target flags, and queries asking whether a specified interval cut has any enabled directed relation edge in the required orientation.

## 4. Shape of cross relations on the cofacial token order

Fix two disjoint contiguous token intervals \(A,B\) and write their elements in the chosen cyclic order, starting with \(A\) then \(B\). If \(i<i'\) are source positions in \(A\) and \(j<j'\) are target positions in \(B\), the endpoints of the paths for \((i,j)\) and \((i',j')\) alternate on the simple auxiliary cycle. When both relations hold, choose two witnessing directed paths with no internal token and no dummy arcs. These paths must intersect at an inner vertex by planar topology. Swapping suffixes at an intersection gives both other relations. Consequently
\[
 R(i,j)=R(i',j')=1\ \Longrightarrow\
 R(i,j')=R(i',j)=1.
 \tag{4}
\]

Drop all empty rows and all empty columns of the cross matrix (emptiness here refers to the static relation, independent of flags). The remaining 1-entries in each row form a consecutive interval \([L_i,H_i]\) in the retained columns. To prove this, let \(j\) be a retained column strictly between the first and last 1 of row \(i\), and let row \(h\) witness that \(j\) is not an empty column. If \(h<i\), use (4) on \((h,j)\) and \((i,H_i)\); if \(h>i\), use it on \((i,L_i)\) and \((h,j)\). Either implies \(R(i,j)=1\); the case \(h=i\) is immediate.

Moreover, both sequences \(L_i\) and \(H_i\) are nonincreasing in row order. For \(i<i'\), if \(L_i<L_{i'}\), (4) applied to the first 1's implies \(R(i',L_i)=1\), a contradiction. If \(H_i<H_{i'}\), apply (4) to the last 1's to contradict \(H_i\). The neighboring rows of a retained column \(j\) therefore form an interval as well, given by intersecting the suffix condition \(L_i\le j\) with the prefix condition \(H_i\ge j\). These intervals can be constructed by binary searching the two monotone sequences.

The reasoning is the same for \(B\to A\), starting the cyclic order with \(B\).

## 5. Near-linear construction of the interval matrices

Build a balanced binary segment tree over the \(K=O(N)\) tokens in an arbitrary fixed linearization of their cyclic order. Each internal node has consecutive left and right child intervals. It stores the two oriented cross matrices between its children, represented by the retained row/column indices and their interval endpoints. The total size of these compressed representations is \(O(K\log(K+2))\).

We must find these intervals without materializing the dense Boolean matrices. Use one deterministic static multiple-source shortest-path data structure for the fixed augmented graph of Section 2, on the common token-cycle face. It provides distance queries between any two distinct tokens in \(O(\log(N+2))\) time after \(\widetilde O(N)\) preprocessing.

For one oriented cross pair, let \(d(i,j)\) be the finite augmented distance matrix. When endpoints alternate, two shortest paths intersect, and swapping directed path suffixes gives
\[
 d(i,j')+d(i',j)\le d(i,j)+d(i',j').
\]
The shortest paths can use auxiliary arcs; they remain embedded in the same plane graph and the alternating-boundary intersection argument still applies. Thus reversing column order produces a standard finite Monge matrix. The transpose is also Monge. SMAWK obtains a row-minimum witness for every row and a column minimum for every column with \(O(|A|+|B|)\) distance-value queries. Use (2) to discard every row or column whose minimum is greater than one. There is no infinity/tie ambiguity because we deliberately made all token distances finite. A surviving row's minimum equals one and its supplied witness is a 1-entry in a retained column.

By Section 4, within the retained column list all relation entries of the row are a contiguous interval. Binary search to the left and right of the minimum witness, using (2) for each distance comparison, to find its exact endpoints. This takes \(O(\log(K+2))\) distance queries per retained row. Compute neighboring row intervals for all retained columns as stated above. Across a segment-tree level, the sum of all child interval sizes is \(K\), and there are logarithmically many levels. Thus the interval-matrix construction takes \(O(K\log^2(K+2)\log(N+2))=\widetilde O(N)\) time.

The finite dummy lengths are only a terminal-avoidance encoding and a tool for matrix search. Their distances never enter a dynamic query except through the precomputed Boolean relation.

## 6. One dynamically flagged interval matrix

Consider one cross matrix with nonempty static rows and columns retained. Each row has static neighbor interval \([L_i,H_i]\); each column has static neighbor interval in row indices too. Both row endpoints are nonincreasing.

Maintain two standard structures:

- A segment tree over rows. For every row \(i\), maintain the integer
  \[
  C_i=\#\{\text{target-enabled columns in }[L_i,H_i]\}.
  \]
  Treat \(i\)'s score as \(C_i\) if its source flag is enabled and \(-\infty\) otherwise. The structure supports range addition of \(1\) or \(-1\) to the raw counts \(C_i\), toggling a single source flag, and querying the maximum score on a row interval. It can also keep the number of source-enabled rows in a range. The lazy tags update raw counts even for inactive rows, so a later activation uses the correct count. These are standard segment-tree operations, each logarithmic time.
- A balanced search structure or segment tree of target-enabled column indices, supporting toggle and finding the smallest/largest enabled column in any column interval in logarithmic time.

A target toggle changes \(C_i\) by a uniform increment on exactly the contiguous neighboring row interval of that column. A source toggle only changes one row score/flag. Thus each update to this cross matrix costs logarithmic time.

**Rectangle predicate.** Given any contiguous row interval \(U\) and contiguous column interval \(W\), determine if it contains an entry \(R(i,j)=1\) with both endpoint flags enabled. The input intervals may be specified in original uncompressed token coordinates; map them to the retained row/column lists by binary search.

Find the smallest target-enabled column \(p\) and largest such column \(q\) in \(W\). If none, return false. First test whether any source-enabled row of \(U\) belongs to the neighbor-row interval of \(p\), or to that of \(q\), using a range enabled count. If either test succeeds, return true. If neither succeeds, any source-enabled row in \(U\) whose interval still hits a target-enabled column of \(W\) must have its whole interval strictly inside \((p,q)\): an interval containing neither extreme but meeting some other enabled column between them cannot extend beyond either extreme. Conversely every row interval entirely in \((p,q)\) is inside \(W\). The row indices with \(L_i>p\) and \(H_i<q\) form a contiguous interval (the intersection of prefix and suffix conditions, because the endpoints are nonincreasing). Find it by binary searches, intersect with \(U\), and ask if its maximum active score is positive. This last condition is exactly existence of a hit. The case \(p=q\) automatically has an empty strict-interior interval. Thus a rectangle predicate costs \(O(\log(K+2))\) time.

This data structure neither enumerates all 1-entries nor updates the flags of all neighbors of a toggled column.

## 7. Global updates and cut queries

Each token has one source flag and one target flag. In the dyadic segment tree, a token belongs to one child at each ancestor, so its source flag is represented as a row in one of that ancestor's cross matrices, and its target flag as a column in the other. Empty static rows/columns need no stored record. When a primal vertex toggles, flip its single deletion token's two flags and its block-cut mark. When a nonbridge boundary arc toggles, change its token's role flags to the stipulated active or inactive pair; when a bridge arc toggles, update only the bridge gate. To install a token flag change, perform the corresponding logarithmic cross-matrix operations at its at most \(O(\log(K+2))\) ancestors. This gives \(O(\log^2(N+2))\) worst-case update time, independent of the degree or repeated boundary occurrences of a toggled vertex.

For a cut query from complement \(\overline I\) to cyclic interval \(I\), consider the least common ancestor in the dyadic tree of any candidate pair \(p\in\overline I,q\in I\). The two token leaves lie in opposite children of that ancestor, and the ancestor's linear interval must contain at least one of the at most two cut positions between the two cyclic sides. Therefore every possible such LCA is on one of at most two paths of logarithmic length adjacent to those cut positions. Enumerate these \(O(\log(K+2))\) internal nodes. At each node examine the two oriented cross matrices. Intersect the source child with \(\overline I\) and the target child with \(I\); each intersection is a union of at most two ordinary intervals, giving at most four rectangle predicates per orientation. Section 6 decides every predicate logarithmically. At least one succeeds if and only if (3) holds, because every ordered pair of distinct token leaves belongs to exactly one oriented cross matrix at its LCA.

A physical reachability query first handles inactive/equal endpoints, then uses the two tree gates, and finally evaluates this cut query (returning no if the obstruction exists). Its total worst-case time is \(O(\log^2(N+2))\).

Preprocessing includes the block-cut tree, planar dual and token embedding, one static MSSP, compressed Monge matrices, and segment tree initialization from current flags. Their total time and space are \(\widetilde O(N)\). No arbitrary-precision real arithmetic is involved (the auxiliary lengths are 0,1,3 and all count fields fit logarithmically many bits). This completes the theorem.

## 8. Scope, useful special cases, and limitations

- Directed graphs can have cycles, disconnected active subgraphs, multiple cofacial occurrences and arbitrarily many changes. The original *host* remains fixed. This is deterministic and online.
- The theorem includes static preprocessing of a *large* planar interior network, with all subsequent dynamic actions occurring at its common face. A vertex activation/deactivation can affect arbitrarily many interior incident arcs; the token abstracts the contraction of those arcs in the dual.
- Boundary-edge updates mean embedded edges having the common face as one incident face. It is not enough that an edge's endpoints are cofacial: a chord with both endpoints on the boundary may have two inner faces. Toggling an interior chord independently does not fit the single-token dual contraction argument. A chord may nevertheless disappear as part of a cofacial vertex's deactivation, which is fully supported.
- Query endpoints must lie in the designated face of the fixed embedding. Arbitrary interior queries need a different dual construction; adding their artificial arc may require crossing primal edges. No extension to them is asserted.
- The earlier cofacial dual-VC bound is a separate structural observation; this online result is much stronger for the stated query/update model and does not use VC. The general planar offline arbitrary-vertex updates theorem (28) still applies with unrestricted query endpoints and unrestricted *host-edge* toggles.
- A small executable check of the dual role/cut equivalence on randomly oriented planar grids ran 7,000 trials over grids of sizes \(2\times2\), \(3\times3\), \(4\times5\), with random boundary vertex and arc activity, comparing ordinary directed BFS with the inner-dual obstruction. All matched. This is a sanity check of orientation and contractions, not part of the proof.
