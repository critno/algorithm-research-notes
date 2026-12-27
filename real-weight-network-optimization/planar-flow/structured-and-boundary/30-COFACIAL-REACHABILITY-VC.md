# Cofacial reachability has dual VC dimension two

## Main structural claim

Let \(G\) be a plane directed graph and \(Y\) a set of vertices incident to one common face. Define the reachability set system
\[
 \mathcal R=\{\operatorname{Reach}_G(v,Y):v\in V(G)\}.
\]
The dual VC dimension of \(\mathcal R\) is at most two. This is tight, whereas the primal VC dimension can equal three. No source/sink assumption on \(Y\) is needed.

This is a strengthening in the cofacial case of the general planar reachability VC bound three in Karczmarz and Włodarczyk, SODA 2027, arXiv:2610.13473v1, Lemma 9. Their low-stabbing order and DAG propagation need the dual dimension for the interval-count exponent. Keeping the primal bound three and using dual bound two yields a modest improvement in the cofacial dynamic setting.

## Proof of the dual bound

Suppose three distinct reachable-target sets \(R_1,R_2,R_3\) are shattered by the dual family. Choose physical representatives \(u_i\) with \(R_i=\operatorname{Reach}_G(u_i,Y)\). Then for every \(S\subseteq\{1,2,3\}\) there is a cofacial witness \(y_S\in Y\) such that precisely the \(u_i\) with \(i\in S\) reach \(y_S\).

For any physical vertex \(v\), label it by
\[
 A(v)=\{i:u_i\leadsto v\}.
\]
Along a directed arc, labels only grow by inclusion. Because singleton witnesses exist, \(u_i\) cannot be reached by another \(u_j\), and \(A(u_i)=\{i\}\). Indeed \(u_j\leadsto u_i\) would imply \(u_j\leadsto y_{\{i\}}\).

For each \(i\), the set of vertices with label exactly \(\{i\}\) is a weakly connected region \(S_i\). To see this, every vertex of the region is reachable from \(u_i\), and its directed path from \(u_i\) has constant label \(\{i\}\): labels cannot grow and later shrink. The region contains both \(u_i\) and the singleton witness.

For each unordered pair \(\{i,j\}\), let \(P_{ij}\) be the weakly connected component of the exact-label \(\{i,j\}\) subgraph containing the pair witness \(y_{\{i,j\}}\). A path from \(u_i\) to this witness starts in label \(\{i\}\); all later labels are either \(\{i\}\) or \(\{i,j\}\), since no other label can precede the final pair label. Its suffix in exact label \(\{i,j\}\) is connected to the witness and lies in \(P_{ij}\). Thus some physical edge joins \(S_i\) to \(P_{ij}\). The same argument gives an edge joining \(S_j\) to \(P_{ij}\). All six regions are disjoint and connected because their labels differ, except that distinct pair components use different pair labels anyway.

Add an artificial vertex \(q\) inside the common face and join it by undirected artificial edges to the seven witnesses for all nonempty labels. Adding a common apex to cofacial vertices is a standard planar augmentation; it introduces no crossing. These artificial edges are used only for the undirected topological argument, and never for original directed reachability.

Contract the six connected regions \(S_i,P_{ij}\) into single vertices (these contractions can be done in the underlying plane graph, preserving a planar embedding). Keep the triple witness \(z=y_{\{1,2,3\}}\) as a separate physical vertex. Parallel edges and loops can be ignored for the following subgraph. The contracted graph contains the six-cycle
\[
 S_1,P_{12},S_2,P_{23},S_3,P_{13},S_1
\]
and \(q\) is adjacent to all six cycle vertices, by the artificial edges to their respective witnesses. Choose one edge for each of these adjacencies. They form the simple wheel with six rim vertices. The wheel has one face bounded by the rim cycle and six triangular faces, each containing \(q\) and two consecutive rim vertices. This is true in any planar embedding of this wheel subgraph.

The artificial edge \(qz\) places the vertex \(z\) in a triangular wheel face, because it cannot cross the wheel and the only faces incident to \(q\) are the triangles. The two real boundary vertices of that face are one singleton and one adjacent pair, for instance \(S_i,P_{ij}\). Their labels both exclude the third source \(u_k\), \(k\notin\{i,j\}\).

But \(u_k\) must reach \(z\). A directed physical path from \(u_k\) to \(z\) maps under the contractions to a walk in the augmented embedded graph, using no artificial edge. Its starting vertex \(S_k\) lies outside the chosen face and is not one of that face's boundary vertices. To reach \(z\) strictly inside the face, the walk must touch some vertex of the boundary triangle. It cannot touch \(q\), which is not physical. It cannot touch \(S_i\) or \(P_{ij}\), because every vertex of these original contracted regions has a label excluding \(k\), so none can be on a path starting at \(u_k\). This is a contradiction. \(\square\)

The argument also applies to disconnected plane graphs and repeated boundary vertices: choose the face containing all witnesses and the standard artificial star in that face. It is immaterial which boundary occurrence is used for an artificial edge.

## Tightness

For dual dimension two, take two source vertices \(a,b\) each with an edge to a common sink \(c\), and one isolated vertex \(d\). All four vertices are cofacial. Take \(Y=\{a,b,c,d\}\); the two source reach sets are shattered by the membership columns corresponding respectively to \(d,a,b,c\).

For primal dimension three, take three sink terminals \(a,b,c\) on the outer face. Put three pair-source vertices \(p_{ab},p_{bc},p_{ca}\) alternating with the sinks around a six-cycle. Orient their edges toward the pair of adjacent sinks. Put a triple-source \(q\) inside the cycle and give it one outgoing edge to each sink; this is planar. Add an isolated vertex for the empty set. The sink vertices realize singleton sets, the pair sources realize every pair, and the triple source realizes the full set, so all eight subsets of \(\{a,b,c\}\) occur.

## Offline cofacial update and query corollary

Suppose the fixed plane host graph has a distinguished face and all event terminals are incident to it. Here event terminals means vertices whose activity may be toggled, endpoints of each toggled edge, and both endpoints of every reachability query. Other vertices may have arbitrary fixed initial activity, including inactive. The common-face property persists after deleting other vertices/arcs and turning small-block terminals into sinks.

Apply the mixed vertex/edge toggle algorithm in 28-OFFLINE-PLANAR-VERTEX-TOGGLES.md. At the start of a small block, the non-exceptional logical graph after removing all temporary outgoing query-terminal copies is faithful to a real planar graph \(P\) with the temporary incoming terminals \(Y^-\) corresponding to physical cofacial sinks. The primal VC dimension of the relevant reach family remains at most three by the cited general planar bound; its dual dimension is now at most two by the theorem above.

In Lemmas 29–31 of Karczmarz–Włodarczyk, the stabbing-order bound depends on the dual dimension, while the number of distinct sets and rebuild count depend on the primal dimension. Separate these parameters in their proof. With \(b=|Y|\), the interval count is \(\widetilde O((b+1)^{1/2})\). The dictionary still contains \(O((b+1)^3)\) distinct sets by the primal bound. Inserting a new set and rebuilding the common order costs \(O((b+1)^3((b+1)+(b+1)^3))=O((b+1)^6)\) via their Theorem 6. At most \(O((b+1)^3)\) rebuilds occur. Thus all-node propagation time on an acyclic graph of size \(M\) becomes
\[
 \widetilde O(M(b+1)^{1/2}+(b+1)^9).
\]
SCC contraction and source-only exception handling from 28 remain unchanged.

The small-block matrix time is therefore \(\widetilde O(t s^{1/2}+s^9)\), for large block size \(t\) and small block size \(s\). Total amortized event time is
\[
 \widetilde O(N/t+t/s^{1/2}+s^8+s^2).
\]
Choose \(t=\lceil N^{17/33}\rceil\) and \(s=\lceil N^{2/33}\rceil\). The first three terms are \(\widetilde O(N^{16/33})\), and the last is smaller. The total deterministic time is
\[
 \widetilde O(N+T N^{16/33}),
\]
with near-linear working space as in the original block accounting.

This is a restricted cofacial theorem; arbitrary interior query endpoints destroy the ground-set cofacial assumption. The prior general-planar exponent \(24/49\) should remain the primary general result. No claim is made that \(16/33\) is optimal for the restricted model. In particular, the geometric structure of all-cofacial reachability may permit more specialized algorithms not using general VC interval maintenance.
