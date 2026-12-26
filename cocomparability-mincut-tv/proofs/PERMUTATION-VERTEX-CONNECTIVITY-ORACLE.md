# Exact local vertex connectivity of permutation graphs via core-sparse Monge queries

## Result

Given a permutation graph on n vertices in diagram form (distinct ranks x_v,y_v∈[1,n], edge iff coordinate orders disagree), preprocess in O(n log² n) time and space to answer maximum number of internally vertex-disjoint paths for ANY distinct pair, adjacent included, in O(log² n) time. Return compact separator witness in same query time: for nonadjacent, min vertex separator; for adjacent, min separator in graph with direct edge removed (number paths is 1+its cardinality). Extend to arbitrary nonnegative real vertex costs, reporting min weight vertex separator (for adjacent, in graph minus direct edge). Unit-cost path-count interpretation only. Weighted comparison/arithmetic complexity independent of magnitudes.
This is separate from edge connectivity score oracle. Classic nonadjacent minimal separators in permutation diagram are scanlines (Bodlaender–Kloks–Kratsch, Treewidth and Pathwidth of Permutation Graphs, 1992 report Lemma 3.1, https://pure.tue.nl/ws/files/4297898/390171.pdf); our nonadjacent characterization is that classical fact with direct proof; new algorithmic use of sparse Monge, adjacent extension and query structures require separate novelty screen.

Define positive or zero vertex cost a_v (unit default), total M, X(i)=Σ_{x_v≤i}a_v, Y(j)=Σ_{y_v≤j}a_v,
 F(i,j)=Σ_{x_v≤i,y_v≤j}a_v,  D(i,j)=X(i)+Y(j)−2F(i,j), 0≤i,j≤n.
D is Monge (minimum convention), mixed difference at cell (i−1,j−1) is −2a_v when (x_v,y_v)=(i,j), otherwise0. Its core (nonzero mixed differences) size≤n. D is the total weight of vertices NW or SE of thresholds, i.e. those crossed by diagram scanline.

## 1. Nonadjacent terminals

Orient s<t coordinatewise: x_s<x_t, y_s<y_t. Exact min separator weight:
 min_{x_s≤i<x_t, y_s≤j<y_t} D(i,j).
Proof: threshold scanline gives valid separator, retaining southwest vertices containing s and northeast containing t; all SW<N E coordinatewise so no cross graph edges. Conversely remove optimum separator. Incomparability-connected components are totally ordered by poset comparison (uniformity along incomparability paths). Choose gap between components containing s,t, put all earlier in A, later B; all A<B. Set i=max x_A, j=max y_A. Then s coordinates ≤i,j and t coordinates >i,j. Every A is southwest, every B northeast, so corresponding scanline separator subset of removed vertices. Nonnegative costs give equality. Compact witness thresholds i,j.

## 2. Adjacent terminals (new structure)

Let x_s<x_t and y_s>y_t. Delete edge st, denote graph G'. In unit setting any internally vertex-disjoint path family can include direct st in addition to those in G', exactly +1. Thus solve separator of s,t in G' excluding terminals. Weighted variant solves this separator without +1 interpretation.

Any cut with singleton terminal component has cost≥total costs of its original neighbors except other terminal; these two degree-type candidates valid (remove those neighbors). Otherwise optimal separator Z leaves connected terminal components A0,B0 each of size≥2 in G'. All cross pairs between A0,B0 are comparable in original permutation poset except st. For nonterminal u∈A0, it compares to all B0; comparison direction uniform along connected incomparability paths in B0. Analogous for nonterminal v∈B0 against A0. Choose one nonterminal pair; their direction forces consistency over all A0/B0 cross pairs except st. So either all such pairs A0<B0, or reverse. Other connected components C of G'−Z compare uniformly to A0/B0 and each other (only exceptional nonedge st lies between A0/B0). In orientation A0<B0, cannot have B0<C<A0, since nonterminal pair a<b would be contradicted; hence C below both, above both, or between (one order gap), and can include all these components in a left/right union A,B preserving orientation except st. Thus no loss of remaining vertices.

In A(s) before B(t) orientation, all other A vertices satisfy x<x_t,y<y_t; all other B vertices satisfy x>x_s,y>y_s. Between A_other and B_other choose coordinate thresholds i,j by maxima/minima. Clamp i to [x_s,x_t−1] (moving toward this interval cannot exclude eligible opposite side, and only adds allowable vertices). On y-axis the two terminal requirements reversed: clamp j to [y_t−1,y_s]; within this band A eligibility y<y_t and B eligibility y>y_s already stronger. Thus we can maximize retained sets to
 A={s}∪{v:x_v≤i, y_v<y_t},
 B={t}∪{v:x_v>i, y_v>y_s},
 i∈[x_s,x_t−1].
Neither normal set contains s or t. All cross pairs except st comparable, valid in G'. Maximal coverage never worsens cost, so exact candidate
 L_forward=min_i [X(i)+Y(y_s)−a_s−a_t−F(i,y_t−1)−F(i,y_s)].
Equivalent
 L_forward=(Y(y_s)−Y(y_t−1))/2−a_s−a_t + (1/2) min_i[D(i,y_t−1)+D(i,y_s)].
Reverse orientation swap x/y roles (then t has lower x' and s higher) and apply same formula. Take min of both orientation costs and the two weighted-star neighbor candidates. Unit path connectivity =1+that minimum. Recover i and orientation witness; actual separator complement of displayed A∪B. Singleton witness obvious.

## 3. Static nonadjacent submatrix RMQ, explicit construction

Persistent segment tree for each row D(i,·): as i advances, add a_v to ALL columns and subtract 2a_v on suffix j≥y_v. O(n log n) time/space baseline roots, range minimum/argmin and point access O(log n). Also weighted prefix/dominance via same point access or standard range tree.

Build dyadic segment tree over row indices i=0..n. For node I=[l,r], baseline D(l−1,j) (if l=0 instead D(0,j), adjust local offset); local relative row values
 R_I(i,k)=D(i,j)−D(l−1,j), k=# points in row block (l..r) with y≤j.
Depend only on k and i, not j within a local event interval. Boundary l=0 handled by including initial i=0 with no point, so R_I(0,k)=0, all later local differences normal. R_I is core-sparse Monge of size B×(B+1), where B=|I| or smaller event count, with at most B mixed nonzero entries; sorted local y list known.

For each node store relative column minima f_I(k)=min_{i∈I} R_I(i,k). Can compute via merge from children: left child's f relative to same baseline; right child's add offset mass(left)−2 weighted count of left points at/below j; merged min of these two. Merge event lists O(B), constant special case row0. Or compute with local suffix increments and min segment tree O(B log B). For every maximal global j interval on which k constant, precompute absolute column-interval min of baseline D(l−1,j)+f_I(k), using persistent row range minimum O(log n). Total O(B log n) per node. Store each interval minimum and argmin plus linear-time 1D RMQ over list of full intervals. At query rectangle decompose row interval into O(log n) nodes. For each, find first/last local j-event blocks via binary search, handle at most two partial intervals using baseline persistent row range minimum and local f, and middle full blocks by RMQ. O(log n) per node, O(log² n) total. Preproc O(n log² n), storage O(n log n) for this part. Recover argmin j; to recover i minimizing relative R for chosen k, store witness with f_I during merge (choose corresponding child witness) or segment tree min witness. Thus actual thresholds.

Alternative: general Monge submatrix RMQ by Gawrychowski–Mozes–Weimann, arXiv:1502.07663v3 and journal 2020; needs random entry access, which adds dominance query cost. Above simple sparse-event method avoids invoking full structure.

## 4. Static adjacent sum-of-two-columns RMQ via core-sparse minplus multiplication

For each same dyadic row block I and relative Monge R_I, form H_I=R_I^T⊗R_I (min-plus). It has dimensions at most (B+1)², and entry
 H_I(k1,k2)=min_{i∈I}(R_I(i,k1)+R_I(i,k2)).
Its condensed representation computable from the O(B)-size cores and boundaries in O(B log B) time and output core O(B) by Core-Sparse Monge Matrix Multiplication, ESA2025, Thm1.1 and1.2:
 https://drops.dagstuhl.de/storage/00lipics/lipics-vol351-esa2025/html/LIPIcs.ESA.2025.74/LIPIcs.ESA.2025.74.html .
Fact4.1 there gives O(log B) random-entry oracle in O(B log B) prep (allow O(B log B) words if weighted range sums). Theorem4.7 gives smallest minimizing inner index in O(log B), O(B) additional space and same construction time. R_I explicit boundaries computed using row block mass/prefix and local sorted ranks; each mixed nonzero weighted point obvious.

For query min_{i∈[lq,rq]} [D(i,j1)+D(i,j2)], decompose row interval into O(log n) nodes I. At each I, binary-search local ranks k1,k2 of j1,j2. Candidate =H_I(k1,k2)+D(l−1,j1)+D(l−1,j2), baseline row0 convention as above. All entry and baseline queries O(log n); H witness retrieves i. Choose minimum. Thus O(log² n) query, O(n log² n) construction/space over all levels. Build also for transposed diagram (same asymptotic), to support reverse terminal orientation. This uses external core-sparse multiplication theorem; no need materialize any B² dense matrix.

## 5. Witness reporting and scope

Nonadjacent separator NW∪SE of returned thresholds. Adjacent, for orientation above, report all vertices except s,t in middle y band y_t≤y≤y_s, plus y<y_t with x>i, plus y>y_s with x≤i. Other orientation swaps axes. Degree candidate reports all original neighbors of singleton terminal except the opposite endpoint. In either case can list using O(n) scan, or standard 2D orthogonal reporting structure (priority search tree for two-sided/unbounded quadrants, and rank inverse for middle band) in O(log n+output size) after query thresholds. Only internally disjoint path NUMBER/separator certified, not explicit family of paths.

General cocomparability graphs need not admit such easy vertex oracle: bipartite matching H reduces to local vertex connectivity in co-bipartite graph with cliques L+s and R+t and cross edges exactly H between L and R (no s-t, no cross from s/t). Minimum separator equals minimum vertex cover of H, equivalently maximum matching. This is cocomparability (complement bipartite/transitively orientable). The special two-order representation is essential.

Classical separator scanline source above is nonadjacent. No claim prior literature has not obtained equally fast queries; search found numerous scanline/treewidth algorithms but no identical adjacent/core-sparse data structure yet.
