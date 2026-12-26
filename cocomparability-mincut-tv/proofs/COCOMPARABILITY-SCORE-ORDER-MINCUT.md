# A score-order characterization of global minimum cuts in cocomparability graphs

This note supersedes the unnecessary affine-hull sweep in PERMUTATION-GRAPH-RECTANGLE-MINCUT.md. The result applies to all posets, and yields a much simpler implicit permutation graph algorithm.

## Theorem
Let P be a finite poset of n>=2 elements, G its undirected simple incomparability graph, and d(v) the degree in G. Write p(v)=#{u:u<v}, q(v)=#{u:v<u}. Give each vertex the integer score

  w(v)=d(v)+2p(v)=n-1+p(v)-q(v).

Let v_1,...,v_n be any ordering of vertices by increasing score. Then

  λ(G)=min(min_v d(v), min_{1<=r<n} (Σ_{i=1}^r w(v_i)-r(r-1))).

Each term is a genuine cut capacity (the former singleton, the latter prefix). In particular one may find a global minimum cut knowing only degree and precursor/successor counts, not the adjacency list of G. If the transitive orientation of the complement is supplied, the counts and bucket sorting take O(n+|E(complement)|) time and O(n) auxiliary storage, using d=n-1-p-q. A poset whose predecessor/successor counts are given directly needs only O(n) additional work.

## Proof of the structural downset claim
Suppose G is connected. A global minimum cut of value L<δ=min d has connected nonempty sides S,T: if one side splits into several graph components, their cuts are disjoint and sum to L, contradicting minimality in a connected graph. Also |S|,|T|>=δ+1 since for 1<=t<=δ, a t-element side satisfies L>=t(δ-t+1)>=δ. At most L vertices of either side meet crossing edges. Thus each contains a vertex with no crossing edge, say s0,t0.

If a vertex z is comparable to every vertex of a set A with connected incomparability graph, then all elements of A are above z or all below z. Along an incomparability edge the direction cannot switch by transitivity, hence along every connecting path it is constant. Since s0,t0 have no crossing edges, after exchanging sides assume s0<t for every t in T and s<t0 for every s in S (the direction is consistent on s0,t0).

Assume there are w in T and v in S with w<v. Each T-neighbor z of w must have at least one S-neighbor. Otherwise z is comparable with all S, hence either z<s0<w or z>v>w, both contradicting its incomparability with w. Charge a crossing edge with T endpoint z to each such T-neighbor, and separately all crossing edges incident to w. They are distinct by their T endpoints, so L>=d(w)>=δ, contradiction. Therefore no T vertex precedes an S vertex, i.e. S is a downset.

If G is disconnected, its connected incomparability components are pairwise totally ordered, because every vertex of one component is comparable to every vertex of the other and comparability direction is constant along their internal paths. Thus the first component is a nonempty proper downset and has cut 0. This handles the disconnected case without special computation.

## Score formula and optimal fixed-cardinality ideal
If S is a poset downset of r elements, every ordered predecessor of v in S lies in S. Every unordered pair inside S is either a comparable pair or an incomparable edge. Hence

  2|E_G(S)|=r(r-1)-2Σ_{v∈S}p(v),
  |cut(S)|=Σ_{v∈S}d(v)-2|E_G(S)|
           =Σ_{v∈S}w(v)-r(r-1).

Crucially if u<v in the poset then p(v)>=p(u)+1 and q(u)>=q(v)+1. Therefore w(v)>=w(u)+2. A score prefix is automatically a downset regardless of tie-breaking. Among all r-element sets its score sum is minimal, so among all r-element downsets its cut is minimal. Use the structural claim to cover any mincut of value below δ, with singletons covering the remaining case. In the disconnected case replace a zero-cut downset by the equally small score prefix (its capacity cannot be negative). This proves the exact formula and yields a minimizing partition.

## Corollaries for implicit geometric inputs
For a permutation graph represented by coordinate ranks x_v,y_v in [1,n], adjacency is inversion. Here p(v)=#{u:x_u<x_v,y_u<y_v}, d(v)=x_v+y_v-2-2p(v), so w(v)=x_v+y_v-2. All scores are obtained immediately and bounded by 2n-2; count/bucket sort and prefix evaluation take O(n). Only the minimum degree needs inversion counts, achievable in O(n log n) time, O(n) memory by a Fenwick tree. No quadratic graph representation or dynamic convex hull is needed.

If all n points are given in a d-dimensional product order with distinct coordinate ranks, predecessor and successor counts are offline orthogonal dominance counts. For fixed d, range trees give O(n log^{d-1}n) arithmetic/comparison time and standard polylogarithmic space; the score formula adds O(n). Ties in coordinates are allowed in the poset definition once actual order is fixed, and the score still strictly increases along strict comparable pairs. Exact geometric equality corresponds to whichever poset convention is specified.

## Important limitations
This is a unit-edge-capacity global mincut, not arbitrary weighted edges or local s-t edge connectivity. E.g. y permutation [7,1,5,0,8,3,6,9,4,2] (x coordinates zero-based), terminals 0 and 9: unique min s-side {0,1,3} of cut 6, whereas terminal singleton cuts and all separating southwest rectangles have capacity >=7. Hence replacing local mincuts by score prefixes is false. The counterexample is compatible with the global theorem.

The proof also shows why simple coordinate prefixes fail, see the previous 10-point example; use rank-sum score instead. The original rectangle formula remains valid but unnecessary for computing the global optimum.

## Literature status
This is a new derivation, not a verified priority claim. Work on separator orders in interval/cocomparability/AT-free graphs supports the comparability-direction lemma, while the score ordering and cut minimization are derived directly above. Restricted edge-connectivity literature should not be conflated with this exact unrestricted global cut.
