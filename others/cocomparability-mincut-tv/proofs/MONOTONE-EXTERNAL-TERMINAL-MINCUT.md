# Global mincut with a monotone weighted external terminal

## Scope
Let P be a poset on B, |B|=N, whose internal graph G_B is the unit-edge incomparability graph. Add one extra vertex t. Its adjacency capacity to each v∈B is a nonnegative **integer** a_v; zero means no edge. Assume a is order-preserving: u<v implies a_u<=a_v. The graph can be understood as having parallel unit arcs to the external terminal only. This arises by contracting a poset upset (that is, the complement of an ideal) to one vertex; for any u<v in the retained ideal, every external incomparable neighbor of u is also an incomparable neighbor of v. The counts a_v thus encode external edges monotonically.

Given internal predecessor/successor counts and a, one can compute the global exact minimum cut value of the augmented graph in O(N log²N) time and O(N) auxiliary space, using the implicit affine hull sequence described in OPTIMIZED-IMPLICIT-AFFINE-HULL.md. This is a restricted weighted result, not arbitrary weighted cocomparability mincuts or an all-pairs reduction. Weight integrality matters in the structural proof (existence of a vertex incident to no crossing unit of capacity).

## Structure of a cut below its weighted minimum degree
Write d'(v)=d_B(v)+a_v for v∈B, and d'(t)=sum a_v. Let δ'=min d'. If the graph connected, take a minimum cut S,T of value L<δ', oriented so S⊆B (t∈T). The graph induced by S is connected by minimum-cut minimality; S has at least δ'+1 vertices from the same counting inequality t_size(δ'-t_size+1) when t_size<=δ'. The internal graph is simple, and the external weighted edges are all crossing for their selected endpoint, so summing weighted degrees still proves this inequality. Since every positive capacity is integral, at most L vertices of S have any incident crossing edge. Pick s0∈S with no crossing edge incl a(s0)=0.

Every w in T∩B is comparable to s0. Partition T∩B into D={w:w<s0}, U={w:s0<w}. Every D element precedes every U element, so no incomparability edge between D and U. Also a(D)=0 by monotonicity.

Claim: D is a downset of P and D∪S is a downset. It suffices to exclude v<w for v∈S,w∈D, and w<v for w∈U,v∈S. For the latter, take any incomparability neighbor z of w in T∩B. If z had no S neighbor, it would be comparable with all S and uniformly below or above S because G_B[S] connected. The first case gives z<s0<w, the second z>v>w, both contradiction. So each such z has an edge to S; these charged crossing edges are distinct by z, and distinct from all crossing edges incident to w. Moreover a(w)<=a(v), so choose a(w) units of crossing external edge v-t; these are distinct from previously charged internal edges. Total L>=d_B(w)+a(w)=d'(w)>=δ', contradiction. For v<w with w∈D the same argument reverses inequalities for z; a(w)=0, so no external charge required. This proves the claim, as D<U already holds. A cut below δ' thus has S=I\D for downsets D⊆I, with every a(D)=0 and no edges between D and B\I.

Disconnected case: If δ'=0, singleton already zero. Otherwise components of G_B are totally ordered. Components with any positive a all join t; components with none remain separate. Since a order-preserving, any zero-attachment component precedes all components with nonzero attachment. The first disconnected component is a zero-attachment downset; it is a special case D=empty, I=component. (If t itself isolated, δ'=0.) Thus a zero candidate is captured by the same search.

## Surrogate objective and optimization
Define w(v)=d_B(v)+2p(v)=N-1+p(v)-q(v), as in COCOMPARABILITY-SCORE-ORDER-MINCUT.md. For any downset D⊆I with a(D)=0, set S=I\D, p=|D|, r=|S|>=1. The actual cut in augmented graph is

  C(S)=C_B(D)+C_B(I)-2|E_B(D,B\I)| + Σ_{v∈S}a(v).

Here C_B denotes unit cut in G_B; the identity follows by checking the three pair types between D,S,B\I. Consequently C(S) is at most

  H(D,S)=2Σ_D w + Σ_S(w+a) - p(p-1) - (p+r)(p+r-1).

Equality holds for every below-δ' global cut described above (and the disconnected downset candidate). The surrogate suffices: an arbitrary candidate D⊆I gives H>=C(S)>=λ, so to attain the true global value it is enough to find a candidate no larger than H of the structural optimum.

Fix p,r. Ignore ideal constraints temporarily and minimize the linear score sum over disjoint D,S of these sizes subject a(D)=0. D can be taken to be exactly the p lowest w vertices among zero-a vertices. Indeed if D contains a higher-w zero-a vertex x while a lower-w zero-a vertex y lies in S, exchange lowers objective by w_x-w_y; if y lies outside D∪S, exchange lowers it by 2(w_x-w_y). If equal, exchanges preserve objective and allow any fixed tie order. After choosing this D, take S to be r lowest w+a vertices among the remainder. These choices actually obey ideal constraints! The zero-a set is itself an ideal since a monotone, and w strictly increases along comparable pairs, so D is ideal. The score w+a strictly increases along comparable pairs, hence a predecessor of any selected S vertex not in D must also be selected in S. Therefore I=D∪S is ideal. Thus the relaxed linear minimizer is feasible in the surrogate search. In particular every structural optimum yields a surrogate no larger than its cut.

The global mincut value is exactly the minimum of weighted singleton degrees and all these H(p,r), p=0..number zero-a, 1<=r<=N-p. Every candidate gives upper bound actual cut, and one attains global value by structure unless a singleton does (including t).

## Implementation
Sort zero-a vertices by w, all vertices by w+a. Sweep p growing: transfer the next zero-a vertex into D, delete it from remaining sorted multiset and increment Σ_D w. Let its remaining ordered scores be b_1,...,b_{N-p}. Maintain

  F(j)=sum_{i<=j}b_i - j(j-1),   j=1..N-p.

Then H(p,r)=F(r)-2pr+2Σ_D w-2p(p-1). The minimum in r is a support query for the lower hull of points (r,F(r)) with slope parameter -2p. Deleting the score b_k: new F(j)=old F(j) for j<k and old F(j+1)-b_k+2j for j>=k. This is remove gap k, shift suffix coordinate by -1, affine suffix value increase. An order-statistic sequence (or Fenwick frequencies for fixed score order IDs) locates k. Use the implicit affine lower-bridge hull sequence with O(log²N) amortized/worst-case operations and O(N) space. Each iteration one support query and one deletion, so total O(N log²N) time. Sorting arbitrary (possibly large integer) a scores O(N logN), counted comparison/arithmetic operations; bit complexity is not claimed independent of integer encoding. Recover a partition from best p,r and deterministic tie orders; actual cut must equal global λ since H does and actual≤H.

The order-reversed version handles a monotone nonincreasing external terminal symmetrically.

## Unresolved local mincut recursion
After a mincut separates a poset ideal from its upset, contracting the opposite side in the retained ideal yields precisely the monotone terminal model. Hence this theorem may accelerate some subsequent contraction subproblems. It does NOT alone prove a full nearlinear Gomory-Hu tree: low-degree singleton contractions can produce arbitrary external incidence, and multiple terminal contractions need additional invariants. The explicit counterexample to all-pair southwest rectangles in earlier notes rules out a naive global-prefix interpretation.
