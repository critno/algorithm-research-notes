# Extensions of all-pairs score mincut oracle

Use ALL-PAIRS-SCORE-MINCUT-ORACLE.md:
x_v=w_v+1, h(z)=z²+Σ_v min(0,x_v−2z).
λ(s,t)=min(d_s,d_t,min_{z=0..n}[h(z)+dist(2z,[a,b])]), a=min(x_s,x_t), b=max(x_s,x_t).
When degree term wins, singleton gives a cut. Otherwise minimizing z gives actual cut selecting x_v<2z with lower-score terminal forced selected, upper-score terminal forced omitted. For strict nontrivial λ<min terminal degrees, every minimizing tangent assignment attains actual λ and |S|=z, since surrogate inversion slack and tangent square slack are nonnegative. Hence no FREE vertex can have score x_v=2z: toggling it leaves tangent unchanged but changes cardinality, yielding actual cut strictly below λ. Forced terminals exempt.

## 1. Genuine Gomory–Hu fundamental-cut tree in O(n log n)

Use standard Gusfield 1990 algorithm (D. Gusfield, Very simple methods for all pairs network flow analysis, SIAM J. Comput. 19(1), DOI10.1137/0219009), variant re-hanging ALL current children of target lying on source side, not merely unprocessed vertices. Its correctness is for arbitrary mincut oracle in original graph, yielding actual fundamental minimum-cut partitions; see also Network Flow Algorithms, Algorithm 3.8, or formal Cslib theorem for arbitrary symmetric submodular f, https://www.cslib.io/cslib-frontier/CslibFrontier/Algorithms/Lean/GomoryHu/Gusfield.html. We accelerate implementation, not change rewiring.

Fix root r; initially every nonroot has parent r. Process each nonroot source s once in any fixed order. Let t=p(s), compute minimum s–t cut X containing s and not t, value λ. For every current child v of t other than s with v∈X, set p(v)=s; preserve its edge value if already assigned (unprocessed values overwritten on processing). Set new value for s to λ. If t≠r and old p(t)∈X, set p(s)=p(t), p(t)=s, transfer former value of t onto s and assign λ onto t. Otherwise keep p(s)=t. This is Gusfield's exact operations.

Store every parent's children in independent balanced BST keyed by (x_v,v-ID), unique. Deterministic AVL (or equivalent split/join), stable node handles, parent pointers, root owner tags. To read p(v), ascend its BST parent pointers to root owner, O(log n). Reassigning a whole split subtree needs only change root owner. Total n child records. Point delete/insert O(log n), ordered split O(log n) by standard height-aware join recursion. Labels indexed by child, so lazy parent reassignment preserves labels of processed children.

At iteration s:
1. Find t via root owner, remove s from t child set.
2. Oracle returns compact X in O(1): singleton, complement singleton, or score threshold with s/t forced. Among other children of t the forced exceptions s,t are absent, so moved set is exactly score prefix/suffix or whole/empty. Split once, assign moved root owner s, retain rest owner t. Group s was empty before iteration: no vertex assigned an unprocessed parent by previous iterations, only current processed source becomes parent; all previous swap targets and their parents already processed/root.
3. Read old p(t) if t≠r, test membership in compact X in O(1). If swap, delete t from old parent's group, insert s there, insert t into s group; update labels. Else insert s back under t with new label.
All children including previously processed ones reparented lazily, standard theorem applies. O(n log n) worst-case, O(n) space after counts. This is a TRUE fundamental-cut Gomory–Hu tree, unlike simpler score-path bottleneck VALUE tree.

## 2. Compatible dynamic relation updates: O(log n)

Fixed vertex universe n. A single strict ordered relation u<v inserted/deleted, promised to preserve transitivity, antisymmetry and unchanged orientations. Insertion changes d_u,d_v by −1, x_u by −1, x_v by +1; deletion reverses. Includes adjacent swap on either line of permutation representation. Does not solve general dynamic orientation/transitive closure or bulk vertex relocation.

Maintain lazy segment tree z=0..n with leaf h(z), aggregate min plus min/max argmin indices for h(z), h(z)−2z, h(z)+2z. Changing integer score x→x+1 increases min(0,x−2z) by1 iff 2z≥x+1, suffix add +1 from ceil((x+1)/2). x→x−1 decreases by1 iff 2z≥x, suffix add −1 from ceil(x/2). Two endpoint changes, two suffix additions O(log n). Degrees individually O(1) update.

For pair interval a≤b, query min degrees and three range minima:
a+min_{2z<a}(h−2z),
min_{a≤2z≤b} h,
−b+min_{2z>b}(h+2z).
Ignore empty ranges. O(log n), minimizing z gives compact exact cut witness (expand O(n)). O(n) space.

## 3. One-shot arbitrary edge sensitivity in strict nontrivial-pair regime

Fix queried s,t with λ<min(d_s,d_t). Hypothetical independent insertion of absent unit edge uv or unit parallel capacity, or deletion of existing unit edge uv: new λ changes by at most1. Exact O(1) static/O(log n) dynamic sensitivity decisions, even if hypothetical edit leaves class. Do not apply to λ=min endpoint degree without further proof.

### 3.1. Orientations and ideal extrema

For ANY minimum s–t cut, main structural proof supplies anchor orientation and valid downset(source),upset(sink) hard pins. If x_s<x_t, it MUST orient s as source of ideal representative: otherwise ideal with t selected,s omitted has surrogate λ, but reversed tangent penalty exceeds sorted orientation by constant x_t−x_s>0 at every z, yielding separating cut below λ. Symmetric when x_t<x_s. When scores equal, either allowed.

For mincut binary x=1_S in its valid anchor orientation, apply finite isotonic projection lemma with monotone hard-pin unary as in main note. Result y minimizes same convex energy (coarea proves equality; every threshold away from finitely many values is minimum pinned cut). Each coordinate level of y equals average x on that level: perturb entire level by sufficiently small ±ε preserving antitonicity (non-tight gaps positive), projection variational inequality forces sum residual zero there. Therefore {y=1}⊆S and {y>0}⊇S. Pins respected by all optimal thresholds, so both are nonempty proper ideal mincuts.

Consequently when scores unequal, inclusion-minimal and maximal s-side mincuts themselves ideals in sorted orientation (complement if s has higher score). All ideal pair minimum cuts correspond exactly to minimizing tangent z and forced threshold set, nested in z. Smallest/largest minimizing z give min/max ideal side. For equal scores, each mincut's anchor orientation yields containing/contained extrema in that orientation (complement swaps extrema). Forced-source membership is intersection of the two orientations' minimal s-sides; forced-sink membership complement of union of maximal s-sides. Each is constant-time membership test by threshold and forced terminals. Min/max minimizing z via three range-min expressions and tied extreme argmins. Static O(1) RMQ on h,h±2z (all linear space/preprocessing).

### 3.2. Insertion

Unit insertion raises λ iff every old minimum cut crosses u,v: otherwise λ survives, and if all cross, every other cut has integer capacity≥λ+1. By mincut lattice (union/intersection of min s–t shores are mincuts by submodularity), every mincut crosses u,v iff they are fixed on opposite sides in all mincuts. If both crossing orientations occur, union puts both selected and intersection both omitted. If not fixed opposite, some min keeps them together. Use forced membership from extrema. O(1) static or O(log n) dynamic.

### 3.3. Deletion

Unit deletion lowers λ iff some old mincut crosses existing edge uv. For any mincut x crossing original edge uv, in valid anchor orientation consider projection y. We have E(x)≥E(y)+G·(x−y)≥E(y), both energies optimal/equal. Convex Bregman slack sum over edges is nonnegative, hence each edge slack zero. In detail edge slack for differences dx=x_i−x_j,dy=y_i−y_j is |dx|−|dy|−sign(dy)(dx−dy), sign(0)=0; unary linear slack zero. If x_u−x_v=±1 but y_u=y_v, slack1, impossible; opposite signs likewise impossible. Thus y_u≠y_v and some ideal threshold mincut crosses uv. Applies even to low-degree u,v and original nonideal mincut. Therefore suffice to check an optimal tangent z crossing uv in either valid orientation.

For each orientation unforced v selected iff x_v<2z, forced pair terminals fixed. If neither perturbation endpoint forced, crossings precisely min(x_u,x_v)<2z≤max(x_u,x_v), integer interval (empty if tied). If one forced, opposite membership of other determines prefix/suffix z interval; if both forced, all/none. Restrict pair's three range-min expressions to candidate z interval; min=λ iff an optimal z exists there. Both equal-score terminal orientations tested. O(1) static / O(log n) dynamic.

## 4. Rank-space equivalence to offline planar dominance counting

For permutation supplied as distinct rank pairs (i,π_i), x_i=i+π_i−1, d_i=i+π_i−2−2p_i, p_i=# earlier smaller values. All individual offline dominance counts p_i give oracle in linear extra time.
Conversely add universal vertex r (rank point left of all x, above all y, incomparable in poset to every original point). Any v-r mincut equals augmented degree d'_v: cut S containing v not r has d_T(v) original crossings plus |S|−1 distinct r→other selected edges, totaling≥d'_v. Singleton proves equality. Thus n oracle queries recover d_v=d'_v−1 and p_i. Extra work linear.
For offline red-blue dominance counts in integer rank space, compute individual predecessors of combined red points and blue query points with tie-consistent distinct rank order implementing strict/weak inequalities; subtract blue-only predecessor counts from separate instance (same relative tie order). Both permutation individual-count instances, linear rank preparation by bounded-universe radix/counting sort. Thus oracle preprocessing plus linear queries interreducible with offline planar dominance counting up to linear overhead. No superlinear unconditional lower bound claimed. Arbitrary real coordinates incur sorting as usual.
Chan–Pătraşcu SODA10 primary https://people.csail.mit.edu/mip/papers/invs/paper.pdf establishes O(n√log n) word-RAM offline dominance counting. Recent Hexagon https://hexagonmath.org/pdf/2612.06590v1 reports packed Walsh O(n√log n/(loglog n)^{1/4}) including individual planar range counting; verify exact theorem/model before substituting newer headline. Our O(n) post-count result robust.

## 5. Literature screen

Searches for local/all-pairs edge connectivity in cocomparability and permutation graphs did not find ideal-or-singleton characterization or score distance-transform formula. Beware permutation graph sometimes generalized prism (two copies connected by matching), e.g. Goddard–Raines–Slater 2003, Jami–Szigeti: unrelated to inversion graphs. Chandran–Ram, On the Number of Minimum Cuts in a Graph, SIAM J. Discrete Math. 2004 DOI10.1137/S0895480103427138 includes cocomparability via chordality bound on number of GLOBAL mincuts, not local value algorithm. No verified priority claim. General deterministic almost-linear-in-explicit-edges GH algorithms (arXiv:2507.20354) do not give nearlinear in implicit dense permutation input; special representation gives improvement.

### Connectivity qualification for Section 3

The anchor/ideal extrema sensitivity proof assumes connected underlying graph of the pair; λ=0 between disconnected components requires separate handling. Static preprocessing can build the same score oracle separately per connected component in total O(n) after counts: components totally ordered, local predecessor/successor counts subtract numbers of earlier/later external vertices; degrees unchanged. If s,t in same component, apply strict-pair tests in that component; any vertex outside is freely assignable, deletion of edge outside cannot affect their connectivity, and a single insertion involving an exterior component cannot raise inside λ (choose entire exterior component on suitable side). If s,t in distinct components, λ=0; deletion never lowers, insertion raises to1 iff it directly joins precisely those two components. For dynamic compatible relation updates, the sensitivity assertions are for connected graph throughout (unless separately maintaining such component data); the dynamic VALUE oracle itself is valid disconnected. Random testing exposed precisely this unrelated-component forced-membership issue, corrected here.
