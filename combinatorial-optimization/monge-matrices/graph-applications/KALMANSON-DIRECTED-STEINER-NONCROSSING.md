# Exact directed Steiner arborescences for Kalmanson kernels and tree metrics

## Theorem

Let V be n vertices in a supplied cyclic order, with a symmetric finite real matrix d satisfying both Kalmanson inequalities for every i<j<k<l:
 d_ij+d_kl <= d_ik+d_jl,
 d_il+d_jk <= d_ik+d_jl.
All directed offdiagonal arcs are present, with cost W_uv = a_u+b_v+d_uv, for arbitrary real departure and arrival fees a,b. Arc costs may be signed: the feasible object is a finite rooted directed arborescence on a subset containing root and all required terminals, not an arbitrary directed walk or subgraph with cycles. Given O(1) matrix queries (or explicit d), the optimum and physical tree can be found deterministically in O(n^3) comparison/arithmetic time and O(n^2) space. Every optimum can be replaced without cost increase by one whose edges are geometrically noncrossing in the circular vertex order, preserving its vertex set and all vertex outdegrees.

More generally add any real fee f_v(k) for each selected vertex depending on its actual outdegree k, with +infinity allowed for forbidden degrees. A noncrossing optimum still exists. If all allowed degrees <=B, exact dynamic programming takes O(B^2 n^3) time and O(B^2 n^2) space (use B+1 for B=0). This includes arbitrary selected-vertex prizes and degree constraints, signed costs. If no feasible arborescence return infeasible.

Important subclasses: arbitrary symmetric tree metric (not necessarily a path metric); arbitrary asymmetric directed additive tree distance after absorbing a potential; Euclidean distances among points in convex position. For tree metric one may preprocess constant-time distance queries by LCA in linear space/time. The Kalmanson theorem is distinct from aligned Monge and permits all artificial diagonals arbitrary.

## 1. Noncrossing optimality, preserving all degrees

Draw vertices in circular order; two edges with four distinct endpoints cross exactly when their endpoints alternate. For fixed vertex set and outdegrees, the entire sum of row and column fees is fixed: sum_v outdeg(v)a_v + sum_selected_nonroot b_v. All added f_v are also fixed. Thus it suffices to compare the symmetric d-kernel cost under exchanges preserving vertex set, degrees and root reachability.

Define a strict secondary symmetric Kalmanson matrix
 D_ij = |i-j|(n-|i-j|).
For i<j<k<l write A=j-i,B=k-j,C=l-k. Elementary expansion gives crossed-pair excess over nested pairing 2AC>0, and over separated pairing 2B(n-A-B-C)>0. Since l-i<n, both strict. Among optimal feasible arborescences choose one minimizing sum of D over its edges (finite possibilities).

Suppose distinct directed edges p->q and u->v cross geometrically. Their four endpoints are distinct. Both alternative unordered pairings are noncrossing, and each has d-sum <= original by the two Kalmanson inequalities, and strictly lower D-sum.

Case 1: q and v are incomparable in rooted ancestor order. Swap heads: replace p->q,u->v by p->v,u->q. This preserves the rooted tree: after removing old edges, q and v subtrees are disjoint; both p and u lie outside both (otherwise original edge to one head would imply comparability). Reattaching each subtree from its other parent is acyclic and reaches all vertices. Vertex set, each outdegree and indegrees preserved. The alternative pairing lowers lex (primary,secondary), contradiction.

Case 2: q and v comparable. WLOG q ancestor of v. Because parent of v is u and endpoints distinct, q is a proper ancestor of u on the unique directed path q ... u. The directed rootward-to-leaf path segment under consideration is
 p -> q -> ... -> u -> v.
Replace it by
 p -> u -> ... -> q -> v,
where the middle path is traversed in reverse, replacing each of its arcs by the reversed actual arc. All outside edges unchanged. This rearranges a connected path of distinct vertices into another simple path with the same endpoints, and all attached off-path subtrees keep their parents. Thus resulting graph is an arborescence rooted at same root and every vertex outdegree unchanged (each path nonfinal vertex retains exactly one edge along path, plus its original off-path children). Indegrees unchanged as well. Symmetry means every reversed middle edge has same d-cost and D-cost; row and column fees globally unchanged by degree preservation. The two boundary edges use the other alternative pairing p-u,q-v, with d-sum no larger and D-sum strictly smaller. Contradiction.

Hence no crossing exists. This proof also works for any straight-line symmetric kernel where every geometric crossing strictly satisfies the analogous exchange inequalities, not only circularly ordered points. The circular model is needed for polynomial interval optimization below. No nonnegative edge assumption was used, since exchanges preserve selected vertices and do not discard cycles or negative branches. It also applies to any fixed feasible degree sequence, arbitrary degree fees, and any additional constraints depending solely on selected set and individual degrees. Constraints on specific arc legality or path depth are not preserved and are excluded.

## 2. Why noncrossing becomes projective

Rotate the cyclic order so root is first (vertex 1). Alternating endpoints and Kalmanson conditions depend only on cyclic order, so unchanged. Among selected vertices, the subtree of each vertex occupies a contiguous interval of the rotated order. For root this is automatic. Suppose a nonroot subtree S contains selected a<c, and selected b strictly between them lies outside S. Its internal undirected tree path from a to c must have a consecutive pair x,y straddling b, since b not in path. The pair has endpoints x,y in S. Root 1 is strictly to the left of both (not in S). The undirected b-to-root path stays entirely outside S (outside descendants cannot have a path via the removed subtree edge). It must leave open interval (min(x,y),max(x,y)) without touching either endpoint; its first leaving edge alternates endpoints with x-y, contradiction noncrossing. Therefore projective contiguity holds. Conversely a tree assembled from the boundary-rooted projective interval DP state constructions below is noncrossing and rooted; we need only feasibility and existence.

An interval in the following DP consists of all original ranks between its boundaries, allowing omission of any interior nonrequired vertices. If two consecutive selected subtrees have a gap containing only optional vertices, the gap may be omitted. Required vertices are never omitted. The rotated order leaves d and W queryable at original IDs.

## 3. Cubic projective interval DP with optional omissions

For i<=j, define C_R(i,j) as optimal noncrossing projective tree within [i,j], rooted at i, both i,j selected, all required vertices therein selected. Define C_L(i,j) symmetrically rooted at j. Singleton C_R(i,i)=C_L(i,i)=0. Incomplete I_R(i,j), i<j: tree including directed boundary arc i->j, formed by attaching a left part rooted at j (all its selected vertices <=j) to a right partial tree rooted at i (selected >=i). The parts occupy disjoint intervals [i,k] and [l,j], i<=k<l<=j, with no required vertex in open gap (k,l). Then
 Z(i,j) = min { C_R(i,k)+C_L(l,j) : i<=k<l<=j, no required in (k,l) },
 I_R(i,j)= W_ij+Z(i,j),
 I_L(i,j)= W_ji+Z(i,j).
I_L represents same parts joined by j->i. Their internal root-degree fees, if any, handled in Section 4.

Complete recurrence:
 C_R(i,j)=min_{i<k<=j} [ I_R(i,k)+C_R(k,j) ],
 C_L(i,j)=min_{i<=k<j} [ C_L(i,k)+I_L(k,j) ].
In first recurrence, k is last child of root i in ordered child subtrees, its left part is already in I_R and its right part is C_R(k,j); common vertex k merged. The mirror uses first child of root j. The DP can assemble any projective tree exactly: child subtrees occupy disjoint ordered contiguous blocks of selected vertices, and a child's own children all lie either strictly to its left or strictly to its right because the child's subtree is contiguous and the child's root not in any grandchild subtree. Taking last child of a left-boundary root yields exactly the incomplete + complete split; preceding child blocks form the left partial complete tree; gap between its last selected and child's leftmost selected is optional-only. Conversely each recurrence glues trees with disjoint interior selected ranks (overlap only at stated boundary vertex), adds one directed edge between roots as needed, so produces a rooted feasible tree. Geometric noncrossing follows from ordered subparts and the boundary arc covering its interior; edges on disjoint rank intervals cannot cross. The singleton and empty required cases are explicit.

Compute by increasing interval length. Incomplete Z uses strictly shorter complete intervals; then complete uses already computed incomplete on same/shorter interval and complete of strictly shorter interval (possibly singleton).

Naive four-endpoint split for Z is unnecessary. For each fixed i,j, scan l=i+1,...,j. Maintain min C_R(i,k) over candidate k<l with no required in (k,l). The new candidate k=l-1 is inserted; if l-1 required, all earlier k invalid and reset minimum to this candidate. Otherwise take min with existing. The case l=i+1 begins with k=i. Evaluate min+ C_L(l,j), retain best. This is O(j-i) time. Complete recurrences each O(j-i), total O(n³) time and O(n²) space. Every chosen split/edge stored, backtracking visits disjoint subtrees or two partial trees sharing root; total O(n) selected edges and O(n) recursion records in a final tree, even if optional gap spans many ranks.

Finally min C_R(1,j) over j>=1 with no required vertex after j. All required covered, root selected, optional final suffix may omitted. Empty required set still allows selecting extra vertices if signed costs/selection rewards make them worthwhile; the recurrence searches them and also root-only j=1. No issue if all actual costs nonnegative. Return original physical IDs.

## 4. Degree fees and degree constraints

Use C_R/L(i,j,k) where root's current number of children in this partial tree is k, and its fee f_root is NOT yet paid; all other vertices whose subtrees completed have their fees paid. Singleton has k=0. Incomplete I_R(i,j,k,l) carries current root i degree k including new i->j, and secondary boundary root j current degree l from its left partial subtree. Both endpoint fees unpaid, all other fees paid. Build by replacing Z complete parts with C_R(i,u,k-1)+C_L(v,j,l) over same optional-only gap and adding W_ij; no feasible k=0. Mirror I_L with +1 at right parent and endpoint degree counts recorded in natural endpoint order. For each fixed k,l the same scanning min costs O(j-i).

When gluing I_R(i,kVertex,kParent,lChild) with C_R(kVertex,j,mChild), merge two partial child-root trees (left/right side), pay f_(kVertex)(lChild+mChild), retain parent degree kParent. Allowed total degree bound enforced when paying; partial degree can be limited B because only future addition. Mirror for C_L. To avoid a third degree loop in complete recurrence, precompute for each child root t, right boundary j and possible existing l:
 G_R(t,j,l)=min_m [C_R(t,j,m)+ f_t(l+m)].
Only finite allowed l+m considered. G_L symmetric. These values cost O(B² n²) in total and are available before any larger complete span needing them. Then complete recurrence minimizes over joining child vertex and its carried l, O(B) extra factor per parent-degree state. Total O(B² n³) time and O(B² n²) space, plus G. Pay f_root(k) on final complete and minimize. Backpointers include counts for actual recovery. Prize/vertex selection fee is f_v independent of k; linear row and column cost can be left in each W as before, not double-counted. If fees arbitrary for each k up to n-1, B=n suffices. No degree feasibility test separate needed: DP returns infinity for impossible trees.

## 5. Examples and supplied kernel representations

### Tree metric
Let an arbitrary weighted undirected host tree of nonnegative edge lengths contain all vertices (additional host vertices permitted). Attach a distinct zero-length leaf label at every candidate vertex to define cyclic DFS order of labelled leaves. Every host tree edge partitions labels into two cyclic intervals (one side is a contiguous subtree interval, complement circular contiguous). Tree distance is sum of nonnegative edge lengths times these split metrics. Each circular split metric is Kalmanson: among four in cyclic order, if split has 0,1,3,4 on a side all pairings have equal count of crossing pairs; for 2/2, an alternating split is impossible, crossed pairing crosses twice, both other pairings cross at most twice. Nonnegative sum preserves both inequalities. This proves tree metric theorem for any tree topology. Allow arbitrary directed lengths along each host-tree edge: write common symmetric length as half of sum of both directional lengths (require nonnegative sums), plus potential difference obtained by integrating half the directional difference from a fixed vertex. The directed path distance is symmetric tree metric + potential(v)-potential(u), absorbed into row/column fees. In particular arbitrary nonnegative directional host-tree lengths work.

### Convex Euclidean and more general circular split kernels
For points in convex position, crossing diagonals meet. Triangle inequality for the four legs through intersection gives each noncrossing pair length <= crossing pair total, hence Kalmanson. Any nonnegative weighted sum of circular interval split metrics likewise works, even if splits are not compatible with one tree. A finite supplied symmetric Kalmanson matrix need not be a metric for the DP theorem; no diagonal used.

## Literature scope

Kalmanson matrices are classical in solvable TSP structure and include convex-position Euclidean distances and tree metrics; see the survey "Well-solvable special cases of the traveling salesman problem" (Burkard, Deineko, van Dal, van der Veen, Woeginger, SIAM Review 40(3), 1998), and Kalmanson's original 1975 four-point conditions. The interval DP is in the spirit of standard projective dependency parsing (Eisner), with optional-only gaps and weighted rooted arborescences; it is not a new general parsing primitive. Initial focused literature search did not identify this exact directed Steiner/row-column/degree-fee theorem, but no definitive novelty claim is made. The structural contribution is the two-case degree-preserving noncrossing exchange for BOTH incomparable and comparable edges, enabling arbitrary optional subset and directed vertex-dependent costs. General symmetric costs, nonconvex Euclidean inputs, or only one Kalmanson inequality are not covered.

## Literature clarification (later focused search)

Klinz and Woeginger, The Steiner Tree Problem in Kalmanson Matrices and in Circulant Matrices, JCO 3 (1999), 51-58, DOI 10.1023/A:1009881510868, already proved polynomial dynamic programming for the ordinary undirected Kalmanson Steiner problem. Publisher abstract confirms this; full paper is subscription-restricted in current access, so exact earlier running time/degree-fee extensions have not been checked. Do not claim that ordinary Kalmanson Steiner tractability is new. Moreover for endpoint fees, orientation is immaterial apart from root adjustment: for any undirected tree on selected S oriented from r,
 sum W_uv = sum_edges (a_u+a_v+d_uv) + sum_(v in S)(b_v-a_v) + a_r-b_r.
Hence the directed endpoint-fee problem is precisely an undirected node-weighted Steiner problem with modified Kalmanson edge costs, and fixed selected full arbo is just MST. Our independent exchange proof preserves arbitrary vertex selection and individual degrees (so nonlinear degree-fee extension and explicit interval DP remain useful); compare to the earlier paper before claiming original contribution. The separate nearlinear tree-metric directed Steiner via exact cut saturation, active-demand transport and shifted UFL DP is different from this cubic Kalmanson result and has its own known UFL attribution.
