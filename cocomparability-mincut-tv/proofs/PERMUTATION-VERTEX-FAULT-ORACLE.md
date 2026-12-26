# Exact local permutation-graph vertex separator after few edge/vertex failures

Build O(n log² n) preprocessing of PERMUTATION-VERTEX-CONNECTIVITY-ORACLE.md once. Given any query s,t and any k failed original edges, f failed vertices (neither terminal failed), exact minimum weight separator in the residual graph between nonadjacent terminals in time 3^{O(k+f)} polylog(n). If terminals adjacent in residual graph, temporarily add their direct edge to failed set; for unit vertex costs, maximum internally vertex-disjoint s-t paths equals separator value +1 (if no residual direct edge no +1). Weighted variant computes separator in that edge-deleted graph. Nonnegative real vertex costs. Witness compact: exceptional labels plus either two threshold ranks or single exceptional-side neighbor union; can expand O(n) scan or reporting. Fixed failures give polylog query, even though residual graph not permutation. Inserted edges NOT claimed.

## 1. Exception set and labeled cut structure

Let E consist of all endpoints of failed edges, failed vertices and s,t; K≤2k+f+2 (one additional deleted terminal edge adds no new endpoints). Call all other vertices regular. Only exception-exception edges may differ from original permutation graph. Enumerate all assignments of E to A-side, B-side, removed, with s∈A,t∈B and failed vertices removed (their weight does not count). If any surviving cross exception pair is an edge in residual graph, discard assignment. Cost for explicitly removed NONfailed exceptional vertices added.

Lemma: There exists an optimal separator with one of two forms:
 (i) one entire side contains only exceptional vertices;
 (ii) every cross pair with at least one regular vertex is comparable in original permutation poset, with a SINGLE uniform orientation a<b for a∈A,b∈B (or all reversed), while exception-exception cross pairs need only be nonedges in residual graph.

Proof. Take optimal separator Z; components of residual graph−Z containing s and t distinct. If either contains no regular vertex, take it as exceptional-only side, other surviving vertices on other side. Otherwise take regular anchors a,b in these components. Every regular vertex of one component compares to ALL vertices of the other (since no residual cross edge and failed edges only between exceptional vertices). Comparison direction uniform along connected paths, which consist of original incomparability edges even after deletions. Thus anchors comparable, orient a<b; consistency shows all cross pairs between these two components with at least one regular vertex have this direction. More generally components containing regular vertices are totally ordered by their regular anchors; every cross pair involving a regular vertex has that component order, by uniformity along paths. The order is transitive by transitivity of original poset. Any component consisting solely of exceptions has uniform comparison with each regular anchor and can be inserted in a gap of regular-component order: cannot lie above a later regular anchor and below an earlier one (transitivity). Choose gap between terminal components in regular-component order, assign all earlier left and all later right. Exception-only components with regular-anchor relations place on compatible side (if in boundary gap either). No cross pair of exceptions is a residual edge, since all pairs between distinct components nonedges. This gives form(ii) without discarding extra survivors. Orientation reverse if a>b.

## 2. Exceptional-only side

For any assignment, suppose A side has only its labeled exceptions, no regular vertex. To maximize survivors, retain on B side every regular vertex with no neighbor among A exceptions; remove all regular neighbors of A. Each regular neighbor set is union of two orthogonal quadrants in original point diagram. Union of K such sets can be evaluated by partitioning at K x/y boundaries (O(K²) disjoint cells), weighted orthogonal rectangle sums from persistent dominance structure, subtract any exceptional points counted. Add explicit removed exceptional cost. Check exception cross validity as above. Symmetric B-only side. This covers form(i), with no need for terminal components connected in candidates.

## 3. Uniform oriented form with regular vertices on both sides

Try orientation A<B and reverse (swap side labels for calculation). Let Lx,Ly be maximum x,y coordinates among exceptional A, Ux,Uy minimum x,y coordinates among exceptional B minus1. Both sets nonempty because terminals pinned, so all finite.

Regular A must be coordinate-below every exceptional B: x≤Ux,y≤Uy. Regular B must be above every exceptional A: x>Lx,y>Ly. Cross regular-to-regular comparisons also A<B, so choose thresholds i,j, and retain maximal eligible regular sets
 A_reg={v regular:x_v≤min(i,Ux), y_v≤min(j,Uy)};
 B_reg={v regular:x_v>max(i,Lx), y_v>max(j,Ly)}.
Any oriented valid separator can choose such thresholds (e.g. maxima of regular A), then enlarging cannot violate cross relations or already checked exceptional-exception nonedges. Conversely these sets valid; if one side ends with no regular vertices, still valid as long terminals survive pinned. Nonnegative weights ensure maximizing retained sets good.

Coordinate threshold i clamps independently to between Lx and Ux inclusive without reducing either retained set: if i is below both, increase to smaller cap (B max unchanged, A expands); if above both, decrease to larger cap (A min unchanged, B expands). Then two cases per axis:
* normal Lx≤Ux: choose i∈[Lx,Ux], both caps inactive; A x≤i, B x>i.
* inverted Lx>Ux: any i∈[Ux,Lx] gives fixed gap; A x≤Ux, B x>Lx.
Similarly y.

Thus if both axes normal, original-point retained mass is SW(i,j)+NE(i,j)=M−D(i,j), and maximizing regular mass reduces to rectangle min D (subtract exceptional points retained as described below).
If x normal, y inverted, original retained mass F(i,Uy)+M−X(i)−Y(Ly)+F(i,Ly). Removed mass minimizes
 X(i)+Y(Ly)−F(i,Uy)−F(i,Ly)
 = (D(i,Uy)+D(i,Ly))/2+(Y(Ly)−Y(Uy))/2.
Use min sum of two columns over i interval, core-sparse query structure. If x inverted,y normal, transpose. If both inverted, fixed two quadrant counts.

In these calculations only REGULAR points count. We deliberately use original data structure and correct exceptional contribution. Partition every NORMAL threshold interval at x/y coordinates of all K exceptional vertices: choose integer subintervals on which each exceptional coordinate comparison to threshold is constant (e.g. break at coordinate itself into < vs ≥). O(K+1) intervals each axis. On each product cell all exceptional membership in original SW/NE retained sets constant, including caps in inverted axes. Therefore subtract exceptional retained mass as fixed additive correction and evaluate the corresponding original D / sum-columns / quadrant query over that cell. Also subtract all exceptional weight from regular universe mass; add explicit removed nonfailed exceptional masses. Equivalently calculate true candidate weight at returned minimizer directly by constant counts and labeled point checks. Taking best over O(K²) cells per labeling/orientation gives optimum for form(ii).

## 4. Cost, witness, remarks

O(3^K) labels, O(poly(K)) checks and threshold-cell queries per label, each preprocessed geometric RMQ O(log² n), orthogonal weighted sums O(log n). Total 3^{O(k+f)} polylog n. Source/target adjacency in residual checked directly from original permutation and failed edge list. Weights nonnegative, exact real arithmetic. Recover chosen exceptional labels and threshold/caps, separator regular complement of retained SW/NE, plus explicitly removed exceptional nonfailed vertices. Exceptional-only witness regular neighbor union as above.

For no failures, this general algorithm also handles ordinary nonadjacent and adjacent queries (s,t treated exceptional), albeit simpler formulas in main vertex note. No edge insertions: such edges can connect comparable vertices, breaking uniform-comparison propagation along connected paths and requiring potentially multiple ordered gaps. No dynamic updates of preprocessing claimed; this is a static fault oracle for each independently specified set of failures.
