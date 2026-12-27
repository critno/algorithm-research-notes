# OMv lower bounds for dynamic discrete congruent-ball coverage and exact Hausdorff in R^3

## Statement

Fix a finite red point set R in three-dimensional Euclidean space and a common radius r. A dynamic set B of blue centers supports insertions/deletions. Query whether every red point is within distance <=r of some active blue center, or count covered red points (equivalently, uncovered red points). The decision problem is directed Hausdorff threshold, max_{x in R} min_{y in B} ||x−y||<=r, with R fixed and B mutable.

Conditional on the ordinary Online Matrix-Vector Multiplication (OMv) conjecture (Henzinger–Krinninger–Nanongkai–Saranurak, STOC 2015, arXiv:1511.06773), no data structure with polynomial preprocessing can have simultaneously amortized update O(N^{1/2−epsilon}) and amortized query O(N^{1−epsilon}) for any fixed epsilon>0 for this problem (using the standard OuMv consequence allowing polynomial preprocessing). In particular update and query cannot both be O(N^{1/2−epsilon}), even for ordinary OMv directly with near-quadratic-preprocessing-in-matrix-size. Here N bounds total red and active blue points; all coordinates and the common radius may be integer with O(log N) bits (constant-power magnitude). Only O(sqrt N) possible mutable blue centers are needed. The hardness is for exact decision/count, not constant-relative approximate Hausdorff; no SETH or stronger hinted conjecture is used.

This is a Euclidean congruent-BALL construction with discrete point coverage. It does not assert the same lower bound for continuous union volume or for 2D congruent disks. The closest related known work we located: Chan's 2003 semi-online geometric optima and measure structures and Chan–Skrepetos CCCG2015 *Dynamic Hausdorff Distance Approximation* (https://tmc.web.engr.illinois.edu/dyn_haus_cccg.pdf) describe a fully dynamic exact 2D threshold algorithm around sqrt(n) amortized and approximate high-dimensional structures; their approximate grid result is not contradicted here. *Conditional Lower Bounds for Dynamic Geometric Measure Problems* ESA2022 gives OMv lower bounds for square range marking and several Klee/Depth variants; these are axis-parallel, not this exact Euclidean sphere coverage restriction. Jin–Xu's generalized OMv lower results address rectangles/orthants and related measures. This focused primary-source screen did not identify the exact 3D congruent Euclidean balls discrete-coverage/Hausdorff threshold gadget. Do not claim unconditional lower bounds or overstate priority.

## 1. Row/column incidence with one fixed Euclidean radius

Let m denote the dimension of a Boolean matrix A (called n in many OMv definitions). For every grid entry (i,j)∈[m]×[m], create the conceptual red point

    P_ij = (i, j, mu (i²−j²)),
    mu = 1/(100 m²),
    H = 1/(4 mu²) = 2500 m⁴.

We only retain red points with A_ij=1. The conceptual construction is independent of A otherwise. For each row t and each column t, define unscaled base centers

    Q^row_t = (2t, 0, −1/(2mu)),
    Q^col_t = (0, 2t, +1/(2mu)).

Both have squared norm H+4t². Set the scaled centers

    s_t=1−t²/H,      C^row_t=s_t Q^row_t,      C^col_t=s_t Q^col_t.

Note that s_t>0.999 for all t in [m] (indeed s_t>=1−1/(2500m²)). We will show one common radius r0, close to sqrt(H), makes the row ball around C^row_t contain exactly the conceptual grid points with i=t, and the column ball around C^col_t exactly those with j=t. This is the key Euclidean realization absent in an ordinary 2D grid of fixed-radius disks.

For row center Q and P=P_ij,

    ||P||²=i²+j²+mu²(i²−j²)²,
    ||P||²−2<P,Q>
       =i²+j²−4ti+(i²−j²)+mu²(i²−j²)²
       =2(i−t)²−2t²+mu²(i²−j²)².

The plus i²−j² comes from the negative z-coordinate of Q. With s=s_t, expand

    ||P−sQ||²
       = s²(H+4t²)−2s t²+2s(i−t)²
         +(1−s)(i²+j²)+mu²(i²−j²)²
       = H + 2s(i−t)² + E,

where

    E = −5t⁴/H + 4t⁶/H²
          +(t²/H)(i²+j²) + mu²(i²−j²)².

The cancellation identity in the second line follows by substituting s=1−t²/H and expanding. For the column center, the sign of its z-coordinate cancels the x² term instead of y², giving the same formula with 2s(j−t)² in place of 2s(i−t)². The error E formula remains identical. This is a one-quadratic-coordinate version of a radial nuisance cancellation gadget: z lifts i²−j² so opposite large center heights isolate the two different coordinate squares; the tiny scaling cancels the t-dependent constant so both share one radius.

Uniformly over all indices,

    5t⁴/H <= 5/2500 = .002,
    4t⁶/H² <= 4/(2500² m²) <= .000001,
    t²(i²+j²)/H <= 2/2500 = .0008,
    mu²(i²−j²)² <= 1/10000 = .0001.

In particular |E|<.004. When i=t (row case), distance squared <=H+.004; when i≠t, distance squared >=H+2s−.004>H+1.99. The same bounds hold with j=t or j≠t for columns. Therefore choose the single rational radius

    r0 = 50m² + 1/(100m²).

It has squared radius H+1+1/(10000m⁴), strictly within both margins. This proves exact incidence: every red grid point in row t is strictly inside row ball t; every other red grid point strictly outside. Likewise for columns. Equality does not occur, so strict and closed definitions are interchangeable for the reduction.

## 2. Exact integer coordinates and the gap

No rounding is actually required. Multiply EVERY coordinate and the common radius by H=2500m⁴, an integer common denominator. It is divisible by 100m², because H/(100m²)=25m². The point P's z-coordinate denominator divides 100m²; the base Q centers are integer since 1/(2mu)=50m²; multiplying scaled centers by H replaces their rational factor with integer H−t². The radius r0 has denominator dividing 100m². Therefore all output coordinates and the radius Hr0 are EXACT integers, and the gap in squared distances is amplified by H² with the same strict signs. Magnitudes O(m^6), squared distances O(m^12) (O(log m) bits or a constant number of word-size integers). If nonnegative coordinates are desired for a standard [U]^3 word model, translate all points by a common integer vector large enough to eliminate negative coordinates; distances unchanged and magnitudes remain polynomial.

A permanent dummy center point far from all conceptual gadget points and both rows/columns, plus a red point coincident with it, can be added when nonemptiness of both colors is required in the Hausdorff definition. For example in unscaled coordinates take both dummy points (0,0,10r0). It lies at distance >r0 from all matrix-grid reds and all row/column centers. It always covers its own red point, never a matrix red. Multiply by the same H. This uses only one constant offset in counts. Coincidence across red/blue is allowed; if globally distinct required, put dummy red at a small rational nonzero displacement of 1/100 within r0, choose a denominator dividing H (or multiply H by100), and keep distances to all gadget points far. Thus avoid any empty-set convention issue even for all-zero matrix or all-one vector pair.

The gap gives exact 3D directed Hausdorff decision with a radius of O(log m)-bit integer value. It also survives an absolute unscaled perturbation yielding squared-distance error <0.4, or constant absolute distance error in the enlarged integer gadget (distance margin after scaling grows Omega(m²)); but no fixed multiplicative distance approximation follows, because the near-threshold relative gap shrinks polynomially in m. Known constant-relative approximate dynamic Hausdorff upper bounds remain consistent.

## 3. Online vector-pair reduction

Preprocess a Boolean matrix A∈{0,1}^{m×m}: set fixed R={P_ij:A_ij=1}, plus the dummy red if needed, and make available the 2m integer-scaled row/column centers as possible dynamic blue vertices. For each online vector pair u,v∈{0,1}^m, maintain exactly those row centers t with u_t=0 and those column centers t with v_t=0, plus the permanent dummy center. Between successive vector pairs this takes at most 2m insertions/deletions (one per bit change).

By the exact incidence property, red point P_ij is uncovered iff u_i=v_j=1. Thus the number of uncovered matrix reds is the integer sum sum_{i,j} A_ij u_i v_j, and it is positive iff Boolean u^T A v=1. All-red-covered decision is exactly the negation of that Boolean result. Equivalently, directed Hausdorff max_{x in R} min_{y in B}||x-y||<=r0 (after uniform scaling, Hr0) iff u^T A v=0. A covered-count query yields the same answer by subtracting from the fixed red size; the dummy contributes one known covered point.

There are m online pairs, hence O(m²) updates and m queries, with output for each pair before the next. Total points N<=m²+2m+O(1), so a data structure with update O(N^{1/2−epsilon}) and query O(N^{1−epsilon}) gives online time

    O(m² m^{1−2epsilon} + m m^{2−2epsilon})
      = O(m^{3−2epsilon}),

up to setup O(m²) and polynomial preprocessing. The usual OuMv theorem of Henzinger–Krinninger–Nanongkai–Saranurak (STOC 2015, arXiv:1511.06773, theorem on OuMv) rules out this combination under ordinary OMv even with polynomial matrix preprocessing in its standard formulation. Use an arbitrarily small exponent slack if necessary to absorb polylog factors. The reduction uses no hinted form of OMv, no SETH and no assumption about AP shortest paths.

The matrix may have few 1s so actual N is smaller; this only helps the hypothetical data structure and does not weaken translation of the worst-case bound. If one insists on N=Theta(m²) for every instance, one can pad with Theta(m²) always-covered red points in a small separate cluster around the dummy center (choose distinct rational points on a tiny lattice then multiply all coordinates by a further polynomial to make them integer). They are far from matrix gadget and other dynamic blues, always covered, and do not affect the decision; size remains Theta(m²). This is optional.

## 4. Direct vector reduction for the symmetric exponent

For ordinary online matrix-vector multiplication (given v, output all m bits of A v), hold column centers with v_j=0 active. For each row i in sequence, have all row centers EXCEPT row i active. Then a matrix red is uncovered iff it lies in row i and v_j=1. The coverage flag is the negation of (Av)_i. Switching row i to i+1 changes at most two active row centers; updating columns at a new v changes at most m. Thus over m online vectors the total is O(m²) updates and O(m²) queries. If both update and query are O(N^{1/2−epsilon}), total operation time O(m^{3−2epsilon}), giving the same symmetric root lower directly from OMv (with its standard polynomial-preprocessing consequence or require preprocessing truly subcubic in m if using only the original total-time conjecture). All operations for a vector finish before the next vector arrives.

Both insertions and deletions are essential to this version; Section 6 below shows that even the semi-online model suffices. It does not prove an incremental-only lower bound or a lower bound for continuous union volume of congruent balls. The mutable geometry is particularly restricted: exactly 2m possible centers (and a permanent dummy), all balls congruent, red sites completely static, one fixed radius, integer polynomial coordinates. This is complementary to the earlier near-linear static exact 3D Hausdorff result: unless OMv fails, arbitrary fully dynamic changes cannot maintain even its fixed-radius decision with polylogarithmic update and query in this model.


## 5. Symmetric Hausdorff hardness without allowing reverse-distance violations

The directed reduction extends to the symmetric Hausdorff distance with only O(m) permanent extra sites. In unscaled coordinates, each possible row center C_t has negative z-coordinate, and each possible column center positive z-coordinate. Define an anchor location A_t=C_t+(0,0,sign(C_t.z)*r0/2), i.e. move farther away from the matrix plane, and insert BOTH a permanent red and a permanent blue at A_t for every one of the 2m possible dynamic centers (whether active at the moment or not).

Every active original blue center is within r0/2 of its permanent red anchor, and each permanent blue anchor is itself red-covered. Thus every blue vertex is within r0 of a red vertex at all times. Each permanent red anchor is within r0 of its coincident permanent blue. No permanent blue anchor covers a matrix red point: their vertical distance is at least s_t*50m²+r0/2−mu m² > r0, since s_t>=1−1/(2500m²), mu m²=.01 and r0≈50m². Other permanent anchors do not matter because each already has its own mate. Hence all reds are within r0 of a blue exactly when the original matrix reds satisfy that condition. Together, the symmetric Hausdorff threshold is true iff the original directed matrix-coverage threshold is true.

Scale everything by 2H instead of H to keep the r0/2 anchor displacement exactly integral. All coordinates and radius remain O(log m)-bit integers; the red set and all added anchor points are fixed throughout. If global point distinctness is required, move each permanent red anchor by a fixed tiny nonzero rational displacement, e.g. in x direction by 1/100, and scale by an additional factor100. Its own blue and its corresponding active center remain strictly within r0 by the large distance margins. All lower bounds and operation counts of the directed reduction therefore apply to EXACT fully dynamic symmetric Hausdorff threshold as well.


## 6. The insertion-known-deletion (semi-online) version

The same lower bound holds even when, at each insertion, the object's later deletion time is supplied (semi-online updates). For OuMv, do not preserve active centers between successive vector pairs. Upon receiving the pair, insert the desired row and column centers, each with lifetime through the one upcoming query, then delete them all before the next vector pair. The schedule is entirely known from the current input pair; no future vector is required. There are still O(m) insertions/deletions per round and m queries. Permanent anchors, if used for the symmetric version, are known to survive the entire sequence.

For the direct OMv row-by-row schedule, once a vector v is given its whole m-query processing block is known. Column centers for v_j=0 live through that block, then are deleted. For each row t, its center should be present at every query except t. Realize it by two lifetimes in that block (an initial interval ending immediately before its own row query, and a re-insertion interval starting immediately after and ending after the final query), skipping empty intervals. Each lifetime's deletion time is known when inserted. There are O(m) insertions/deletions and m queries per vector, as above. Thus the same OMv symmetric sqrt bound holds in this semi-online model, with only future times inside the current vector's block revealed. The fully online setting is a fortiori hard. This does not yield an incremental-only lower bound, because repeated deletion/reset remains necessary.

## 7. Continuous union volume of Euclidean balls of two different radii

A further direct consequence is a lower bound for dynamic continuous three-dimensional union VOLUME of balls with arbitrary centers and two fixed radii per input (a noncongruent-ball family). It is not a continuous congruent-ball theorem.

In the reduction of Section 1, around each retained matrix red point P_ij place a permanent small closed ball of unscaled radius delta0=1/(1000m²). These are mutually disjoint since distinct matrix sites have distance at least 1 and 2delta0<1. For any row or column large center C, its squared-distance gap relative r0² is at least .98 in absolute value. Convert this into a lower bound on distance to the sphere boundary:

    | ||P−C||−r0 | = | ||P−C||²−r0² | / (||P−C||+r0).

All gadget red-center distances are <=O(m²); directly from coordinates, each is <=100m² for m>=1 and r0<=51m², so the denominator <=151m². Therefore this margin exceeds .98/(151m²) > 1/(1000m²)=delta0. If the red center is in its designated row/column ball, the entire small closed ball is strictly contained in that large ball by triangle inequality; if in a non-designated ball's complement, its entire small ball is strictly disjoint from that large ball. This holds for every possible active large center, not just one of them.

Run TWO dynamic union-volume structures with the same common updates of large row/column balls: the first additionally contains all permanent small balls for 1-entries of the Boolean matrix, and the second contains no small balls. Let V1,V2 be the volumes of the resulting unions. For each input vector pair, every small ball is either already wholly covered by some active large ball or wholly disjoint from their union; two small balls are disjoint by construction. Thus

    V1−V2 = (#uncovered matrix entries) * volume(one small ball).

This is zero exactly when Boolean u^T A v=0. The operation counts and online order are unchanged up to factor two. Scale all coordinates and both radii by 2H=5000m⁴; as before the large radius and centers become exact integers, and the small radius becomes exactly 5m², also integral. Largest radius and coordinates still polynomial, radius ratio O(m⁴). This is a family with only two possible radii and all dynamic updates acting on the large radius; the small-radius balls are permanent. It also works semi-online using Section 6's lifetime schedule. No equal-radius continuous-volume result follows.

The lower assumes exact union-volume query answers can be compared exactly (e.g. a real-value oracle, or an output representation admitting exact equality/comparison with the stated cost). Union volumes may contain pi and other nonrational geometric values; we never require their rational encoding or explicitly computing pi, only comparison of V1 and V2. An alternative quantitative version uses additive-error estimates on a scale where one small-ball volume is >4 times the uniform allowed additive error: after integer scaling its volume is (4pi/3)(5m²)^3, so fixed absolute error <=1 suffices by comparing the difference against a simple constant threshold, with the two errors summed. We do not claim a hardness result for constant multiplicative volume approximation, because the additive witness may be a tiny fraction of the total volume.

## 8. Why the simple row-column realization needs three dimensions

In the plane, trying to realize m² private red points each inside EXACTLY its unique pair of one row disk and one column disk would put m² distinct depth-two cells into the arrangement of 2m disks. Pseudodisk families have linear union complexity and hence linear constant-shallow-depth arrangement complexity via the standard Clarkson–Shor sampling bound. Thus the simple pairwise private-incidence gadget cannot hold for planar disks at large m. This is not a lower bound against every other 2D reduction; it merely explains why the three-dimensional quadratic saddle lift provides a genuinely useful new geometric coordinate.

## 9. Constant-factor approximation hardness of discrete maximum depth

On the SAME three-dimensional congruent-ball row/column construction, instead activate a row sphere for u_i=1 and a column sphere for v_j=1. For each retained matrix site P_ij, its cover multiplicity/depth is exactly u_i+v_j in {0,1,2}, since no other row/column ball contains it. The maximum multiplicity among the fixed red matrix sites is 2 iff Boolean u^T A v=1; otherwise it is at most 1. Assume either a nonempty matrix point set or give max over an empty set value0 (all-zero matrix can be answered directly). No permanent anchor contributions are needed for this discrete-depth application.

Consequently the same ordinary OuMv/OMv exponent bounds hold even for an approximate maximum-depth query that returns an actual red point with cover depth at least OPT/(2−c) for any fixed c>0, with its actual depth or equivalent integer witnessed estimate: in the positive case the integer depth is strictly >1, hence 2, while in the negative case every actual depth <=1. More generally a one-sided numerical approximation constrained to [OPT/(2−c),OPT] separates the cases. For two-sided factor-α multiplicative estimation, when α<sqrt(2), positive case returned estimate >=2/α >α, while negative case estimate <=α; this also separates. Handling OPT=0 is part of multiplicative estimator convention (must return0). The update schedule can be semi-online exactly as in Section 6. This is maximum depth OVER FIXED MATRIX RED SITES ONLY. In continuous all-space maximum depth, different row/column balls may overlap at unrelated positions and create high depth; the argument does not apply. Thus no claim about congruent balls' continuous maximum depth is made.
