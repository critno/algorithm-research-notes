# Planar dynamic discrete coverage count by congruent Euclidean disks: OMv root lower bound

## Theorem

Fix a planar point set P and a radius R. Maintain a fully dynamic (or semi-online insertion-known-deletion) collection of disk centers, all disks having exactly radius R. Query the number of fixed P points covered by at least one active disk, equivalently the number uncovered. In the word RAM with O(log N)-bit integer coordinates and radius, and even if only O(sqrt N) possible active-center sites are specified at initialization, no polynomial-preprocessing data structure has simultaneously amortized update and query O(N^{1/2−epsilon}) for any fixed epsilon>0 under the ordinary OMv conjecture (using its polynomial-preprocessing online consequences). If using only total-time OMv directly, the same implication holds for preprocessing n^{3−delta} in matrix dimension n. Here N is the total geometric instance size; the lower uses fixed red query sites and only blue center updates.

This is an EXACT COUNT lower bound already in R², not a single global all-covered yes/no bit. It is a congruent Euclidean-DISK result, not an axis-aligned square or rectangle result. In particular it can be contrasted with efficient dynamic comparable-square coverage structures. The known Dallant–Iacono ESA2022 *Conditional Lower Bounds for Dynamic Geometric Measure Problems*, https://doi.org/10.4230/LIPIcs.ESA.2022.39, Theorem9 uses square ranges of two drastically different side lengths to isolate a column and then a row. Their geometry does not give an equal-size disk lower; the new construction uses the curvature of a circle and the fact that counting allows prefix differences rather than physically isolating an individual row. The 3D companion lower gives a true all-covered flag obstruction; we do not assert that flag in 2D from this proof. Focused related-work search did not locate this congruent Euclidean planar count gadget.

## 1. Near-circle row/column geometry, one common radius

Let m>=1 be Boolean matrix dimension. Set

    R = 100 m³,
    delta = 1/(100 R m).

For each conceptual matrix location (i,j) in [m]×[m] define

    P_ij = (j, R − j²/(2R) + i delta).

Only retain a point when A_ij=1. These are arranged in a narrow curvilinear grid near the top of a circle of radius R. For each column t∈[m], define a possible disk center

    C_t = (2t, 2R − t²/R).

For each row prefix t∈{0,1,...,m}, define

    A_t = (0, (t+1/2)delta).

All disks use the SAME radius R. There are m column sites and m+1 possible prefix sites; column disks may be any subset active, and at most one prefix disk active.

### Exact columns

Compute

    ||P_ij−C_t||²
      = (j−2t)² + (−R+t²/R−j²/(2R)+i delta)²
      = R²+2(j−t)²−2R i delta
         +(t²/R−j²/(2R)+i delta)².

The final squared term is nonnegative and bounded by

    (3m²/(2R)+m delta)²
      <= (0.015/m + 0.0001/m³)²
      < 0.0003/m².

If j=t, the negative term is at least 2R delta=1/(50m) in magnitude, which strictly exceeds this error. Hence same-column points are strictly INSIDE the disk. If j≠t, 2(j−t)²>=2 while 2R i delta<=1/50, so distance squared>=R²+1.98>R². Thus every C_t covers exactly the t-th column.

The geometric reason: both representative and query points are near the same upper circular arc, and doubling the representative's coordinates places the possible covering disk tangent to that arc from outside. Curvature cancels all terms except the squared horizontal column difference.

### Exact row prefixes

Compute

    ||P_ij−A_t||²
      = j² + (R−j²/(2R)+(i−t−1/2)delta)²
      = R²+2R(i−t−1/2)delta
         +(−j²/(2R)+(i−t−1/2)delta)².

For 0<=t<=m and i∈[m], the magnitude of i−t−1/2 is <=m+1. The final squared term is bounded by

    (m²/(2R)+(m+1)delta)²
      <= (0.005/m+0.0002/m³)²
      <0.00003/m².

If i<=t, then 2R(i−t−1/2)delta<=−R delta=−1/(100m), so even after the positive error the point is strictly INSIDE. If i>=t+1, the linear term is >=R delta, so it is strictly OUTSIDE. Therefore A_t covers exactly rows i<=t, with A_0 covering none and A_m covering all retained grid sites. This changes the vertical prefix with tiny center shifts; the same circular curvature from point placement cancels the horizontal squared-coordinate contribution.

Strict/closed disk conventions coincide for all constructed incidences. This construction does not assert a disk isolating arbitrary row t alone. It deliberately obtains prefix-only row filtering, sufficient for the COUNT query below.

### Integer scaling

Multiply all coordinates and the common radius by the integer D=200 R m. It is a multiple of 2R and of 200Rm (the denominator needed for both delta and half-delta). Thus every red point, column center, prefix center, and radius becomes EXACT integer, no rounding. Coordinate magnitudes O(R² m)=O(m^7), squared distances polynomial, i.e. O(log m)-bit words (constant number of words for products). All sites may be translated into nonnegative coordinates if desired. The margins remain strict after scaling.

## 2. OMv reduction using counts, not a single covering predicate

Preprocess the m×m Boolean matrix A by creating red sites P_ij exactly for its 1-entries. For each online Boolean vector v∈{0,1}^m, activate column centers C_j precisely when v_j=0. Switch from the previous vector by at most m updates, or delete all and reinsert for a simple known-lifetime schedule.

Now insert the single prefix disk A_0. Query the number of UNcovered red points, denoted U(0). For t=1,...,m, delete A_(t−1), insert A_t, and query U(t). The exact incidence identities give

    U(t) = sum_{i>t, j:v_j=1} A_ij,

so

    U(t−1) − U(t) = sum_{j:v_j=1} A_tj.

Thus Boolean (Av)_t equals 1 iff this nonnegative integer difference is nonzero. A data structure returning covered count supplies U(t) by subtracting its answer from |P|. All m output vector bits are computed before the next online vector. Only one prefix disk is active at once; equality of radii and integer coordinates hold uniformly. This is NOT a reduction to only the boolean test U(t)=0, which would lose the successive prefix count differences.

Across m online vectors, use O(m²) updates and O(m²) queries, and N<=m²+O(m) total red and possible/active blue centers. If update and query are both O(N^{1/2−epsilon}), the online total is O(m^{3−2epsilon}), contradicting the ordinary OMv consequence with polynomial preprocessing (Henzinger, Krinninger, Nanongkai, Saranurak STOC2015, arXiv:1511.06773). No SETH or special hinted OMv assumption. If the matrix has fewer 1-entries, N may be smaller, which only strengthens violation of the hypothetical upper bound; optional polynomially many permanent always-covered pads can standardize size, but are unnecessary. In the fully dynamic setting deletions are allowed. The reduction also works semi-online: every chosen column disk can be inserted for the entire current vector's known query block and deleted at its end. Each prefix disk is inserted for exactly one query. All such lifetime deletion times are known when inserted; nothing depends on future input vectors. It does not imply an incremental-only monotone-marking lower bound.

## 3. Optional continuous two-radius disk union area consequence

As in the 3D companion lower, the same geometry implies a planar continuous union-area lower for NONCONGRUENT disks with two fixed possible radii (one small permanent and one large mutable). Place a permanent small disk of radius delta/100 at each retained P_ij. Distinct red sites are at least delta apart (within one column) or at least 1 apart (between different columns), so small disks pairwise disjoint.

All prefix and column tests above have squared-distance margins at least R delta/2 for sufficiently large constants already fixed: for a prefix inside, margin >=Rdelta−0.00003/m²; for column inside, >=2Rdelta−.0003/m²; outside margins are >=Rdelta or 1.98 respectively. In every case margin >=Rdelta/2. Distances to gadget centers plus R are at most 4R (by coordinates and m≪R). Therefore the absolute distance to the large-disk boundary is at least delta/8>delta/100. A small disk is wholly contained in any large disk whose red center is covered, and disjoint from every large disk that does not cover its center.

Run two dynamic union-area structures, one additionally containing all permanent small disks, the other only active large disks. At each prefix query the difference of exact areas equals U(t) times area of one small disk. Differences between adjacent prefix queries determine whether the row Boolean product bit is positive, by comparing whether the area differences are equal (or by computing the sign). No need to evaluate pi as a rational number. The exact-area output model must support exact equality/comparison at the claimed cost; alternatively enlarge all integer coordinates and radii further by a polynomial factor so the common small-disk area dominates any prescribed constant absolute error in repeated estimates. The extra scaling can make delta/100 an integer radius (multiplying D by 100 suffices). The resulting radius ratio is polynomial. This is two-size continuous Euclidean disk area, not congruent continuous union area and not a relative-approximation lower bound. It is a direct auxiliary corollary of the discrete congruent count gadget.

## Appendix: insertion-only worst-case conditional lower bounds

The same OMv-family implications apply to insertion-only ("incremental") structures with worst-case update and query bounds in the ordinary writable word-RAM model. This is the standard rollback trick (see Dallant and Iacono, *Conditional Lower Bounds for Dynamic Geometric Measure Problems*, ESA 2022, Lemma 8, https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.ESA.2022.39). It does NOT establish the analogous amortized incremental bounds.

After preprocessing, retain its state. For an online vector block, simulate the incremental structure by explicitly logging every word write (address and old word), including writes on a query, allocation metadata, and stored pseudorandom state. An operation of worst-case time t writes O(t) words. The whole block is a valid incremental sequence from the initial state. After delivering that vector's answer, undo this log in reverse order. Undo costs at most a constant times simulation time. No deletion operation of the given data structure is invoked; each block begins from the same preprocessed state. A standard random-access workspace of polynomial address size suffices; allocation/deallocation can be simulated with logged metadata. This argument bounds total simulation time from worst-case costs, never from amortized incremental bounds (undo could repeatedly restore expensive states).

* For the planar congruent-disk count construction, initialize with fixed red sites. In each OMv block, insert the disks for inactive columns, then cumulatively insert A_0,A_1,...,A_m, where A_t covers precisely rows i≤t of the red sites. These covered red subsets are nested, so keeping older prefix disks has exactly the same effect on coverage counts as replacing them by the current prefix disk. Query after each insertion; consecutive count differences recover the row products. Undo all block writes. Each legal incremental block contains O(m) inserts and O(m) queries; active geometric size is still O(m²).

* For the three-dimensional row/column gadget, each online (u,v) block inserts only its inactive-row and inactive-column balls, computes the coverage/Hausdorff threshold answer once, and restores the initial state. If symmetric Hausdorff requires permanent anchors, include them at preprocessing. Each block contains O(m) inserts and one query. Thus the previously derived ordinary OuMv asymmetric and ordinary OMv symmetric worst-case implications remain valid.

Deterministic structures directly give deterministic OMv/OuMv reductions. For randomized structures with a standard per-answer bounded failure probability on each fixed oblivious operation sequence and worst-case time guarantee, run O(log m) independent copies of the preprocessor/structure and take a majority of exact outputs per query. Every hypothetical vector block is its own legal sequence from preprocessing; randomness may be correlated across blocks by restoration, but the union bound over all blocks and all queries still applies without inter-block independence. The same fixed matrix and vector sequence may be fixed independently of the algorithm's randomness (the usual setting in randomized OMv hardness); no adaptive-adversary guarantee is inferred from this argument. A genuinely worst-case-in-expectation Las Vegas operation guarantee can instead be summed in expectation and converted to bounded-error total time by a constant-factor global timeout. Randomized amortized incremental bounds are not covered.
