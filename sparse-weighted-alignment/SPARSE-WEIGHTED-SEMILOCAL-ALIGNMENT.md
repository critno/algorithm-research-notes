# Sparse weighted semi-local alignment and LCS via collapsed profile tags

Private research theorem, 2026-12-26. Read WEIGHTED-BICHROMATIC-AND-CIRCULAR-ARC-CLIQUE.md for the collapsed lazy profile machinery, whose proof is summarized and adapted below. This is a separate weighted-grid extension, not dependent on the 2D guide oracle. For full dense matches the input bound is dense; no general subquadratic weighted edit-distance or LCS claim is made.

## 1. Problem and results

Let a directed (n+1) by (m+1) alignment grid have zero-weight horizontal and vertical edges to the east and north. At M supplied distinct cells (r,z), 1<=r<=n, 1<=z<=m, optionally add the diagonal edge (r-1,z-1)->(r,z) with arbitrary nonnegative real weight w_{r,z}. If duplicate edges are supplied, merge by keeping their largest weight. A negative diagonal may be discarded in the zero-horizontal/vertical setting because two zero edges substitute for it. The sparse input consists of these actual M edges and dimensions, not an implicit dense matrix.

An optimal path between comparable corners collects a weighted chain of diagonals with strictly increasing row and column coordinates. In LCS terminology the diagonals are weighted admissible matches of a pair of sequences; we do not require weights to be identical or integral or even determined by the symbol alone.

**Theorem.** There is a deterministic exact data structure with time and space

    O((n+m+M) log^2(2+n+m))

supporting arbitrary substring-of-X versus prefix-of-Y optimal alignment score queries in O(log(2+n+m)^2) time. The full original grid's natural semi-local boundary matrices have O(n+m+M log(2+n+m)) total nonzero mixed differences (for each of the four natural blocks, hence also their constant union and seams), with explicitly constructible condensed representations in the same near-linear-polylogarithmic time/space. These blocks give substring of X versus all Y, substring of Y versus all X, and suffix-prefix comparisons in either orientation.

The real weights never need rounding, bounded magnitudes, integer expansion or packed real arithmetic. All operations are exact addition, subtraction, comparisons, and ordinary O(log(n+m+M))-bit indices/pointers. When M is Theta(nm) the time is dense up to logarithms; benefits apply to actually sparse matches/positive-saving diagonals.

A more general extension handles arbitrary horizontal edge reward profiles piecewise constant in the row coordinate in each column, with a total of K breakpoints/described bands, together with M arbitrary weighted diagonals, and zero vertical rewards. The same type of preprocessing bound with +K holds, allowing signed rewards. See Section 8. This latter generalization is useful for weighted staircase scoring and sparse nonuniform alignments.

## 2. True cap profiles and crossing facts

For r=0..n, t=0..m and l=1..n+1 let

    H_t^r(l) = longest path score from (l-1,0) to (r,t), if l<=r,
               0 if l>r.

Upward zero edges mean this also optimizes over a final row cap t. At fixed time r, profiles are pointwise nondecreasing in t. For any t1<t2 and l1<l2<=r, the paths from (l1-1,0) to (r,t1) and (l2-1,0) to (r,t2) have alternating endpoints on the bottom/right boundary of the planar grid. They meet at a vertex (distinct diagonals lie in distinct unit cells). Tail exchange gives

    H_t1^r(l1)+H_t2^r(l2) <= H_t2^r(l1)+H_t1^r(l2).

The inequality extends to empty later suffixes by nonnegative cap advantage. Hence

    H_t2^r(l)-H_t1^r(l) is nonnegative and NONINCREASING in l.

This remains true if only a specified subset of diagonals in the last column is permitted: removing diagonals does not affect planarity, so the same exchange proof applies to the partial-column grid. It also holds with arbitrary signed horizontal/diagonal rewards, because no path cycle is present and all vertical moves are free; empty suffix profiles are still zero.

Each profile is stored as a persistent balanced tree of signed jumps at ABSOLUTE l coordinates and an initial bias. A constant on a prefix changes one leaf jump and bias; a splice of one profile's prefix and another's suffix creates at most one new jump at the boundary (other subtrees reused at the same coordinates). Point lookup is O(log n). When the strict superiority of one profile over another is known to be a prefix/suffix of the relevant domain, a single-crossing max merge costs O(log n) and at most one new jump leaf: descend their trees simultaneously comparing prefix masses and biases. An interval-restricted search costs O(log n), and if profiles tie outside the relevant interval the output can use either on that tied region.

## 3. Recurrence with multiple matches per column

Fix a column r and let O_t=H_t^{r-1} be all old profiles in the preceding column, immutable throughout the current step. Because a path uses at most one diagonal traversing column r, for each cap t

    H_t^r(l) = max( O_t(l),
                   max_{(r,z) supplied, z<=t} E_z(l) ),

where

    E_z(l) = O_{z-1}(l)+w_{r,z}  for l<=r,
             0                   for l>r.

The term uses OLD O_{z-1}, not any profile already updated by a diagonal of column r. This prevents counting two same-column matches. The first term describes a horizontal-zero crossing and no selected diagonal; a diagonal at height z can be followed by free upward edges to t. Conversely each candidate is realizable by appending its diagonal to an old optimal path.

Process the diagonals of the column in increasing z. Keep a running envelope G of the E_z candidates already processed (EMPTY if no candidate). We maintain the true grid profiles for the PARTIAL column containing exactly the processed diagonals.

There are two distinct crossing directions needed to build the new threshold lower bound efficiently:

**Candidate-vs-candidate (strict prefix).** For new height z and previous z'<z, on l<=r

    E_z(l)-E_z'(l) = O_{z-1}(l)-O_{z'-1}(l) + w_{r,z}-w_{r,z'}.

By Section 2, the old larger-cap difference is nonincreasing in l. So every new-minus-earlier-candidate difference is nonincreasing on [1,r]. The difference E_z-G is the minimum of these differences (where G nonempty), hence also nonincreasing there. For l>r candidates all tie at zero. Thus strictly positive E_z>G holds on a prefix, and max(E_z,G) is one crossing splice. Call the resulting running candidate envelope G_new.

**Candidate-vs-old-baseline (strict suffix of processed starts).** At the new height z, for any candidate z'<=z so far,

    E_z'(l)-O_z(l) = w_{r,z'} - (O_z(l)-O_{z'-1}(l)).

The old-cap difference inside parentheses is nonincreasing in l; hence this difference is NONDECREASING on [1,r]. Its maximum over candidates G_new-O_z is nondecreasing there. Thus G_new>O_z holds on a suffix of [1,r]. Outside this processed-start domain they tie at zero, so if strict superiority begins at c we may keep G_new from c all the way to n+1. Locate c in the processed prefix; if no strict superiority use O_z unchanged. One splice constructs

    g_z = max(O_z,G_new).

By the recurrence, g_z is exactly the TRUE new cap-z profile for the partial column through height z.

For every cap t>=z, replace the current profile by its max with g_z. For t<z do nothing. Indeed before this update it was already max(O_t,G_old), and O_z<=O_t and G_old<=current profile. Taking max with g_z adds exactly the newly available E_z term. Thus the update gives the true partial-column profiles everywhere. Importantly g_z is a true smaller-cap profile in THAT NEW partial grid, so the same cap-monotonicity argument used for the bichromatic suffix-chmax applies: for any covered cap t>=z the strict win of its old profile over g_z coincides with strict win of its true new profile over g_z and is a prefix in l. A single-crossing max merge suffices at the extreme profiles of each outer-tree node.

Empty columns require no profile update; only save the next outer version pointer.

## 4. Persistent outer tree and collapsed max tags

Maintain an outer binary tree on t=0..m with the true pointwise-minimum and pointwise-maximum threshold profiles of each node's interval (simply those of its extreme t values). At any step the old profiles of all descendants were ordered by threshold. The updates in Section 3 are uniform pointwise chmax operations over threshold suffixes.

If a node has accumulated uniform chmax operations without pushing to children, their composition is x->max(x,v) for an unknown common envelope v. Let m_old be its old minimum profile, m_new=max(m_old,v) its current true minimum. Every stale descendant f>=m_old, so

    max(f,v)=max(f,m_new).

Thus the entire lazy tag is collapsed to the actual current minimum profile m_new, no need to form the envelope v of the historical max tags. On pushing a dirty node, update each child's two extreme roots by max with m_new. The result is its true current profile, so its strict superiority relative to the lower-threshold m_new is a prefix by Section 2. This is exactly the sign set of the stale f>m_new, proving that each push comparison admits one crossing even though f itself is stale. Mark children dirty if they have descendants, reset parent dirty. Repeated max tags are captured by each child's new minimum. If the child is a leaf its updated root is its complete profile.

A suffix update traverses O(log m) nodes and pushes only before partial recursion, while the old state is true. Fully covered nodes replace both extrema by max with g_z using Section 3; partial nodes rebuild extrema by referencing the corresponding child roots. Each touched node needs O(log n) inner work/copied nodes, creating O(1) new absolute jump leaves. The outer tree itself is path-copied persistently, including whenever a push changes lazy children. Extracting an arbitrary cap root from a saved version requires only one root-to-leaf descent and O(log m) such pushes, costing O(log m log n) work and transient/copied nodes; it never mutates a saved old version.

Per column retain the old outer version as immutable. For each supplied diagonal retrieve exactly two old cap roots O_{z-1},O_z from that version, form E_z and g_z by the Section 3 splices, and update the CURRENT partial-column outer version. The previous version is unaltered, hence match reuse within one column is impossible. Save the final version at every column index r after all its diagonals (including repeated pointer for an empty column).

The outer tree has O(m) initial nodes; initialization can use shared zero inner roots. Sort the sparse diagonal list by column and height in O(M log(2+M)) comparison time if not already sorted. Each diagonal entails a constant number of outer cap queries/updates and inner splices. With M<=nm and standard word-size indices, total time and persistent space are O((n+m+M) log^2(2+n+m)); the number of newly created ABSOLUTE inner jump values over all preprocessing operations is O(n+M log(2+m)), up to O(m) extra leaf creations if synchronizing a final entire cap tree. For an online query h_t^r(l), get its cap root from saved version r and evaluate at l in O(log m log n); retain the resulting copies only if useful, or discard query temporaries.

This is an exact data structure for substring of the column sequence versus prefix of the row sequence. It also provides, at no extra cost, all optimal interval scores against the entire row sequence: at version r the max extreme h_m^r is already materialized at the outer root.

## 5. Sparse mixed cores of all natural semi-local blocks

### 5.1 All intervals of X against all Y

Let F(a,b)=H_m^b(a+1) for 0<=a<=b<=n (empty interval 0). The planar exchange of paths from two bottom start positions to two top ending positions yields

    F(a,b)+F(a',b') >= F(a,b')+F(a',b)   for a<a'<=b<b'.

Therefore for fixed absolute left-boundary jump coordinate a, the quantity F(a,b)-F(a-1,b) is nondecreasing as b runs from a to n. Before the diagonal it is zero, with at most one activation at b=a; handle that diagonal separately. Every strict increase in its monotone tail produces a strictly new real jump value at that absolute coordinate among the saved root profiles. By Section 4 there are O(n+M log(2+m)) such distinct pairs, hence the number of off-diagonal nonzero mixed differences of F is bounded by that number. A standard square finite extension M(a,b)=-P(a-b) below the diagonal, P>sum of all positive match weights, adds at most O(n) diagonal differences and none strictly below.

Extract these changes in O((n+M)polylog) time by comparing consecutive saved h_m roots: on the common valid left-boundary prefix all differences of jumps have the same weak sign, so subtree-mass equality proves no changed leaf. Decompose the prefix into O(log n) aligned intervals, recurse only on strictly differing sums, and emit the leaves. Handle the single diagonal activation separately. This incurs O(log n) per changed leaf plus O(n log n) for row comparisons.

Transpose the alignment grid for all intervals of Y against all X. Its M actual diagonals remain M and coordinates/dimensions interchange.

### 5.2 Suffix of X against prefix of Y

At final time n synchronize every outer node, pushing its collapsed tags once. This takes O(m log n) additional time/nodes and O(m) new leaf-jump creations. We now have the complete persistent root profiles H_t^n(l) for every t.

By Section 2 the difference H_{t+1}^n(l)-H_t^n(l) is nonincreasing in l. Thus at each absolute left-boundary jump coordinate, the jump value across t is nonincreasing. Every strict change again charges to a distinct absolute leaf value. The rectangular suffix-prefix block has O(n+m+M log(2+m)) nonzero mixed differences; retrieve them by consecutive-root mass comparison with uniform-sign jumps, in O((n+m+M)polylog) time. Boundary vectors can be extracted by ordinary prefix evaluation/traversal.

Reflect both grid axes (reverse both sequences and map each supplied diagonal accordingly) to obtain the symmetric prefix-of-X versus suffix-of-Y block. The full conventional semi-local boundary score matrix consists of these four natural blocks, with seams/boundary/artificial out-of-domain entries according to the chosen convention. The valid blocks have the sparsity just proved; standard linear artificial extensions introduce O(n+m) seam/diagonal contributions. One may simply store the four condensed blocks separately to avoid assumptions about an arbitrary extension convention.

This proves the claimed sparse semi-local weighted score representation, independent of numeric match weights. It differs from the classical unit-Monge O(n+m) representation, whose count relies on unit/integervalued density. Our more general weight model costs a factor logarithmic in M/dimensions and depends on the actual number of diagonals.

## 6. Sparse weighted edit-distance special case

For character-dependent deletion costs d_i and insertion costs p_j, and substitution cost s_{ij} at diagonal cell (i,j), the usual edit grid has horizontal deletion, vertical insertion and diagonal substitution edges. A path between fixed comparable corners pays the sum of deleting all consumed X characters and inserting all consumed Y characters, minus the savings obtained from diagonals:

    saving w_{ij}=d_i+p_j-s_{ij}.

A nonpositive saving can be ignored. Horizontal/vertical baseline costs telescope and give row/column-only endpoint terms. If the supplied model has only M positive-saving cells, maximizing total saving is exactly our sparse weighted alignment problem. Adding the baseline back (subtracting the max saving) gives exact edit costs for the same query shapes, with the same sparse setup; additive endpoint terms do not alter mixed-density support.

This is the standard alignment reformulation, NOT a reduction of arbitrary weighted edit distance to a small instance: M may be nm, e.g. if many mismatches are cheaper than deleting and inserting. Affine gap penalties, state-dependent costs, or arbitrary dense scoring rules are not covered by this sparse-saving statement.

## 7. Relation to full rectangle range LIS/oracle

If a problem asks for full substring-of-X versus substring-of-Y weighted alignment, treat the M actual diagonal cells as planar points. Multiple points can share original row or column. Rank points by (original column,-original row) for the new first coordinate and by (original row,-original column) for the second; after merging duplicate cells by max weight, these coordinates are distinct ranks. Points sharing an original column become decreasing in their two artificial coordinates, and likewise for a shared row. Strictly increasing chains of the permutation points are therefore exactly feasible strictly increasing match chains. Original interval bounds are mapped to ranks containing all points with tied original coordinate. The WEIGHTED-RECTANGLE-LIS.md / FAST-WEIGHTED-RECTANGLE-LIS.md results now apply to M points, with the stated n^(1+o(1))-type preprocessing in M (plus sorting/coordinate overhead) and polylog or fast rank queries. The sparse partial-shape algorithm of Sections 1–5 is stronger in preprocessing for its query shapes, but does not by itself give the full rectangle near-linear-polylog setup.

## 8. Optional extension: arbitrary stepwise horizontal rewards

The same collapsed profile tree also supports a more general grid model with K described constant-reward horizontal bands over all columns, arbitrary exact signed band rewards, and M arbitrary weighted diagonal edges. Vertical moves remain free. For a fixed column r and cap t, its horizontal candidate is

    max_{s<=t} (O_s + e_r(s) * 1[l<=r]),

where e_r(s) is the horizontal reward at threshold s. Diagonal candidates remain as in Section 3, now allowing signed weights because horizontal options always exist. Process threshold bands in order, splitting them additionally at each supplied diagonal height. A sub-band I=[L,R] with constant horizontal reward c and no diagonal within it has true final profile

    H'_t = max(O_t + c * 1[l<=r], g_prev) for t in I,

where g_prev is the true cap L-1 profile after the event (EMPTY if L=0). Indeed O_s is pointwise nondecreasing with cap s, so within a constant-reward band the best horizontal crossing uses s=t; all earlier candidates are exactly accounted for by g_prev. Higher thresholds never influence lower caps.

For each such band apply one combined uniform transformation (add step c, then chmax with g_prev) to its outer interval. On fully covered nodes the two extrema are first step-shifted, then merged with g_prev. The result is their TRUE final profile at this cap, so Section 2 guarantees their strict superiority over g_prev on a prefix. On partial nodes push existing pending transforms before descending. Process bands in ascending cap order: a dirty node is wholly in already processed caps or wholly in untouched caps unless later split, so a push compares true profiles of the same old or final grid. During a combined uniform update do not interleave a push between its add and max.

At a singleton threshold z where there is a diagonal, form its candidate D=O_{z-1}+w on l<=r (no match below threshold 1). Every earlier eligible candidate represented by g_prev has old cap at most z-1 plus a constant reward on l<=r. Thus D minus each earlier candidate is nonincreasing in l<=r, and D-g_prev is also nonincreasing there; their max is one strict-prefix splice. Next compare this max of earlier+diagonal candidates to the horizontal-at-z baseline O_z+c: each candidate's old cap <=z, so candidate-baseline difference is nondecreasing on l<=r. A second strict-suffix splice creates true H'_z. Assign that profile at the threshold leaf, rebuild ancestor extremes, and continue with it as the boundary g_prev. The processing of that leaf uses immutable old-column profiles as before. To obtain g_prev for a band, retrieve the freshly completed profile at its preceding cap; O(log m) node pushes.

Lazy collapse with signed adds still works: a uniform sequence of adds and max operations on a threshold node has form f->max(f+u(l),v(l)); all descendant old f>=old min. Let r0 be their sync time and U sum of constants of additions since then. For l<=r0 every such addition includes l, so u(l)=U. For l>r0 old f=0 for all descendant thresholds, and their current true profile values after the uniform transform equal current minimum m(l). Thus push uses prefix add U, splice in m on l>r0, then max with m. The sign argument uses actual final higher-vs-lower cap monotonicity, unchanged with signed rewards. Negative constants do not affect the algebra. Maintain child pending scalar sums and sync times exactly as in the weighted bichromatic proof.

There are O(n+K+M) sub-bands/singletons. Each requires O(log m log n) outer/inner operations. This proves the generalized setup bound and the same distinct-jump charging (add O(K log m) to the core count). The model includes standard separable vertical-height rewards after subtracting their endpoint potentials; nonseparable vertical rewards are outside this result.

## References and distinction

Alexander Tiskin, *Semi-local string comparison: Algorithmic techniques and applications*, arXiv:0707.3619 / J. Discrete Algorithms 2008, https://arxiv.org/abs/0707.3619 ; classical semi-local query shapes and unit-Monge representation. The present theorem uses arbitrary weighted sparse edges and a different profile-tag algorithm.

Gawrychowski, Gorbachev, Kociumaka, *Core-Sparse Monge Matrix Multiplication: Improved Algorithm and Applications*, ESA 2025 / https://arxiv.org/abs/2408.04613 ; sparse density representation and weighted alignment motivation. Our construction bounds/outputs the sparse weighted boundary cores directly, with no multiplication recurrence factor depending on core magnitudes.

Keisuke Korogi, *Near-Linear Preprocessing for Range Weighted Longest Increasing Subsequence Queries*, https://arxiv.org/abs/2610.20983 ; earlier one-dimensional weighted single-crossing profile idea. The present extension handles multiple weighted diagonals per column and persistent cap versions.

A primary-source search did not identify this same arbitrary-real sparse multiple-diagonal collapsed-tag theorem; this is a private research candidate, not a claim that no prior sparse weighted alignment algorithm exists. Precise novelty comparison with all sparse semi-local alignment literature would be needed before publication.

## Related-work correction (Dec 26, follow-up search)

Jaehyun Koo and Dario Moschetti, Near-Linear Time Maximum Weight Clique for Objects Inscribed in a Circle, arXiv:2611.37563v1 (27 Nov 2026), https://arxiv.org/html/2611.37563v1, already proved the weighted compatible bichromatic quadrant structure (Theorem 6), interval variant including weighted range LIS (Corollary 8), and O(n log^2 n) weighted circle/circular-arc/clique (Corollaries 2–3), more generally circle trapezoids and polygon-circle graphs (Theorems 1 and 4). Their Section 5 Lemmas 20–21 and the persistent outer segment tree implement exactly the scalar range-add and true-min chmax collapsed lazy primitive independently rediscovered here. Credit their prior algorithm; do NOT claim novelty of that primitive or those previously solved bounds. Their Sections 1.1 and 1.3 explicitly state that a subquadratic weighted core-size bound was not known, and mention the O(n) WLIS core question. The structural core bound and explicit extraction via newly created absolute jump values here are separate contributions, as are the general sparse weighted alignment transitions with many diagonals per column / horizontal reward bands, and the arbitrary rectangle oracle via normalized planar valley, adjacent-floor interpolation, and stored-root component decomposition. Cite Koo–Moschetti for the lazy technique in all manuscript uses.

Focused primary-source comparison found Tiskin's rational fixed-score expansion and unit-Monge results, Gawrychowski–Gorbachev–Kociumaka (ESA 2025, arXiv:2408.04613) core-sensitive multiplication, Gorbachev–Kociumaka (STOC 2025) integer-cost core bounds O(W times perimeter), Gorbachev (arXiv:2610.01311v2) approximation schemes for general arbitrary-real dense boundary cores, Carmel–Tsur–Ziv-Ukelson (CPM 2016, DOI 10.4230/LIPIcs.CPM.2016.17) almost-Monge nonplanar bridge extension with bounded integer costs/dense-grid time, and Sakai (TCS 2022, DOI 10.1016/j.tcs.2022.02.004) quadratic-time unit substring-substring oracle. No identical sparse arbitrary-real explicit supplied diagonal plus horizontal-band model theorem was located in this follow-up search. Claim the actual scope, not subquadratic for dense full edit-distance input.
