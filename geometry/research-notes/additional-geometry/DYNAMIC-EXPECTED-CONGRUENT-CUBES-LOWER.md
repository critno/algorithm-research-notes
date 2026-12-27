# Dynamic expected coverage of congruent cubes: OuMv lower bounds

## Statement and relation to deterministic union

For every fixed d >= 2, assume the OuMv_d hypothesis of Jin and Xu, STOC 2022 (https://arxiv.org/abs/2202.11250). The dynamic expected volume of independently active congruent axis-aligned cubes in R^d requires
\[
  \max(t_u,t_q)=N^{1-1/d-o(1)}
\]
under the usual polynomial preprocessing and amortized-time conventions of this hypothesis. Here N is the maximum number of stored cubes. More precisely, simultaneous bounds O(N^{1-1/d-epsilon}) contradict OuMv_d for every fixed epsilon>0. In dimension two, the ordinary OMv conjecture suffices (its standard implication to OuMv is enough). The result applies to fully dynamic insertions/deletions and a multiset of cubes (independently active coincident copies). It holds with only two activation probabilities, p and 1, where p=1/(r^d+1) and N=O(r^d) in the reduction. All coordinates are polynomially bounded integers; alternatively rescale all cubes to literal unit side length with rational coordinates. It is robust to inverse-polynomial additive output error, so this is not a lower bound obtained by hiding exponentially many bits in a real number.

The analogous statement is true for expected discrete coverage of a fixed set of deterministic red points and dynamic stochastic congruent cubes. In fact there one can take only a single common activation probability p=1/(r+1) in the fully dynamic case or p=1/(r²+1) in the incremental case, no fixed stochastic baseline cubes at all, and N counts both red points and blue cubes.

For d=2 this contrasts sharply with our deterministic exact comparable-square discrete union count, which can be maintained in polylogarithmic time, and with the known planar continuous comparable-square polylogarithmic techniques. Independence probabilities are not a trivial additional weight: expected coverage encodes multiplicative overlap rather than just Boolean union.

The primary comparison is Yildiz, Foschini, Hershberger, and Suri, “The Union of Probabilistic Boxes: Maintaining the Volume”, ESA 2011, https://sites.cs.ucsb.edu/~suri/psdir/esa11.pdf, Theorem 3 and §5: dynamic expected continuous volume in O(N^((d-1)/2) log N) amortized update, constant query; analogous discrete result via tiny boxes. Thus at d=2 their general upper exponent is conditionally tight even when every box is congruent. The new result here is the congruent-shape lower-bound gadget, not the ESA upper bound. Focused primary search found no previous matching stochastic-congruent lower bound; no absolute novelty assertion is made.

## 1. OuMv_d model

Preprocess an arbitrary binary tensor A indexed by [r]^d, in polynomial time. Each online query provides d binary vectors v_1,...,v_d of length r. Before receiving the next query, return whether
\[
  Z=\sum_{i\in[r]^d} A_i\prod_{a=1}^d v_a[i_a]
\]
is nonzero. For r online queries, the hypothesis prohibits O(r^{d+1-epsilon}) online running time for fixed epsilon>0. For d=2 the standard OuMv consequence of OMv suffices (Henzinger et al., STOC 2015, https://people.csail.mit.edu/virgi/6.s078/papers/omv.pdf). Our reductions recover the entire integer Z, stronger than the required Boolean output. They use O_d(r) updates and O_d(1) volume queries per online tuple, hence would take O_d(r^{d-d epsilon}) per tuple if both dynamic bounds were O(N^{1-1/d-epsilon}), with O(r^d) objects. Preprocessing depends only on A. This contradicts the stated hypothesis after r tuples.

## 2. Common local cube gadget

Fix C=[0,r]^d and L=2r. Each cell has volume one, indexed by i in [r]^d, with a coordinate interval [i_a-1,i_a]. All boundary conventions concerning equality can be ignored in continuous volume. Each product of coordinate prefixes [0,c], suffixes [c,r], or full intervals [0,r] of C is the intersection of C with a side-L cube: choose, respectively, [c-L,c], [c,c+L], or [0,L] along that axis. The resulting cubes lie in D=[-L,r+L]^d. Empty prefixes/suffixes give empty interior intersections.

For discrete red points use interior cell centers (i_a-1/2) and the same gadget, so no ambiguity on slab boundaries. In this model faces may be closed.

For each selected index j with v_a[j]=1, insert two independent stochastic side-L cubes: one covers within C exactly the prefix x_a <= j-1, and the other exactly the suffix x_a >= j, both full in every other coordinate. At a cell i, precisely one of the two cubes covers it when i_a != j, and neither covers it when i_a=j. If k_a=sum_j v_a[j], the total stochastic covering multiplicity contributed by this vector family at cell i is k_a-v_a[i_a]. Every cube has common activation probability p and survival probability q=1-p. The uncovered probability is multiplied by q^(k_a-v_a[i_a]).

Any vector family may be toggled by O(r) edits. We use all 2^d subsets of vector families in a query, clearing the preceding tuple’s cubes first. In each subset S, define K_S=sum_{a in S} k_a. Let U_S be the expected uncovered measure inside C, or the expected count of uncovered red points. Define normalized query result F(S)=U_S/q^K_S. For either version, a baseline cell/point survival b_i independent of the vectors gives
\[
 F(S)=\sum_i b_i\prod_{a\in S} q^{-v_a[i_a]}.
\]
By the elementary product expansion, the alternating sum
\[
 \Delta=\sum_{S\subseteq[d]}(-1)^{d-|S|}F(S)
 =\sum_i b_i\prod_{a=1}^d(q^{-v_a[i_a]}-1)
 =t^d\sum_i b_i\prod_{a=1}^d v_a[i_a],\qquad t=p/q.
\]
The last equality uses that every v entry is zero or one. Since d is constant, the total operations for all subsets remain O_d(r) updates and O_d(1) queries. This also works if the same family is repeatedly deleted/reinserted: instances are independent, and only expectation under the current set is used.

## 3. Discrete reduction

For each A_i=1, place one permanent deterministic red point in cell i. There are no other red points, and no baseline blue cubes. Write b_i=A_i. The data structure reports expected covered red count, so U_S is the fixed number of red points minus that output. The preceding identity now gives
\[
 Z=\Delta/t^d.
\]
Choose p=1/(r+1), so 0<p<1 and q^(dr) is at least an absolute positive constant depending only on d. Every query normalization is bounded. The signal t^d=r^{-d}; an error O_d(r^{-d}) with a sufficiently small constant in each raw expected count suffices to recover Z by rounding to the nearest integer. All coordinate and probability inputs need O(log r) bits. For exact field arithmetic the recovery needs only O_d(log r) extra arithmetic operations per online tuple for powers and O(r) total vector preparation. Finite-precision recovery needs only O(log r)-bit fractional accuracy in addition to O(log r) integer bits, with a constant depending on d. If the tensor is sparse, the total number of objects is at most O(r^d), sufficient for the lower bound.

A standard geometric kd-tree range-product/aggregate approach also suggests the usual upper exponent 1-1/d for this discrete weighted expectation model (including zero probabilities via separate zero-cover counters), but this note only asserts the lower bound without relying on a new implementation of that upper bound.

## 4. Continuous matrix/tensor encoding without red points

The goal is to encode arbitrary binary A in the survival probability over C using only congruent cubes. For each cell i with A_i=1, use the inclusion-exclusion expansion of its indicator:
\[
 {\boldsymbol 1}_{cell\ i}(x)=
 \prod_{a=1}^d\left({\boldsymbol 1}_{x_a\le i_a}
                    -{\boldsymbol 1}_{x_a\le i_a-1}\right).
\]
This is a signed sum of 2^d anchored prefix boxes P, with exactly 2^{d-1} negative and 2^{d-1} positive terms. For each positive term, insert one side-L cube representing that prefix. For each negative term -1_P, replace it by 1_{C\P}-1_C; the complement is disjoint (up to boundaries) union of at most d products of prefixes, suffixes, and full intervals, by partitioning on the first axis on which x exceeds the prefix bound. Insert one side-L cube for each component. All the inserted cubes have stochastic probability p.

Accordingly, the total covering multiplicity of the cubes inserted for cell i is exactly
\[
 2^{d-1}+{\boldsymbol 1}_{cell\ i}(x)
\]
at almost every x in C. This is an equality of nonnegative integer counts, not a subtraction of actual stochastic probabilities. Let M=sum_i A_i and B=2^{d-1}M. Summing over the encoded cells gives baseline survival q^{B+A_i} inside each unit cell i. This uses O_d(M) baseline cubes, all with side L and probability p.

All baseline and vector cubes lie in D. To make the volume outside C irrelevant, permanently add O_d(1) deterministic side-L cubes (probability one) covering D\C, without overlapping the interior of C: use the 2d axial slabs [-L,0] and [r,r+L]; in the other d-1 coordinates cover [-L,r+L] using the three intervals [-L,0], [0,L], [r,r+L], whose union is the full interval because r<L. For each slab Cartesian-product all choices of these intervals. Their cubes lie in D, cover exactly D\C up to boundary, and have no effect in the interior of C.

The data structure reports the expected covered volume of all cubes, so U_S=vol(D)-reported value is exactly expected uncovered volume inside C. Divide additionally by q^B before taking the alternating sum; this is a known scalar from the input tensor. Equivalently use b_i=q^{A_i}=1-pA_i in the common identity. Then
\[
 \frac{\Delta}{t^d}=\sum_i(1-p A_i)\prod_a v_a[i_a]
 =\prod_a k_a-p Z,
 \qquad
 Z=\frac{\prod_a k_a-\Delta/t^d}{p}.
\]
This exactly recovers the online Boolean tensor query, even though the dynamic volume is over ordinary continuous unweighted space.

Take p=1/(r^d+1). The largest exponent in the normalization is B+K_S=O_d(r^d), hence q^(B+K_S) is bounded below by a positive d-dependent constant. The desired integer Z has signal p t^d = Theta_d(r^{-d(d+1)}). Thus query values accurate within a sufficiently small O_d(r^{-d(d+1)}) additive error suffice, including the error introduced by finite arithmetic in the normalization. O_d(log r)-bit arithmetic precision is enough: evaluate powers by repeated squaring with error budget inverse polynomial, account for O(r^d) maximum volume and polynomially conditioned formulas, and round the resulting integer. For exact field arithmetic no precision argument is required. In dimension two the signal is Theta(r^{-6}), not exponentially small.

Integer corners have magnitude O(r). For literal unit cubes rescale by L, obtaining O(log r)-bit rational coordinates and a known common volume factor L^{-d} in every query. This changes the requested additive tolerance by another polynomial factor only. If coincident stochastic copies are disallowed, either combine coincident copies into one with survival q^count (not preserving the two-probability property), or perturb the cube corners by distinct rational translations of sufficiently small polynomial magnitude. The latter preserves congruence, the two probabilities, and the lower bound: expected union volumes of two configurations differ by at most the sum of symmetric-difference volumes of their individual cubes, under the shared-activation coupling. Each translation of size at most delta has symmetric-difference volume O_d(L^{d-1} delta); choose delta sufficiently smaller than r^{-d(d+1)}/(N L^{d-1}) so all queried expected volumes remain within the tolerated error. Distinct translations of polynomial bit size in this range exist for O(r^d) cubes. The fixed deterministic padding can likewise be perturbed if necessary, using exactly the same coupling bound. The finite-precision recovery formulas use the ideal unperturbed D, and tolerate the corresponding absolute difference even if perturbed boxes extend outside it.

## 5. Simpler planar grounded-rectangle obstruction

Even deterministic exact dynamic area of arbitrary 1-grounded planar rectangles has an ordinary OMv sqrt N obstruction. Given r by r Boolean A, choose a horizontal strip for each column j, divided into r unit-width slots i. Insert baseline grounded rectangles on those slots of height 2i where A_ij=1. For a vector v, cover the entire strip of every inactive column v_j=0 with one extra tall grounded rectangle of height H=2r+2. Probe by adding a temporary global full-width grounded rectangle of height h. Its union area is sum over all slots max(h,Hslot), where inactive-slot heights are H, active-slot heights are either 2i or 0. For h=2i-1,2i,2i+1, the second finite difference of union area equals the number of active slots of height exactly 2i, namely (Av)_i: the function max(h,z) has unit discrete second difference at integer z and zero elsewhere. All inactive heights and zero heights contribute zero. Thus O(r) updates and queries per online vector compute all r coordinates, using O(r^2) rectangles and integer coordinates. The matching general planar O(sqrt N polylog) update is available from Bhore et al., ICALP 2026, https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.ICALP.2026.34. The construction has arbitrary width/height ratios; it does not contradict any congruent-square deterministic bound. Discrete grounded rectangles admit an even simpler red-grid mask: cover inactive columns with tall grounded column slabs and temporarily cover row prefixes; consecutive row-prefix query differences recover the uncovered red points in the desired row.

## 6. Scope and limitations

The main new distinction is the conditional lower bound for equal-size independent stochastic cubes, including the continuous problem with no red points and with small integer coordinates. It is not an unconditional lower bound, a lower bound for deterministic *geometric union* (p=1 only), or for constant-factor approximate expectation. The needed accuracy is inverse polynomial in N; approximate algorithms with error independent of N are not ruled out. The d>=3 exponent is the OuMv_d bound, not automatically a matching upper for continuous stochastic volume. Conversely, in d=2 it matches the 2011 upper exponent. The argument does not rely on large precision or coordinate spread; p varies inversely polynomially with r, and is not a fixed constant independent of input size. The p=1 deterministic padding is part of the continuous gadget; replacing it by q extremely small introduces a controllably small error but then uses a second nontrivial probability.

## 7. Matching directly dynamic upper for the discrete expected-count variant

There is a simple exact dynamic structure for arbitrary axis-aligned blue boxes (not merely cubes) and arbitrary red points with signed real weights. Blue box B is independently active with probability p_B in [0,1]. A red point weight may itself include that point's independent activation probability. Denote current counts by n for boxes and m for points. With real arithmetic and comparisons, deterministic amortized bounds are
\[
\begin{array}{ll}
 \text{blue insert/delete/probability change} & \widetilde O((m+1)^{1-1/d}+\operatorname{polylog}(n+2)),\\
 \text{red insert/delete/weight change} & \operatorname{polylog}(m+n+2),\\
 \text{expected weighted covered measure query} & O(1),
\end{array}
\]
using \(\widetilde O(m+n+1)\) space and preprocessing. The d=1 version has polylogarithmic blue updates. This direct point structure avoids the discrete-to-continuous tiny-box conversion of ESA 2011, and in dimension d>=3 improves the resulting general continuous-derived exponent. It also differs from the 2011 deterministic discrete union structure of Yildiz, Hershberger, and Suri: the latter's Boolean measure upper exponent is the same, and the multiplicative/zero bookkeeping here extends it to arbitrary independent activation probabilities. The chapter on uncertain boxes and points of Yildiz's 2013 dissertation (https://escholarship.org/content/qt67j3p0zv/qt67j3p0zv_noSplash_7fdd9187a96ce6a5fb34bfc62c9ad507.pdf) already states matching dynamic stochastic-discrete exponents in Theorem 3.3.8; therefore the upper bound is an alternative direct proof, emphatically not a new complexity theorem. The preceding congruent-cube lower still applies and makes that established exponent conditionally tight on this highly restricted class. In fact the dissertation's §3.4 asks whether both point and box operations can be polylogarithmic; the conditional lower here rules this out for the stochastic model even with fixed red points and congruent boxes.

### Algebraic state

For any red point x define
\[
 c(x)=\#\{B\ni x:p_B=1\},\qquad
 a(x)=\prod_{B\ni x,\ p_B<1}(1-p_B)>0.
\]
Its weighted uncovered contribution is w(x)a(x) when c(x)=0 and zero otherwise. Always c(x)>=0. A p_B=1 insertion adds one to c(x) for all points in B; deletion subtracts one. A p_B<1 insertion multiplies a(x) by q_B=1-p_B>0; deletion divides by q_B. These are exact uniform range updates, and toggling probability is deletion plus insertion.

On a kd-tree node containing red slots, maintain
\[
 c_{min}=\min c(x), \qquad W_{min}=\sum_{x:c(x)=c_{min}}w(x)a(x).
\]
An empty/live-free node has c_min=+infty and W_min=0. Merge children by taking smaller c_min and summing only W_min values at the minimum (ties sum both). Uniform range updates simply change c_min additively or W_min multiplicatively, storing separate lazy tags for the integer and scalar operations. Both tags push to children in constant arithmetic time. Empty nodes may ignore tags (their subsequent activation is only by fresh insertion into a new group, not resurrecting a tombstone). The root contributes W_min iff c_min=0, and zero otherwise. Maintain the sum of all root contributions as the global uncovered weight and separately the total weight of live points. Output their difference. Signed weights do not affect comparisons, which involve c only. A leaf stores a and c separately from w·a so weight zero does not erase the true product. Alternatively always retain a at live leaves and push tags before weight changes. Deletion simply marks the leaf empty; its old tags need not participate in any future aggregate.

### Why a static balanced kd-tree is enough

Maintain the red slots in ordinary binary-counter age groups. A new point starts a singleton; merge equal-size groups into a group of twice their historical slot count, rebuilding its balanced alternating-axis kd-tree. Construction takes O(g log g) for g slots, including all tombstones. Existing leaves have their real (c,a) states transferred exactly by pushing pending tags across the tree in O(g) time. No blue object need be scanned. Insertion of a point never enters an existing frozen group: its c,a are initialized directly via a global blue query below, so historical lazy multipliers never erroneously affect it. A point ID records its group and leaf; update these handles during rebuilding.

Each group of g slots is a static balanced kd-tree, cycling coordinates, splitting by median under lexicographic (coordinate,unique stable ID) order. For purposes of range decomposition, conceptual coordinate ranks are unique per axis; a closed geometric range corresponds to a rank interval including the entire equality group. A fixed axis-parallel query face meets at most one child on a split in that axis, and at most two children on other-axis splits. With exact median balance and cyclic axes, at depth h at most O(2^{h(1-1/d)}) nodes are cut by that face, so in d>=2 the sum over levels through ceil(log_2 g) is O(g^{1-1/d}); d=1 gives O(log(g+1)). Count also completely contained maximal children, which are at most twice the boundary-node count plus the root. Hence a blue box update performs O_d(g^{1-1/d}) push/merge/range-lazy operations per group (or O(log g) in one dimension). Tombstones do not modify splitting geometry and increase neither the indexed slot count nor the crossing proof.

There is at most one group of each power-of-two size. Therefore \(\sum_g g^{1-1/d}=O_d(G^{1-1/d})\) for d>=2, where G is total historical slots currently retained. A blue operation updates the maintained global root sum by subtracting each affected group's old contribution and adding its new one, without querying individual red points. A red deletion or weight change pushes tags along its one leaf path and rebuilds the ancestor aggregate in O(log G). Binary-counter insertion costs O(log² G) amortized beyond initialization: each slot is rebuilt at most once per size level, with O(log g) construction charge at a level.

To bound G by live m rather than total arrival history, start epochs at live capacity M=max(1,m) and rebuild all current live points when either m leaves [M/2,2M] (ignoring rounding near zero) or M red insertions have occurred since the last rebuild. This rebuild costs O(M log(M+2)) via tag push and partition of live points into binary groups; it is paid by Omega(M) red edits/inserts since the last rebuild, apart from constant-size cases. During an epoch G=O(M)=O(m+1). Rebuild never processes blue objects. Geometry, aggregate, lazy tags, point ID data, and tombstones all have O(m+1) live red space.

### New-point initialization

Maintain a standard dynamic 2d-dimensional orthogonal range-product index on blue endpoint vectors. A blue box with lower endpoint l and upper endpoint r contains x iff
\[
 l_a\le x_a,\quad -r_a\le -x_a\quad(1\le a\le d).
\]
Store additive value 1 and multiplicative value 1 for any p_B=1, and additive value 0 and multiplicative value 1-p_B for all others. The commutative aggregate operation is addition of counts and multiplication of positive reals. A dynamic orthogonal dominance range tree for constant dimension supports these operations and queries in polylogarithmic amortized time and nearlinear space, by standard weight-balanced range-tree rebuilding. It handles repeated endpoint vectors using stable IDs. At a fresh red insertion, query its exact pair (c,a), then enter the age grouping scheme. Update the blue index alongside every blue box update before processing later red operations. The only arithmetic divisions are by strictly positive q_B, and no logarithm, exponential, probability sampling, or bit-dependent step is needed. Real values may be arbitrarily small; the model is the same exact real-arithmetic model as ESA 2011, and is independent of probability magnitudes.

Thus for stochastic discrete coverage, even arbitrary dynamic red points and weights achieve the lower-bound exponent under OuMv_d (when total N and m are comparable). For continuous stochastic coverage in dimensions d>=3 the gap to the general ESA 2011 upper bound remains; no matching continuous upper is claimed.

## 8. Stronger incremental-only lower

The fully dynamic assumption in §§2–4 is unnecessary. For each enabled vector family at an online subset query, a selected index j had two cubes with ideal core predicates x_a<=j-1 and x_a>=j (interpret as x_a>j for the half-open cell partition; equality has measure zero and red points are centers). They create survival factor q^{1-v_a[i_a]} for this one selection, equivalently multiplicity 1 off cell j and 0 on it. After reading U_S, append two further cubes with ideal predicates x_a<=j and x_a>j-1, with all other axes full. Their multiplicity is 2 on cell j and 1 off it, so the four independent stochastic cubes now have combined depth exactly 2 everywhere in the core (almost everywhere for continuous area; exactly at every red center). All use the same probability p. The old group's survival multiplier becomes the known constant q², and need never be removed.

Maintain a counter H initially zero; increment by two for every selection so neutralized. At the beginning of each subset or tuple, all old vector groups have survival q^H uniformly on the relevant cells. Use
\[
 F(S)=U_S/q^{H+K_S}
\]
in the discrete version and also divide by q^B in the continuous version. Record the H appropriate to the instant each U_S is queried; H need not be the same across the 2^d subsets. The normalized F(S) values are then precisely the same as in §2, and their alternating sum still recovers Z. The deterministic padding in §4 covers all outside contributions for the whole execution.

Each activated mask requires two insertions and its neutralization another two. There are at most O_d(r) masks per tuple across 2^d subset queries, and r tuples, hence O_d(r²) new cubes over the whole incremental execution. This is O_d(r^d) because d>=2. The maximum object count therefore remains O_d(r^d). Choose p=1/(r^d+1) in the continuous case as before; H may reach O_d(r²), but q^{B+H+K_S} remains bounded below by a positive d-dependent constant. In the discrete case choose p=1/(r²+1) instead of the fully dynamic choice 1/(r+1), again keeping q^{H+K_S} bounded below. The discrete signal t^d is now r^{-2d}, still inverse polynomial; all other precision arguments are unchanged. If distinct cubes are required, perturb continuous instances by small polynomial-rational translations, sized against the total ever-inserted count; in the discrete construction perturb any coincident square/cube slightly, keeping all grid-center incidences exactly unchanged. In either case there is no ambiguity between boundary equality and a cell center.

Consequently the headline bound applies even to **incremental stochastic expected coverage/volume with amortized insertions and queries**. Preprocessing and the total precision/geometry budget are determined by r and the input tensor, with no dependence on future vectors. This strengthened statement uses the same positive-complement principle as our separate deterministic depth proof, detailed at [DYNAMIC-CONGRUENT-CUBE-MAXDEPTH-LOWER.md](DYNAMIC-CONGRUENT-CUBE-MAXDEPTH-LOWER.md).
