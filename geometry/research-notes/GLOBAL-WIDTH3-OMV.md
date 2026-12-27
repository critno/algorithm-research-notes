# Conditional square-root barrier for exact fully dynamic global width in three dimensions

## Abstract

The width of a point set P ⊂ R³ is the minimum distance between two parallel supporting planes enclosing P, i.e. min_{||n||=1}(max_p n·p − min_p n·p). We prove that even the decision version for one fixed width threshold, under arbitrary point insertions and deletions, has a conditional square-root barrier under the ordinary online Boolean matrix-vector multiplication (OMv) conjecture. There are no colors, no range filter, and the query does not supply a direction. Coordinates are polynomially bounded integers. Our row selector is implemented by two actual temporary points, while each online vector bit changes just two actual sites (constant insert/deletes).

More generally, with polynomial preprocessing, amortized update O~(N^u) and query O~(N^q) imply u+max(u,q)≥1 under OMv. In particular a data structure maintaining the value after each update (O(1) query) in O(N^(1/2−ε)) amortized update time would contradict OMv for every fixed ε>0. This is a three-dimensional global lower bound, distinct from earlier two-dimensional orthogonal *range* width constructions; it does not settle the planar global-width question. The proof uses an explicit polynomial-grid separation of all continuous directions, not only the intended discrete normals.

## 1. Problem and constants

Given an a×b Boolean matrix M and an online Boolean vector v, let
A_{ij}=0 if M_{ij}=1, and 1 otherwise;
B_j=0 if v_j=1, and 1 otherwise.
We will test the row i product bit by comparing the global width against 2R+1/2.

Set L=a+b+1≥3, T=1000 L², h=1/T, R=1000 T². For all grid row indices ℓ∈{-2a,...,2a} let y_ℓ=ℓ h, and for all grid column indices k∈{-2b,...,2b} let z_k=k h. Ordinary rows and columns are 1≤ℓ≤a and 1≤k≤b; every other label is a guard. Define the matrix weights w_{ℓk}=A_{ℓk} for ordinary pairs and 3 otherwise, and the vector weights t_k=B_k for ordinary k and 3 otherwise.

Let d_y=3Rh/4 and d_z=3Rh/8. All these scale choices are fixed once a,b are known, before the online vectors. We write a query normal with positive first component as a positive normalization of (1,y,z).

## 2. Construct actual 3D points

For each row-column label ℓ,k and each σ,τ∈{-1,+1}, put the positive-side site

P_{ℓk}^{σ,τ} = (
 R−R y_ℓ²−(R/2) z_k²+w_{ℓk}−σ d_y y_ℓ−τ d_z z_k,
 2R y_ℓ+σ d_y,
 R z_k+τ d_z).

For each column label k and τ∈{-1,+1}, put the negative-side site −Q_k^τ, where

Q_k^τ = (
 R−(R/2) z_k²+t_k−τ d_z z_k,
 0,
 R z_k+τ d_z).

All P sites are fixed matrix data. Ordinary Q sites are the only ones changed by online vector bits; replacing a weight affects two sites, so delete two and insert two. The guard Q sites never change.

Add two permanent points ±(0,0,Z), with Z=ceil(3R/(4bh)). To query row i add precisely two temporary points ±(-Y y_i,Y,0), with Y=4R/h, replacing the previous query row's two points if needed. These are regular points rather than a directional restriction in the query. Ask the width of the entire live set.

There are 4(4a+1)(4b+1)+2(4b+1)+4=Θ(ab) live points at each answered query. A row change costs at most four single-point operations, a changed vector bit at most four. Every coordinate is an integer: for instance R y_ℓ²=1000ℓ², (R/2)z_k²=500k², d_y y_ℓ=750ℓ, d_z z_k=375k, and the other linear coefficients are corresponding multiples of T. The row selector x coordinate −Y y_i=−4Ri is integral; Z is obtained by ordinary integer ceiling. Magnitudes are polynomial in L: T=O(L²), R=O(L⁴), Y,Z=O(L⁶), and all other coordinates no larger. The finite universe contains both variants of each ordinary Q site and all possible row selectors, again Θ(ab) points. Grid sites are distinct: adjacent row/column coefficients differ by fixed positive multiples of Rh even after tangent offsets; for a fixed label, its different sign choices are distinguished by y/z coordinates. Negative alternatives differ by their unit x-coordinate change. Row and z guards are far outside these cap coefficient ranges and distinct. Hence the reduction works either with indexed records or ordinary sets of distinct points, and uses O(log L) bits per coordinate.

## 3. The two tangent-envelope lemmas

Let f(y,z)=R+R y²+(R/2)z² and g(z)=R+(R/2)z². Expanding the site formula gives exactly

max_{σ,τ} P_{ℓk}^{σ,τ} · (1,y,z)
 = f(y,z)+w_{ℓk}
   −R(y−y_ℓ)²−(R/2)(z−z_k)²
   +d_y|y−y_ℓ|+d_z|z−z_k|,

max_τ Q_k^τ · (1,y,z)
 = g(z)+t_k −(R/2)(z−z_k)²+d_z|z−z_k|.

Thus each side consists of a discrete family of planes tangent to a convex quadratic surface, with small pairs of opposite tilts. The tilts have two purposes.

### Lemma 1: At an exact label point, its own weight wins

At y=y_i,z=z_j, the own positive site value is f(y_i,z_j)+w_{ij}, and the own Q value is g(z_j)+t_j. A different grid row has |y_i−y_ℓ|=s h for an integer s≥1. Its y-loss is R h²(s²−3s/4)≥Rh²/4. A different column similarly has z-loss ≥Rh²/8. As Rh²=1000, any different label loses at least 125, whereas the spread of all weights is at most 3. Therefore the intended exact own values are strict maxima over their respective side (possibly tied among the sign variants of the same site label). This applies also to guard labels.

### Lemma 2: Everywhere in the bounded grid box, the nearest labels give a lower bound

If |y−y_ℓ|≤h/2 then −R(y−y_ℓ)²+d_y|y−y_ℓ|≥0. If |z−z_k|≤h/2 then −(R/2)(z−z_k)²+d_z|z−z_k|≥0. Consequently for a nearest grid label in each coordinate, the positive-side support is at least f(y,z)+w_{ℓk} and the negative-side support, in direction −(1,y,z), at least g(z)+t_k. This covers the entire closed grid box, including half-grid boundaries with either tied label chosen. The extra tangent offsets are essential: unperturbed quadratic tangents alone could create smaller spurious values between grid normals.

## 4. All-direction separation

For a fixed row query i, let W(P) denote the ordinary global width after inserting its selector. We show

Mv has row i=1  ⇒ W(P) < 2R+1/2,
Mv has row i=0  ⇒ W(P) ≥ 2R+1/2.

All directions in R³ are accounted for, and only this single threshold is tested.

### YES

There is an ordinary column j with A_{ij}=B_j=0. Evaluate the width in direction (1,y_i,z_j)/sqrt(1+s), where s=y_i²+z_j².

First check that the extra guards and opposite-side points do not affect the exact values in Lemma 1. The row selector has raw projection identically zero in this direction. The permanent z-guard has raw support Z|z_j|≤3R/4+bh<R, while the intended support on each side is at least R. Every positive-cap site has positive raw projection at this direction; every Q site likewise has positive raw projection, so the reflected negative sites cannot interfere with the positive maxima, and the positive sites cannot interfere with the negative maxima. For a quantitative check, in the expansions of §3 one has |y_i−y_ℓ|,|z_j−z_k|≤3Lh. Even using the *worse* signs of both tilts, the entire quadratic-plus-tilt deficit is at most

R(3Lh)²+(R/2)(3Lh)²+(3Rh/4)(3Lh)+(3Rh/8)(3Lh)
 < 20 R L² h² < R/2.

Thus each raw projection exceeds R/2; the Q-only calculation is smaller. This proves opposite-side exclusion, not just equality of each cap's internal maximum.

Now Lemma 1 gives the exact width along the selected unit normal:

 [f(y_i,z_j)+g(z_j)]/sqrt(1+s)
 = [2R+R s]/sqrt(1+s)
 = 2R+ R (sqrt(1+s)−1)²/sqrt(1+s)
 ≤ 2R + R s²/4.

Since s≤L²/T², the error is at most 250 L⁴/T²=0.00025. Thus the global minimum is strictly below 2R+1/2. No numerical approximation is involved; the bound only ensures the decision gap.

### NO: the supports force every potentially small direction into the selected row's cell

Suppose, for contradiction, that some unit direction n=(n_x,n_y,n_z) has width strictly below 2R+1/2. Width is invariant under n→−n, so assume n_x≥0.

The two row-mask points have projection span 2Y |n_y−y_i n_x|. The two z-guard points have span 2Z |n_z|. Both are lower bounds on the actual width. Therefore
 |n_y−y_i n_x| < (R+1/4)/Y < 0.251 h,
 |n_z| < (R+1/4)/Z < 1.334 b h.

Using n_x≤1 and y_i≤ah, obtain |n_y|<(a+0.251)h. In particular |n_y|+|n_z| < 2Lh, so n_x=sqrt(1−n_y²−n_z²)>0.999. This simultaneously excludes n_x=0 and every near-equatorial direction with n_x close to zero; no projective chart assumption was made in deriving these bounds.

Normalize its raw chart by letting y=n_y/n_x,z=n_z/n_x. Then
 |y−y_i| < (0.251/0.999)h < 0.252 h < h/2,
 |z| < (1.334/0.999)b h < 1.336 b h < 2b h.
Hence the nearest grid row is uniquely the desired ordinary row i, not even a row-cell boundary. Choose a nearest grid column k, possibly a guard or tied between two columns. The guard range from −2b to 2b ensures such k has |z−z_k|≤h/2.

Because the Boolean product row is zero, w_{ik}+t_k≥1 for every ordinary k; for a guard column it equals 6. This remains true of both choices at a tied column boundary. Use Lemma 2 on the two sides, which supplies actual points with the indicated support lower bounds; additional points can only increase width. Therefore the width in this direction is at least

 [2R+R(y²+z²)+1]/sqrt(1+y²+z²)
 ≥ 2R+1/sqrt(1+y²+z²)
 = 2R+n_x > 2R+0.999,

contradicting width <2R+1/2. This proves the NO implication and completes the all-direction analysis. Equality at the chosen decision threshold may be treated as NO; the YES implication has a strict gap. A squared-width oracle compares with (2R+1/2)² using integer or constant-word rational arithmetic.

## 5. Online reduction and preprocessing

Consider r×r OMv. Partition into rectangular blocks with a rows and b columns, padding incomplete blocks by zero bits. Build one independent geometric dynamic structure per block: matrix P sites, initial vector markers, guards, and an initial row mask. Use the dynamic preprocessing bound for N=Θ(ab) live points; if initialization is only by insertions, charge that polynomial initialization as preprocessing. Each scope can be fixed in advance, including the finite universe.

For each of the r incoming vectors and each block: update its b ordinary vector markers (at most 4b operations; unchanged bits may be skipped); then for each of its a rows change the row mask in O(1) point edits and query the global width, OR the answer over all blocks of the same row. Return all row bits before seeing the next vector. There are O(r²/(ab)) blocks. Thus the online time, including operation construction and output assembly, is

 O~(r³/a · U(N) + r³/b · (U(N)+Q(N))),

where U,Q≥1 denote amortized per-edit and query costs. There are polynomially many operations and all geometry updates and threshold tests require constant-word arithmetic or a polylog factor at worst. No postprocessing depends on the unknown future vector. Polynomial preprocessing O(N^p) costs overall O~(r² (ab)^{p−1}), plus O(r²) to read the matrix and construct sites. Take p≥1 without loss of generality.

Suppose U(N)=O~(N^u), Q(N)=O~(N^q) with u+max(u,q)<1. Choose a constant α strictly between u and 1−max(u,q). Fix a sufficiently small constant η>0 (depending on p and the strict exponent gaps) and let a=ceil(r^{αη}), b=ceil(r^{(1−α)η}). Then N=Θ(r^η) up to rounding. The two online exponents are at most

 3−η(α−u), and 3−η(1−α−max(u,q)),

both strictly below 3. Preprocessing is exponent 2+η(p−1), strictly below 3 if η is small enough. This gives a truly subcubic algorithm for ordinary OMv, contradiction. The same accounting applies to amortized updates across each block's whole operation sequence. A randomized structure with bounded error per answer can be amplified with a logarithmic number of independent copies and a union bound over the polynomial number of tests, in the usual randomized OMv model.

For an algorithm maintaining the width after every update, Q=O(1), so u<1/2 is forbidden. Conversely this proof does not assert a matching upper, a lower bound for the two-dimensional global problem, or an unconditional RAM lower bound. It applies to ordinary OMv in the corresponding machine model: polynomial integer coordinates and threshold arithmetic require only O(log r)-bit words. A real-RAM oracle may also be used as a reduction, but a word-RAM conjecture alone should not be claimed to rule out a stronger unrestricted real-RAM model; state the usual model alignment.

## 6. Prior and scope

The geometric upper-bound context is Chan, A Fully Dynamic Algorithm for Planar Width, SoCG 2001/DCG, https://tmc.web.engr.illinois.edu/wid.pdf . It obtains O(sqrt(n) log³ n) amortized online insertion/deletion for global planar width and explicitly leaves sub-square-root planar width open, as well as dynamic 3D width. The 2025 paper Minimum-width double-slabs and widest empty slabs in high dimensions (https://www.sciencedirect.com/science/article/pii/S0925772125000112) summarizes the substantially harder static 3D width bound circa that work. Earlier 2D dynamic range-width lower-bound construction in this research repository is explicitly about a moving geometric range selecting matrix rows; it does not imply this global result.

For related conditional dynamic geometry lower bounds see J. Dallant and J. Iacono, Conditional Lower Bounds for Dynamic Geometric Measure Problems, ESA 2022, https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.ESA.2022.39, especially their dynamic measure problem list. The conjecture used here is Henzinger, Krinninger, Nanongkai and Saranurak, Unifying and Strengthening Hardness for Dynamic Problems via the Online Matrix-Vector Multiplication Conjecture, STOC 2015. A focused literature check did not find this explicit global 3D width encoding in prior work; this is not an exhaustive priority claim.

The structural distinction from the planar range-width gadget is that the two coordinates of the 3D direction chart permit independent row restriction (by a single actual symmetric point pair) and column bit updates (by one column's two sites). In the planar angular chart there is only one degree of freedom, so this proof is genuinely three-dimensional. The exact decision gap is constant additive relative to a large baseline; no constant-factor approximation lower bound is claimed.
