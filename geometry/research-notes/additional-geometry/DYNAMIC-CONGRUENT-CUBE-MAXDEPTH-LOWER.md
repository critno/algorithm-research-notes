# Dynamic maximum depth for congruent cubes: incremental conditional lower bounds

## Main theorem

Fix d>=2. Assume the OuMv_d hypothesis of Jin and Xu (STOC 2022; https://arxiv.org/abs/2202.11250), and in d=2 use the ordinary OMv conjecture via its standard OuMv consequence (Henzinger et al., STOC 2015; https://people.csail.mit.edu/virgi/6.s078/papers/omv.pdf). Then dynamic maintenance of the exact greatest depth of a point in a family of congruent closed axis-aligned d-dimensional cubes in all of R^d cannot simultaneously have amortized insertion and query costs O(N^{1-1/d-epsilon}) for any fixed epsilon>0, with polynomial preprocessing. This holds even in the incremental-only model; it therefore also holds in the fully dynamic model. Coordinates can be distinct cubes with polynomially bounded integer corners and common side length, hence word-RAM inputs. N is the maximum number of inserted cubes. The query returns merely the maximum depth number, not a witness.

In d=2 the result matches the existing general rectangle upper exponent 1/2 from “Dynamic Maximum Depth of Geometric Objects”, SoCG 2025 (https://drops.dagstuhl.de/storage/00lipics/lipics-vol332-socg2025/html/LIPIcs.SoCG.2025.77/LIPIcs.SoCG.2025.77.html), and Bhore et al., ICALP 2026 (https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.ICALP.2026.34). Dallant and Iacono, ESA 2022, full version https://arxiv.org/abs/2112.10095, §4.1 Lemmas 24–25, already prove the matching OMv exponent for dynamic arbitrary squares, including the incremental amortized case. Their geometric selection uses both unit squares and larger blockers. The contribution here is enforcing **one common side length for every object**, across all dimensions, even under incremental amortization. A focused search found no equivalent previously published unit/cube restriction; novelty should be stated as this precise strengthening, not as the first depth lower bound.

The result also contrasts conceptually with deterministic continuous union area of comparable squares (known polylog techniques) and our deterministic discrete weighted coverage polylog structure: depth keeps exact multiplicities instead of merely their positivity.

## 1. Algebraic encoding of binary tensor by integer multiplicities

Let A be an arbitrary r by ... by r binary d-tensor, preprocessed before the online queries. Fix the core C=[0,r]^d. Write i(x) for the unique cell index in [r]^d for x in (0,r]^d, using the half-open convention i_a-1 < x_a <= i_a. Denote the center of cell i by x_i=(i_1-1/2,...,i_d-1/2).

At first work conceptually with prefix x_a<=c, suffix x_a>c, and unconstrained coordinate predicates, restricted to C. Any conjunction of these predicates in different axes is realized, as an upper envelope at all points and exact indicator at the cell centers, by a single congruent closed cube. Explicit geometric realization appears in §4. In particular the desired predicates may have empty intersection; such cubes still cause no issue.

For every i with A_i=1, write its cell indicator as
\[
 {\boldsymbol1}_{i(x)=i}=\prod_{a=1}^d
  ({\boldsymbol1}_{x_a\le i_a}-{\boldsymbol1}_{x_a\le i_a-1}).
\]
Expand into 2^d signed prefix-product terms P. Replace every negative term
\[
 -{\boldsymbol1}_P={\boldsymbol1}_{C\setminus P}-1
\]
with the complement indicator and a constant -1. The complement of a prefix product is a disjoint union of at most d mixed prefix/suffix/full products: partition by the first axis where the prefix predicate fails. Thus we obtain a multiset of O_d(1) positive product terms whose total multiplicity is exactly
\[
 2^{d-1}+{\boldsymbol1}_{i(x)=i}.
\]
Use one physical cube per positive product term. There are M=sum_i A_i ones and B=2^{d-1}M. At every point of the core the physical baseline multiplicity is at most B+A_{i(x)}, with equality at every cell center. Crucially there are no negative weights or deletions in this baseline; the minus signs were only an algebraic construction of positive coverage multiplicity relative to a known common offset. O_d(r^d) cubes suffice.

## 2. Online query for d binary vectors

An OuMv_d query provides v_1,...,v_d in {0,1}^r and asks whether there exists i with A_i=1 and all v_a[i_a]=1. For every axis a and every nonselected index j (v_a[j]=0), insert two *exclusion mask* cubes whose core predicates are x_a<=j-1 and x_a>j, with other axes unconstrained. At a cell i their aggregate ideal multiplicity equals 1 unless i_a=j, in which case it is 0. If k_a is the number of zero entries of v_a, these masks contribute
\[
 k_a-(1-v_a[i_a])=k_a-1+v_a[i_a]
\]
at that cell. The expression is zero when k_a=0, as then every entry is one.

Let an additional common offset H represent all masks left over from earlier queries (§3), and let P be the padding depth in C (§4). The active cubes' physical depth is at most
\[
 P+B+H+\sum_{a=1}^d k_a
   + A_{i(x)}-\sum_{a=1}^d(1-v_a[i_a(x)])
\]
throughout the padded core, with equality at the centers. Thus the maximum depth equals
\[
 P+B+H+\sum_a k_a+1
\]
if and only if the OuMv_d answer is yes. In a no instance the depth is at most this threshold minus one. The threshold is a known integer. Padding guarantees no point outside the core can satisfy a larger depth; no spatial range query is assumed.

Only O_d(r) insertions and one exact depth query are required for a tuple. This computes the Boolean output before the next tuple arrives.

## 3. Incremental undo by positive complements

We must remove the effect of a tuple before the next one, but genuine deletions are unavailable in the incremental model. An exclusion mask for axis a, index j was two slabs representing
\[
 {\boldsymbol1}_{x_a\le j-1}+{\boldsymbol1}_{x_a>j}
 =1-{\boldsymbol1}_{i_a(x)=j}.
\]
Append two new slabs for the same a,j, with predicates x_a<=j and x_a>j-1. Their multiplicity is
\[
 1+{\boldsymbol1}_{i_a(x)=j}.
\]
The full four-slab group therefore contributes exactly 2 everywhere in the ideal core. Each physical individual slab is a subset of its ideal predicate in the core, and exact at the centers. Summing preserves the required upper/equality invariant: the group's physical contribution is at most 2 everywhere and exactly 2 at every center. Hence it can remain forever if H is increased by 2. The common offset is exact in the conceptual depth score and need not be represented by a literal extra cube.

After answering the online tuple, perform this undo for all its excluded indices, before accepting the next tuple. This is another O_d(r) insertions. There are exactly r online tuples in the hypothesis, so the total number of mask and undo cubes is O_d(r²), bounded by O_d(r^d) for every d>=2. The preparation and total future padding budget depend only on r, not on any unknown future vector entries.

## 4. Exact closed geometry, polynomial coordinates and global padding

### 4.1. Stable core predicates despite closed faces and distinct cubes

Use a common side length L=2r (for constant r handle the trivial case separately). Take a fixed small rational eta=1/16. For prefix x_a<=c, realize it by [c-eta-L,c-eta]; for suffix x_a>c, by [c+eta,c+eta+L]; for full coordinate use [-r/2,3r/2]. Each axis interval has length L. For points x in (0,r]^d, the prefix/suffix interval is contained in its required ideal predicate. All cell centers have distance at least 1/2 from integral predicate cut positions, so the cube realizes the ideal product *exactly* there. Degenerate prefixes at c=0 and suffixes at c=r are fine (no center hits them). In the full-axis case every core point is contained.

If duplicate cubes are disallowed, give each emitted instance a unique sufficiently small rational translation (say in the first coordinate, with magnitude <eta/4). This preserves all subset relations and center equalities. Distinct original placements have separated coordinates by a constant, since cut positions are integers or half-integers with fixed eta offsets; if two original placements happen to be identical, the different translation distinguishes them. We know a polynomial upper bound O_d(r^d) on all baseline and future mask instances, so can preallocate an O(r^{O(d)}) denominator for distinct tiny offsets. They can be assigned by an advancing serial counter independent of future vector values. No geometric approximation or numerical error is used: the comparisons are exact rational bounds and the depth remains an integer.

### 4.2. Force the global maximum into the interior

Define the padded core C'=[1/4,r-1/4]^d, which excludes x_a=0 and contains every cell center. Use 2d groups of K side-L padding cubes, one group for each lower and upper face of C'. For the group associated with the lower face of axis a, all its cubes have exact lower endpoint 1/4 in that axis and span full C' in all other axes. For the upper face use exact upper endpoint r-1/4 in that axis. Such cubes exist because C' has side <L. Make every cube in each group distinct if needed by tiny translations in a different coordinate b!=a while preserving full containment of C' in that coordinate; d>=2 makes this possible. All members of a group thus have the same critical face. Groups may use different serial shifts in noncritical coordinates, chosen to avoid any other identical placement (alternatively their critical face already distinguishes them from nonpadding cubes). Offsets are chosen in a polynomially sized rational denominator range known initially. K can be a known integer > the maximum total number of baseline, mask and undo cubes ever emitted: O_d(r^d) baseline and O_d(r²) tuple masks. Set P=2dK.

Every point in C' has padding depth exactly P. Every point outside C' violates at least one of its faces, so misses all K cubes of that face group and has padding depth at most P-K. Even if it belonged to every nonpadding cube ever emitted, its total depth would be <P. In contrast all cell centers have depth at least P. This proves that the global maximum is attained in C', including all boundary possibilities, and that the core upper-bound/equality-at-centers suffices.

All corners have absolute value O(r) before rational denominator scaling, and all denominators can be chosen common and polynomial in r (including eta and 1/4). Multiply coordinates and side length by that common denominator. Then every cube has the same positive integer side length and polynomially bounded integer coordinates. Word sizes O_d(log r)=O_d(log N) suffice if the usual padding makes N=Theta_d(r^d); padding indeed has that order regardless of the tensor sparsity. If literal unit side length is desired, divide instead by L and keep polynomial-bit rationals.

## 5. Complexity and conditional conclusion

The baseline and padding are constructed in polynomial preprocessing from A and r, before all vector tuples. Total live cubes at most O_d(r^d+r²)=O_d(r^d), including all incremental undo and padding. Per tuple O_d(r) insertions, O_d(1) query, and O_d(r) other work. Across r online tuples, an amortized simultaneous dynamic time O(N^{1-1/d-epsilon}) would give total O_d(r² · r^{d-1-d epsilon}) = O_d(r^{d+1-d epsilon}) online time, contradicting OuMv_d. The online reduction is deterministic and all queried vectors are answered before later input is revealed. For randomized data structures adopt the error convention of the conjecture and amplify over the polynomially many oracle calls in the usual manner.

This is a lower bound for exact *maximum depth* over all space. It does not give the same bound for the area of ordinary Boolean union, for approximate depth with relative error independent of N, or for small maximum-depth promise. In fact the construction's padding and offsets make the maximum depth large, so it is consistent with depth-parameterized algorithms.

## Related stochastic expectation lower

A companion construction uses the same tensor cell gadget with independent activation probability p, replacing additive coverage multiplicities by survival powers q^count. Alternating sums over enabled vector families isolate the tensor product. It gives the same exponent for expected volume of congruent stochastic cubes (with inverse-polynomial additive tolerance), including continuous volume without a red point set. Unlike the deterministic depth result, that expectation reduction naturally uses insertion/deletion, because multiplicative normalization and outside padding are simpler in the fully dynamic model. See the separate expected-volume proof.
