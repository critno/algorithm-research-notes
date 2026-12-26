# A four-dimensional Hopcroft reduction for exact bichromatic Euclidean closest pair

## Summary and exact scope

The planar point-line incidence decision problem (Hopcroft's problem) reduces in linear time to common-threshold bichromatic Euclidean closest pair (equivalently unit-spherical emptiness) in dimension **four**, for integer or rational input with bounded bit length. The reduction preserves O(log U) coordinate bit length when input numerators/denominators and integer line coefficients have magnitude <=U. It also gives a real-input reduction using a formal infinitesimal, with constant overhead for the standard bounded-degree, constant-arity geometric predicate model (or bounded-degree algebraic decision trees on normalized line-input coordinates). It does not automatically give a reduction for an unrestricted real-RAM with unbounded-degree computations.

This advances the usual d>=5 reduction cited in Gan–Tao SIGMOD 2015 / TODS 2017 and in the three-dimensional EMST preprint of Dec 23, 2026. No unconditional n^{4/3} general real-RAM lower bound is claimed. The implication is conditional: a sufficiently fast 4D exact BCP algorithm in the relevant model/coordinate regime would give a corresponding algorithm for Hopcroft incidence detection. The usual conjectured n^{4/3} complexity remains a conjecture, with Erickson's unconditional lower bound only for the restricted partitioning algorithm model. The integer coordinate version and real geometric model are distinguished below. This result gives no lower bound for 3D BCP.

## 1. Algebraic gadget

Represent a planar line by

 a x + b y + c = 0,     a²+b²=1.

For p=(x,y) put r²=x²+y² and ell=ax+by+c. Choose a positive small parameter mu; let A=1/(4mu²). Map each planar point to the red 4-vector

 P=(x, y, mu(x²-y²), 2mu xy).

For each line, define the auxiliary blue 4-vector

 Q=(-2ac, -2bc, -(a²-1/2)/mu, -ab/mu).

Then, using a²+b²=1,

 ||P||² = r² + mu² r⁴,
 ||Q||² = 4c² + [(a²-1/2)² + a²b²]/mu² = A+4c²,

and

 ||P||² - 2<P,Q> = 2(ell²-c²) + mu² r⁴.

Thus the base squared distance is

 ||P-Q||² = A + 2c² + 2ell² + mu² r⁴.        (1)

The nuisance term 2c² depends on the line. Without compensating it, (1) only yields a variable-radius emptiness reduction. The key is that Q has huge squared norm A+4c², while the planar point's norm is moderate. A tiny radial adjustment of Q changes its squared norm by the required amount, with only tiny error on its cross inner product with P.

Use the polynomial-in-mu scaling

 s = 1-c²/A = 1-4c² mu²,

and actually map the line to B=sQ. For mu sufficiently small, s>0. Expanding directly,

 ||P-B||²
 = s²||Q||² - 2s c² + 2s ell² + (1-s)r² + mu² r⁴
 = A + 2s ell² + E,                             (2)

where

 E = mu² r⁴ + (1-s)r² - 5c⁴/A + 4c⁶/A².      (3)

Indeed s²(A+4c²)-2s c²=A-5c⁴/A+4c⁶/A². Every term of E is O(mu²) for any fixed planar point and line. The coefficient 2s of ell² tends to 2 as mu→0.

For an alternative with nonnegative error use t=c²/(A+3c²), s=1-t. Then s²||Q||²-2s c²=A+||Q||² t², and E=mu²r⁴+t r²+||Q||²t² >=0. This Newton-step variant is convenient for numerical estimates but the polynomial scaling above is preferable for formal infinitesimals.

## 2. Explicit linear-time integer/rational reduction with a common threshold

First suppose x,y and unnormalized integer line coefficients a0,b0,c0 have absolute value <=U, U>=1. Assume a0,b0 are not both zero; malformed lines can be removed/handled separately. Normalize by sqrt(a0²+b0²). The normalized a,b,c need not be computed using square roots: the only quantities used in Q and s are ac=a0c0/(a0²+b0²), bc, a², ab and c², all rational with constant-size formulas.

Set

 mu = 1/(100 U³),
 A = 2500 U⁶,
 delta = 1/(4 U²),
 T = A+delta.

For every point and line, r²<=2U² and c²<=U². We have s>=1-1/(2500U⁴)>0.999. The absolute value of E is bounded, using (3), by

 4U⁴/(10000 U⁶) + 2U⁴/(2500 U⁶) + 5U⁴/(2500 U⁶)
 + 4U⁶/(2500² U¹²)
 < 0.004/U².

(Each bound is intentionally loose.) If the planar point lies on the line, ell=0 and (2) is strictly below T. If it does not, a0x+b0y+c0 is a nonzero integer whose square is at least 1. Hence

 ell² >= 1/(a0²+b0²) >= 1/(2U²),

and (2) is greater than A+(0.999-0.004)/U² > T. Therefore

 there is a planar incidence  <=>  min_{red P,blue B} ||P-B||² < T.

All distances are uniformly separated from T on both sides. The number of points is unchanged; there is one red point per input point and one blue point per input line. Compute U by a linear scan and then all coordinates independently in O(n) arithmetic operations. No square roots, incidence enumeration, or numerical precision search. All output coordinate numerators and denominators, and T, have O(log U) bits (constant many operations with polynomials in integer input of bounded degree). If U is polynomial in n, the input and output are O(log n)-bit rational coordinates. Distinct original points produce distinct P. Lines can be canonicalized and duplicate geometrical lines removed if desired; opposite normal choices produce the same Q and B, and distinct lines give distinct blue points because the norm of the last two B coordinates determines s and their direction determines (a,b) modulo sign, after which first coordinates determine c. The red and blue points are well separated in scale, so sets do not coincide.

If the original points have rational coordinates with numerators and positive denominators <=U, and lines have integer coefficients <=U (clear each line's three denominators first, increasing U by a fixed power at most), then a nonzero ell² >=1/(2U^6), because it is a nonzero integer divided by two point denominators and by sqrt(a0²+b0²). Choose mu=1/(100 U^5), A=2500 U^10, delta=1/(4U^6); the same error estimate gives |E|<0.004/U^6, s>0.999, and the same strict decision equivalence. Again all bit lengths are O(log U).

**Unit radius if required.** An input common squared threshold need not be a perfect rational square; if the target algorithm specifically requires unit-radius spheres and arithmetic without radicals, take rational radius R=1/(2mu)+mu*delta instead. Then R²=A+delta+mu² delta² lies well inside the proved gap. Divide every coordinate by common R; this yields the same instance with distance threshold 1 and rational coordinates.

**Integer-coordinate BCP if required.** The rational output can be rounded to a common fine integer lattice without losing the gap. In integer-input case all output coordinates have magnitude O(U³) and squared distance separation from T is Omega(U^-2). Choose integer scale S=C U^6 for a sufficiently large fixed even C (e.g. 10^8), map each coordinate z to the nearest integer of Sz. The error after dividing back by S is at most 1/S per coordinate, hence every squared distance changes by O(U³/S)=o(U^-2) with this choice. Compare integer squared distance against S²T (which is an integer, since S is an even multiple of U). Coordinate magnitudes O(U^9), still O(log U) bits. Rational-input version similarly uses S=C U^12, since coordinate magnitude O(U^5) and gap Omega(U^-6). On the word RAM integer division/rounding of these constant-word-size rational expressions costs constant time, or a binary search within O(log U) comparisons if only elementary exact arithmetic/comparisons are allowed. This variant does not rely on unit-time lcm of all denominators. Tiny additional rational perturbations within the gap can enforce coordinate distinctness if a target formulation demands it.

## 3. Arbitrary real Hopcroft, with a model restriction explicitly stated

The same transformation uses only finitely many real input points and normalized lines. Take mu to be a positive formal infinitesimal epsilon, and set common threshold

 T(epsilon) = 1/(4epsilon²) + epsilon.

In the incidence case ell=0, (2) has distance A+O(epsilon²), which is strictly below T for sufficiently small positive epsilon. In the non-incidence case ell²>0 is a fixed real number and s→1, so distance A+2ell²+O(epsilon²) strictly exceeds T for sufficiently small epsilon. Since the instance is finite, both assertions hold simultaneously for all pairs at all sufficiently small positive epsilon. As in Section 2 one can set common rational radius R=1/(2epsilon)+epsilon² and divide coordinates if a fixed unit threshold is wanted.

The transformed coordinates are Laurent polynomials in epsilon of fixed degree (each uses a fixed set of normalized input coefficients), and the threshold is Laurent polynomial too. Every geometric comparison involving a fixed number of these coordinates and a polynomial/rational expression of bounded degree can be evaluated symbolically by taking the sign of its first nonzero Laurent coefficient; constant-factor arithmetic overhead suffices. Thus a geometric 4D BCP decision algorithm whose real predicates are bounded-degree and constant-arity transfers to real planar Hopcroft with the same asymptotic operation count in this model, plus linear setup. It does not matter if the algorithm chooses arbitrary adaptive combinatorial branches: each resulting branch agrees with an actual sufficiently small positive epsilon.

For a conventional fixed-degree polynomial algebraic decision tree with normalized (a,b,c) input coordinates, even if a query polynomial involves many input coordinates, each substituted expression has bounded Laurent degree and each coefficient is a bounded-degree polynomial in the original normalized coordinates. Therefore the decision-tree depth increases only by a constant factor, under its usual convention that one bounded-degree polynomial sign test is a step. Transforming arbitrary real line coefficients to the normalized representation takes O(n) arithmetic with square roots, or one may explicitly state the normalized-line model. If using arithmetic RAM operations of unbounded degree, expanding arbitrary intermediate Laurent expressions might require growing work. Do not claim a linear ordinary real-RAM reduction for arbitrary real inputs.

The integer/rational proof of Section 2 is an ordinary numerical reduction, with a chosen explicit mu, and does not have the above predicate restriction. Conversely, choosing mu numerically from input magnitude alone cannot handle unrestricted real inputs: a nonzero incidence residual may be arbitrarily small, which is why the infinitesimal model is separated.

## 4. Significance and precise prior comparison

* Jeff Erickson, On the Relative Complexities of Some Geometric Problems, CCCG 1995, https://cglab.ca/~cccg/proceedings/1995/Paper15.pdf and longer version https://jeffe.cs.illinois.edu/pubs/pdf/relative.pdf . He introduces formal infinitesimal transformations for bounded-degree algebraic decision trees, explicitly distinguishing algebraic computation trees/real RAM, and discusses relationships among Hopcroft, halfspace emptiness, spherical emptiness, BCP and EMST. His standard squared-incidence (Veronese) lift uses six homogeneous coordinates (five affine dimensions).
* Junhao Gan and Yufei Tao, DBSCAN Revisited: Mis-Claim, Un-Fixability, and Approximation, SIGMOD 2015, https://www.cse.cuhk.edu.hk/~taoyf/paper/sigmod15-dbscan.pdf , Lemma 3 cites Hopcroft-hardness of unit spherical emptiness in d>=5. Their TODS 2017 journal article https://www.cse.cuhk.edu.hk/~taoyf/paper/tods17.pdf retains the d>=5 distinction. The 4D case was treated as a separate conjectural difficulty. Our perturbative radial compensation demonstrates a reduction in d=4 in the explicitly specified models, not a universal transformation between arbitrary-real unrestricted RAMs.
* Timothy Chan and David Zheng, Hopcroft's Problem, Log-Star Shaving, 2D Fractional Cascading, and Decision Trees, SODA 2022 / 2023 journal, https://doi.org/10.1137/1.9781611977073.10 . Their O(n^{4/3}) planar incidence algorithm matches the conjectured (not general proven) exponent, and their randomized 3D/4D BCP and EMST O(n^{4/3}) bounds predate the 2026 3D breakthrough.
* Kangke Cheng, Guanlin Mo, Hu Ding, Euclidean Minimum Spanning Trees in Three Dimensions in Near-Linear Time, arXiv:2612.39536v1, Dec 23 2026, https://arxiv.org/html/2612.39536v1 . Appendix H explicitly cites Hopcroft-hardness from dimension 5 and notes it does not apply in dimension 3. Their new static exact 3D Las Vegas nearlinear algorithm is consistent with the reduction here. Our separate deterministic static nearlinear 3D algorithm likewise does not contradict it.

An o(n^{4/3}) 4D BCP algorithm for O(log n)-bit integer/rational coordinates implies o(n^{4/3}) integer/rational Hopcroft on the corresponding bounded coordinate regime, modulo the exact preprocessing cost above (linear word operations for bounded O(log n) bits; O(n log n) also negligible). In the real bounded-degree geometric predicate regime, it implies the usual real-input Hopcroft algorithm with the same n-exponent and no numerical bit restrictions. This supplies a clear conditional barrier for four-dimensional geometric algorithms, not a theorem proving Hopcroft's conjectured exponent. It does not give a bound on (1+constant)-approximate BCP: the relative gap in Section 2 is inverse-polynomial in U.

For EMST the same implications follow because an exact EMST of the combined colored points necessarily contains an exact nearest red-blue edge (cut property). For DBSCAN and threshold connectivity, Gan–Tao's MinPts=1 reduction gives the corresponding consequence. For fully dynamic 4D NN/BCP, a hypothetical nearlinear build plus polylog updates/queries gives a nearlinear static solver either by n insertions or by using each line-query blue point one at a time against a fixed red set. These consequences need no new geometric construction.

The conceptual reason dimension four is sufficient here is that after normalizing a line, its squared-distance quadratic decomposes into a universal isotropic term x²+y² and two trace-free quadratic features x²-y², 2xy, plus the two linear coordinates. The apparent line-dependent sphere radius is removed by the huge-norm blue scaling trick. The universal isotropic term is supplied by the red vector's squared norm itself; hence no extra coordinate is needed for it. The remaining residue is second order in the chosen small parameter.
