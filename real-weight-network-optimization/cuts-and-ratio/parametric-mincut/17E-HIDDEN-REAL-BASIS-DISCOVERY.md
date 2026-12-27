# Recovering a small real coefficient basis without being given the hidden basis

## Theorem

Let x_1,...,x_N be arbitrary real numbers. Suppose it is promised that there exist d real numbers alpha_1,...,alpha_d, not necessarily rationally independent, such that each x_j=p_j dot alpha for some integer p_j in [-B,B]^d. The alpha and p_j are not supplied. For fixed d and B polynomially bounded in N, one can deterministically recover a basis beta of at most d real values and exact integer coefficient representations of all x_j of magnitude B^{O_d(1)}, in N polylog(N) field arithmetic operations and comparisons, plus fixed-dimensional bounded-integer computations of polylog bit complexity. This gives an input preparation procedure for low-real-arithmetic-rank algorithms; e.g. apply separately to intercept/capacity values and slope values for the algebraic-surrogate parametric mincut theorem.

There is no oracle for unbounded rational linear dependence. We test only bounded integer relations, by the real Frank-Tardos sign compression (arXiv:2610.10153 §3.1 as adapted in the companion note) and fixed-dimensional integer linear feasibility (Lenstra 1983). The original real values never need to be approximated to a precision depending on their magnitude or denominators. The stronger dependent-hidden-basis proof in Section 3 is not needed if the promised hidden basis is Q-linearly independent; Section 2 is the simpler special case.

## 1. Bounded relation testing and greedy selection

Given s real numbers b_1,...,b_{s-1},x with s<=d+1, and a bound H, find an integer relation

q x = sum_i n_i b_i,
1<=q<=H, |n_i|<=H,

or certify none exists with those bounds.

Apply the real Frank-Tardos integer sign replacement to the vector (b_1,...,b_{s-1},x) with test coefficients bounded by H. The sign of every dot product, including exact zero, is preserved. Now the relation condition is one integer linear equality on s integer variables plus coordinate boxes and q>=1, with integer coefficient bit length poly(d,log H). Fixed-dimensional Lenstra feasibility returns a witness or correctly says none; for fixed d this costs poly(log(H+2)) bit operations. The same method checks for a nontrivial homogeneous relation sum_i t_i b_i=0 with |t_i|<=H: test s branches with t_j>=1 (a nonzero vector can be flipped to have a positive coordinate). All certificates returned are exact relations on the actual real inputs, not numerical approximations.

Greedily process x_j, maintaining a list of selected original real values b. Set H_0=max(1,d! B^d). If the bounded relation exists, store the rational representation of x_j (all coefficient numerators and their common positive denominator bounded by H_0). If none exists, append x_j to the selected basis with its unit representation; previously stored representations are padded with a zero coordinate.

Under the promise, there are at most d selections: associate to every original value an arbitrary unknown promised integer coordinate column p_j in Z^d. If p_j is in the rational linear span of the coordinate columns of the previously selected values, choose a maximal independent subset of those columns and a nonzero square minor of it. Cramer's rule gives a rational representation whose numerators and common denominator are at most d! B^d in magnitude, hence an actual real relation within the tested bound. Therefore every selection increases the dimension of the span of the corresponding hidden columns. This argument does NOT require hidden alpha to be Q-independent. If the algorithm selects more than d, it may reject the promised representation bound.

At the end every input has an exact rational representation with bounded numerators/denominator H_0. The selected basis length r<=d. The remaining issue is to ensure that the common denominator of all these representations is small, instead of naively multiplying N denominators.

## 2. Simpler Q-independent hidden basis case

If the hidden alpha values are Q-linearly independent, any actual rational relation among input values is the identical rational relation among their hidden coordinates. The greedy b columns are therefore linearly independent over Q (any dependence within hidden column dimension would have been caught with the Cramer bound). Every subsequent numerical representation is unique. Choose one fixed nonzero r-by-r minor Delta of the selected column matrix P. For every x_j, its rational coordinate denominators divide |Delta| by Cramer's rule on that minor, and |Delta|<=d!B^d. Hence the least common multiple of all reduced denominators is at most d!B^d, although the hidden columns/minor are unknown.

Compute this lcm explicitly by gcd on the small integers. Divide every selected basis value by that lcm. Multiplying each rational coordinate by the lcm gives exact integers of magnitude <=H_0^2. This already proves the input-discovery corollary under the Q-independent promise.

If hidden alpha have dependencies with huge integer coefficients, the selected actual basis may also be Q-dependent despite passing the bounded tests. Then uniqueness cannot simply be asserted, and the above common determinant conclusion requires extra work. The following elimination argument handles that case.

## 3. General dependent-hidden-basis case: eliminate bounded relations until a determinant certificate exists

Maintain b as a subset of the original selected values, with r<=d, and exact representations of every x_j:

q_j x_j = sum_{i=1}^r n_{ji} b_i,
1<=q_j<=H, |n_{ji}|<=H.

Initially H=H_0. Keep these as common-denominator vectors, reducing by their integer gcd if desired. Under the hidden promise, associate each b_i with its unknown integer coordinate column P_i in [-B,B]^d, and each x_j with p_j. Form, for analysis only,

delta_j=q_j p_j - sum_i n_{ji} P_i in Z^d.

Their coordinates have magnitude at most L=(d+1)HB. By the exact stored representations, every delta_j has dot product zero with hidden alpha. Let K be their rational span; choose any independent basis of K from the delta_j columns, say K_1,...,K_k. All these analysis columns have magnitude at most L.

Consider the integer matrix M=[P_1,...,P_r,K_1,...,K_k] in Z^{d x (r+k)}. If the columns P_i are dependent modulo K, M is column-dependent. Because the K columns are independent, every nonzero linear kernel vector has some nonzero coefficient in its P coordinates. Standard integer dependence by minors gives a nonzero integer kernel vector with all components at most

R=max(1,d! L^d)

in absolute value: choose an independent spanning subcollection and express one other column via a nonzero square minor, clear that determinant. Dot the relation with hidden alpha. Every K column contributes zero, hence there is a nontrivial actual homogeneous relation among the current b_i with coefficients bounded by R.

Consequently perform the bounded homogeneous relation test from Section 1 with bound R. If it returns any actual relation sum_i t_i b_i=0, choose j with t_j !=0, flip to t_j>0, and remove that selected basis value. Substitute

b_j = -sum_{i!=j} (t_i/t_j)b_i

in all stored representations. The new common denominator for x_l is q_l' = q_l t_j, and the new numerator at i != j is n'_{li}=n_{li} t_j-n_{lj} t_i. Thus the new absolute coefficient bound H' = 2HR is valid. Reduce common gcds if desired. Repeat with the smaller basis and updated H. This procedure is justified whenever ANY actual bounded relation is found, even if it does not arise from dependence modulo the current analysis K; exact substitution suffices. It removes at least one selected value, so at most d eliminations. If all selected values are removed, all x_j are zero, and the empty basis is valid.

For fixed d, H and R throughout are B^{O_d(1)} (from recurrence H'<=2H d![(d+1)HB]^d), so their bit lengths are O_d(log(B+2)). Each elimination scans N coefficient vectors of length at most d and uses exact integer arithmetic of polynomial bit complexity. Homogeneous relation tests use the small fixed-dimension procedure rather than unbounded dependence detection.

Eventually the bounded relation test certifies no nonzero relation with bound R. By the implication proved above, the current P columns must be independent modulo K. Hence M has full column rank r+k<=d. Choose one fixed nonzero (r+k)-by-(r+k) minor Delta of M, with |Delta|<=R. For each x_l, the defining delta_l identity shows

p_l = sum_i (n_{li}/q_l) P_i + (1/q_l) delta_l,
delta_l in K.

This is a valid rational coordinate vector y in the FULL independent column matrix M, whose first r coordinates are exactly the stored rational coefficients of x_l. By Cramer's rule on the fixed minor Delta, all coordinates of y, and hence every reduced denominator of every stored representation, divide |Delta|.

Therefore the lcm of all stored reduced common denominators is at most R. (One may first reduce each rational coefficient individually; reducing the common denominator by gcd of all numerators and denominator yields exactly their least common multiple.) Compute the lcm explicitly, divide the remaining actual selected basis values by it, and multiply all representation coefficients appropriately. The new integer magnitude bound is at most H R, still B^{O_d(1)}. This reasoning never needed to know the hidden coordinate vectors, the relation subspace K, or the witnessing determinant. It is an existential analysis certificate for the actually computed bounded representations.

If the promised dimension/coordinate bound is not satisfied, the algorithm can either reject when it exceeds d selections or a final lcm exceeds R, or still succeed and return a valid verified small basis if such a representation happened to be found. Under the promise neither rejection can occur. All returned equalities are exact by their construction. The complexity counts N greedy tests each polylog for fixed d, at most d homogeneous elimination tests, at most d full representation scans, and the final lcm computation. This proves the stated deterministic near-linear discovery even when the hidden basis contains arbitrary rational dependencies.

## 4. Integration into parametric mincut

Given only the real numeric capacities/intercepts/slopes, if it is promised that the intercept/capacity list admits such a bounded integer representation with fixed d_a and the slope list with fixed d_b, run this discovery on each list independently. It returns explicit real bases and integer coefficient vectors with polynomial magnitude in N (for fixed dimensions and original B polynomial in N). The sum coefficient bounds required in the algebraic-surrogate theorem remain polynomial. Then apply its sign-region/algebraic-sampling and bisection algorithm, with no supplied hidden basis required. The discovery does not make a claim for arbitrary unrestricted data or hidden coordinates of unbounded integer magnitude; its promise is substantive.

References: arXiv:2610.10153v1, §3.1, for real-input Frank-Tardos compression with exact sign/equality preservation; Lenstra, *Integer Programming with a Fixed Number of Variables*, Math. Oper. Res. 8(4), 538–548 (1983), for integer feasibility in fixed dimension. The latter receives only small integer data after compression, so its usual binary complexity is compatible with our field-model operation count.
