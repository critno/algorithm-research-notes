# Grid candidate graph: exact gap-promised incidence testing

This short supplement does not resolve arbitrary-real Hopcroft. The weighted grid adjacency transform was also found independently on another route. The specific extension below is an exact decision algorithm under a scale-gap promise, using polynomial approximation only as a certified test.

Let n=Θ(r³); points indexed (i,j), lines indexed (a,b), with 0≤i,a<r and 0≤j,b<O(r²). The only candidate pairs are b=j−ia. Every pair has arbitrary real coordinates/coefficients and actual residual L=y_{i,j}−A_{a,b}x_{i,j}−B_{a,b}; the grid index relation is only the given candidate relation. All noncandidate original pairs are assumed already excluded by the calling algorithm, if any. Missing vertices may be encoded with zero mask weights.

## Exact bilinear adjacency transform over a uniform field RAM

For arbitrary line weights g(a,b), compute all H(i,j)=∑_a g(a,j−ia) in Õ(r³), using zero extension outside the b-index range. Define G_a(z)=∑_b g(a,b)z^b, H_i(z)=∑_a z^{ia}G_a(z). Take L0≥max_a binom(a,2), and form

  A(z,w)=∑_a G_a(z) z^{L0−binom(a,2)} w^{r−1−a},
  B(z,w)=∑_{h=0}^{2r−2} z^{binom(h,2)} w^h.

The coefficient [w^{r−1+i}] AB is z^{L0+binom(i,2)}H_i(z), using binom(i+a,2)−binom(i,2)−binom(a,2)=ia. Both product dimensions are O(r²) in z and O(r) in w. Kronecker substitution (stride exceeding the product z-degree) gives a single univariate polynomial multiplication of length O(r³). Standard quasi-linear polynomial arithmetic over arbitrary fields proves the bound without root extraction or free FFT constants. A dot product with arbitrary point weights gives ∑_{candidate edges}f(i,j)g(a,b); moreover the individual row sums are available.

## Gap promise and Chebyshev

Suppose known 0<δ≤M and every candidate residual either equals zero or satisfies δ≤|L|≤M. If δ=M, (1−L²/M²)² is the exact zero indicator. Otherwise map s∈[δ²,M²] to [-1,1] by φ(s)=(2s−M²−δ²)/(M²−δ²). For t real, define

 P(t) = ( T_ℓ(φ(t²)) / T_ℓ(φ(0)) )²,

with T_ℓ the Chebyshev polynomial and ℓ=Θ((M/δ)log(n+2)). P(0)=1 and P≥0. For δ≤|t|≤M its numerator has absolute value≤1 before squaring, while |T_ℓ(φ(0))|≥exp(Ω(ℓδ/M))/2. Choose the absolute constant in ℓ so P(t)≤1/(4r^4 C) where C is an absolute upper bound constant on candidate pair count /r^4. The denominator is nonzero. One can compute the polynomial exactly by the recurrence T_0=1,T_1=X,T_{k+1}=2X T_k−T_{k−1}. Quasi-linear univariate operations or even O(ℓ²) recurrence arithmetic are enough for the bound. No numerical approximation is performed.

The total S=∑_{candidate edges} P(L) satisfies S≤1/4 if there is no incidence, and S≥1 if there is one. Comparing S to 1/2 gives exact deterministic decision under the promise. Row-wise sums enable finding an incident point when the promise holds (then scan its O(r) candidate neighbors).

Let d=deg P=O((M/δ)log n). Taylor expansion at −B gives

 P(y−A x−B)=∑_{u+v≤d} x^u y^v (-A)^u P^{(u+v)}(−B)/(u!v!).

This is O(d²) separable terms. Compute all derivative evaluations on line B-parameters by fast univariate multipoint evaluation, with total Õ(nd+d²) operations, or within Õ(nd²) including forming all separable weights. Evaluate each term using the weighted grid transform. Total Õ(nd²)=Õ(n(M/δ)²) operations. In particular M/δ≤n^η for a fixed η<1/6 gives a strict power improvement over n^(4/3) on this promised grid-candidate problem.

Even absent a valid lower gap promise, with a true upper M the nonnegative polynomial sum S<1 is a sound no-incidence certificate, since a genuine zero contributes 1. A large S need not imply incidence; it can simply indicate residuals smaller than δ. Arbitrary real-RAM inputs can have such values at arbitrarily many incompatible numerical scales. No strongly polynomial way to choose a low-degree filter that avoids all nonzero residual scales is established here. Independent row/column scaling does not in general resolve this, because alternating product ratios around candidate cycles are scale invariant.
