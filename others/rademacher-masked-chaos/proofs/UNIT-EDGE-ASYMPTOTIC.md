# Sharp asymptotic L1 lower bound and stability for unit-edge Rademacher quadratics

Related to Pelczyński's conjectured sharp L2/L1 constant2 for arbitrary real homogeneous quadratic Rademacher chaos. Here coefficients restricted to ±1/0 on a simple graph, but sign pattern unrestricted and number of edges grows.

**Theorem.** For every sequence of signed simple unit-edge graphs with m→∞ and Q=sum_edges a_e x_u x_v (a_e∈{±1}), independent fair signs, one has
liminf E|Q|/sqrt(m) >=1/sqrt(pi).
Equality attained asymptotically by K_{2,t}: Q=(x_h+x_j) sum_{leaf}x_v. Moreover if E|Q|/sqrt(m)→1/sqrt(pi), all but o(m) edges come from two hubs joined to leaves with a single common signed row direction (after leaf sign switches and possibly switching a hub, identical K_{2,t} block). This sharp asymptotic gap >1/2 implies any counterexample to Pelczyński with unit-coefficient signed graph, or any global minimum of E|Q|/sqrt(m), occurs at bounded m (not explicit here); C4 gives ratio1/2, so large m excluded. Arbitrary real coefficients conjecture remains open.

## 1. Gaussian mixture limit for unit-edge graph

Use log-selected hub partition from original binary proof (page_929edd0c94a0819182904c47848647c6 §4). Sort unweighted degrees, choose dyadic K in [m^(1/8),m^(1/4)] with K d_{K+1}=o(m), possible by disjoint interval averaging; let R top K, U rest. Pad isolates if needed. R-internal edges o(m) so normalized core Q piece negligible in L2. Let A be signed adjacency on U, B cross signed incidence, ell=B x_R, W=||ell||², internal mass m_U, cross mass C=m−m_U−o(m).

Replace U signs by standard Gaussians, matching first two moments, characteristic mismatch o(1) for fixed Fourier parameter, since sum low degrees^(3/2) /m^(3/2)=o(1). Conditional field exponent differs o(1) in expectation from independent normal variance W/m by resolvent bound: E W=C and E||Aell||²=||A B||_F²<=K Σ_{u∈U} d_u² <= 2K m d_{K+1}=o(m²). These estimates use only absolute unit coefficients, so signed internal A causes no issue. Hence characteristic functions of Q/sqrt(m) and
Y = g^T A g/(2sqrt(m)) + sqrt(W/m) Z,
independent Gaussians g,Z, independent hubs, differ o(1) at each fixed parameter. Both have uniformly bounded second moment (<=1), so along all weakly convergent subsequences common limit and first absolute moments converge (uniform integrability). Thus E|Q|/sqrt(m)−E|Y|→0.

Write β=m_U/m, ω=W/m. Along subsequence β→β0∈[0,1]. Gaussian base eigen coefficients λ_i/(2sqrt(m)) with total variance β. Rowwise Minkowski and scalar Khinchine give
E√W = E||(ell_u)||_2 >= sqrt[Σ (E|ell_u|)^2] >= sqrt(C/2).
Indeed row of d signed unit entries is sum d independent fair signs, variance d, absolute mean≥sqrt(d/2). Thus E√ω>=sqrt((1−β−o(1))/2).

## 2. Gaussian base with no dominant eigenvalue

Suppose largest eigenvalue absolute variance share of base <=.95 (ignore β=0 trivial). Partition eigen components into groups each with variance at least .05β: if component >=.05β choose it and rest; else accumulate until >=.05β, which is <.1β. Conditional characteristic modulus of Y is product (1+t² λ_i²/m)^(-1/4) times exp(-ωt²/2). Product in each group ≥1+sum λ_i² t²/m, then worst group split at .05/.95 because pair product minimized endpoints. Hence
|phi_{Y|W}(t)| <= [(1+1.9 β t²)(1+.1 β t²)]^(-1/4)*exp(-ω t²/2).
For symmetric comparison conditional characteristic on RHS, this is centered Gaussian variance mixture with variance V=4β(.95 G_1+.05 G_2)+ω, G_1,G_2 independent unit-scale Gamma(shape1/4), independent W. Fourier absolute moment identity E|X|=(2/pi) int_0^infty [1−Re φ_X(t)] dt/t² implies Y's E|Y| >= corresponding comparison mean abs:
sqrt(2/pi) E sqrt[4β(.95 G_1+.05 G_2)+ω].
Conditional on G's, function x↦sqrt(a+x²) convex for x>=0. Jensen and rowwise Khinchine lower bound this by
F(β)=sqrt(2/pi) E_G sqrt[4β(.95 G_1+.05 G_2)+(1−β)/2],
up to o(1) from core edges. F concave in β∈[0,1] since radicand affine. Endpoint F(0)=1/sqrt(pi). Endpoint F(1)>.5687>1/sqrt(pi), certified by elementary rational integral below. Thus F(β)>=1/sqrt(pi), strictly larger for any positive limiting β.

Endpoint certificate F(1) is Fourier integral (2/pi)∫_0∞ (1−[(1+1.9 t²)(1+.1 t²)]^(-1/4)) dt/t². Integrand bracket increasing. Restrict t∈[.001,100], geometric mesh y≈1.001x. Use bracket at x, denominator y² for lower Riemann bound. Upper-bound fourth roots via consecutive integer square roots on rational, scale U=10^12. Exact JS BigInt/Python arithmetic equivalent:
~~~python
from math import isqrt
U=10**12
i=U//1000
S=0
while i<100*U:
    j=i+i//1000
    den=(10*U*U+19*i*i)*(10*U*U+i*i)
    num=100*U**4
    amp=1+isqrt(isqrt(U**4*num//den))
    bracket=max(0,U-amp)
    S += bracket*U*(j-i)//(j*j)
    i=j
assert S>=893724685273
assert 7*S > 565*11*U//1000
~~~
Exact observed S=893724685273; multiply by 7/11 <=2/pi gives .5687338906. 1/sqrt(pi)<.565. Strict margin robust.

## 3. Dominant Gaussian eigenvalue share >=.95

Conditional on hubs, drop all independent centered quadratic eigen terms except a largest one, by Jensen of absolute value. Let X=(Z_1²−1)/sqrt(2) variance1 and Z_2 standard independent normal. Then lower bound E|Y|>=E|sqrt(.95 β) X + sqrt(ω) Z_2|, because largest component variance>=.95β and (for fixed normal noise) E|aX+noise| nondecreasing in a>=0: symmetric noise makes its shift expectation even convex in shift and hence increasing in |shift|. Sign of largest coefficient immaterial. For fixed scalar X, function t↦E_Z|aX+tZ| is convex and even, hence Jensen over sqrt(ω) yields lower bound with t=E√ω>=sqrt((1−β)/2)−o(1).

For β>=.72, drop Gaussian noise by Jensen to obtain
sqrt(.95 β) E|X| >= sqrt(.95*.72) * 2 e^(-1/2)/sqrt(pi) >1/sqrt(pi),
since E|Z²−1|=4φ(1), E|X|=2e^-1/2/sqrt(pi), and 4*.95*.72=2.736>e.

For 0<=β<=.72, use shifted Gaussian bound
E|a+bZ| >= sqrt(2/pi)*sqrt(a²+b²).
Proof for b>0: with r=|a|/b, h(r)=E|Z+r|=2φ(r)+r(2Φ(r)−1), derivative of h(r)/sqrt(1+r²) has sign h'(r)−2rφ(r)≥0 by monotonic density, so minimum at0. b=0 trivial.
Apply conditional on X to obtain lower bound
G(β)=sqrt(2/pi) E sqrt[(1−β)/2 + .95β X²],
again concave in β. G(0)=1/sqrt(pi); G(.72)>.5722 by rational certificate below. Thus strict improvement for any positive limiting β<=.72.

Endpoint G(.72)=(2/pi)∫_0∞ sqrt(.14+.342(z²−1)²) exp(-z²/2) dz. Restrict z∈[0,5], mesh .001. Lower-bound sqrt via min endpoint |z²−1| on noncrossing cells, otherwise0. Lower-bound exp at right endpoint y by (1−y²/(2N))^N with N=16384, repeated squaring rounded down. Exact certificate:
~~~python
from math import isqrt
U=10**12; N=16384; S=0
for i in range(5000):
    j=i+1
    mn=i*i-10**6 if i>=1000 else (10**6-j*j if j<=1000 else 0)
    val=isqrt(U**2*(140*10**12+342*mn*mn)//(1000*10**12))
    b=U*(2*10**6*N-j*j)//(2*10**6*N)
    for _ in range(14): b=b*b//U
    S+=val*b//(1000*U)
assert S>=899205061441
assert 7*S>565*11*U//1000
~~~
Exact observed S=899205061441; multiply7/11 gives .5722214027. Together no-dominant case gives liminf theorem, and strict gap if β bounded away0.

## 4. Sharpness and stability

K_{2,t} unsigned block: E|x_1+x_2|=1 and independent leaf sum mean abs ~sqrt(2t/pi). Normalize sqrt(2t), gives 1/sqrt(pi). Signed row switches preserve.

If asymptotic ratio reaches 1/sqrt(pi), previous two cases force β→0 for chosen hub partition. Therefore almost all edges cross hub/low partition, and Gaussian quadratic base negligible in L2. We have E√(W/m)→1/sqrt2 from scalar comparison E|Y|≈sqrt(2/pi) E√(W/m). Show cross rows mostly degree2: for sum S_d of d fair signs, E|S_d|/sqrt d equals1/sqrt2 only at d=2; uniformly >=.75 at every other positive d. Even d=2k ratio sqrt(2k)binom(2k,k)/4^k increases strictly in k (successive squared ratio 1+1/[4k(k+1)]), d=4 gives.75; odd d next-even absolute means equal, so its ratio larger; d1=1. Rowwise Minkowski bound then forces total d≠2 cross degree weight o(m), else E√W/sqrt(m)>1/sqrt2 by constant.

Discard d≠2 rows: expected norm of their ell-vector is <=sqrt(o(m)), negligible. Let A_t be fraction of degree2 rows whose two signed hub spins agree (active). W_2/m=2(C_2/m) A_t where C_2/m→1. E A_t=.5, E√A_t→.5. Since sqrt a−a>=a(1−a)/2 for 0<=a<=1, implies E[A_t(1−A_t)]→0 and Var A_t→1/4.

Group degree2 rows by unordered hub pair p and sign product ± (orient full row up to global sign). Let proportions w_p^± among all such rows, total sum1. Active indicator=(1±x_i x_j)/2, so Var A_t=(1/4)Σ_p (w_p^+−w_p^-)² by pair-product orthogonality. Near 1/4 forces one signed group weight→1 because sum of squares <= max |w_p^+−w_p^-| *Σ|w_p^+−w_p^-| <= max |difference|<=1. Hence one common signed row direction supports m−o(m) edges. This completes structure theorem.

No general real-coefficient claim: for weighted graph with max coefficient→0, high-low incidence can align with low-low eigenspectrum and Gaussian linear part may remain correlated. Unit edges guaranteed independent Gaussian comparison via degree bound. Primary related open-problem context: Pelczyński conjecture and complex hypercontractive bounds in Ivanisvili et al., Comparison of moments of Rademacher chaoses, Ark. Mat. 57 (2019), and Ivanisvili–Xie arXiv:2605.05193 (2026).
