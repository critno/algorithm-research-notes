# A new scalar and Hilbert-valued bound for degree-two Rademacher chaos

Let x_i be independent fair signs and Q=Σ_{i<j} a_ij x_i x_j with real coefficients. The scalar Pełczyński conjecture asks whether ||Q||₁≥||Q||₂/2. Here we prove

||Q||₁ ≥ c₂ ||Q||₂,    c₂ = sqrt((9/8)(1−sqrt(1−8/(9π)))) = 0.415160464225... .

Equivalently ||Q||₂ ≤ 2.408707201604... ||Q||₁. The theorem also holds for Hilbert-valued coefficients. For any real Walsh polynomial of degree at most 2, including constants, we prove the related bound ||f||₁ ≥ c_nonhom ||f||₂, where R=1/π and c_nonhom is the smaller positive root of A²−8A⁴/9=(R/2)(1−A²), approximately 0.39490916544.

These are improvements, not a proof of the conjectured constant 1/2. Context: the homogeneous comparison bound e^{d/2} (d=2: ratio e) appears in Ivanisvili–Tkocz, Ark. Mat. 57 (2019), https://archive.ymsc.tsinghua.edu.cn/pacm_download/116/10588-ARKIV-2019-0057-0001-a007.pdf; Ivanisvili–Xie, arXiv:2605.05193v1 §1.2 (https://arxiv.org/html/2605.05193v1) discusses homogeneous vs arbitrary-degree polynomials and the conjecture. We do not claim a definitive priority survey.

## 1. Random-cut decoupling

Normalize Σ_{i<j}a_ij²=Var Q=1, and set A=E|Q|≤1. Take independent fair signs g and set x'=g*x; x,x' are independent uniform hypercube vectors. For fixed g put U={i:g_i=1}, V={i:g_i=−1}. Then

(Q(x)−Q(x'))/2 = B_g(x) = Σ_{i∈U,j∈V} a_ij x_i x_j,

using symmetric coefficients a_ij=a_ji, a_ii=0. Each crossing edge appears once. Set Z_g=E_x|B_g| and G=E_gZ_g=(1/2)E|Q−Q'|. Triangle inequality implies Z_g≤A, hence E_gZ_g²≤AG.

For fixed U,V, condition on x_V and apply ordinary sharp Khintchine, followed by Euclidean Jensen:
Z_g² ≥ (1/2)Σ_{i∈U} (E_{x_V}|Σ_{j∈V}a_ij x_j|)^2.
Each i is in U with probability 1/2; conditional on this event, all other vertices are independently in V with probability 1/2. Applying the sharp masked row inequality from [MASKED-KHINTCHINE.md](MASKED-KHINTCHINE.md), whose constant is R=1/π, gives
E_g Z_g² ≥ (1/(4π)) Σ_iΣ_{j≠i}a_ij² = 1/(2π).
Thus AG≥1/(2π). The ordered coefficient sum counts each edge twice.

## 2. Gini upper bound

For X=Q centered with E X²=1, let f_±(t)=Pr(±X>t), t≥0. Then ∫f_+=∫f_−=A/2 and ∫t(f_++f_−)=1/2. The independent-copy identity for absolute difference gives G=A−K, where K=∫(f_+²+f_−²). For comparison function h(t)=λ(T−t)_+, square completion yields
K ≥ 2∫h(f_++f_−)−2∫h² ≥ 2λ(TA−1/2)−2λ²T³/3.
Choose T=3/(2A), λ=3/(2T³). Then K≥4A³/9. Consequently
1/(2π) ≤ AG ≤ A²−4A⁴/9.
The right-hand side is strictly increasing on A∈[0,1]. Solve the quadratic in A² to obtain the displayed c₂.

## 3. Arbitrary degree-at-most-two polynomials

Write f=c+linear+quadratic, normalize E f²=1, and let A=E|f|, c=E f. The centered part has the same law as a homogeneous quadratic in one extra independent sign r by replacing each original sign x_i with r x_i. Its variance is 1−c². Difference of independent copies cancels the constant; fixed-cut triangle inequality still gives Z_g≤A. Thus AG≥R(1−c²)/2.

Now s_±=∫f_±=(A±c)/2 and m_±=∫t f_±, with m_++m_−=1/2. The triangular square-completion bound for each tail alone gives ∫ f_±² ≥ 4 s_±³/(9 m_±), with zero-area tails interpreted as zero contribution. Cauchy over the two signs gives K≥(8/9)(s_+^{3/2}+s_-^{3/2})²=A³ k(v), where v=c²/A²∈[0,1] and
k(v)=(2/9)(1+3v+(1−v)^{3/2}).
Hence A²−k(v)A⁴≥R(1−vA²)/2. If A≤.4, the difference between the left and right sides increases in v, since its derivative is R A²/2−k'(v)A⁴≥A²(R/2−2A²/3)>0. Thus necessarily A²−8A⁴/9≥R(1−A²)/2, giving c_nonhom above. If A>.4 the bound holds automatically.

## 4. Hilbert-valued extension

Regard any complex Hilbert space as real, and use an orthonormal real basis of the finite coefficient span. For coordinate polynomials Q_j, Euclidean Jensen gives E||Q||≥sqrt(Σ_j(E|Q_j|)^2)≥c₂ sqrt(Σ_j E Q_j²)=c₂ (E||Q||²)^{1/2}. The same argument applies to the degree-at-most-two result with constant c_nonhom. No claim for general Banach spaces is made.

For independent asymptotic regimes, see [DIFFUSE-COEFFICIENT.md](DIFFUSE-COEFFICIENT.md) and [UNIT-EDGE-ASYMPTOTIC.md](UNIT-EDGE-ASYMPTOTIC.md).
