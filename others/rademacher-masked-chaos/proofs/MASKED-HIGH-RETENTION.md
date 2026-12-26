# Sharp mixed mask inequality for retention p≥4/5 (computer-assisted extension)
This extends the earlier analytically proved high-retention range [.95,1] in MASKED-KHINTCHINE.md to all p∈[.8,1], using the ordinary sparse sharp first-moment theorem and a small exact integer interval certificate. The exact mixed statement is
R_p(a)=E_δ(E_ε|Σ δ_i ε_i a_i|)^2≥K(p) Σ a_i²,
K=p−p²/2,
attained by two equal nonzero coefficients. Combined with sharp low p≤1/2, the remaining mixed phase gap is (.5,.8), and the conjectured critical p=2−4/π≈.72676 remains unresolved. This extension relies on the ordinary sparse L1 theorem in SPARSE-L1.md, which has its own exact certificate; not a fully analytical proof.

## 1. Induction and analytic regimes
Normalize Σa_i²=1, largest two absolute coefficients a=√x≥b=√y, T=1−x−y, q=1−p. Let C=p(2−p)/√2 (ordinary sharp mean in this regime), K=p−p²/2. Assume R bound holds for smaller support. After removing the top two, tail mean G≥√T max(C,H(y/T,p)), tail squared mean ≥ max(KT,G²), where H is explicit decreasing function from the ordinary sparse theorem (because tail normalized max coefficient squared ≤min(1,y/T)). Interpret G=0 at T=0. Similarly after removing largest a alone, mean G1≥√(1−x) max(C,H(y/(1−x),p)), and squared mean ≥max(K(1−x),G1²).
By conditioning whether the two top coordinates are present, as in earlier high-range proof,
R_p ≥ D=p²(a+(G−(a−b))_+/2)^2 +pq[max(a,G)^2+max(b,G)^2] +q² max(KT,G²).   (D)
Here and below G,G1 may be replaced by their stated lower bounds in monotone expressions.
Also removing only a gives R_p≥qK(1−x)+p x. For x≥.55 and p≥.8 this is ≥K: difference increasing in x, and at x=.55 it is (2−13q+20q²−9q³)/40>0 for 0≤q≤.2 (polynomial decreasing on this interval and positive at q=.2).
Near pair T≤.2 with x≤.55: drop the extra term improvements in D to recover
R_p ≥ K−p(1+q−q²)T/2 +p²(a²−b²)/2 +p² a(G−(a−b))_+.
The last two positive terms together ≥p²(a+b)G/2 (split D₁=a−b≤G or≥G). Now y≥.25 and x+y≥.8, x≤.55 imply a+b≥√.55+√.25>1.2 (concavity in x on [.4,.55], choose minimal y=.8−x). Since p≥.8, C≥.8·1.2/√2, this gain is ≥ .6(.8)^2(.8·1.2/√2)√T > .26√T, whereas loss≤.5 T≤.5√(.2)√T<.224√T. Thus near pair fully analytic (including equality at T=0).
For p≥.95, earlier exact high-range argument already applies (via Xie 2026 stability); this new certificate only needs [.8,.95]. The scalar C(p) used here was determined for all p by preceding ordinary sparse theorem, so there is no circular dependence. Base case one coefficient trivial.

## 2. Improved one-largest lower via normalized tail overshoot
For x≤.55, tail nonzero. Let V=p(1−x), σ=√V, r=a/σ, Y normalized sparse sum of the other coefficients (variance1), μ=y/(1−x) (upper bound on maximum squared *unthinned normalized* coefficient), d4=3−1/p>0, k6=30−15/p+1/p²>0. Its moments are
E Y⁴=3−d4 S₂, E Y⁶=15−15 d4 S₂+k6 S₃,
where S_j is sum of jth powers of tail normalized squared coefficients, S₂≤μ, S₃≤μ S₂. These follow by cumulant expansion of independent centered symmetric sparse variables with moments 2,4,6 equal to 1,1/p,1/p² after variance normalization (or direct algebra of even multiplicities).
For L>r², the elementary polynomial lower minorant
(|u|−r)_+ ≥ u²(u²−r²)(L−u²) / [L²(.186√L+r/4)]
holds for every real u. Outside z=u²∈[r²,L] the numerator is nonpositive; inside divide by sqrt z−r, and bound z(L−z)(sqrt z+r)≤ L²( r/4 + .186√L) by max_{w∈[0,1]}w(1−w)=1/4 and max w^{3/2}(1−w)=.4·.6^{3/2}<.186. So d_r=E(|Y|−r)_+≥
[(3−r²)L+3r²−15+min(0, β μ)]/[L²(.186√L+r/4)],
β=d4(15−L−r²)−k6 μ.
This expectation lower bound uses S₃≤μS₂ with negative coefficient, followed by S₂≤μ vs0 depending the sign of β. Maximize this bound over L∈{4,5,6,7,8,9,10,12,15,20,30,40}, include 0; all L>r² in certified domain (p≥.8,x≤.55 ⇒r²<1.53).

With largest coordinate retained mean is E max(a,σ|Y|)=a+σ d_r≥max(a+σ d_r,G1). Jensen conditional on retained largest, plus tail induction, gives
R_p ≥ O=p max(a+σ d_r,G1)^2+q max(K(1−x),G1²).   (O)

## 3. Hermite cubic upper mean and variance-improved Fourier mean bound
For the same normalized Y, let h(z) be cubic Hermite interpolant of sqrt(z) at z1=.49,z2=5.29, matching values and derivatives (sqrt endpoints .7,2.3). Its exact coefficients in increasing powers are
c0=170821/540000, c1=247621/289800, c2=−439/2898, c3=50/4347.
Since fourth derivative of sqrt(z) is negative on z>0, Hermite remainder φ^{(4)}(ξ)(z−z1)^2(z−z2)^2/4!≤0 there; at z=0 follow by continuity. Thus sqrt(z)≤h(z) globally. With above normalized moments,
E|Y| ≤ U=min[1,c0+c1+3c2+15c3+max(0,η μ)],
η=−d4(c2+15c3)+c3 k6 μ,
again using S₃≤μS₂ because c3 k6≥0, and S₂≤μ. The largest-mask conditional mean difference d_1=E[B|δ_1=1]−E[B|δ_1=0] is at least (a+σ d_r−σ U)_+. For biased Bernoulli the orthonormal first-level mask function is (δ_1−p)/sqrt(pq); projection coefficient sqrt(pq)d_1. So Var B≥pq d_1². Ordinary Haagerup mean lower from preceding theorem (H decreasing) yields
R_p ≥ M=[x H(x,p)+(1−x)H(y,p)]² + pq (a+σ d_r−σ U)_+².   (M)

## 4. Compact exact interval verification
For p∈[.8,.95], x∈[0,.55], y∈[0,x], x+y≤.8, verify max(M,O,D)≥K(p). This covers precisely the region not already analytic in §1. Use the exact same fixed-point 2^50 interval arithmetic and Hlo from the ordinary theorem; all remaining operations rational interval or integer square root. Quotients y/T and y/(1−x) upper clamped at1; T lower clamped at1/5 by compact region. K and C monotone, use endpoint bounds. L polynomial bound is evaluated by interval arithmetic for E, denominator, and a positive-part max over all L. Every true box point is covered, interval lower bound on M,O,D sufficient; skipped boxes infeasible or analytic regimes. Reproducible exact verifier below reports visited n=6071, leaves=3016, bad=null (all boxes covered, no depth limit hit). This is a computer-assisted finite certificate, not a general symbolic solution of the intermediate phase.

Standalone exact verifier: [`../verifiers/masked-high-retention.js`](../verifiers/masked-high-retention.js). Run `node verifiers/masked-high-retention.js` from the project root.

Extends to Hilbert coefficients by Euclidean Jensen over real orthonormal coordinates, and sharpness follows from the collinear equal pair.

## Uniform approximation throughout the remaining phase
If c(p)=inf_{M=1}R_p(a), thinning composition shows c(p)/p nonincreasing: for 0<p≤r, write δ_p=η_{p/r} δ_r, condition on η, and apply c(r), giving c(p)≥(p/r)c(r). Since c(.8)=.48, throughout (.5,.8) we have c(p)≥.6p, whereas the conjectured upper min(2p/π,p−p²/2)≤(2/π)p. Thus all retention probabilities are covered by at least a factor 3π/10≈.94248 of the candidate optimum, with exact sharpness already proved for p≤.5 and p≥.8.
