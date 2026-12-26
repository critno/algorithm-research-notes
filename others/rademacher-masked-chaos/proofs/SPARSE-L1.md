# Sharp ordinary sparse Rademacher L1 inequality, full phase (computer-assisted finite certificate)

Let ε_i be independent fair signs and δ_i independent Bernoulli(p), independent of ε, with 0≤p≤1. For real coefficients a,
F_p(a)=E|Σ δ_i ε_i a_i| ≥ C(p)(Σ a_i²)^{1/2},
C(p)=min{p, p(2−p)/√2}.
Both constants are attained: singleton vector gives p, two equal nonzero coefficients gives (2p−p²)/√2. Transition p=2−√2. This is the ordinary first absolute moment, distinct from the sharp *mixed* L2(mask)-L1(sign) theorem whose conjectured transition is 2−4/π. The proof below is fully rigorous computer-assisted: elementary reductions, explicit analytic bounds, and finitely many checked rational interval boxes (not an unverified numerical optimizer). No reliance on the Xie stability theorem. Checked certificate with BigInt arithmetic returns n=158659 visited boxes, leaves=79035 verified boxes, bad=null over p∈[.5,1]. It can be rerun as plain JavaScript (Node or browser console; replace text with console.log in final line). This is not a wholly non-computational proof.

Literature priority: Hencl–Tengvall, Differentiability and capacitary estimates for Sobolev mappings, §2.8 Lemma 2.1 (https://ems.press/content/serial-article-files/38648) explicitly uses the same RB(q) distribution but establishes existence of p,q-dependent norm comparison constants via subgaussian estimates/Hölder; it neither states nor determines the sharp L1 constant here. Additional primary-source searches for "Khintchine" with sparse Rademacher, symmetric three-point variables, zero atom, optimal constant, RB(p), and the explicit pair formula found no direct match. The ordinary Khintchine and distributional perturbation literature is related; this is a limited literature check, not proof of absolute novelty.

## 1. Low p≤1/2
As in the related mixed-norm theorem, δ_p=η_{2p} δ_{1/2}. At half retention the sparse sign is equal in distribution to (ε+ε')/2, so ordinary sharp Szarek gives F_{1/2}(a)≥(1/2)||a||₂. Condition on η, and note E√(Σ η_i a_i²)≥E(Σ η_i a_i²)/||a||₂=2p||a||₂ since Ση_i a_i²≤||a||₂². Thus F_p≥p||a||₂, sharp singleton. At p=0 trivial.

## 2. Haagerup lower-envelope function
Assume .5≤p≤1, Σa_i²=1, t_i=a_i². Set r=2p−1, A=1/(4p), B=3 c_p where c_p=1−1/(4p)−sqrt(1−1/(2p))≥0. Define, for 0≤t≤1,
H(t,p)= sqrt(2p/π) · P(t,p) − [t/(2sqrtπ)] r^{1/t+1/2},
P(t,p)= [1−t/(4p(2+t))−3 c_p t²/((2+t)(2+3t))]/sqrt(1−t/4+t²/16).
The last term at t=0 is defined as 0, including r=0 and1.

The thinned sign characteristic function is φ_p(v)=1−p+p cos v. By the absolute-moment Fourier identity and weighted AM–GM of |φ_p(a_i u)| with weights t_i,
F_p≥ Σ_i t_i H_p(1/t_i),
H_p(s)=(2/π)∫_0∞ (1−|φ_p(v/√s)|^s)/v² dv.
We claim H_p(1/t)≥H(t,p). Since s≥1, periodize over 2π using Σ_{k∈Z}(v+2kπ)^(-2)=(1/4)csc²(v/2). Integration by parts with cot(v/2), φ'_p(v)=−p sin v gives
H_p(s)= (p√s/π)∫_0^π sgn(φ_p(v))|φ_p(v)|^{s−1}(1+cos v) dv.
This holds also s=1 by piecewise absolutely continuous integration; endpoints give zero boundary terms. Substitute u=sin²(v/2), y=2p u. Then split
H_p(s)= (√(2ps)/π)[∫_0^1 (1−y)^{s−1} y^(−1/2) sqrt(1−y/(2p)) dy − ∫_1^{2p} (y−1)^{s−1} y^(−1/2) sqrt(1−y/(2p)) dy].
For the positive integral, sqrt(1−y/(2p))≥1−y/(4p)−c_p y² on [0,1], by the same all-negative Taylor remainder argument used in masked theorem. Beta moments E y=1/(2s+1), E y²=3/[(2s+1)(2s+3)] under density proportional to y^(-1/2)(1−y)^{s−1}. The prefactor times beta value equals sqrt(2p/π)·sqrt(s) Γ(s)/Γ(s+.5).

Elementary Gamma ratio bounds for s≥1:
√(s−1/4) ≤ Γ(s+.5)/Γ(s) ≤ √(s−1/4+1/(16s)).
For either side, compare the squared recurrence ratio to1 as s→s+1, use Stirling limit 1. The numerator minus denominator for the *upper* bound recurrence is −1/16+(1/16)(2+1/(4s)−1/(s+1))>0; thus the quotient relative to its proposed upper bound increases to1, so is ≤1. The lower bound was established in the prior mask theorem by numerator−denominator=−1/16<0. Consequently sqrt(s) Γ(s)/Γ(s+.5) ≥ (1−t/4+t²/16)^(-1/2). The positive integral multiplier lower is nonnegative, justifying multiplication in the lower direction.

For the negative integral let y=1+r z. Bound y^(−1/2)≤1. The prefactor times integral is at most (√s/π) r^(s+.5) B(s,3/2) ≤ r^(s+.5)/(2√π s). Indeed B(s,3/2)=Γ(3/2)/[(s+.5) Γ(s+.5)/Γ(s)] and sqrt(s)/[(s+.5)sqrt(s−.25)]≤1/s because (s+.5)^2(s−.25)−s³=(3/4)s²−1/16≥0. This proves H_p(1/t)≥H(t,p), including p=.5 (negative integral empty).

Thus in any normalized row with largest squared coefficient x and second largest y, if H(t,p) decreases with t, then
F_p ≥ x H(x,p)+(1−x) H(y,p).   (M)

## 3. Monotonicity of H in t
The subtracted t r^(1/t+.5)/(2√π) increases with t (r∈[0,1], interpret r=0 separately), so suffice to control positive-part derivative.

Set e=4+8t+3t², d=1−t/4+t²/16, n=e−A t(2+3t)−B t². Then P=n/(e sqrt d) and its derivative has sign of N=2 d(n'e−ne')−ne d', and exact derivative N/(2e² d^{3/2}). As function of A,B, P' decreases in each because A,B multiply respectively t/(2+t)/sqrt d and t²/((2+t)(2+3t))/sqrt d, both increasing in t on [0,1]. Both A=1/(4p) and B=3c_p decrease with p (differentiate c_p or use that c_p is the quadratic Taylor remainder coefficient for 1/(2p)). Hence for p≤.9, P' maximum at p=.9, where A=5/18, B=1/6. There N times 36 equals
−16−52t+116t²+65t³−147t⁴−27t⁵.
It is strictly negative on [0,1]. To verify entirely rationally use its Bernstein coefficients on intervals [k/4,(k+1)/4], k=0,1,2,3: respectively
[-16,−18.6,−20.475,−21.5234375,−21.75859375,−21.3349609375],
[−21.3349609375,−20.911328125,−19.82890625,−18.2421875,−16.446875,−14.90625],
[−14.90625,−13.365625,−12.0796875,−11.51171875,−12.292578125,−15.2470703125],
[−15.2470703125,−18.2015625,−23.3296875,−31.45625,−43.6,−61].
Some displayed decimals are exact, others can be verified as rational by formula: expand polynomial at t=a+(b−a)z into ordinary power coefficients d_j; degree-5 Bernstein coefficient i is Σ_{j≤i}d_j·binom(i,j)/binom(5,j). All bounds far from zero. Thus H decreasing for p≤.9.

For .9≤p≤1: upper-bound P'(t,p) by P' at A=.25, B=.128 (B(p)≥3(.75−1/√2)>.128). Its numerator exactly
N₀=.452t+4.586t²+1.692t³−4.0335t⁴−.79575t⁵.
For 0≤t≤.1 this derivative is <.032t by dropping negatives, denominator≥2·16·(.975)^1.5. More precisely P'(t,p)≤.032t−(1−p)/4·(2/(2.1)^2), because A(p)−.25≥(1−p)/4 and derivative of t/(2+t)/sqrt d≥2/(2.1)^2 there. Hence if P'>0, q=1−p<.284t. Then r=1−2q≥1−.568t and r^(1/t+.5)≥exp[−.568(1+.05)/(1−.0568)]>.5 (use ln(1−z)≥−z/(1−z)). The derivative of the subtracted term is (1/(2√π)) r^(1/t+.5)(1−ln r/t)>.14, which dominates sqrt(2p/π) P'<.0032. If P'≤0 trivial. For t≥.1, N₀≤.452t+6.278t², d^1.5≥(13/16)^2>.66, and .033e²−(.452t+6.278t²) has all positive degree-4 Bernstein coefficients on [0,1], namely .528,.943,.795666..., .482,.695 (exact polynomial .528+1.66t−3.374t²+1.584t³+.297t⁴). Thus P'<.025. But r≥.8 and t≥.1 imply r^(1/t+.5)≥.8^10.5>.09, so derivative of the negative term >.0252, again larger than sqrt(2p/π) P'<.02. This proves H decreasing over ALL p∈[.5,1].

## 4. Induction and analytic boundary regions
Let C=C(p), q=1−p. Suppose smaller vectors satisfy the theorem. For top two coefficients a=√x≥b=√y, remaining squared mass T=1−x−y, define G=C√T, g=C√(1−x). Removing the largest coefficient, conditional on whether its mask is retained, yields
F_p≥ O:=qg+p max(a,g).   (O)
For both largest coefficients retained, inner expectation over their signs yields half the sum of E max(a+b,|Y|) and E max(a−b,|Y|), where Y is the tail. Hence ≥a+(1/2)(G−(a−b))_+. With exactly one retained, corresponding lower max(a,G) or max(b,G); with neither ≥G. Thus
F_p≥ D:=p²[a+(.5)(G−(a−b))_+]+pq[max(a,G)+max(b,G)]+q²G.   (D)
Base n=1 follows directly; pad zeros/missing second coefficient as needed.

Large x≥.6 is handled by O. Lower O≥p√x+q C√(1−x), concave in x so suffices x=.6 and1. At x=1 p≥C. At .6 for p≤2−√2 use C=p, q≥√2−1>.4 and √.6+.4√.4>1. For p≥2−√2 put u=2−p and C=p u/√2, inequality at .6 reduces to sqrt(1.2)+u(u−1)sqrt(.4)≥u; the quadratic in u after subtracting u has negative discriminant. Thus large x closed.

Near-pair region x≤.6, T≤.04 also analytic. Let d₁=a−b≤√.6−√.36<.175 (since x+y≥.96), and a+b=√(2(1−T)−d₁²). Drop the max improvement for cases with just one selected, and combine a and b contributions in D, to get
D≥ [p(1+q)/2](a+b)+(p²/2)max(d₁,G)+q²G
≥ C sqrt(1−T−d₁²/2)+(p²/4)d₁+(p²/4+q²) C√T.
The first coefficient bound uses C≤p(1+q)/√2; max≥half sum in second. Since sqrt(1−u)≥1−u, the deficit from first term is at most C(T+d₁²/2). The positive d₁ term covers C d₁²/2 because p²/(4C)≥p/4≥.125>d₁/2; the positive √T term covers C T because p²/4+q²≥.2≥√T. Thus F_p≥C also in near-pair region. This handles exact extremizers, leaving a compact region separated from both singular boundary configurations.

## 5. Remaining compact region: exact interval certificate
For p∈[.5,1], 0≤y≤x≤.6 with x+y≤.96, the program below verifies max(M,O,D)≥C(p). Uses only integer fixed-point endpoints with scale 2^50 and outward-directed rounding for +,−,*,/,sqrt. Square roots use exact integer square root, not floating square root. C(p) monotone, bound by endpoint values. Bound H(t,p) on a box using monotonic t proved above: evaluate t at its upper endpoint; its positive part sqrt(2p/π)P increases with p (A,B decrease), so use p lower endpoint, π upper=22/7; negative part increases with p, so use p upper endpoint, π lower=3.14159. For r^s, set z=r^(1/4), w=4/t+2, k=floor(w lower), u=w lower−k. Convexity of z^w in w for 0≤z≤1 gives upper interpolation z^k(1−u+u z) at lower exponent (actual exponent ≥lower). All factors are directed rational intervals; if k>1000 use z^1000≥z^w. For M combine lower H values with the x endpoint minimizing the linear expression. For O and D use each nonnegative factor's lower bounds and upper bound on a−b in the positive part. The output has bad=null, all boxes covered. Each recursive split includes its midpoint in both children; all ignored boxes are either infeasible or analytic regions above, so no gaps. Finite branching termination verified (visited 158659 boxes; no depth limit hit).

Exact executable JavaScript:
Standalone exact verifier: [`../verifiers/sparse-l1.js`](../verifiers/sparse-l1.js). Run `node verifiers/sparse-l1.js` from the project root.

Use this as the induction step for all normalized finite vectors, not only numerically sampled ones. The theorem extends to Hilbert coefficients by Euclidean Jensen across real coordinates, as in masked result. The ordinary sparse mean may sharpen the still-open intermediate range of the mixed-moment phase.

## Equality classification
For nonzero finite coefficient vector and 0<p≤1, equality is only singleton when p<2−√2, only two equal absolute nonzero coefficients when p>2−√2, and either configuration at p=2−√2. Indeed in low p≤1/2 proof, if vector support has ≥2, with positive probability η retains ≥2 nonzero entries, and half-thinned sum is a duplicated-coefficient ordinary Rademacher series, which cannot attain Szarek's known two-equal-coefficient equality (there are ≥4 nonzero entries). Thus strict there. For p≥1/2, rerun the exact certificate with acceptance condition v>ch (strict rather than ≥) and it returns exactly the same n=158659, leaves=79035, bad=null, proving strictness throughout the certified compact region. The large-x analytical one-coordinate bound is strict for x∈[.6,1) by strict concavity of p√x+q C√(1−x) (including p=1); at x=1 equality iff p≤transition. Near-pair analytical lower is strict when T+d₁²/2>0 by strict sqrt(1−u)>1−u for 0<u<1, and if T=d₁=0 it is exactly the two equal coefficients, whose actual F_p equals C only when p≥transition. This covers all configurations.
