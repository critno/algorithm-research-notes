# Sharp randomly thinned Khintchine inequality (with stability)

## Statement
Let δ_i be independent fair Bernoulli variables in {0,1}, and ε_i independent fair Rademacher signs, independent of δ. For any finite nonzero real coefficient vector a, define
B(δ)=E_ε |Σ_i δ_i a_i ε_i|.
Then
E_δ B(δ)^2 ≥ (1/π) Σ_i a_i².
The constant 1/π is optimal in arbitrary dimension, attained asymptotically by equal coefficients a_i=1/√n. More strongly, writing M=Σ a_i² and W=Σ a_i⁴,
E B² ≥ M/π + 10^(−4) W²/M³.
Hence for normalized sequences E B²→1/π if and only if max_i |a_i|→0. This is a mixed L2(mask)-L1(sign) estimate, not the ordinary scalar Khintchine inequality for a single thinned sum. Equivalently it bounds E|UV| where U and V are weighted sums with the same random mask and independent signs conditional on that mask. Targeted literature search on masked/thinned/conditional Khintchine did not find this exact sharp mixed-norm statement; do not assert definitive priority without further checking. All proof steps below are self-contained except standard Gamma beta/Stirling, Fourier absolute-moment identity and Gaussian integrals.

Normalize M=1 and put t_i=a_i², S_j=Σ_i t_i^j. Write R=E B², F=E B. We may omit zero coefficients.

## 1. Mean and mask variance lower estimates
### Mean via duplicated coefficients
Because δ_i ε_i has the law of (ε_i+ε'_i)/2, apply the absolute-moment identity to the vector b with entries a_i/√2 repeated twice (its squared norm is 1, and the original thinned sum scales the resulting Rademacher series by 1/√2).
For any real b with Σ b_j²=1, weighted AM–GM gives
Π_j cos(b_j u) ≤ Π_j |cos(b_j u)| ≤ Σ_j b_j² |cos(b_j u)|^{1/b_j²}.
Thus E|Σ b_j ε_j| ≥ Σ_j b_j² H(1/b_j²), where
H(s)=(2/π)∫_0^∞ [1−|cos(u/√s)|^s]/u² du
= (2√s/π) ∫_0^{π/2} cos^s v dv
= 2 Γ((s+1)/2)/(√(πs) Γ(s/2)).
For the integral equality change variables, periodize the even integrand with Σ_{k∈Z}(v+kπ)^(-2)=csc² v, and integrate by parts; ∫_0^{π/2}(1−cos^s v)csc² v dv=s∫_0^{π/2}cos^s v dv. The final equality is the beta integral.
For z≥1, the ratio f(z)=Γ(z+1/2)/(Γ(z)√(z−1/4)) satisfies f(z+1)^2/f(z)^2=(z+1/2)^2(z−1/4)/(z²(z+3/4))<1, and lim_{k→∞}f(z+k)=1 by Stirling; hence f(z)>1. Therefore for s≥2, H(s)>√(2/π)√(1−1/(2s)). With duplicated vector b we have 1/b_j²=2/t_i≥2 and conclude
F ≥ (1/√π) Σ_i t_i √(1−t_i/4).
Put c₀=7/8−√3/2 < .009. The bound sqrt(1−t/4)≥1−t/8−c₀t² for 0≤t≤1 follows by expanding sqrt(1−t/4) (all coefficients beyond the constant are negative, so its quadratic-or-higher deficit divided by t² increases with t). Consequently
F²≥(1/π)(1−S₂/4−2c₀ S₃).   (1)

### Variance via orthogonal projections of all mask coordinates
For fixed i, let x=|a_i|=√t_i, L=Σ_{j≠i}a_j ε_j, L' independent copy, and Y=(L−L')/2. The other-coordinate sparse sum has the law of Y. Taking means conditional on δ_i, their difference is
d_i=E[B|δ_i=1]−E[B|δ_i=0]=E max(x,|Y|)−E|Y|=E(x−|Y|)_+ ≥0.   (2)
The first-level functions 2δ_i−1 form an orthonormal family orthogonal to constants; Fourier/Bessel therefore gives
R=F²+Var B≥F²+(1/4)Σ_i d_i².   (3)

## 2. Large S₂ regime: convolution and quadratic density lower bound
Let ρ_i be the density of L plus an independent uniform variable on [−x,x]. Direct overlap of intervals gives ∫ρ_i²=E(2x−|L−L'|)_+/(4x²)=d_i/(2x²).
Its centered variance is σ_i²=1−t_i+t_i/3=1−2t_i/3. For any centered density ρ of variance σ² with finite L2 norm, put T=√5 σ and h(z)=3/(4T)(1−z²/T²)_+. Then h is a density, ∫h²=3/(5T), and ∫ρ h≥3/(4T)(1−σ²/T²)=3/(5T), by the quadratic lower function for h over the whole real line. Completing the square gives ∫ρ²≥2∫ρ h−∫h²≥3/(5√5 σ). Hence
d_i ≥ (6/(5√5)) t_i/√(1−2t_i/3).
Using (1),(3) and Σt_i²/(1−2t_i/3)≥S₂+(2/3)S₃, we get
R ≥ 1/π − a S₂ + b S₃,
a=1/(4π)−9/125, b=6/125−2c₀/π.
Since weighted Jensen gives S₃≥S₂², if S₂≥9/50=.18,
R−1/π ≥ (b−a/.18)S₂² > .0001 S₂².
For exact rational verification use π>3.1415, c₀<.009 to get a<.00758, b>.04227; then .04227−.00758/.18>.0001. No numerical optimization needed.

## 3. Small S₂ regime: global cosine lower bound
We use the following elementary inequality, proved in §5:
cos² v ≥ exp(−v²)(1−v⁴/4) for every real v.   (4)
Set A_i=1−t_i and C_i=S₂−t_i². In this regime t_i≤√.18<17/40=.425, so A_i>0. The characteristic function of Y in (2) is nonnegative, φ_Y(u)=Π_{j≠i}cos²(a_j u/2). Applying (4) to each factor and using Π_j max(0,1−z_j) ≥ 1−Σ_j z_j for all nonnegative z_j,
φ_Y(u) ≥ exp(−A_i u²/4)(1−C_i u⁴/64).
The absolute-moment formula for difference in (2) gives
d_i = (2/π)∫_0^∞ φ_Y(u)(1−cos(xu))/u² du.
The kernel (1−cos(xu))/u² is nonnegative. Use 1−cos z≥z²/2−z⁴/24 in the first term and 1−cos z≤z²/2 in the subtracted C_i term (both global). Gaussian integrals ∫_0∞ e^(−A u²/4)du=√π/A^{1/2}, ∫u²=2√π/A^{3/2}, ∫u⁴=12√π/A^{5/2} yield
d_i ≥ (t_i/√π) [A_i^(−1/2) − t_i/(6 A_i^(3/2)) − (3/16) C_i/A_i^(5/2)].
For 0≤t≤17/40, the first two terms sum to (1−7t/6)/(1−t)^(3/2) ≥ 1+t/3. To check, both sides positive, and the difference of squares after multiplying by (1−t)^3 is
t²(1/4−2t/3+t²/3+t³/9)≥0.
The bracket has negative derivative on [0,17/40] and positive value at the right endpoint by rational arithmetic. Therefore
d_i ≥ (t_i/√π)[1+t_i/3−(3/16) C_i/A_i^(5/2)].
Since d_i≥0, squaring and using (1+z)^2≥1+2z when 1+z≥0 (otherwise RHS negative) gives
Σ_i d_i² ≥ (1/π)[S₂+(2/3)S₃−(3/8)T],
T=Σ_i t_i² C_i/A_i^(5/2).

### Bound T≤(3/2)S₂²
For any 0≤t≤17/40 with t²≤S₂≤9/50,
(1−t²/S₂)/(1−t)^(5/2) ≤ (1−50t²/9)/(1−t)^(5/2) ≤ 3/2.
The last step is elementary: sqrt(1−t)≥1−3t/5 (check by squaring, valid t≤5/9); thus
(3/2)(1−t)^(5/2)−(1−50t²/9)
≥ (3/2)(1−t)^2(1−3t/5)−1+50t²/9
= 1/2−(39/10)t+(33/10+50/9)t²−(9/10)t³
≥ 1/2−(39/10)t+8.47 t² >0,
using t≤17/40 and negative discriminant (39/10)²−2·8.47=15.21−16.94<0.
Multiply by t_i² S₂ and sum to obtain T≤(3/2)S₂².

### Finish small S₂ stability
By (1),(3), cancellation of S₂ terms gives
R ≥ 1/π + (1/π)[(1/6−2c₀) S₃−(3/32)T]
≥1/π + (1/π)(1/6−2c₀−9/64) S₃
≥1/π + .0001 S₂²,
because c₀<.009, π<22/7 and S₃≥S₂²; the positive coefficient is >.0025. Combining with §2 proves the theorem (indeed strict inequality for every nonzero finite vector).

## 4. Sharpness and characterization of near minimizers
If Σ a_i²=1 and max_i|a_i|→0, random S=Σ δ_i a_i² converges to 1/2 in probability because Var S=S₂/4→0. Conditional on a mask with S≥1/4, the normalized retained Rademacher sum has largest coefficient at most 2 max_i|a_i|→0, whence its distribution converges uniformly over such masks to N(0,1) by Berry–Esseen (sum of absolute cubed normalized coefficients ≤2 max|a_i|), or the Lindeberg CLT with a contradiction subsequence. Its absolute first moment tends to √(2/π) by uniform integrability from second moment1. Thus B(δ)^2→1/π in probability; B²≤S≤1 allows bounded convergence. In particular equal coefficients a_i=1/√n achieve limiting constant. Conversely stability R−1/π≥.0001 S₂² forces S₂→0 and max_i a_i^4≤S₂→0. This proves the iff.

## 5. Entirely rational proof of cosine inequality (4)
By evenness write w=v². If w≥2 the RHS is nonpositive; done. For 0≤w≤2, the global alternating Taylor lower bound for cos(2v) at degree 10 (from repeated integration starting 1−cos≥0) gives
cos² v ≥ P(w)=1−w+w²/3−2w³/45+w⁴/315−2w⁵/14175.
Here P(w)≥0: subtract (1−w/2)^2 and divide by w² to get 1/12−2w/45+w²/315−2w³/14175. When w≤15/8 both pairs nonnegative. When 15/8≤w≤2 the first pair ≥−1/180 while the second pair ≥(15/8)^2(1/315−4/14175)>1/180.
Let E₆(w)=Σ_{k=0}^6 w^k/k!≤e^w. Since P≥0, e^w cos² v ≥ E₆ P. Exact product expansion:
E₆P −1+w²/4 =
w²/12 −2w³/45 + w⁴/2520 +43w⁵/14175 +223w⁶/226800 −w⁷/226800
+137w⁸/680400 −w⁹/24300 +11w^10/3402000 −w^11/5103000.
Each of the last three adjacent (+,−) pairs is nonnegative for w≤2 by replacing the odd extra factor w with 2. The w⁴ term is positive. After division by w², the remaining first pair is nonnegative for w≤15/8; when w≥15/8 it is ≥−1/180 and the positive 43w³/14175 term is >1/180. Thus E₆P≥1−w²/4, giving (4). No approximation or floating-point grid.

## 6. Application to degree-two chaos
Using this exact R₀=1/π in the random-cut Gini proof in QUADRATIC-CHAOS.md yields
∥Q∥₁/∥Q∥₂ ≥ sqrt[(9/8)(1−sqrt(1−8/(9π)))] (approximately .41516).
The classical homogeneous-chaos literature bound from Ivanisvili–Tkocz (2019) is 1/e≈.367879; the Pełczyński conjectured optimum is 1/2, not resolved here. The new mask theorem is exact and has its own natural probabilistic formulation and applications; the quadratic-chaos constant is only a consequence. For noncentered degree-at-most-two polynomials the same note's final corollary applies with R₀=1/π.

Primary-source context: Haagerup's 1982 proof of sharp ordinary Khintchine constants gives the classical beta/Gamma integral method (https://www.isibang.ac.in/~soumyashant/misc/collected-works-of-haagerup/1980s/1982_The_best_constants_in_the_Khintchine_inequality.pdf). Ivanisvili–Xie 2026 discusses the homogeneous bound, general-degree comparison distinction, and Pełczyński conjecture (https://arxiv.org/html/2605.05193v1 §1.2). Searches for the exact random-mask mixed L2-L1 statement, including "Khintchine" "random subset", "masked", "mixed norm", and Bernoulli-thinned sums, returned ordinary Khintchine, distributional perturbation, and standard mixed norms but no matching sharp 1/π theorem. The cited literature is context; a definitive priority claim is not made.

## 7. General Bernoulli retention probabilities: exact low and high regimes (not full phase yet)
For independent δ_i~Bernoulli(p), write R_p(a)=E_δ(E_ε|Σ δ_i a_i ε_i|)^2. A natural conjecture, supported by equal-coefficient computations and small unequal-vector searches only, is
inf_{Σa²=1} R_p(a) = min(2p/π, p−p²/2),
with transition p*=2−4/π≈.72676. Both candidate upper bounds are rigorous: equal coefficients with n→∞ give 2p/π by conditional CLT as above, and two equal coefficients give p−p²/2 exactly. We prove both endpoint ranges, leaving (1/2,.95) open.

Low range 0<p≤1/2. Express δ_i=η_i ζ_i with independent η_i~Bernoulli(2p), ζ_i~Bernoulli(1/2). Conditional on η, apply the sharp theorem above to the retained coefficient vector. Then R_p≥E_η (Σ η_i a_i²)/π= (2p/π) M, sharp by the equal-vector limit. The stability term gives R_p−(2p/π)M≥10^(-4) E[W_η²/M_η³]≥10^(-4)(2p)^2 W²/M³, interpreting the ratio as zero on M_η=0; this uses M_η≤M and Jensen. For each fixed p>0 in this range, near minimizers are exactly diffuse normalized coefficient vectors.

High range .95≤p≤1, sharp two-coordinate constant. This proof uses Xie's sharp stability of Szarek inequality (https://arxiv.org/abs/2610.07526, Oct. 2026), unlike the low-range self-contained proof. That result says a normalized sorted nonnegative vector a has full Rademacher L1 norm B_full≥1/√2+c d, c=(2−√2)^{3/2}/8>.056, d=||a−(e₁+e₂)/√2||₂. Pad zeros if needed. Normalize M=1 and write q=1−p.

Far case: the masked mean F_p≥p B_full by convexity/Jensen over the coefficients δ_i a_i (pointwise in the signs, then take expectation). Thus R_p≥F_p²≥p²(1/2+√2 c d). If d≥D=q/(p√2 c), this is at least p²/2+pq=p−p²/2.

Near case d<D. Let a≥b be the leading two nonnegative coefficients, T=1−a²−b² the tail squared mass, z=a²−b², D₁=a−b. The distance identity gives a+b=√2(1−d²/2) and T≤1−(a+b)²/2=d²−d⁴/4. Let G be the masked mean of the tail alone; Jensen and ordinary Khintchine give G≥p√(T/2), and its masked squared mean R_tail≥pT/2. For both largest coordinates retained, conditioning on each tail mask and then its signs gives
B_both=(1/2)E max(a+b,|Y|)+(1/2)E max(a−b,|Y|)≥a+(1/2)(B_tail−D₁)_+.
Averaging the tail mask and applying Jensen, E B_both²≥a²+a(G−D₁)_+ (discard the square of the increment). For exactly one retained, B≥a or B≥b respectively; for neither retained use R_tail≥pT/2. Hence
R_p≥ p a²+pq b²+q² pT/2+p² a(G−D₁)_+
= p−p²/2−p(1+q−q²)T/2 +p² z/2+p² a(G−D₁)_+.
The last two positive terms are ≥p² (a+b)G/2: if D₁≥G the first term p²(a+b)D₁/2 suffices; if D₁≤G their sum is p²[aG−D₁(a−b)/2]≥p²(a+b)G/2. By the distance and G estimates, this gain ≥p³(1−d²/2)√T/2. It covers the loss, bounded by p(1+q)T/2, provided
T≤ p⁴(1−d²/2)²/(1+q)².
At p≥.95 the worst d²<D² occurs at p=.95 and D²<.442 (certifiable from c>.056, √2>1.4142). Thus T<.442−.442²/4<.394, whereas RHS ≥.95⁴(1−.442/2)²/1.05²>.448. Therefore the gain dominates. This proves exact R_p≥p−p²/2 for p≥.95, with equality for two equal nonzero coefficients. When p=1, reduce directly to classical Szarek; no issue with D=0. The proof can reach p approximately .948 by finer constants but we use clean .95.

Partial literature context: searches for RB(p) sparse signs found Hencl–Tengvall (https://ems.press/content/serial-article-files/38648?nt=1) treating ordinary sparse moment estimates, and distributional stability of Szarek, but no direct determination of the mixed L2-mask L1-sign expectation. The middle interval is not settled here; the separate high-retention proof extends the exact interval to p ≥ 4/5. Numerical data do not prove the conjecture. A simple pair smoothing/majorization route fails: random examples with 3–5 coefficients show replacing two coefficients by their common RMS can increase R_p even at p=.3,.5,.7. Do not assume Schur convexity.

### Joint sparse-p asymptotic characterization for 0<p≤1/2
Normalize Σt_i=1 as before, but allow p=p_n to vary, including p→0. With θ=2p and η_i Bernoulli(θ), the conditional half-mask stability gives
R_p−2p/π ≥10^(-4) E[ W_η²/M_η³],
W_η=Ση_i t_i², M_η=Ση_i t_i.
Because W_η²≥Σ_i η_i t_i⁴, condition termwise on η_i=1 and use convexity of x↦x^(−3) on x>0:
E[ W_η²/M_η³] ≥ θ Σ_i t_i⁴/[t_i+θ(1−t_i)]³ ≥ θ Σ_i t_i [t_i/(t_i+θ)]³.
This explicit relative deficit bound implies that if R_p/p→2/π, then for every ε>0, Σ_{t_i≥εp} t_i→0 (otherwise the last lower bound divided by p is bounded below by a positive constant times that mass).
Conversely suppose this Lindeberg-type condition. Let S=Σ δ_i t_i with δ_i Bernoulli(p). For any fixed ε>0, the contribution of t_i≥εp to S/p converges to zero in probability by Markov, since its expectation is the total heavy mass. The remaining contribution has mean tending to 1 and variance at most ε (Σ light t_i). Taking ε↓0 proves S/p→1 in probability. Also P(any heavy retained)≤p·#heavy≤(Σ heavy t_i)/ε→0 for every ε>0, giving max_{i:δ_i=1} t_i/p→0 in probability. Thus conditional on the random mask, normalized Rademacher sum has maximal squared coefficient max δ_i t_i/S→0 in probability, and by Berry–Esseen and uniform second-moment integrability its absolute mean divided by √S tends in probability to √(2/π). Therefore B(δ)^2/p→2/π in probability. Since S/p≥0 has mean 1 and converges to 1 in probability, it is uniformly integrable (indeed converges in L1); B²/p≤S/p, so R_p/p→2/π. This establishes the iff even in the arbitrarily sparse regime.

## 8. Hilbert-valued coefficient extension and exact joint near-equality characterization
This is a full extension of the sharp low-p theorem to real and complex Hilbert spaces (for complex, regard space as a real Hilbert space with same norm). Let a_i be finitely many vectors, t_i=||a_i||², M=Σt_i, δ Bernoulli(p), ε real fair signs; define B_H(δ)=E_ε||Σ δ_i ε_i a_i||. Then for 0<p≤1/2,
E B_H² ≥ (2p/π) M.
The constant remains sharp, by collinear scalar diffuse vectors. In the normalized case M=1 there is the same dimension-free relative stability
E B_H²−2p/π ≥10^(-4)·2p Σ_i t_i [t_i/(t_i+2p)]³.   (H)
To see this, use an orthonormal real basis of the finite coefficient span, coordinates a_{ij}. For every mask, Euclidean Jensen on absolute coordinate values gives B_H²≥Σ_j B_j², where B_j=E_ε|Σ δ_i ε_i a_{ij}|. Apply the scalar low-p relative stability of §7 to each coordinate vector of squared mass M_j=Σ_i a_{ij}² (omit zeros), normalized coordinates u_{ij}=a_{ij}²/M_j. With θ=2p the deficit is c θ Σ_j M_j Σ_i f_θ(u_{ij}), f_θ(u)=u⁴/(u+θ)^3. Here f_θ is convex (second derivative 12θ²u²/(u+θ)^5≥0). Jensen with weights M_j, whose sum is 1, gives Σ_j M_j f_θ(u_{ij})≥f_θ(t_i) termwise. This proves (H). At p=1/2 one may also directly transfer the stronger .0001 S₂² stability from the scalar theorem by Jensen of the convex function u↦(Σ_i u_i²)^2 over coordinate rows.

### Exact near equality for varying vector dimension and retention probability
Consider any sequence with Σ_i||a_i||²=1, arbitrary Hilbert dimension per instance, and p∈(0,1/2] possibly tending to zero. Let A=Σ_i a_i⊗a_i be the (real) covariance operator of trace1. Then R_p^H/p→2/π if and only if BOTH:
(i) for every ε>0, Σ_{t_i≥ε p} t_i→0 (relative Lindeberg condition);
(ii) λ_max(A)→1 (asymptotically collinear energy).
Here the covariance operator is on the real Hilbert span, appropriate also for complex coefficients with real signs (one real line, not only one complex line).

Necessity (i) follows immediately from (H). For (ii), let F=E_δ B_H. We show F/√p−E||G_A||→0 under (i), uniformly in changing finite dimension, where G_A is centered Gaussian with covariance A. Set X_i=δ_i ε_i a_i/√p, matching Gaussian Y_i=g_i a_i, g_i iid standard real Gaussian. Both sequences have zero means, independent summands, equal individual covariance a_i⊗a_i. For fixed ε>0 discard heavy t_i>εp; the induced error in either expected norm is ≤√(Σ_heavy t_i), by second-moment orthogonality. For retained light summands, Σ E||X_i||³=Σ t_i^{3/2}/√p≤√ε, and Σ E||Y_i||³≤E|g|³√ε. Smooth the norm by φ_s(x)=sqrt(||x||²+s²), which differs from the norm by at most s. Its third Fréchet derivative norm is ≤C/s² uniformly over dimensions, from differentiating D²φ_s(x)[u,v]=〈u,v〉/r−〈x,u〉〈x,v〉/r³ (r=√(||x||²+s²)); each of the three terms in the first derivative of this expression containing one x is bounded by 1/s², and the triple-x term by 3/s². Taylor to second order, replace one independent summand at a time and cancel mean/covariance; expectation error ≤C'√ε/s². The full comparison error is therefore ≤2√(heavy mass)+2s+C'√ε/s². Taking limit along the sequence then ε↓0 with s=ε^{1/6} proves the comparison.

Let λ_j eigenvalues of A, sum1. Gaussian mean norm is Γ(λ)=E sqrt(Σ_j λ_j g_j²), symmetric concave in λ. Hence Γ(λ)≥√(2/π) by Jensen over the extreme unit vectors. If λ_max≤1−η for fixed 0<η≤1/2, the vector is majorized by (1−η,η,0,...), so concavity and symmetry give Γ(λ)≥Γ(1−η,η)>√(2/π) (strict sqrt Jensen comparing g₁²,g₂² on a probability-one set). The gap depends only on η, independent of dimension. This majorization step can equivalently be proved by successively merging eigenvalue masses while respecting the cap 1−η, using concavity at each pair split. Since F²≤R_p^H and F/√p≈Γ(λ), near equality forces λ_max→1.

Sufficiency: choose real principal unit eigenvector h for A, a_i=b_i h+v_i perpendicular. Then Σ b_i²=λ_max→1, Σ||v_i||²=1−λ_max→0. The scalar projected vector b normalized has the same relative Lindeberg property because b_i²≤t_i and Σ b_i²→1. By §7 its masked squared mean divided by p tends to 2/π. For every mask the triangle inequality gives 0≤B_H−B_b≤E_ε||Σ δ ε v_i||≤sqrt(Σ δ_i||v_i||²). Thus the L2(mask) norm difference is ≤√(p(1−λ_max))=o(√p). This shows R_p^H/p→2/π and proves the characterization.
