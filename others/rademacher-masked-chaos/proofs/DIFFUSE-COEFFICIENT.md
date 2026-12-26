# Gaussian quadratic-plus-linear L1 bound and diffuse-coefficient Pelczyński theorem

**Theorem A.** For standard Gaussian vector g, real symmetric A and real b, put F=g^T A g−tr A + b^T g. Then
(E|F|)^2 >= (1/4) Var(g^T A g) + (1/2) Var(b^T g).
The quadratic and linear terms need not be independent. Numerical interval certificates below, using exact scaled-integer arithmetic, prove the claimed constants. The constants are not individually sharp for pure Gaussian quadratics/linears; they are selected for application below.

**Theorem B.** Let Q_n=sum_{i<j} a_ij x_i x_j be real homogeneous quadratic Rademacher chaoses, normalized Σ a_ij²=1. If max |a_ij|→0, then liminf E|Q_n|>=1/2. This is a diffuse-coefficient version of the general Pelczyński conjecture (arbitrary real coefficients constant2), not a complete proof. Contrary to the unit coefficient theorem, no signed degree bound needed and correlated Gaussian fields allowed.

Actually the limit lower bound has a uniform positive gap over .5 (see remarks at end if derived), but main stated .5 bound is sufficient. Known unit signed sharp asymptotic 1/sqrt(pi) stronger in that restricted model.

## 1. Normalize Gaussian variance components

Diagonalize A and rotate b. Write F=Σ a_i(Z_i²−1)+Σ b_i Z_i with independent standard normals. Set quadratic variance β=2Σa_i², linear variance w=Σb_i². If β=0, ordinary Gaussian norm gives theorem. Divide by sqrt(β), assume β=1, write r=sqrt(w). By overall sign flip of all Gaussians, E|F|>=E|Σ b_i Z_i|=sqrt(2/pi)*r. If w>=1.84, this is already >=sqrt(.25+.5 w), since 2/pi>=7/11 and (7/11−.5)*1.84>.25. Thus restrict to w<=1.84.

## 2. Maximal quadratic spectral variance share <=.75

The modulus of characteristic function is
prod_i (1+4a_i² t²)^(-1/4) * exp[-(t²/2)Σ_i b_i²/(1+4a_i² t²)].
If each 2a_i²<=.75, partition the variances into two groups with shares between .25 and .75: choose a component in this interval if present; otherwise accumulate components below.25 until at least.25 (sum<.5). Product factors in each group >=1+group sum*2t². Pair group product minimized at .25/.75, and damping exponent is most weakly negative when denominators bounded by 1+1.5t². Hence
|phi_F(t)| <= A_w(t) = [(1+1.5t²)(1+.5t²)]^(-1/4) exp[-w t²/(2+3t²)].
Absolute moment Fourier identity gives E|F|>=L(w)=(2/pi)∫_0∞ (1−A_w(t))dt/t². L is concave in w>=0, and 1−A_w(t) nondecreasing in t>=0. Show L(w)>=T(w)=sqrt(.25+.5w) on [0,1.84] via exact lower bounds at w increments .1, last1.84. Verified endpoint margin minimum .0029078. Concavity yields L>=chords of endpoint bounds; T has second derivative >=−.5 on interval, so T exceeds its chord by at most .5*.1²/8=.000625. Thus theorem valid and actually positive uniform margin in this case.

Exact certificate using U=10^12, integrating t∈[.001,1000] with geometric cells y≈1.001x. Upper fourth-root amplitude using integer square roots, upper exp using (1+v/N)^(-N)>=exp(-v), N=2^14, with upward rounded fixed-point repeated squaring. Lower bracket evaluated at x; divisor y². Observed endpoint min scaled diff=2907802266 at w=1.84.
~~~python
from math import isqrt
U=10**12; N=1<<14
ceildiv=lambda a,b:(a+b-1)//b
cells=[]; i=U//1000
while i<1000*U:
    j=i+i//1000
    den=(2*U*U+3*i*i)*(2*U*U+i*i)
    num=4*U**4
    amp=1+isqrt(isqrt(U**4*num//den))
    cells.append((i,j,amp))
    i=j
for W in list(range(0,181,10))+[184]:  # w=W/100
    S=0
    for i,j,amp in cells:
        den=100*N*(2*U*U+3*i*i)
        p=W*i*i
        ex=ceildiv(U*den,den+p)
        for _ in range(14): ex=ceildiv(ex*ex,U)
        AA=ceildiv(amp*ex,U)
        S+=max(0,U-AA)*U*(j-i)//(j*j)
    lower=7*S//11 # 7/11<2/pi
    target=1+isqrt(U*U*(50+W)//200)
    assert lower-target>=2*U//1000
~~~

## 3. Dominant spectral variance share >.75

Take dominant Gaussian Z, coefficient a with |a|>=sqrt(.375)>.612. By flipping overall polynomial sign if needed assume a>0, changing sign of all other coeffs allowed; flip Z to assume its linear coeff b>=0. Let U0=a(Z²−1)+bZ and let remainder consist of centered even quadratic Q_e and linear dZ', with d>=0, b²+d²=w, Z' standard normal in remaining independent Gaussian coordinates (if d=0 ignored). Q_e can be correlated with Z', but global sign flip of remaining coordinates preserves Q_e and negates linear part. Thus
E|F|=E max(|U0+Q_e|, d|Z'|).

First lower bound V1=E_Z max(|U0|, sqrt(2/pi)*d) by Jensen over remaining variables, since Q_e mean0 and max(|x|,y) convex jointly. Reducing sqrt(2/pi) to .7978 gives valid lower bound.

Second lower bound: partition |Z'|<1 vs >=1. For each bin, Jensen over remaining variables gives E_Z max(|U0+c_j|,d μ_j), where c_j=conditional Q_e mean (unknown), μ_j=conditional E|Z'|. Define
M(a,b,t)=inf_c E_Z max(|a(Z²−1)+bZ+c|,t)
=inf_c (E|U0+c+t|+E|U0+c−t|)/2.
Then E|F|>=p_1 M(a,b,d μ_1)+p_2 M(a,b,d μ_2).
Use lower bounds p_1>=.6826,p_2>=.3172, μ_1>=.4598,μ_2>=1.525. These follow from elementary Gaussian integral: p1=2φ(0)∫_0^1 exp(-z²/2)dz∈[.6826894,.6826896] by alternating series sum_{k=0}^∞(-1)^k/[2^k k!(2k+1)], φ0∈[.39894227,.39894229], φ1∈[.24197071,.24197074] from pi and alternating exp. μ1=2(φ0−φ1)/p1 and μ2=2φ1/p2. M is increasing in t (pointwise before inf). Hence V2=.6826 M(a,b,.4598d)+.3172 M(a,b,1.525d) lower bounds.

Both V1 and M are nondecreasing in a>=0. V1 is convex even as function a by Z→−Z and global negation inside absolute. For M, objective jointly convex in (a,c), inf over c convex, and same symmetry with c sign reversal makes M even. Thus reduce a=.612 exactly for both lower bounds. Let V(b,d)=max(V1,V2,.7978 sqrt(b²+d²)). This function is Lipschitz <=.8(|Δb|+|Δd|), as follows directly from expectation |Z|<=.8, const multipliers, inf over c, p_1 μ_1+p_2 μ_2<=true E|Z'|, and max. Target T(b,d)=sqrt(.25+.5(b²+d²)) Lipschitz <=1/sqrt2 times L1. Suffices verify V−T>=.008 on grid step .005 in b,d>=0, radius<=1.365: rounding either coordinate to nearest grid costs at most(.8+.708)*.005<.00754; any point of radius<=sqrt(1.84) rounds within grid radius1.365.

Exact grid certificate below uses lower Riemann weights for standard normal Z on centered cells width .002 in [-8,8]. For fixed cell with center z_j, far endpoint absolute Z_j, lower weight w_j <= cell probability obtained using φ(0)>=.39894 and exp(-Z_j²/2)>= (1−Z_j²/(2N))^N, N=2^20, repeated square round down. Truncating tails is safe for lower bound on absolute expectations. For u_j=.612(z_j²−1)+b z_j, throughout cell variation <=.002(.612|z_j|+b/2)+.612(.001)². Weighted total error <.0024 uniformly b<=1.365 (sum w<=1, sum w|z_j|<=E|Z|+.001<.799). For any arbitrary shift c and threshold t, E max(|U0+c|,t) lower bounded by Σ w_j(|u_j+c+t|+|u_j+c−t|)/2 minus .0024. Justify lower weights even if local Lipschitz subtraction makes bound negative: take max of this local bound and0 before replacing true weights by smaller w_j, then remove max. Thus V1 use c=0; M take weighted median minimization of two shifted discrete atom lists, exact cumulative weights and weighted sums. All shifts/atom values integers at scale U=10^9, weights integer scale WU=10^12.

Observed minimum grid margin after all downward error rounding, and using upward target sqrt, is .019807167 at b=.855,d=.675 (grid indices171,135), well above .008. Therefore theorem holds with positive margin in this case too.

Reproducible Python version of exact JS BigInt certificate:
~~~python
from math import isqrt
from bisect import bisect_right
U=10**9; WU=10**12; EU=10**15; N=1<<20
zz=[]; ww=[]
for z in range(-7999,8000,2): # z/1000 is cell center
    Z=abs(z)+1
    den=2*10**6*N
    e=EU*(den-Z*Z)//den
    for _ in range(20): e=e*e//EU
    w=WU*2*39894*e//(1000*100000*EU)
    if w: zz.append(z); ww.append(w)
for bi in range(274): # b=bi/200
    # a=.612, u_j scaled U
    arr=sorted((612*(z*z-10**6)+5000*bi*z,w) for z,w in zip(zz,ww))
    x=[a for a,w in arr]
    p=[0]; s=[0]
    for a,w in arr:
        p.append(p[-1]+w); s.append(s[-1]+a*w)
    total=p[-1]
    def abs_at(q):
        i=bisect_right(x,q)
        return q*(2*p[i]-total)+s[-1]-2*s[i]
    def median_pair(t):
        l=x[0]-t; r=x[-1]+t
        while l<r:
            m=(l+r)//2
            if p[bisect_right(x,m-t)]+p[bisect_right(x,m+t)]>=total:
                r=m
            else:
                l=m+1
        return abs_at(l-t)+abs_at(l+t)
    di=0
    while bi*bi+di*di<=273*273:
        # d=di/200, thresholds scaled U
        t1=3989000*di # .7978d
        t2=2299000*di # .4598d
        t3=7625000*di # 1.525d
        b1=(abs_at(-t1)+abs_at(t1))*10000
        b2=6826*median_pair(t2)+3172*median_pair(t3)
        V=max(b1,b2)//(2*WU*10000)-2400000 # subtract .0024
        V=max(V,7978*isqrt(U*U*(bi*bi+di*di)//40000)//10000)
        T=1+isqrt(U*U*(20000+bi*bi+di*di)//80000)
        assert V-T>=8*U//1000
        di+=1
~~~
Grid uses integer radius273 =>1.365; all target parameter points with r²<=1.84 round within it (max radius sqrt(1.84)+sqrt(2)*.0025<1.365). BigInt JS version evaluated full grid exactly; code above equivalent (prefix weights of JS Number exact since <=10^12, weighted sums BigInt).

Combining §§1–3 proves Gaussian quadratic-plus-correlated-linear Theorem A.

## 4. Diffuse weighted Rademacher application

Normalize Σ a_ij²=1. Let max coefficient μ→0, choose top K=ceil(μ^-1/3) vertices by influence I_i=Σ_{j≠i}a_ij² (pad isolated if needed). Since Σ I=2, low U influence<=2/(K+1)→0. Core R-internal energy variance Σ_{edges in R}a²<=K² μ²→0; remove it at o(1) expected absolute cost. Gaussianize U via Lindeberg matching first two moments; third-order mismatch at fixed t bounded C_t Σ_{i∈U} I_i^(3/2) <=2C_t sqrt(max low influence)=o(1), since each slope is sum independent signs or normals, variance I_i and fourth moment<=3I_i². Conditional on R signs, resultant Y=g^T A g/2+ell^T g where A low adjacency zero diag, ell=B x_R, no independence assumption between quadratic and linear. Uniform bounded second moments ensure first absolute moment comparison converges (common weak subsequential limit). Let β=sum low-low a², C=sum high-low a², β+C=1−o(1). Conditional Gaussian theorem gives
E_g|Y|>=sqrt[β/4+||ell||²/2].
Apply Jensen convexity in ||ell||>=0 then rowwise Minkowski and scalar sharp Khintchine:
E√[β/4+||ell||²/2]>=sqrt[β/4+(E||ell||)²/2]>=sqrt[β/4+C/4]=1/2−o(1).
Hence diffuse-weight theorem. Sharpness cannot be attained by fixed finite coefficient arrays in this diffuse class; lower is an asymptotic barrier. Unit graph sharp asymptotic theorem 1/sqrt(pi) is stronger there. A general Pelczyński counterexample sequence, if any, must retain at least a nonvanishing coefficient; the remaining mixed finite-core/continuous problem is not solved.

## Remarks

The Gaussian inequality proof actually has strict uniform margin over target for w<=1.84, and for w>=1.84 direct Gaussian-linear squared gap grows (already positive at1.84). Compactness over normalized parameters with β+w=1 gives universal ε0>0 such that (E|F|)^2 >= [.25+ε0] Var(quadratic)+[.5+ε0]Var(linear) after perhaps tiny margin (can choose explicit from certificates). Therefore diffuse coefficient sequences in fact have uniform asymptotic gap >1/2; statement Theorem B is weaker but simple. If quoting strict gap, note β→0 endpoint direct normal ratio squared2/pi>.5. This makes it plausible to reduce Pelczyński conjecture to a finite heavy core plus controlled Gaussian tail, but interaction with a nonzero core constant after conditioning remains unresolved.

Explicit uniform gap: in amplitude case L(w)−T(w)>=.002−.000625=.001375 for w<=1.84, so squared gap>=.001375 and divided by1+w<=2.84 gives >.00048. Dominant grid case margin >=.019807−.00754>.012 (or strict >0 if using only asserted .008 certificate; exact observed minimum supports .012); using reported integer result verify stronger uniform assert V−T>=.019*U to obtain >.011. Direct-linear case w>=1.84 gives relative squared gap [(7/11−.5)w−.25]/(1+w), increasing in w and at1.84 >.00032. Consequently
(E|F|)^2 >= .2503 Var(quadratic)+.5003 Var(linear).
Diffuse Rademacher theorem then yields liminf E|Q| >=sqrt(.25015)>.5001. This positive gap is explicit. The dominant-grid exact BigInt check indeed returned minimum .019807167; to make displayed certificate explicitly certify stronger margin change final assert to >=19*U//1000 (all tested states pass).
