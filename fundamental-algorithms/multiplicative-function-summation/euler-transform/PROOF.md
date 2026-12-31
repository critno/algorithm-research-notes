# Exact multiplicative summation by an integer Euler transform and linear-width multi-exponent product

Mathematical derivation. Comparison: the research repository's existing [multiplicative-function-summation result](https://github.com/critno/algorithm-research-notes/tree/main/fundamental-algorithms/multiplicative-function-summation), dated 2026-12-30, already states a broader input model (degree and coefficient bit lengths polynomial in the binary length of N) and time 2^{O(b/(log b)^{1/6})} by an external-port tensor-network construction. The first theorem below is a simpler INDEPENDENT fallback for a narrower class, and is slower; do not describe it as improving the old general theorem. The distinct sharper theorem is the eventual-nonnegative Euler-exponent subclass, using a new linear-width multi-exponent grouping.

## 1. Theorems and precise input

Fix positive integer C and positive integer s. Let b=bitlength(N), N>=2. Input gives dense or sparse ordinary integer coefficient arrays P_e(X), 1<=e<=b, satisfying

    deg P_e <= C e^s,             ||P_e||_1 <= 2^{C e^s},              (A)

where ||.||_1 is the sum of absolute coefficients. Zero polynomials are allowed. P_0=1. Coefficients may be negative. These conditions are polynomial growth in e of both degree and coefficient bit lengths, not in b independently of e. The arrays themselves have polynomial in b description length, with exponent depending only on fixed C,s (use standard finite encoding, no gratuitous padding; separately charge reading encoded input if needed). Define the multiplicative function f by f(1)=1 and f(p^e)=P_e(p) for primes p. Only e<=floor(log_2 N) matter.

Theorem A (independent fallback). There is a single deterministic Turing algorithm uniform over all supplied arrays satisfying (A), computing the EXACT signed integer sum S_f(N)=sum_{n<=N} f(n) in time

    2^{O_{C,s}( b / (log_2 log_2(b+4))^{1/s} )} * poly_{C,s}(b).       (1)

It uses Ni's certified exponential evaluator and the imported general counting engine. No prime listing or factoring of an N-bit-size unknown is presumed. Since b=Theta(log N), this is N^{o(1)}. This theorem does NOT improve the already-reported more general 1/6 exponent in the repository.

Theorem B (sharper subclass). Define the integer Euler coefficients alpha_{d,j} of F(X,T)=sum_{e=0}^b P_e(X) T^e by the unique factorization

    F(X,T) = product_{d=1}^b product_{j=0}^{C d^s}
                (1-X^j T^d)^{-alpha_{d,j}}     mod T^{b+1}.            (2)

Assume also there exists a fixed constant d0, independent of input b and arrays, such that alpha_{d,j}>=0 for every d>d0. (All nonnegative is d0=0.) Then the SAME mathematical scheme with different cutoff computes the exact sum in

    2^{O_{C,s,d0}( b / (log_2(b+4))^{1/(2s)} )} * poly_{C,s,d0}(b).    (3)

In particular s=1 gives 2^{O(b/sqrt(log b))}, the exponent of Ni's original arithmetic counting engine. s=2 gives exponent 1/4, improving the 1/6 general bound on this subclass; s=3 matches it. This is not a universal improvement for arbitrary signed Euler coefficients. The extra condition is concretely checkable from the explicit alpha arrays in the next section. If not satisfied, algorithm A is available under (A).

Example: f(n)=z^{Omega(n)} for any fixed positive integer z (total prime factors counted with multiplicity). P_e=z^e constant polynomial, so s=1, and F(T)=(1-zT)^{-1}. Here alpha_d=(1/d) sum_{k|d} mu(k) z^{d/k} is the number of primitive necklaces of length d on z symbols: inclusion-exclusion on minimal period gives numerator the number of words of minimal period d, each cyclic orbit has exactly d words. Thus alpha_d>=0, and Theorem B gives the exact integer sum in 2^{O_z(b/sqrt(log b))}. We do not claim the distribution of Omega for arbitrary k by interpolation at growing z; this example's z is fixed. Ordinary fixed divisor powers, sigma functions, and many weighted combinatorial Euler products fit the nonnegative class. E.g. f(n)=2^{omega(n)} has local F=(1+T)/(1-T)=(1-T)^{-2}(1-T^2), a single negative alpha_2, and qualifies too.

We reuse Ni [Exact prime counting and deterministic prime finding in time N^{o(1)}](https://hexagonmath.org/2612.00123v1) Theorem 2.3 and Sections 5--7, as stated with the imported counting engine; we do not independently prove that engine. Ni Definition 10.3 and Theorem 10.4 specifically use fixed-size arithmetic descriptions and fixed numbers of analytic factors. Our descriptor sizes grow, so below we re-estimate actual counts and error rather than invoke that theorem uniformly. The classical Euler transform itself is not asserted to be new.

## 2. Exact computation and bounds for the multivariate Euler coefficients

Construct (2) inductively on d, maintaining equality through T^{d-1}. If the residual after dividing by the factors already constructed has coefficient A_d(X) at T^d, take its integer coefficients as alpha_{d,j}; the factor (1-X^j T^d)^{-alpha} has first new term alpha X^j T^d. Integer binomial coefficients for arbitrary signed integer exponents show the formal construction is over Z, and uniqueness follows coefficient by coefficient. The degree constraint deg [T^e] <= C e^s is preserved: in a product, sum of the degree bounds C*sum e_i^s is <=C*(sum e_i)^s for integer s>=1. Powers and inverses of a unit series also preserve this property by expansion.

For efficient computation and explicit height, use G(X,T)=T*dF/dT * F^{-1} = sum G_n(X) T^n. From F G=T F', compute

    G_n=n P_n - sum_{i=1}^{n-1} G_i P_{n-i}.

Its degree is <=C n^s, norm satisfies ||G_n||_1 <= 2^{C n^s}(2^n-1). Indeed divide the recurrence's norm inequality by 2^{C n^s}, since i^s+(n-i)^s<=n^s; the normalized sequence H_n obeys H_n<=n+sum_{i<n}H_i, then H_n<=2^n-1 by induction.

Let A_d(X)=sum_j alpha_{d,j}X^j. Logarithmically differentiating (2) (or differentiating each unit factor directly, without a formal log in Z) gives

    G_n(X)=sum_{d|n} d A_d(X^{n/d}).

This is inverted by the elementary Adams-substitution Möbius identity

    n A_n(X)=sum_{k|n} mu(k) G_{n/k}(X^k).                           (4)

To verify it substitute the previous formula and sum the coefficient of d A_d(X^{n/d}); it is sum_{k|n/d}mu(k), equal to 1 if d=n, zero otherwise. Thus division by n in (4) is exact, because the constructive alpha already exists. Degree bounds survive substitution k*C(n/k)^s <= C n^s, and substitutions preserve coefficient norm. In particular

    sum_j |alpha_{d,j}| = ||A_d||_1 <= 2^{(C+1)d^s}                 (5)

since there are at most d divisors, each G term bounded by 2^{(C+1)d^s}. Polynomial operations, divisor loops to b, ordinary sieve mu(k) for k<=b, and exact integer division in (4) all take polynomial b time for fixed C,s; intermediate norm/degree bounds are polynomial bit lengths and polynomial counts of coefficients. This proves actual uniformity of the transform for arbitrary supplied input.

## 3. Dirichlet identity and coefficient formulas

Use the finite ring with basis [n], 1<=n<=N, addition coefficientwise and [x][y]=[xy] if xy<=N, zero otherwise; identity [1]. Every 1+nilpotent series is a unit. Define

    Z_{d,j}=sum_{m^d<=N} m^j [m^d],
    Z_{d,j}^{-1}=sum_{m^d<=N} mu(m)m^j [m^d].

The inverse follows from sum_{r|m}mu(r)=[m=1] under Dirichlet convolution. Comparing each prime's formal factor in (2) shows

    sum_{n<=N} f(n)[n] = product_{d,j} Z_{d,j}^{alpha_{d,j}}.          (6)

This is an exact finite ring equality using unique factorization. For one pair (d,j) and any signed alpha, the coefficient at [m^d] of Z_{d,j}^{alpha} is

    m^j D_alpha(m),      D_alpha(m)=product_{ell^v || m} binom(alpha+v-1,v). (7)

The generalized binomial is an integer for negative alpha too; derive (7) from (1-T)^{-alpha}. It can be computed by the finite product, exact division by v!, including zero/signed coefficients. D_alpha(1)=1. No approximation or division in a finite residue ring is used.

## 4. Large-degree factors: sparse colored partitions

Choose a cutoff D>=2 later, 2<=D<=b+1. In the right side of (6), for each pair (d,j) with d>=D, represent its contribution by one variable x_{d,j}>=1, index x_{d,j}^d and weight x_{d,j}^j D_alpha(x_{d,j}), as in (7). Pairs with alpha=0 can be omitted; leaving them with coefficient 0 on nonunit is also correct. Enumerate all choices whose product of indices is <=N, WITHOUT enumerating individual primes or all x assignments.

For each pair enumerate a bit-length profile h_{d,j}=floor(log_2 x_{d,j})>=0. A necessary condition is sum_{d>=D,j} d h_{d,j}<=b. A profile with h=0 fixes x=1. For every positive h, explicitly loop over all integers 2^h<=x<2^{h+1}. The product-of-index test is repeated exactly on the chosen tuple; profiles alone only impose a necessary bound. Within a profile the number of choices is at most 2^{sum h}<=2^{b/D}. Every feasible tuple occurs once. The product check uses only <=2b+O(1) bits before cutoff, since each x<2^{h+1} and h+1<=2h for h>=1.

How many profiles? They are colored integer partitions of total size <=b with m_d=Cd^s+1 colors for size d, color j. For t=b^{-1/(s+2)}, the count is bounded by

    exp(t b) product_{d>=1}(1-exp(-td))^{-m_d}.

For u>0, sum_{d>=1} d^s exp(-u d) <= O_s(u^{-(s+1)}) uniformly: for u<=1 use integral comparison (e.g. d^s <= (x+1)^s on intervals and e^{-ud}<=e^{-ux}), for u>=1 exponential decay makes u^{s+1} times this sum bounded. Expanding log product as sum_{k>=1,d>=1} m_d exp(-t k d)/k bounds log by O_{C,s}(t^{-(s+1)} sum_{k>=1} k^{-(s+2)})=O_{C,s}(b^{(s+1)/(s+2)}). Therefore total profiles exp(O_{C,s}(b^{(s+1)/(s+2)})). They can actually be generated by recursion over the O_C(b^{s+1}) pairs, trying h=0..floor(remaining/d); every valid partial choice extends by zeros, so number of recursion nodes at most polynomial b times the total leaves, not an additional superexponential factor.

Every nonunit high variable x<=2^{b/D+1}. Factor them by an SPF sieve through this bound, or by trial division within the same exponential budget. Using (7), compute each feasible tuple's integer weight W and integer product Q<=N. The low-part partial sum is evaluated at floor(N/Q). The sum over high tuples of W * lowSum(floor(N/Q)) is exactly the sum of coefficients of (6) by the convolution multiplication rule, even when weights W are negative.

All arithmetic here is polynomial bit time per tuple besides the stated sieve/enumeration: log |alpha|<=O_C(d^s), generalized binomial factors have log magnitude <=v*log(|alpha|+v+1); sum of d*prime-exponent multiplicities across x's <=2b, and j<=Cd^s. Hence bit lengths of weights are O_{C,s}(b^s + b log b) (safe polynomial bound). The product Q and floor division by Q are exact. The entire high enumeration/sieve, excluding lowSum calls, costs

    2^{O_{C,s}( b/D + b^{(s+1)/(s+2)} )} * poly_{C,s}(b).             (8)

It is not an implicit enumeration of N integers. This sparse profile argument also applies to any fixed polynomial number of colors per exponent, as used here.

## 5. Low-degree factor expansion and exact signed count

For d<D, expand Z_{d,j}^{alpha} as |alpha| labelled copies of Z_{d,j} if alpha>0, or Z_{d,j}^{-1} if alpha<0. Exactly R=sum_{d<D,j}|alpha| slots are created, with R<=sum_{d<D}2^{(C+1)d^s} by (5). A labelled slot i has integer x_i>=1, index x_i^{d_i}, and weight x_i^{j_i} times mu(x_i) if its sign is negative. Labelled copies correctly implement convolution powers, not unordered factorizations, since each slot is independently chosen. The unit x=1 has weight1 in either sign. To compute the partial sum with product <=Q0 (Q0=floor(N/Q), 1<=Q0<=N), enumerate h_i=floor(log_2 x_i), at most (b+1)^R profiles; dismiss those with sum d_i h_i>b; omit unit slots. Domain pins 2^{h_i}<=x_i<2^{h_i+1}, and actual integer product <=Q0, are checked exactly inside each remaining count. Slots are disjoint over profiles.

For each slot compute x_i^{j_i} (if j_i>0) with binary exponentiation and bound variable w_i in [0,x_i^{j_i}). These give x_i^{j_i} choices in an exact integer query. If j_i=0 use constant1 with no free variable. For each negative nonunit slot x_i>=2, use the exact Ramanujan identity

    mu(x_i) = sum_{y_i in U(x_i)} exp(2*pi*i*y_i/x_i),

where U(x) are reduced residues. Proof by inclusion-excluding the gcd: sum_{k|x}mu(k) sum_{0<=t<x/k}exp(2*pi*i*t/(x/k)) = mu(x). Require 1<=y_i<x_i and a unique inverse u_i in [1,x_i-1] through y_i*u_i=1+x_i*v_i, 0<=v_i<y_i. This equation holds exactly for reduced residues, and inverse and quotient are unique. Units x_i=1 were already omitted. The exponential is evaluated at (x_i+y_i)/x_i in [1,2], equivalent by periodicity.

We use Ni Theorems 5.3,5.5,6.1 certified evaluation of E(t)=exp(2*pi*i*t), approximation error <=2^{-6 beta-6} on [1,2], and polynomial-time construction of the table at precision beta. Do NOT apply his fixed-number-of-analytic-factors theorem to growing R. By a surviving profile,

    number of raw x choices <=2^{sum h_i}<=2^b;
    product of x_i <2^{sum(h_i+1)}<=2^{2b};
    product of weights x_i^{j_i} <= 2^{2C D^{s-1} b}.

The last inequality uses j_i/d_i<=C D^{s-1}, sum d_i h_i<=b and h_i>=1 on remaining slots. Thus the number of raw terms after adding y and weight choices is <=2^{(3+2C D^{s-1})b}. Choose integer precision beta large constant times (1+C D^{s-1})(b+1). For the cutoff choices below, R=b^{o(1)}, all true phase factors have absolute value1; let delta=2^{-6 beta-6}. The product error of r<=R factors is at most r(1+delta)^{r-1}delta<=2R delta for large b. Multiplying by number of raw terms yields total <1/2 by the chosen precision, separately per profile. For zero negative slots the query is exact without analytic terms. This bound is critical: crude N^{R} choices would need beta proportional to R b and lose the faster rate. The bit-length profiles restrict every assignment before the precision estimate, so the product may be large only within the explicitly bounded box.

Ni Sections 7.1--7.2, Lemmas 5.7,7.2 express each certified evaluator as a finite signed sum of integer component quotients with common denominator s_beta of O(beta) bits. For each chosen pole U+iV and horizontal/vertical component, choose sign branch X=U*x -2^{p_beta}(x+y) <0 or >=0, form denominator X^2+V^2*x^2>0, and component quotient floor(2^{p_beta+t_beta} x*(|X| or |V|x)/denominator). Use unique quotient+remainder, and a free variable in [0,quotient) to count this multiplicity. The other coordinates are constant-size arithmetic constraints with O(beta)-bit values, as in Ni Table 1. Hence we reuse the exact kernel expansion; all auxiliary variables other than genuine multiplicity witnesses are uniquely forced. For the r negative slots there are beta^{O(r)} expanded queries (generator per factor polynomial beta, signs/components), and coefficients are Gaussian integers whose product has O(r beta) bits. Count each nonnegative integer query, form signed Gaussian numerator over denominator s_beta^r, then round its real part. The true profile sum is integer because the Ramanujan sums are mu and all weights are integral. It is recovered EXACTLY. Summing profiles recovers lowSum(Q0), and the outer convolution is likewise exact.

## 6. A linear-width multi-exponent product

We need to check the product of the x_i^{d_i} <=Q0 with actual bounded arithmetic. Independent of the count engine, the following concrete multiplication circuit avoids paying O(b log D) word-width overhead when d ranges up to D.

Each active slot has integer bit budget w_i=h_i+2, so x_i<2^{w_i} including its range comparisons. Let W_d=sum_{i:d_i=d} w_i and W=sum_d d W_d<=3b. For each d set X_d=product of its slots by a balanced binary product tree (omit absent d, and represent X_d=1 as constant). Assign each multiplication output the sum of the descendant leaf widths; all intermediate values are bounded. At each tree depth the width sum is <=W_d. Number of slots of a given d is <=2^{(C+1)d^s}, so that tree has depth O_C(d^s). Its total width bill, including all multiplication/output/equality-chain objects with a constant number of records per multiplication, is O_C(W_d*(1+d^s)). Across d<D this is

    O_{C,s}( b D^{s-1} ).                                            (9)

Now combine distinct d powers in LINEAR weighted width (rather than balanced tree of all final d-powers):
For each binary bit position l of d, form Y_l=product of X_d with that bit equal to 1. To build its product tree, give each positive d its prefix-free Elias gamma code: floor(log2 d) zeros followed by the ordinary binary expansion of d. The code has length 2 floor(log2 d)+1 and is prefix-free (leading zeros determine remaining length). Build the trie of the chosen d codes for bit l, suppress unary branches, use binary multiplication at branch nodes. Therefore each X_d leaf participates in at most O(1+log d) multiplication ancestors; the sum of intermediate width budgets of this tree is at most O(sum_{d:bit_l(d)=1} W_d(1+log d)). Across all l, a given positive d has at most 1+log2 d set bits, so total bill is

    O(sum_d W_d(1+log d)^2) = O(sum_d d W_d)=O(b).

Copy/fan-out edges to the different trees are charged to these same incidences; the bound includes variable references and equality checks. Every intermediate product is uniquely determined and its allocated width is the sum of its factors' widths.

Let V_l=sum_{d:bit_l(d)=1} W_d, then Y_l<2^{V_l} if nonempty. Combine Y_l by binary Horner starting at Z_{l_max+1}=1, Z_l=Y_l*(Z_{l+1})^2. Its result Z_0=product_d X_d^d is exactly the required product. Assign width U_l=sum_{r>=l} 2^{r-l} V_r, omit empty/known unit portions. A stage's multiplication and power objects cost O(U_l), and

    sum_l U_l <= 2 sum_l 2^l V_l = 2 sum_d d W_d = O(b).

This is a deterministic straight-line implementation, not a product oracle. All exponent bits are known indices; the only unknowns are actual x_i. Check Z_0<=Q0 via a final copy at top O(b) width and integer comparison. Each power/mul stage has operands no larger than result width, satisfying the leveled arithmetic layout.

Similarly x_i^{j_i} for the weight is constructed by binary powering: sum of exponents of all intermediate powers is O(j_i), since prefix binary exponents at least double and at most two results occur per prefix. Thus all weight-power/multiplicity objects have total width O(sum_i (1+j_i)w_i)=O_C(b D^{s-1}), by the profile budget. Combining (9), all range pins, and kernel/inverse blocks, the total assigned arithmetic-object bit width is

    S = O_{C,s}( b D^{s-1} + r beta ),                              (10)

where r is the number of active negative slots. The number T of arithmetic objects is O_{C,s}(R*(1+log(D+1)) + D^2*(1+log(D+1))+1) (one per slot/weight tree node/bit tree node/constant-size kernel; generous counting of empty d is allowed). A larger harmless polynomial in D works too. Every variable fits its assigned budget; arithmetic products and addition/carry comparisons use constant-size product/chain layouts, or separate uniquely determined product variables. No general whole-factor product of O(R) inputs is treated as a constant-degree object.

For Theorem B, choose B0 the actual largest padded top arithmetic budget O_{C,s,d0}(b D^{s-1}); the constancy of r follows (5) for d<=d0. Thus (10) gives S=O_{C,s,d0}(b D^{s-1}), despite large R. In Theorem A we can use the simpler bound S=O_{C,s}(T b D^{s-1}), all objects padded uniformly; this avoids relying on the improvement from (10) there.

## 7. Actual weighted network and grouping cost

We spell out the uniform bound used, reusing the precise raw estimates of Tulsyan's arithmetic compiler from the previous Dirichlet-powers note (pinned [commit 4193596](https://github.com/xennygrimmato/eth-hamiltonicity/tree/4193596/lean-bridge-anthropic/bridge/EthFollowup/Primes)). Write B0=Theta(b D^{s-1}) for the top arithmetic parameter, at least all requested object widths from sections 5--6, and S=sum_o w_o over T objects. For each width w_o choose largest dyadic level h with 2^h w_o<=B0, so B0/2^h<2w_o. The compiler's limb count L_h<=2L_0/2^h+1, transform side R_h<=R_0/2^{floor(h/2)}+2, common wire width W0=O(sqrt B0), with W0 L_0=O(B0), W0 R_0=O(B0^{3/4}). Thus W0 sum_o L_h=O(S+T sqrt B0), and W0 sum_o R_h=O(T B0^{3/4}).

Specifically [ArithLNetCount.lean](https://raw.githubusercontent.com/xennygrimmato/eth-hamiltonicity/4193596/lean-bridge-anthropic/bridge/EthFollowup/Primes/ArithLNetCount.lean) gives the raw object-family incidence sums (numAW_eq, aBSum_le') BEFORE the fixed-spread bound; variables/products/chains/comparisons respectively have at most 1,26,4,1 limb-wire multiples, and the balanced stage extra term is O(g(sum_o R_h+T)). A product at the wider result level can read narrower operands by padding as permitted by operand level monotonicity; costs are charged to its own level. Chains have fixed coefficient mass and a product belongs to one such chain. The [ArithLNetDeg.lean](https://raw.githubusercontent.com/xennygrimmato/eth-hamiltonicity/4193596/lean-bridge-anthropic/bridge/EthFollowup/Primes/ArithLNetDeg.lean) raw g_mul_card_inc_le' inequality and the above give the actual network bounds

    U = O(S+T sqrt B0),
    P = O((S+T sqrt B0)/g + T B0^{3/4}+1).                           (11)

All network local weights and shared equality strings are binary. The [ArithLNetParsimony.lean](https://raw.githubusercontent.com/xennygrimmato/eth-hamiltonicity/4193596/lean-bridge-anthropic/bridge/EthFollowup/Primes/ArithLNetParsimony.lean) arithNet_value theorem assumes well-formedness, not spread; it ensures exact count of arithmetic assignments. Width/level construction above keeps products in allowed level direction, and extra free multiplicity variables are genuine counted choices. The generic arithmetic context/reader from [ArithLPackage.lean](https://raw.githubusercontent.com/xennygrimmato/eth-hamiltonicity/4193596/lean-bridge-anthropic/bridge/EthFollowup/Primes/ArithLPackage.lean) uses explicit descriptor and unary top n, counts, g,P. All those parameters and their contexts are polynomial b here (B0=b*polylog b, T=b^o, g polynomial). The raw polynomial reader/geometry is uniform; each row/column local DFT uses O(sqrt B0)-bit words and polynomially many operations. No exponential-size table is constructed, and no fixed-spread constant is extrapolated.

Take actual largest clique level K<=b^{1/50} from Ni Theorem 2.3, g=3K^8. By the bounded power growth of its level schedule log K=Theta(log b), and the levels are constructible polynomial time. In both choices below T=b^{o(1)} and B0=b^{1+o(1)}. Hence

    gP/K = O((S+T sqrt B0)/K + T K^7 B0^{3/4}+K^7)
          = O(S/K + b^{0.89+o(1)}),

where 3/4+7/50=0.89. This is lower order than b/sqrt(log b). U=O(S+T sqrt B0). Set lambda=ceil((U+gP/K)/K^2) and B'=ceil(2gP/K)+g^2. Its main exponent e_l K^2 lambda + 2gP/K has e_l=O(1/sqrt(log b)), so the runtime logarithm is O((S+b)/sqrt(log b)), and the extra K^g and clique polynomial-size factors contribute O(b^{9/50}log b + b^{2/50}log b), negligible. This accounts for actual T' reader polynomial and finite-alphabet Turing overhead as in Ni; all arithmetic query outputs have <=O(T B0) bits. The number of pole/component branches beta^{O(r)} and profile count (b+1)^R add O((R+T)log b)=b^{o(1)} to the log time, with polynomial preparation/recombination. Thus each lowSum call costs

    2^{O((S+b)/sqrt(log b)) + b^{o(1)}} * poly(b).                    (12)

The constants in (11)--(12) are absolute engine/layout constants with any fixed C,s,d0 scale factors indicated; no dependence on a fixed width profile or a variable number of analytic factors is smuggled into them.

## 8. Cutoff choices and running time

Theorem A: take D=max(2,floor(c*(log_2 log_2(b+4))^{1/s})) with c>0 sufficiently small depending only on C,s. From (5), R<=D*2^{(C+1)D^s}<=log(b)^{1/8} for all sufficiently large b if c is chosen, e.g. (C+1)c^s<1/16. The bounded small b cases can be directly evaluated. T<=log(b)^{1/4}, and the simple uniform width estimate S=O_C(T b D^{s-1}) gives log time of (12) O_C(b D^{s-1}/log(b)^{1/4})=o(b/D) for fixed s. The high enumeration (8) dominates at exp(O(b/D)), proving (1). Every summand is exactly recovered with certified rounding regardless of signed f values.

Theorem B: choose D=max(2,ceil((log_2(b+4))^{1/(2s)})), clipped at b+1 if necessary. From (5), R<=D 2^{O_C(sqrt(log b))}=b^{o(1)}, T=b^{o(1)}. All negative slots are among d<=d0, so r<=sum_{d<=d0}2^{(C+1)d^s}=O_{C,s,d0}(1). Formula (10) gives S=O_{C,s,d0}(b D^{s-1}), including beta O_C(b D^{s-1}). Because D^s=Theta(sqrt(log b)), the log time of (12) is O(b/D). High enumeration (8) also costs exp(O(b/D)), since b^{(s+1)/(s+2)}=o(b/D). This proves (3). The linear-width gamma-tree product circuit is essential for the no-extra-log rate when s=1.

All integer result lengths are polynomial in b: for n=product p^e <=N, ||P_e||_1 p^{C e^s}<=2^{C e^s(1+log_2 p)}, sum e^s(1+log p)<=O(b^s), so |f(n)|<=2^{O_C(b^s)} and |sum f|<=N*max. Intermediate signed count combinations have polynomial b bit lengths by the finite boxes and O(T B0) count bound, the high coefficient product bound, and number of profiles/tuples. The state may be streamed through profiles; we assert no strengthened space theorem beyond the time budget.

No unrestricted #CircuitSAT or arbitrary multiplicative function theorem follows: f here is exactly given by prime-independent integer polynomials P_e in p with the indicated growth. In particular the stronger existing general result allowing input-dependent coefficient heights polynomial b even at e=1 is not superseded.

## 9. Brief separate direct Farey rank/select corollary (not a novel mechanism)

Patrascu--Pawlewicz, [Farey Statistics in Time n^{2/3} and Counting Primitive Lattice Points in Polygons](https://arxiv.org/abs/0708.0080), studied exact ranks/order statistics in F_N in O(N^{2/3}) time, following prior ANTS 2004 factoring-hardness discussion. Ni's PDF (searched full text) has no Farey mention; nonetheless his fixed arithmetic-description counting interface already yields the following immediate consequence, so no generic technique novelty is claimed.

Count reduced fractions 0<a<b<=N with a/b<=u/v (u,v bounded by N^{O(1)}, v>0), using a*u'=1+b*v' with 1<=u'<b, 0<=v'<a. Witness inverse and quotient are unique exactly when gcd(a,b)=1. Add comparison a*v<=u*b. This is a fixed number of O(b)-bit arithmetic objects (the letter b here as denominator is distinct from the binary length). Handle 0/1,1/1 separately. Thus deterministic 2^{O(bits(N)/sqrt(log bits(N)))} exact rank by direct fixed-size generic counting; arbitrary rational cutoff may first be bracketed or charged its actual encoding length. To select valid requested 1-index rank k, count all F_N, and binary search smallest dyadic grid index j with rank(j/2^t)>=k, t=2 bits(N)+2. Distinct reduced fractions have distance at least 1/N^2, bigger than grid step. Therefore interval ((j-1)/2^t,j/2^t] contains the unique answer unless it is 0/1 (handled). Recover numerator and denominator by successive exact-count-controlled bit/range bisections on their coordinates restricted to that interval. O(bits(N)) calls, same exponential rate. This does not give polynomial-time integer factorization; it is a subexponential direct arithmetic count as expected from the new engine.

Companion tests check exact Euler expansion including signed powers, generalized binomial coefficients, high tuple enumeration, actual labelled low convolution, and gamma-code multi-exponent product/width bound against direct small-integer arithmetic and sieve factoring. They do not implement the external Ni/Anthropic engine or independently verify its kernel theorem.
