# Approximation schemes for polynomially described multiplicative sums

January 1, 2027

## 1. Statement

Let \(N\ge 2\), \(b=\lceil\log_2(N+1)\rceil\), and \(h=\lfloor\log_2N\rfloor\). The input consists of integer-coefficient polynomials \(P_1,\ldots,P_h\), together with rational accuracy parameters \(0<\varepsilon,\xi\le 1/2\). They define \(f(1)=1\) and a multiplicative function on the relevant integers by

\[
f(p^e)=P_e(p)\qquad(p\text{ prime},\ p^e\le N).
\]

In particular, this is a succinct input model, not an independent oracle for the value at every prime. Let \(D=\max_e\deg P_e\), with the zero polynomial assigned degree zero, and let \(L\) include the explicit encoding lengths of the polynomials, \(N\), and the accuracy parameters. Write

\[
S=\sum_{n\le N}f(n),\qquad A=\sum_{n\le N}|f(n)|.
\]

**Theorem.** There is a randomized algorithm of bit complexity

\[
\operatorname{poly}\bigl(L,b,D,1/\varepsilon,\log(1/\xi)\bigr)
\]

which, with probability at least \(1-\xi\), returns a rational \(\widehat S\) satisfying

\[
|\widehat S-S|\le \varepsilon A.
\]

There is also a deterministic algorithm of bit complexity

\[
\exp\!\left(O\!\left(\log^2\!\left(2+\frac{(b+1)(D+1)}{\varepsilon}\right)\right)\right)
\operatorname{poly}(L,b,D,1/\varepsilon)
\]

with the same guarantee. Both results are unconditional.

If \(f\ge 0\) on \([1,N]\), then \(A=S\ge1\). Hence the randomized result is an FPRAS. Taking internal accuracy \(\varepsilon/2\) gives the usual two-sided factor \(1+\varepsilon\). For signed \(f\), the stated additive error relative to absolute mass does not imply a relative approximation when \(S\) is small or zero.

Division-free integer arithmetic circuits for the local polynomials are also allowed, with promised bounds on output degree and coefficient bit length. One can first expand them in the truncated ring of polynomials modulo a sufficiently large power of two and lift the output coefficients by their centered representatives. Truncation preserves low coefficients even when an intermediate polynomial has enormous degree; modular arithmetic prevents excessive intermediate coefficient growth. The time to expand is polynomial in the circuit size and the promised output bounds and is added to the stated complexity. There is no such conclusion for arbitrary Boolean circuits, an unrestricted oracle indexed by primes, or circuits without these output bounds.

We prove the randomized theorem first. The deterministic variant uses the same rounding, counting and error estimates with a different way of obtaining the bucket weights.

## 2. Uniform local estimates

We use a weak consequence of the unconditional prime number theorem in short intervals: for some absolute \(x_0,c,C>0\), all intervals contained in \([u,2u]\) with length \(\ell\ge(2u)^{3/4}\) and \(u\ge x_0\) contain between \(c\ell/\log u\) and \(C\ell/\log u\) primes, up to harmless endpoint conventions. This is far inside the range of the classical results of Huxley and later refinements. One precise modern source is Guth and Maynard [GM], Corollary 1.3, with its fixed slack chosen below \(3/4-17/30\). Their stated upper length \(x^{0.99}\) is no obstruction: an interval longer than that can be partitioned or covered with intervals of lengths about \(u^{0.9}\) to obtain the requisite constant-factor bounds. We use only these constant-factor bounds, not a high-accuracy short-interval asymptotic.

Markov's polynomial inequality implies that for any polynomial \(P\) of degree at most \(D\), on an interval \(I=[u,v]\) of length \(\ell=v-u\), writing \(M=\max_I |P|\),

\[
\max_I |P'|\le \frac{2D^2M}{\ell}.
\]

Put \(D_1=D+1\). If \(P\ne0\), there is a one-sided subinterval of length \(\ell/(4D_1^2)\) from a point attaining \(M\) on which \(|P|\ge M/2\). We can take a smaller interior closed subinterval to avoid endpoint issues. In particular,

\[
\int_u^v|P(t)|\,dt\ge \frac{M\ell}{8D_1^2}.
\tag{1}
\]

Also, the total variation of \(P\) is at most \(2D_1M\), by partitioning at the zeros of its derivative. Taking the absolute value does not increase total variation. These estimates are independent of the signs and sizes of the polynomial coefficients, including when \(P\) changes sign between primes.

Choose a suberror \(\tau=\varepsilon/100\), and set

\[
K=\left\lceil C_1b^2D_1^2/\tau\right\rceil,\qquad
\delta=K^{-1},\qquad
\alpha=1+\delta,\qquad \eta=\tau/b,
\]

for a sufficiently large absolute \(C_1\). For the randomized algorithm take an integer cutoff \(X\), polynomial in \(b,D,1/\varepsilon\), large enough that

\[
\begin{aligned}
X/2&\ge x_0,\\
\frac{\delta(X/2)}{16D_1^2}&\ge (2X)^{3/4},\\
C_2 b^3D_1^2/(\delta X)&\le \tau,\\
C_2 b^2D_1^2/X&\le \tau
\end{aligned}
\tag{2}
\]

for an appropriately large absolute \(C_2\). The second inequality, for example, follows from \(X\ge C_3(D_1^2/\delta)^4\); all four conditions are thus met with a fixed polynomial cutoff and fixed constants. They also hold with stronger margins as the underlying scale increases. One can round \(X\) up to a power of two.

For an interval \(I=[u,u+\delta u)\), \(u\ge X\), let

\[
W_s=\sum_{p\in I}P(p),\qquad W_a=\sum_{p\in I}|P(p)|,
\]

where the sums are over primes. By the Markov neighborhood and the short-interval estimate,

\[
W_a\ge c_4\,\frac{M\delta u}{D_1^2\log u}
\tag{3}
\]

for nonzero \(P\). Indeed the interior portion of the Markov neighborhood has length at least \(\delta u/(8D_1^2)\); condition (2) makes this long enough for the prime-count estimate. Consequently a nonzero polynomial has strictly positive absolute prime mass in each such complete bucket. It follows that, throughout buckets used by the algorithm,

\[
\max_{p\in I}\frac{|P(p)|}{W_a}
\le C_4\frac{D_1^2 b}{\delta X}\le\frac{\tau}{b^2}.
\tag{4}
\]

For these formulas we may absorb fixed factors converting between natural and binary logarithms into the constants, since \(u\le N\).

## 3. Geometric buckets and randomized weight estimates

Compute the rational powers of \(\alpha\) through

\[
J=\max\{j\in\mathbb Z_{\ge0}:\alpha^j\le N\}.
\]

There are \(J=O(b/\delta)\) of them. If some \(j\le J\) satisfies \(\alpha^j\ge X\), let \(j_0\) be the smallest such index and set \(Y=\alpha^{j_0}\). Then \(X\le Y<\alpha X\), except that equality at endpoints is harmless. Otherwise treat all primes up to \(N\) as small; in this case \(N<\alpha X\), so this is still within the polynomial time bound.

The small primes are those \(p<Y\); the other primes are large. Use complete large buckets

\[
I_j=[\alpha^j,\alpha^{j+1}),\qquad j_0\le j<J.
\]

Rounding a prime power \(p^e\), \(p\in I_j\), means replacing it **only in the product-size test** by \(\alpha^{e(j+1)}\). Its actual weight \(P_e(p)\) is not rounded. Since \(p\ge\alpha^j\) and \(p<\alpha^{j+1}\), the size is increased by a factor at most \(\alpha^e\). Its integer rounded cost is \(e(j+1)\). We need only types \((j,e)\) with \(1\le e\le h\) and \(e(j+1)\le J\). In particular \(p^e\le N\) for every prime in an admissible bucket/type. The final incomplete bucket, and types of individually excessive rounded cost, are omitted because their rounded size alone exceeds \(N\). This omission will be covered by the boundary estimate, not assumed harmless.

For each admissible type, write \(W_s(j,e),W_a(j,e)\) for the true signed and absolute masses:

\[
W_s(j,e)=\sum_{p\in I_j}P_e(p),\qquad
W_a(j,e)=\sum_{p\in I_j}|P_e(p)|.
\]

There are at most \(T=Jb\) such types. For a zero polynomial use weight zero exactly. Otherwise let \(B_I\) be the number of integers in the bucket, computable from its rational endpoints by ceilings. Draw integers uniformly from this set. Test each for primality by a deterministic polynomial-time primality test [AKS]. On a sampled integer \(u'\), let \(Z=P_e(u')\) if it is prime and \(Z=0\) otherwise. Then

\[
\mathbb E Z=W_s/B_I,\qquad
\mu_a=\mathbb E|Z|=W_a/B_I.
\]

The integer bucket size satisfies \(B_I=\Theta(\delta u)\), and (3) implies

\[
|Z|\le M,\qquad
\mu_a\ge c_5M/(D_1^2 b).
\]

Neither \(M\) nor \(\mu_a\) needs to be computed. Hoeffding's inequality shows that the empirical mean of \(s\) independent samples satisfies

\[
\Pr\left[|\overline Z-\mathbb E Z|>\eta\mu_a\right]
\le 2\exp\left(-c_6s\eta^2/(D_1^4b^2)\right).
\]

The same bound holds for the empirical mean of \(|Z|\). Choose, uniformly for all types,

\[
s=\left\lceil C_5 D_1^4b^2\eta^{-2}
\log(8\max(1,T)/\xi)\right\rceil.
\]

Multiplying the sample mean by \(B_I\) produces an estimate \(\widetilde W_s\), and analogously an optional \(\widetilde W_a\). The union bound gives, simultaneously over all types, with probability at least \(1-\xi/2\),

\[
\begin{split}
|\widetilde W_s-W_s|&\le\eta W_a,\\
|\widetilde W_a-W_a|&\le\eta W_a.
\end{split}
\tag{5}
\]

The second estimate is useful if one wants a separate estimate of \(A\). If \(W_a>0\), an all-zero sample would violate the second inequality, since \(\eta<1\); thus on the good event the absolute estimator is positive. Signed weights, in contrast, may cancel and legitimately yield a zero signed estimate. We never infer nonzero signed mass from positivity of absolute mass.

All draws can be generated by uniform binary rejection using \(O(b)\) bits per attempt, with acceptance probability at least \(1/2\); the interval of size one is handled directly. Cap each loop after \(O(\log(Ts/\xi))\) attempts, and report failure if the cap is reached. This adds at most \(\xi/2\) failure probability by the union bound. Conditional on successful generation, each draw is independent and exactly uniform. Alternatively, use uncapped rejection if expected time is preferred. The capped construction gives the stated polynomial worst-case time bound. All subsequent analysis is on the simultaneous good event; its probability is at least \(1-\xi\).

## 4. Small primes: compress cumulative counts, not capacities

Explicitly enumerate the \(m\) small primes \(p_1,\ldots,p_m\) by an ordinary sieve up to the cutoff. Thus \(m\le2X\), or \(m\le N<\alpha X\) in the small-only case.

For each \(i\), define \(F_i^+(t)\) and \(F_i^-(t)\) for integer \(0\le t\le N\). They are the sums of \(|f(n)|\) over positive integers \(n\le t\) supported on the first \(i\) primes, separated by the positive or negative sign of \(f(n)\). Ignore zero-weight terms. Initially \(F_0^+(t)=\mathbf1_{t\ge1}\) and \(F_0^-(t)=0\). The update for prime \(p_i\) chooses an exponent \(e\ge0\), with \(p_i^e\le N\), where the weight of \(e=0\) is 1. If the corresponding weight has magnitude \(w\) and sign \(\sigma\), contribute \(wF_{i-1}^{\rho}(\lfloor t/p_i^e\rfloor)\) to sign \(\sigma\rho\). This is an exact nonnegative recurrence separately in the two parities; prime factorization is unique and each prime exponent is chosen only once.

Do not explicitly store all capacities. Represent each approximate cumulative function \(G_i^{\rho}\) by an increasing list of integer breakpoints, maintaining

\[
G_i^\rho(t)\le F_i^\rho(t)\le (1+\gamma)^iG_i^\rho(t),
\qquad
\gamma=\frac{\tau}{10\max(1,m)}.
\tag{6}
\]

Given \(G_{i-1}^{\rho}\), apply the recurrence exactly to its step function: every breakpoint \(x\) with increase \(\Delta\) is shifted to \(xp_i^e\) and contributes increase \(w\Delta\) to the target sign, if the shifted breakpoint is at most \(N\). Sort and merge these breakpoints to obtain raw monotone functions \(H_i^\rho\). The nonnegative recurrence preserves the previous error, giving

\[
H_i^\rho(t)\le F_i^\rho(t)\le (1+\gamma)^{i-1}H_i^\rho(t).
\]

For each sign separately keep its first positive breakpoint, if there is one. Thereafter retain a breakpoint precisely when the raw cumulative value exceeds \(1+\gamma\) times the last retained value. This produces \(G_i^\rho\), taking the last retained value on intervals between breakpoints, and gives \(G_i^\rho\le H_i^\rho\le(1+\gamma)G_i^\rho\) at every threshold. Zero prefixes remain zero. Thus (6) follows by induction. **All product-threshold decisions here are exact integer comparisons:** only accumulated masses, not thresholds or logarithmic weights, are compressed.

If \(C\) bounds the coefficient bit length, each local weight has \(O(C+Db+\log(D+2))\) bits. A product uses at most \(b\) distinct prime factors, and every CDF sums at most \(N\) terms, so all cumulative values have

\[
B_{\rm mass}=O(b(C+Db+\log(D+2))+b)
\]

bits. Each retained positive value increases by a factor exceeding \(1+\gamma\), and the true approximants are nonnegative integers no larger than the true counts. Hence lists have \(O(1+B_{\rm mass}/\gamma)\) breakpoints per sign. There are at most \(b+1\) choices for each small prime; shifting, sorting, merging and trimming take a total of \(\operatorname{poly}(m,L,b,D,1/\varepsilon)\) bit operations. These are standard weighted-knapsack CDF trimming ideas; see also [SVV], [GKM+], [LS].

Let \(F_s=F_m^+-F_m^-\), \(F_a=F_m^++F_m^-\), and \(G_s=G_m^+-G_m^-\). Since \((1+\gamma)^m\le e^{\tau/10}\), (6) implies

\[
|G_s(t)-F_s(t)|\le\tau F_a(t),\qquad |G_s(t)|\le F_a(t).
\tag{7}
\]

## 5. One exponential for all large-prime choices

Consider first a fixed pattern \(k=(k_{j,e})\) of counts of primes of each admissible type. At rounded cost

\[
d=\sum_{j,e} e(j+1)k_{j,e}\le J
\]

the pattern has at most \(b\) total slots and at most \(b\) total exponent units: every rounded prime is at least 2 and its rounded product is at most \(\alpha^J\le N\).

Temporarily allow independently drawn primes with replacement within each type. The resulting absolute and signed masses, after dividing by permutations of identical-type slots, are

\[
I_a(k)=\prod_{j,e}\frac{W_a(j,e)^{k_{j,e}}}{k_{j,e}!},
\qquad
I_s(k)=\prod_{j,e}\frac{W_s(j,e)^{k_{j,e}}}{k_{j,e}!}.
\]

Let \(T_a(k),T_s(k)\) be the same absolute and signed masses restricted to choices having distinct underlying primes. With distinct primes, the factorial divisors remove exactly the orderings of identical-type slots, so \(T_a,T_s\) counts every actual large-prime product for that pattern once. A repeated prime is forbidden even if it is assigned two *different* exponents. Distinct buckets have disjoint primes, so only intra-bucket collisions can occur.

Patterns of zero absolute mass contribute zero and can be ignored. For every other pattern, divide each slot's absolute prime weights by the corresponding \(W_a(j,e)>0\). This gives independent probability distributions. By (4), the probability that two slots in the same bucket choose the same prime is at most \(\tau/b^2\), including mixed exponents. A union bound over at most \(b^2\) pairs yields collision probability at most \(\tau\). Thus

\[
(1-\tau)I_a(k)\le T_a(k)\le I_a(k).
\tag{8}
\]

Also, the absolute mass of all signed collision terms is bounded by their unsigned weight, so

\[
|I_s(k)-T_s(k)|\le I_a(k)-T_a(k)\le\tau I_a(k).
\tag{9}
\]

Let \(\widetilde I_s(k)\) be obtained by substituting the approximate signed \(W_s\) of (5). Since \(|W_s|\le W_a\) and each signed weight error is at most \(\eta W_a\), expansion or telescoping of a product with at most \(b\) slots gives

\[
|\widetilde I_s(k)-I_s(k)|
\le\big((1+\eta)^b-1\big)I_a(k)\le2\tau I_a(k).
\]

This remains true for zero signed sums and negative coefficients. Combining with (8),(9),

\[
|\widetilde I_s(k)-T_s(k)|\le4\tau T_a(k).
\tag{10}
\]

The conversion from \(I_a\) to \(T_a\) in (8) is important: the collision loss is controlled relative to the **true distinct-prime absolute mass**, not merely the independent replacement model. Summing over all patterns of cost \(d\), let \(C_s(d), C_a(d)\) be the true distinct-prime signed and absolute masses, and \(\widetilde C_s(d)\) our approximate coefficient. Then

\[
|\widetilde C_s(d)-C_s(d)|\le4\tau C_a(d).
\tag{11}
\]

All approximate coefficients are obtained by the single formal power series

\[
U(t)=\sum_{j,e}\widetilde W_s(j,e)t^{e(j+1)},\qquad
\widetilde C(t)=\exp(U(t))\bmod t^{J+1}.
\]

Indeed each exponential of one monomial expands into the per-type terms \(W^{k}/k!\) above, and multiplication accumulates rounded costs. The coefficients can be computed without numerical exponentiation, by rational arithmetic:

\[
\widetilde C_s(0)=1,\qquad
d\widetilde C_s(d)=\sum_{i=1}^d i[t^i]U(t)\,\widetilde C_s(d-i)
\quad(1\le d\le J).
\tag{12}
\]

The sampled \(\widetilde W_s\)'s have common denominator \(s\) and polynomial bit lengths. Each truncated power-series coefficient has denominator dividing \(s^J J!\), since it is a linear combination of coefficients of \(U^r/r!\) with \(r\le J\). Numerator bit lengths remain polynomial: take the sum of the absolute values of all coefficients of \(U\), raise one plus it to the power \(J\), and multiply by the denominator bound. This bounds every absolute coefficient of the truncated exponential, even when cancellation occurs. The rational recurrence takes polynomial bit time, keeping fractions reduced after each operation; intermediate partial sums of at most \(J\) such rational terms have polynomial bit length as well.

## 6. Combining the two parts

Compute

\[
\widehat S=\sum_{d=0}^{J}
\widetilde C_s(d)\,
G_s\!\left(\left\lfloor N/\alpha^d\right\rfloor\right).
\tag{13}
\]

Every floor here can be evaluated by exact divisions of integers representing the rational \(\alpha^d\). Let \(S_\uparrow,A_\uparrow\) be the true signed and absolute weighted sums restricted to integers whose rounded size is at most \(N\). The small prime contribution is left exact in their sizes. Because all rounding of large prime powers is upward, every such integer is genuinely at most \(N\), and \(A_\uparrow\le A\).

By the decomposition of each integer into its small- and large-prime factors,

\[
S_\uparrow=\sum_d C_s(d)F_s(\lfloor N/\alpha^d\rfloor),\qquad
A_\uparrow=\sum_d C_a(d)F_a(\lfloor N/\alpha^d\rfloor).
\]

Using \(|C_s|\le C_a\), (7) and (11), termwise,

\[
|\widehat S-S_\uparrow|\le5\tau A_\uparrow\le5\tau A.
\tag{14}
\]

The remaining issue is whether potentially sharp concentration near \(N\) makes upward rounding lose substantial mass. The next step is needed even for entirely nonnegative local weights.

## 7. Bound the true boundary loss

If an actual integer \(n\le N\) is excluded from the rounded calculation, it has a large prime factor and

\[
n>N/\alpha^b,
\tag{15}
\]

because the product-size increase is at most \(\alpha^{\sum e}\le\alpha^b\). This includes omitted final incomplete buckets and types that by themselves exceed the rounded capacity. An integer with only small primes has never had its size rounded and cannot be lost.

Write a possibly excluded integer as \(n=mp^e\) for a chosen large prime divisor \(p\), with \(p\nmid m\), so the exponent \(e\) is its exact valuation. Fix \(m,e\), and set \(B=(N/m)^{1/e}\). We only need \(B\ge Y\ge X\). The potentially lost primes lie in

\[
B\alpha^{-b/e}<p\le B.
\tag{16}
\]

The interval is contained in \([B-b\delta B,B]\subseteq[B/2,B]\), since \(1-\alpha^{-b/e}\le b\delta/e\le b\delta\) and \(\delta b<1/2\).

Consider \(P_e\) over \([B/2,B]\), and put \(M=\max|P_e|\) there. If \(P_e=0\) the whole comparison is zero. Otherwise Markov gives an interior subinterval of length at least \(B/(16D_1^2)\) on which \(|P_e|\ge M/2\). Conditions (2) ensure the uniform short-interval prime lower bound applies there, so

\[
\sum_{\substack{B/2\le q\le B\\q\ {\rm prime}}}|P_e(q)|
\ge c_7\frac{MB}{D_1^2\log B}.
\tag{17}
\]

Deleting the primes \(q\mid m\) removes at most \(bM\). By the polynomial cutoff in (2), this is at most half the right-hand side of (17).

For the numerator, the covering interval \([B-b\delta B,B]\) has length \(b\delta B\), large enough by (2) for the uniform prime count upper bound at scale \(B/2\). Thus it contains at most \(C_7 b\delta B/\log B\) primes. Each has absolute weight at most \(M\) because the whole covering interval lies in \([B/2,B]\). Combining these estimates, whether or not some compared primes lie below \(Y\),

\[
\sum_{\substack{B\alpha^{-b/e}<p\le B\\p\ {\rm prime},\,p\nmid m}}
|P_e(p)|
\le \frac{\tau}{b}
\sum_{\substack{B/2\le q\le B\\q\ {\rm prime},\,q\nmid m}}
|P_e(q)|,
\tag{18}
\]

where the ratio \(O(D_1^2b\delta)\le\tau/b\) follows by choice of \(C_1\).

Multiply (18) by \(|f(m)|\) and sum over all \(m,e\) with \(B\ge Y\). Every integer lost by the rounding has at least one large prime divisor and therefore contributes at least once to the left-hand side. Every comparator integer \(mq^e\) on the right is at most \(N\). Crucially, the condition \(q\nmid m\) makes each distinct prime divisor of this integer determine at most one representation \((m,e,q)\); each comparator integer therefore appears at most \(b\) times. By multiplicativity and nonnegative absolute mass, the absolute weight lost is at most \((\tau/b)bA=\tau A\). In particular,

\[
|S-S_\uparrow|\le\tau A.
\tag{19}
\]

The argument does not assume a smooth distribution of the weighted integers \(n\), monotonicity of the local polynomials, or positive signed mass. Only a local comparison after replacing one large prime is used. This is why highly concentrated weights on small-prime products do not cause a problem.

Combining (14),(19) gives \(|\widehat S-S|\le6\tau A\le\varepsilon A\), on the simultaneous sampling good event.

## 8. Randomized bit complexity

The cutoff \(X\) in (2) is polynomial in \(b,D,1/\varepsilon\). Enumerating the small primes and all small-prime CDF operations therefore takes polynomial time in the theorem parameters. The number \(J=O(b/\delta)\), number of types \(T\le Jb\), samples per type \(s\), and their capped rejection sampling and deterministic prime tests are all polynomial as well. The binary length of each rational bucket endpoint is \(O(J\log K)\). Evaluating the input polynomial at a sampled integer requires polynomial bit time in its degree, bit size and \(b\); all weights have polynomial bit lengths. The rational coefficient and product-threshold costs of (12),(13) have already been bounded. Thus the full running time is polynomial in the encoded input, \(D\), \(b\), \(1/\varepsilon\) and \(\log(1/\xi)\), including for the bounded-time sampling convention.

For a long binary rational accuracy encoding, first choose a dyadic accuracy within a factor two from below (and similarly a safe dyadic failure budget); the time spent reading that encoding is included in \(L\). Taking \(N=1\) as a separate case returns \(1\) immediately. This completes the randomized theorem.

## 9. Deterministic bucket weights

The same counting structure admits deterministic approximation at a larger cutoff. Use the classical effective unconditional estimate

\[
|\pi(x)-\operatorname{Li}(x)|\le C_8 x E(x),
\qquad E(x)=\exp(-c_8\sqrt{\log x}).
\]

For an explicit source see [FKS], which directly bounds the prime-counting error with a polynomial-in-\(\log x\) factor and this exponential form; reducing the exponential constant absorbs that factor.

For \(H=P_e\) or \(H=|P_e|\), on a complete bucket \(I=[u,v)\) with \(v=\alpha u\), use the total-variation bound from Section 2 and partial summation to obtain

\[
\left|\sum_{p\in I}H(p)-\int_u^v\frac{H(t)}{\log t}\,dt\right|
\le C_9 D_1 M v E(u).
\tag{20}
\]

Endpoint terms can be absorbed after increasing the fixed constant. The absolute weight integral is at least \(M(v-u)/(8D_1^2\log v)\) by (1). The ratio of the error bound (20) to this lower bound is therefore

\[
O\!\left(D_1^3 b E(u)/\delta\right).
\]

Enlarge the cutoff to

\[
X_{\mathrm{det}}=
\exp\!\left(O\!\left(\log^2\!\left(2+\frac{(b+1)D_1}{\varepsilon}\right)\right)\right)
\]

so that the previous polynomial cutoff conditions hold and the displayed ratio is at most a small constant times \(\eta\) for \(u\ge X_{\mathrm{det}}\). A uniformly constructible choice is a power of two whose exponent is a sufficiently large constant times the square of the binary bit length of \(\lceil 2+(b+1)D_1/\tau\rceil\). Every required reciprocal threshold is polynomial in \(b,D_1,1/\tau\), so this single choice suffices.

Evaluate both the signed and the absolute integrals in (20) by rational midpoint quadrature. On the bucket one can replace \(1/\log t\) by \(1/\log u\) with relative pointwise error at most \(\delta/\log u\), a small fraction of \(\eta\). With \(r\) equally spaced midpoints, the Markov derivative estimate gives an absolute quadrature error for the integral of \(P_e\) or \(|P_e|\) bounded by \(O(D_1^2M(v-u)/r)\). Relative to the lower bound in (1), this is \(O(D_1^4/r)\). Thus \(\operatorname{poly}(b,D,1/\varepsilon)\) samples suffice. The polynomial evaluations are exact rational operations, and a certified sufficiently precise \(\log u\) can be obtained by range reduction to \([1,2]\) and the convergent logarithm series there. Round weight estimates to a common dyadic denominator of \(O(\log(1/\eta))\) bits. The absolute rounding error is negligible relative to \(\eta W_a\) because a nonzero integer absolute mass is at least 1. Identically zero local polynomials are handled separately; all other admissible bucket absolute masses are positive by the earlier lower bounds. Choosing the error allocations with sufficiently conservative constants yields (5) deterministically for signed as well as absolute weights. In particular this does not assume that \(P_e(t)\) is nonnegative for real \(t\).

The same small-prime CDF algorithm, collision estimates, exponential and boundary proof now apply without sampling. All arithmetic other than the explicit small-prime work is still polynomial. Since the small prime count is \(O(X_{\mathrm{det}})\) and its DP cost is a fixed polynomial in that count and the input parameters, the deterministic bit complexity is the quasipolynomial bound in the theorem. This completes the proof.

For perspective, replacing the classical error by the effective Vinogradov–Korobov prime number theorem bound \(\exp(-c(\log x)^{3/5}/(\log\log x)^{1/5})\) changes the cutoff exponent to \(O((\log z)^{5/3}(\log\log z)^{1/3})\), \(z=2+(b+1)D_1/\varepsilon\). Under the ordinary Riemann hypothesis for \(\zeta(s)\), the standard square-root prime-counting error would make the deterministic cutoff polynomial and hence give a conditional deterministic FPTAS in the nonnegative case. The unconditional results do not use this hypothesis.

## 10. Related work and limits

**Explicit knapsack versus a succinct number-theoretic universe.** Approximate knapsack counting has classical randomized and deterministic polynomial-time schemes [SVV, GKM+]. Li and Shi [LS] also approximate the tail of a sum of independent integer random variables under CDF oracle access. These methods are polynomial in the number of explicit items/random variables. A direct prime-by-prime reduction here would have \(\pi(N)\) possible prime choices, which is exponential in the input bit length \(b\). The proof above uses those familiar trimming ideas only for a polynomial-size explicit small-prime set and compresses the exponentially many possible large prime choices.

**Smooth number counts.** Hunter and Sorenson [HS], Sorenson [So], and Makdad and Sorenson [MS] give approximation algorithms for counts \(\Psi(x,y)\) of integers whose prime factors are bounded by \(y\), with specific analytic/computational regimes. These are relevant precedent for compressed descriptions of multiplicative objects, but are not direct statements for arbitrary input polynomials \(P_e\) and an accuracy parameter. In particular, the present polynomial model does not automatically represent an arbitrary sharp prime cutoff indicator.

**Uniform random integers with known factorization.** Classical algorithms provide such samples efficiently (Bach [Ba], Kalai [Ka]). Uniform samples alone do not give a relative approximation for arbitrary weights in our model. For the elementary input \(N=2^h\), \(P_h=1\) and all other \(P_e=0\), only 1 and \(N\) have nonzero weight. Uniform integer sampling almost never sees the contribution at \(N\); the exact threshold treatment of small primes handles it. This is not a lower bound for all randomized methods, merely an illustration that efficient uniform sampling is insufficient as a black-box relative estimator.

**Why the local representation matters.** If independent local oracle assignments were permitted instead of polynomial data, let every prime-power value be zero except possibly f(p^2)=1 at a single secret prime p<=sqrt(N). The two cases (all zero local values, or one marked prime) have sums 1 and 2. Relative error below 1/3 distinguishes them, so random marking shows that a constant-success algorithm in that oracle model needs a linear number of queries in the possible primes, Omega(pi(sqrt(N))), regardless of the present FPRAS. The polynomial input hypothesis is therefore a substantive restriction.

**Signs and conditioning.** The absolute mass guarantee is deliberate. If \(S\) is nonzero with condition number \(\kappa=A/|S|\), one can run the same approximation for \(A\) and for \(S\), then refine precision until a certified interval for \(S\) meets a desired relative tolerance. For example an estimate \(\widehat A\) obeying \(|\widehat A-A|\le\varepsilon_A A\) makes \(\varepsilon_S\widehat A/(1-\varepsilon_A)\) a certified error radius for \(\widehat S\), on the simultaneous good events in the randomized case. Near zero, no uniform relative runtime follows. Thus in particular the theorem is not a relative-approximation result for an arbitrary Mertens sum.

A focused search of approximate-counting and smooth-number algorithm literature did not locate a result directly stating the same arbitrary explicit polynomial local-value model and guarantee. This is not a complete priority review and we make no claim to be the first. Our exact summation algorithms are a separate project result and are not used as primitives in either proof here.

## 11. Finite checks

Direct-enumeration comparisons were performed for 500 small instances containing signed random local polynomials, Möbius, divisor counts, and polynomials with real roots. The tests covered 1,620,242 signwise CDF trimming inequalities, 9,961 signed exponential/coefficient/collision inequalities, 500 complete rounded distinct-prime convolutions, and 176,686 boundary-threshold prerequisites. All passed.

The tests deliberately used exact bucket weights and much smaller cutoffs than those required by analytic theorems, so both branches are exercised. They verify finite combinatorial identities and error-accounting invariants, not asymptotic prime-density bounds or actual performance of optimized implementations. Prime-distribution and sampling accuracy are established by the mathematical arguments above.

## References

- [AKS] Manindra Agrawal, Neeraj Kayal, Nitin Saxena. *PRIMES is in P*. Annals of Mathematics, 160 (2004), 781–793.
- [GM] Larry Guth, James Maynard. *New large value estimates for Dirichlet polynomials*. [arXiv:2405.20552v2](https://arxiv.org/abs/2405.20552), Corollary 1.3.
- [FKS] Andrew Fiori, Habiba Kadiri, Joshua Swidinsky. *Sharper bounds for the error term in the Prime Number Theorem*. [arXiv:2206.12557](https://arxiv.org/abs/2206.12557).
- [SVV] Daniel Štefankovič, Santosh Vempala, Eric Vigoda. *A Deterministic Polynomial-time Approximation Scheme for Counting Knapsack Solutions*. [arXiv:1008.1687](https://arxiv.org/abs/1008.1687).
- [GKM+] Parikshit Gopalan, Adam Klivans, Raghu Meka, Daniel Štefankovič, Santosh Vempala, Eric Vigoda. *An FPTAS for #Knapsack and Related Counting Problems*. FOCS 2011, [DOI 10.1109/FOCS.2011.32](https://doi.org/10.1109/focs.2011.32).
- [LS] Jian Li, Tianlin Shi. *A Fully Polynomial-Time Approximation Scheme for Approximating a Sum of Random Variables*. [arXiv:1303.6071](https://arxiv.org/abs/1303.6071).
- [HS] Simon Hunter, Jonathan Sorenson. *Approximating the number of integers free of large prime factors*. Mathematics of Computation, 66 (1997), [DOI 10.1090/S0025-5718-97-00874-0](https://doi.org/10.1090/S0025-5718-97-00874-0).
- [So] Jonathan Sorenson. *A fast algorithm for approximately counting smooth numbers*. ANTS-IV (2000), [DOI 10.1007/10722028_36](https://doi.org/10.1007/10722028_36).
- [MS] Chloe Makdad, Jonathan Sorenson. *An Algorithm for Ennola's Second Theorem and Counting Smooth Numbers in Practice*. [arXiv:2208.01725](https://arxiv.org/abs/2208.01725).
- [Ba] Eric Bach. *How to Generate Factored Random Numbers*. SIAM Journal on Computing, 17 (1988), [DOI 10.1137/0217012](https://doi.org/10.1137/0217012).
- [Ka] Adam Kalai. *Generating Random Factored Numbers, Easily*. Journal of Cryptology, 16 (2003), [DOI 10.1007/s00145-003-0051-5](https://doi.org/10.1007/s00145-003-0051-5).
