# Sparse signed product and exact division in an ordered arithmetic RAM, with actual output sparsity

Mathematical research note, 2026-12-31. The central new observation is a direct coefficient-ratio decoder for locator polynomials whose roots are distinct powers of 4. No generic polynomial factorization, root operation, exponential, logarithm, floor, or unbounded-integer bit trick is used. The other ingredients are classical Prony / fast Padé and transposed Vandermonde reconstruction. The result concerns an **exact ordered arithmetic/RAM model** (each field arithmetic and comparison costs one unit, no bit bound on real/rational intermediate magnitudes). Integer exponent indices have ordinary O(log(D+2)+log(S+2))-bit words. It is not a sparse integer bit-complexity, modular finite-field, floating-point, or word-RAM coefficient theorem.

## Statements

Let f,g be univariate sparse polynomials, nonnegative integer exponents and arbitrary signed coefficients from an ordered field K. A degree bound D≥2 includes input degrees and relevant output degree. Let s_f,s_g be input numbers of nonzero terms; let t be the actual number of nonzero terms in the product or in the exact polynomial quotient. Set S=max(1,s_f,s_g,t). Let M(s) be the arithmetic cost of degree-s dense multiplication, with the usual smooth superlinear growth (Cantor–Kaltofen is sufficient; the previous uniformly constructed M(s)=O_ε(s log^{1/2+ε}s) is another option).

1. **Promised support bound, arbitrary ordered field:** if a valid upper bound T≥t is supplied, deterministic exact sparse multiplication, or exact division when the quotient is a polynomial, costs O(M(H) log(H+1)+H log(D+1)), H=max(1,s_f,s_g,T). Arbitrary signs and cancellations are allowed. In the division version exact divisibility is a promise.
2. **Unknown actual t, explicitly rational coefficients:** for f,g coefficients given as signed integers or numerator/denominator integer pairs, deterministic exact multiplication and (promised exact) polynomial division cost O(M(S) log(S+1)+S log(D+1)) arithmetic+index operations. No coefficient-height parameter in this ordered arithmetic model. Work is output-sensitive even when the structural support of the product is quadratic but actual output sparse. Exact division by a nonzero polynomial is permitted; a zero divisor is rejected. If not actually divisible, our algorithm can reject after a full degree bound, but no efficient sparse bound is asserted for that case.
3. **Unknown actual t, arbitrary real coefficients:** the same shape of output-sensitive upper bound holds with randomized verification and bounded failure probability δ, O(M(S) log(S+1)+ S log(D+1) + log(S+1) log(1/δ)) where the usual random-word setup is available. This is Monte Carlo (never call it Las Vegas). No deterministic unknown-sparsity guarantee for arbitrary real coefficients is claimed.

With classical M(s)=O(s log s loglog s), main term O(S log² S loglog S+S log D). The earlier uniform half-log multiplication result would give O_ε(S log^{3/2+ε}S+S log D) on the present exact abstract field model. Not a claim of a new circuit exponent for multiplication or half-GCD itself. Real-RAM magnitudes of 4^D, determinant bounds, and verification evaluations may be enormous; the results are operation counts only.

## 1. Direct exponent decoder: the key lemma

Let Q(X)=∏_{i=1}^t(X−β_i), β_i=4^{e_i}, with integers D≥e_1>⋯>e_t≥0. Write E_k=(-1)^k[X^{t−k}]Q, E_0=1, and B_k=β_1⋯β_k. Then

    B_k ≤ E_k ≤ (3/2) B_k,
    (2/3) β_k ≤ E_k/E_{k−1} ≤ (3/2) β_k.

Proof: leading product B_k is one term of E_k. For a subset j_1<⋯<j_k, β_{j_i}/β_i ≤4^{−(j_i−i)}; the integers d_i=j_i−i are nonnegative and nondecreasing. Infinite extension of this sum over such d yields

    E_k/B_k ≤ Σ_{0≤d_1≤⋯≤d_k} 4^{−Σ d_i}
            = ∏_{r=1}^k (1−4^{-r})^{-1}
            ≤ (1−Σ_{r=1}^k4^{-r})^{-1} < 3/2.

The equality is obtained by writing d_i as cumulative sums of nonnegative differences; the product inequality ∏(1−a_r)≥1−Σa_r holds by induction. If working over a non-Archimedean ordered field, the infinite sum here is only notation: use rational finite truncated bounds term-by-term, so no completeness axiom is used. Dividing numerator and denominator by B_k and B_{k−1} gives the claimed interval. The intervals [(2/3)4^e,(3/2)4^e] for integer e are disjoint; in fact e is the maximal e'∈[0,D] with 4^{e'}≤2(E_k/E_{k−1}).

Precompute 4^{2^j}, j=0,…,floor(log₂ D) by repeated squaring. Recover each e by greedy inclusion of bits from high to low, maintaining current product equal to 4^{partial exponent}, with ordinary integer comparison to D and exact field comparison. O(log(D+1)) comparisons/multiplications per root, no log/floor function evaluated. For a hypothetical incorrect Q, reject if E_i are not positive, the decoded ratios leave the promised intervals, exponents are duplicated or out of order, or their product ∏(X−4^{e_i}) does not equal Q. The final product-tree check costs O(M(t)log(t+1)). Overall deterministic O(t log(D+1)+M(t)log(t+1)) decoding, and no root-finding machinery.

## 2. Compute geometric moments without quadratic work

For a sparse polynomial f=Σ_i c_i x^{e_i} and an optional nonzero scale a∈K, define β_i=4^{e_i} and w_i=c_i a^{e_i}, computed by binary powering in O(s_f log(D+1)). The geometric sequence f(a 4^k) has generating function

    S_f(z)=Σ_{k≥0} f(a 4^k) z^k= Σ_i w_i/(1−β_i z).

Build a fraction N_f/D_f by merging leaves (w_i,1−β_i z) with standard numerator cross-products and denominator products. A balanced product tree takes O(M(s_f)log(s_f+1)) arithmetic operations. D_f(0)=1, so Newton inversion and multiplication extract first 2T entries of S_f in O(M(s_f+T)) further time (or truncate first). Same for g. All formal series manipulations use ordinary coefficient arrays and actual polynomial arithmetic.

* For multiplication choose a=1; multiply the two moment vectors entrywise. The result y_k=(fg)(4^k) is a sparse exponential sequence even if most pairwise exponent sums cancel.
* For division if g≠0 choose a>1+Σ_{e<deg g}|g_e|/|lc(g)|. Such a concrete a can be computed using field operations. Then g(x)≠0 for each positive x≥a: for positive degree the magnitude of the leading term exceeds all lower terms, since x>1 and each lower exponent ≤deg(g)−1; the constant case is immediate. For integer g we specifically use a=2+Σ_e|g_e|, a positive integer. Form y_k=f(a4^k)/g(a4^k) by pointwise division. If h=f/g is a polynomial, y_k=h(a4^k)=Σ_i h_i a^{e_i}(4^{e_i})^k; same locator roots. Degree bound for quotient D≥deg f−deg g.

Thus the weighted moment computation with any trial bound T costs O(M(max(s_f,s_g,T))log(max(s_f,s_g,T)+1)+max(s_f,s_g,T)log(D+1)). The base choice or cancellation does not affect arithmetic cost.

## 3. Reconstruct a candidate with T terms

Given any sequence prefix y_0,…,y_{2T−1}, find a rational Padé reconstruction N(z)/d(z), with d(0)=1, deg N<deg d≤T, consistent with the prefix and reduced; reject if none. For the all-zero sequence return the zero candidate separately. Standard fast Berlekamp–Massey / Padé via extended Euclid with half-GCD implements this in O(M(T)log(T+1)) operations. See van der Hoeven and Lecerf, *Sparse polynomial interpolation* (2024), §5 Algorithm 4, https://www.texmacs.org/joris/ffsparse/ffsparse.pdf (steps 3 and 6). If an algorithm returns its declared recurrence length L, check deg d=L and truncation d·Σ y_k z^k−N=0 mod z^{2T}; in particular do not accept a nonproper rational function or a zero locator root. When there truly are t≤T distinct nonzero bases with nonzero weights, their rational generating function is reduced: at z=1/β_i its numerator is w_i∏_{j≠i}(1−β_j/β_i)≠0. Uniqueness follows because cross-multiplying two reduced proper fractions of denominator degree ≤T gives numerator degree ≤2T−1, whose first 2T coefficients vanish. Hence the recovered d is true in the good case.

Apply step 1 to Q(X)=X^t d(1/X), t=deg d, obtaining e_i and β_i. Verify actual Q=product, not simply isolated ranges. Reconstruct weights without solving a dense matrix: let z_i=β_i^{-1}; then

    w_i=−β_i N(z_i)/d'(z_i).

This identity follows from N(z)=Σ_i w_i∏_{j≠i}(1−β_j z). All denominators nonzero because β_i distinct. Multipoint evaluate N and d' at z_i, cost O(M(T)log(T+1)). Return h_i=w_i/a^{e_i} (a=1 for product) and exponents, rejecting zeros and any failed check. Such a returned candidate necessarily matches at least the first t observed moments, which is all we need for exact deterministic verification below; the full prefix also matches by the rational reconstruction identity. This completes the promised-bound theorem.

## 4. Deterministic output sensitivity for integer and explicitly rational inputs

For integer input coefficients, an incorrect candidate produced by this process may have rational coefficients, not integers. Merely substituting a huge integer base using a height bound of true integer product is NOT sufficient if one fails to account for those denominators. The following uniform certificate solves precisely this issue.

For t=number of tentative terms define V as the t×t Vandermonde matrix of first t moments, V_{k,i}=β_i^k, k=0,…,t−1. It is integral, determinant Δ=∏_{i<j}(β_j−β_i) is a nonzero integer with |Δ|≤Δ0:=4^{D t(t−1)/2}. Construct Δ0 by O(log(D+1)+log(t+1)) squaring/multiplication, not by computing any actual discriminant. If the vector of first t moments has a common integer denominator P, Cramer's rule shows all reconstructed weights have denominator dividing PΔ. This holds even for a wrong tentative support, because the weights do match these moments. Therefore, in division (scaled evaluation a), q_i=w_i/a^{e_i} has common denominator dividing PΔ·a^D when a is a positive integer, and in multiplication a=1. All coefficient differences between the true polynomial product and the returned h, or between f and gh, have the same common denominator divisor. Define Λ=PΔ0 a^D; every nonzero coefficient difference has magnitude ≥Λ^{-1}. Λ is an upper bound on the absolute integer common denominator, need not itself be a common multiple. We explicitly distinguish this from clearing denominators.

For product moments (a=1), P=1. For quotient moments (a integer chosen as above), use P=∏_{k=0}^{t−1}|g(a4^k)|, which are exact nonzero integers served already by the moment construction. All ratios y_k are rational with denominators dividing P. For t=0, use P=Δ0=1; candidate zero and ordinary bound (division scale factor is harmless). Computing the exact huge Λ is allowed in arithmetic model and costs O(t+log(D+1)) operations.

Let A bound the coefficient ℓ1 norm of the residual, computable from sparse inputs and candidate:

    A=||f||_1 ||g||_1+||h||_1 for fg−h;
    A=||f||_1+||g||_1||h||_1 for f−gh.

Using exact arithmetic choose B=2+Λ A, and evaluate the residual at B by binary powering of its sparse factors, NOT by expanding the residual. If residual R is nonzero of degree d>0 with leading r_d, then

    |R(B)|≥|r_d|B^d− A B^{d−1}≥(B/Λ−A)B^{d−1}>0.

For d=0, a nonzero constant cannot vanish. Thus equality at this single data-dependent base is an exact deterministic certificate of full polynomial equality; no lower bound on integer or rational input height required. The cost is O((s_f+s_g+t)log(D+1)) scalar operations. No integrality or floor test is needed on the candidate. This verifier is false-positive-free for integer input and every returned candidate.

For explicitly rational input f=F/u,g=G/v (positive integer common denominators formed by multiplying given denominators and absorbing signs), scale to integer polynomials in O(s_f+s_g) scalar operations. Multiply F,G and scale by 1/(uv), or divide F by G and scale by v/u. The integer-polynomial quotient need not itself be integral; the certificate already permits all candidate denominators. Zero inputs are handled directly; all divisors required nonzero. If deg f<deg g and f≠0, quotient cannot be a polynomial.

Start T=max(1,s_f,s_g) and double, capped at output degree+1. At each attempt, apply the actual reconstruction and reject failures; validate any candidate by the above single-base test. On the first T≥t, the true candidate is obtained and accepted. Sum the geometrically increasing costs, giving O(M(S)log(S+1)+ S log(D+1)), including wrong early attempts. If cap <initial T, just one attempt using cap, input processing cost remains bounded by S. For exact division without the promise, if no candidate passes at output-degree cap, it is not divisible. This failure path can cost scale D (which may be exponentially larger than sparse input), not a sparse divisibility algorithm. The promised output-sensitive statement has no such problem. This is a deterministic exact arithmetic theorem, with no height dependence. There is no assertion that the enormous rational values fit a word, or that the same proof gives good bit complexity.

## 5. Unknown t for arbitrary real coefficients

The integer-common-denominator verifier cannot be used for arbitrary unknown real weights; there may be nonzero coefficient sums of arbitrarily small magnitude. However a nonzero residual product difference still has degree ≤2D. Verify each candidate at a fresh uniformly sampled element of a set of consecutive positive integers of size ≥2D·(1+ceil(log₂(D+2)))/δ. If it is false the chance of zero evaluation is ≤δ/(1+ceil(log₂(D+2))), by the univariate root count; union bound over doubling attempts. Use a power-of-two cardinality and random words, no expensive transcendental sampling. Evaluating remains O((s_f+s_g+t)log(D+1)); sample cost O(log D+log 1/δ+loglog D) bits per attempt or O(1+log 1/δ) words. If t bound valid, deterministic correct independent of this test. On promised exact division / multiplication, doubling always passes true candidate at latest true bound, so the form remains output-sensitive even if an earlier false candidate passes. This is a Monte Carlo result. For nondivisible real input, if all guesses at cap fail it gives the correct rejection, but a false acceptance is possible; no stronger bound.

## 6. Comparison and limitations

- Ben-Or and Tiwari, *A deterministic algorithm for sparse multivariate polynomial interpolation*, STOC 1988, https://www.cecm.sfu.ca/~mmonagan/teaching/TopicsinCA13/BenOrTiwari.pdf. Their crucial geometric evaluation method and recovery of a locator via a recurrence are established. The original integer-root algorithm is much more general than a set of widely separated powers. Here a single base 4 and **uniform coefficient-ratio bounds** directly give integer exponents in O(t log D), rather than requiring arbitrary integer root solving. This is a specialization, not a claim to invent Prony interpolation.
- van der Hoeven–Lecerf, 2024 same source in §3: geometric sparse interpolation, standard fast Padé/linear operations, finite-field root/discrete-log recovery and tangent Graeffe. The ratio argument uses an ordered field and cannot be ported to modular finite fields that way.
- Fischer, *Sumsets, 3SUM, Subset Sum: Now for Real!* arXiv:2410.21953, near-linear randomized real RAM algorithms including nonnegative weighted sparse convolutions with real exponents. The present result permits arbitrary signed coefficient cancellations and integer exponents, and uses O(log D) rather than real-sumset techniques; it does not cover arbitrary real exponents and does not improve that prior real-sumsets theorem.
- Grenet, *Fast polynomial computations with space constraints* (2025), https://membres-ljk.imag.fr/Bruno.Grenet/publis/Gre25.pdf, §9.1–9.3, discusses coefficient cancellations, guessed sparsity with verification, exact sparse division, and true bit complexity for integer/finite-field polynomials. See also Grenet et al., *Polynomial modular product verification and its implications* (JSC 2023), and recent arXiv:2606.12100 for Las Vegas / Monte Carlo bit complexity nuances. Our deterministic verification works in ordered arithmetic by a huge evaluation point; it cannot replace such bit algorithms. It is specifically safe for tentative rationals, including a scaled quotient's denominator, rather than assuming output guess is integral. It may still be a known arithmetic-model specialization: priority searches found related standard interpolation/early termination methods but not exactly the coefficient-ratio decoder and this denominator-bounded unknown-sparsity division combination. We do not claim definitive priority.
- General deterministic sparse product/quotient of completely arbitrary real coefficients with unknown output sparsity remains open in this approach. Certifying an arbitrary real sparse product via a fixed small number of evaluations relates to root counts of sparse product differences (real τ questions; cf. Grenet 2025 Open problem 10.5), but this is NOT a reduction proving a lower bound. Do not claim nontrivial hardness or general lower bounds.

## 7. Exact local tests

`check_sparse_root_ratio.py`: exact Fraction-based BM, decoder, Vandermonde residues, unknown-size product guesses and large-base validation. 165 root sets including exponents up to 1024, 182 exact signed integer/rational products with 336 guesses, 310 false rational candidates actually rejected. Includes telescoping cancellation (structural support far larger than true two terms). `check_sparse_division_ratio.py`: 127 exact rational quotients, 178 guesses including 11 nondivisibility cases, 115 false rational moment-matching quotient candidates rejected. Includes x^n−1 divided by x−1, dense quotient with very sparse inputs. All assertions passed. Python finite tests intentionally use naive BM, Horner, and exact large integers; they test identities and exact certificate, not the mathematical fast arithmetic complexity. Fast algorithms were invoked through stated standard uniform polynomial RAM ingredients in the proof.
