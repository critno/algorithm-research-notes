# Uniform growing-modulus Dirichlet powers via the weighted arithmetic-network bill

Private mathematical proof, continuation of dirichlet-power-mod-fixed-proof.md. This is a paper proof using the cited counting engine and its existing arithmetic gadgets, not a new Lean development. The result does not assume a fixed-spread-constant bound uniformly in a growing constant; it derives the actual wire and node budgets.

## 1. Statement and quantitative scope

Write b=bitlength(N), with N>=2. Let M>=2 be a binary input, let m=max{p^a : p^a || M}, and suppose

  m <= b^(1/100).                                       (R)

There is a **single deterministic algorithm**, independent of M,p,a,N,k, which computes the residue

  sum_{n<=N} d_k(n) mod M

for any binary signed integer k within

  2^{O(b(1+log_2 m)/sqrt(log_2(b+2))} + poly(b, bitlength(M), bitlength(k)).    (1)

The same theorem applies to any fixed finite family of arithmetic-count-representable bases f_i with f_i(1)=1, their separately supplied signed integer Dirichlet exponents, and a fixed number of shifted correlations. Constants then depend only on that fixed family, fixed number of correlations, and the underlying counting engine. For shifted roots use bitlength of the maximum bound for b. We give details for the single convolution product; all extensions just add fixed copies.

In particular, uniformly in M under the stronger asymptotic hypothesis

  log_2 m = o(sqrt(log_2 b)),

the counting work is N^{o(1)}. In the original scale this means each prime-power component p^a || M can be as large as 2^{o(sqrt(log log N))}; the output modulus M itself need not obey that bound. Condition (R) is then automatic for sufficiently large b. This does NOT cover a modulus having only small prime factors but an unbounded large prime-power component.

Explicit epsilon formulation: the proof yields a constant C>=1 such that the counting portion is at most 2^{C b(1+log_2 m)/sqrt(log_2(b+2))} for every sufficiently large b. For each epsilon>0 choose c_epsilon = epsilon/(4C) and b_epsilon sufficiently large that C/sqrt(log_2(b+2))<=epsilon/4, condition (R) holds whenever log_2 m<=c_epsilon sqrt(log_2(b+2)), and 2^{epsilon b/2}<=N^epsilon (indeed b<=log_2 N+1). Then for all N with b>=b_epsilon and every M satisfying this prime-power bound, the counting portion is <=N^epsilon. The polynomial input-reading term stays separate; an arbitrarily huge encoded k is not claimed to be readable in N^{o(1)}. In addition, for every M under (R), log_2 M<=m log_2 m, since there are at most m distinct prime bases and each component <=m. Its input length is therefore polynomial in b.

A second corollary, not needed to answer growing moduli: the EXACT integer sum sum_{n<=N} f^{*k}(n) for nonnegative k<=b^(1/100) can be calculated in 2^{O(b(1+log(k+1))/sqrt(log(b+2)))} time by the same weighted product-profile verifier alone (no Frobenius). Thus exact k-fold sums are N^{o(1)} whenever log(k+1)=o(sqrt(log b)). This is a uniform modest-exponent improvement, not an attack on the old barrier k approximately b/log b.

## 2. Sources and the non-fixed-spread ingredient

Sources:
- Vaibhav Tulsyan, [The parity of the prime-counting function in time x^{o(1)}, assuming the new #SAT algorithms](https://hexagonmath.org/2611.00116v1), §4.3.
- Jiayan Ni, [Exact prime counting and deterministic prime finding in time N^{o(1)}](https://hexagonmath.org/2612.00123v1), §2.2 Theorem 2.3, §2.3 and §2.4. The grouping algorithm is the one imported there from Anthropic's counting engine, not a new engine here.

The public source of Tulsyan's arithmetic library pinned by Ni is commit 4193596 of xennygrimmato/eth-hamiltonicity. In its Primes directory, the geometric weighted estimates are available *before* taking the fixed-spread bound:
- [ArithLNetCount](https://raw.githubusercontent.com/xennygrimmato/eth-hamiltonicity/4193596/lean-bridge-anthropic/bridge/EthFollowup/Primes/ArithLNetCount.lean): exact family-wise wire counts (numAW_eq), aBSum_eq and aBSum_le' (which assumes well-formedness, not Spread), and kl_le_geo, kL1_le_geo.
- [ArithLNetDeg](https://raw.githubusercontent.com/xennygrimmato/eth-hamiltonicity/4193596/lean-bridge-anthropic/bridge/EthFollowup/Primes/ArithLNetDeg.lean): g_mul_card_inc_le', bounding the number of incident wire items at any one node by 3 aBSum/g.
- [ArithLNetParsimony](https://raw.githubusercontent.com/xennygrimmato/eth-hamiltonicity/4193596/lean-bridge-anthropic/bridge/EthFollowup/Primes/ArithLNetParsimony.lean): arithNet_value identifies the network value with the arithmetic count under well-formedness and g>=2, independently of Spread.
- [ArithLPoly](https://raw.githubusercontent.com/xennygrimmato/eth-hamiltonicity/4193596/lean-bridge-anthropic/bridge/EthFollowup/Primes/ArithLPoly.lean) and [ArithLPolyChk](https://raw.githubusercontent.com/xennygrimmato/eth-hamiltonicity/4193596/lean-bridge-anthropic/bridge/EthFollowup/Primes/ArithLPolyChk.lean): layout/geometry and local check arithmetic procedures uniformly polynomial in the encoded descriptor and unary size parameters; [ArithLPackage](https://raw.githubusercontent.com/xennygrimmato/eth-hamiltonicity/4193596/lean-bridge-anthropic/bridge/EthFollowup/Primes/ArithLPackage.lean) uses generic aCtxOfL_polyT to create its context from n, descriptor, unary object counts, g and P. We use this generic context and table procedure, not the later specialization with fixed cS.

Here is the weighted re-estimate derived from those ingredients. Let B0=Theta(b) be the top arithmetic size parameter. We assign each object o of a well-formed leveled description (variable, product, chain, comparison) a requested bit budget w_o in [1,B0], and its integer dyadic level h_o is the largest j>=0 for which 2^j w_o<=B0. Define S=sum_o w_o and T=number of objects. This specifies an explicit variable length descriptor; there is no assumption that the number of objects per level is constant.

For the actual gadget shapes, write L_h for the number of limbs at level h, R_h for its transform side length and W for the bits per wire label (W=Wa). From the level shape bounds and the top parameter construction,

  L_h <= 2 L_0/2^h+1,    R_h <= L_side/2^{floor(h/2)}+2,
  W L_0=O(B0), W=O(sqrt(B0)), W L_side=O(B0^{3/4}).

(The symbol L_side here is the top transform side, called L1 in the library.) Thus

  W sum_o L_{h_o}=O(S+T sqrt(b)).                       (2)

The last implication uses B0/2^{h_o}<2 w_o, which holds by maximality of h_o. Also W sum_over_products R_{h_o}=O(T b^{3/4}).

For ease of checking the actual bill, let V,Pd,Cd,Q be the four object families, and write S_X(F)=sum_{o in X} F(h_o). The raw family sizes listed in numAW_eq give the number of wire items at most

  S_V(L) + 26 S_Pd(L) + 4 S_Cd(L) + S_Q(L).

Specifically variables each use their limb family, one product has its own row/column/pointwise/inverse gadget families whose sizes sum to 26 L_h, a carry chain has at most 4 L_h wires, and a comparison has at most L_h. Each wire contributes two ends each of W bits, so

  U=O(S+T sqrt(b)).                                     (3)

For the node load, the raw (pre-spread) degree estimate aBSum_le' has form

  aBSum <= S_V(L)+60 S_Pd(L)+8 S_Cd(L)+2 S_Q(L)
       +g*(|V|+10|Pd|+2|Cd|+2|Q|+17 S_Pd(R)).

This is obtained by summing stage size times degree and the extra g times stage degree due to distributing each stage roughly evenly over nodes. For cell stages, the two input operands of a product may be narrower than its output chain; the monotonicity of limb counts charges each such copy to the product's own (wider) level, so this estimate does not require same-level operands or a bound on per-level multiplicity. The carry block estimates use the coefficient-mass bound and each product appearing in just one chain. Thus, with g_mul_card_inc_le', and label width W, we may choose the integer node bound

  P = max(1, ceil(3 W aBSum/g))
    = O((S+T sqrt(b))/g + T b^{3/4} + 1).               (4)

The raw counts in these formulas are computable directly (or use their displayed integer upper bounds). The network is a 0/1 label system, so its weight bound parameter is 1 and equality interactions have the required shared-wire factorings. Taking P from (4), the label-system definition's node-bit inequality is satisfied; we don't need the fixed-spread estimate for network validity. The independent parsimony theorem arithNet_value only assumes well-formedness.

For the readers, the actual descriptor is explicit. Its total encoded length and the numbers T, B0, h_max are polynomial in b in our construction below. The source's generic context maker aCtxOf has uniform polynomial time when supplied the explicitly bounded unary n,nV,nL,g,P (see aCtxOfL_polyT, whose fixed-c package uses this lemma but whose generic hypotheses are these unary bounds and a polynomial-time descriptor). We can produce all the unary words in polynomial time because g,P below are polynomial in b, and nV,nL are bounded by the explicitly listed objects and O(log b). All local transform, carry, comparison and copy checks are then polynomial time by the generic table procedures, with one fixed polynomial independent of M and of all length profiles. This follows also directly from the layout construction: each object has poly(B0) wires and vertices; the incidence lists and contexts are explicitly constructible with a fixed polynomial in B0,T,g,P; the row/column transforms use residues with O(sqrt(B0)) bits. There is no exponential table materialization. In Ni's grouping notation the actual tau is bounded by a fixed polynomial in b, and the network weight bound is B=1. The source's uniform arithmetic-description compiler is reused, not a uniformity claim about its fixed-spread specialization.

## 3. Uniform grouping at the desired rate

Suppose S=O(b*s), where 1<=s<=O(log b), and T=O(b^(1/100) log b). We now redo Ni's grouping substitution; no constant depending on T or s is inserted into the machine.

Use the uniform sequence K_l of Theorem 2.3. For sufficiently large b choose its largest K<=floor(b^(1/40)); then g=3 K^8. Since K_{l+1}<=K_l^{C0}, maximality implies K>=b^{1/(40 C0+1)} for large b, after harmless constants/floor adjustments. Hence log K=Theta(log b) and the coefficient e_l=O(1/sqrt(log b)). The sequence can be generated in polynomial time: each visited K<=b^(1/40), and the first one above the threshold is at most b^{C0/40}, still polynomial; there are only polynomially many visited levels, each value computable from its level by the cited uniform schedule. The finitely many b with K0 above the threshold can be handled separately. All constants here are engine constants, independent of s, m, p and a.

Theorem 2.3 gives a runtime polynomial factor times the sum of K^g and a clique routine term whose main log2 exponent is

  e_l K^2 ceil((U+gP/K)/K^2) + 2 gP/K,

and whose extra clique exponent is C0 K^2 log_2(K(lambda+B')), lambda=ceil((U+gP/K)/K^2), B'=ceil(2gP/K)+g^2 (since B=1). By (3)-(4),

  U=O(b s+ b^(1/2+1/100) log b)=O(b s),

  gP/K = O((b s+T sqrt b)/K + 3 K^7 (T b^{3/4}+1))
       = o(b s/sqrt(log b)) + O(b^(37/40+1/100) log b + b^(7/40))
       = o(b s/sqrt(log b)).

Indeed the exponent 37/40+1/100=0.935<1. Since s>=1, all fixed-power savings absorb the logarithms. Both lambda and B' are polynomially bounded in b. Consequently K^2 log(K(lambda+B')) = O(b^(1/20) log b) and log(K^g)=O(b^(9/40) log b), each o(b/sqrt(log b)). The e_l K^2 ceiling overhead is also negligible. The poly(b) factor including tau, context preparation, and all layout/check arithmetic has fixed exponent. Thus one count runs in

  2^{O(b s/sqrt(log(b+2)))}.                           (5)

The counting routine/state sizes are bounded by its table and clique budget as in Ni's machine theorem; all contexts are polynomial in b and transition maps are uniform. Passing from the engine's stepped program to the finite-alphabet Turing machine causes only fixed-polynomial overhead in this bound (as in Ni §2.1); it changes the constant O(.) but not its uniform dependence. This proves a weighted-width counting bound without applying a theorem stated only for fixed spread.

## 4. Frobenius exponent reduction without fixed p or a

For one input component q=p^a, use the same elementary truncated-ring proof from the first note. It is a congruence for every prime p and every a>=1:

  A^{p^j} = F_{p^{j-a+1}}(A)^{p^{a-1}} mod p^a for j>=a-1.

Its proof uses ordinary Frobenius mod p and successive binomial congruence lifting; no bound with constant p is needed. Set J=max{j:p^j<=b}; the period T_q=p^{J+a}<=q b has O(log b) bits under (R), because F_{p^{J+1}} sends A to 1 whenever A_1=1. For each signed binary k_i, reduce modulo T_q while scanning its bits and compute the p-adic digits. This uses poly(b) work per exponent bit and does not put the huge original exponent into the count input. The resulting digit-folding identity is

  A_i^{k_i} = product_{l=0}^J F_{p^l}(A_i)^{c_{i,l}} mod q,
  0<=c_{i,l}<q,

where c_{i,0}=r_i mod q, c_{i,l}=p^{a-1} digit_{l+a-1}(r_i) for l>=1. All higher effective digits vanish by the period, including negative k_i via inverses. Here r_i is the nonnegative residue of k_i modulo T_q.

Thus the integer counting problem is to count labelled positive factors a_{i,l,t} (with f_i(a)-weighted choices if applicable) with

  product_{i,l,t} a_{i,l,t}^{p^l} <=N.

There are R=O_f(q log b) labelled factor slots, not k_i slots. Previously we gave each slot its worst-case scale b/p^l; that wastes a factor q. The next step eliminates this waste.

## 5. Exact bit-length profiles and disjointness

Enumerate, for every labelled slot, its integer h=floor(log_2 a) in {0,...,b}. There are at most (b+1)^R profiles, with log2 count O_f(q (log b)^2). For q<=m<=b^(1/100), this is o(b/sqrt(log b)), so the enumeration can be done completely and multiplied with (5) at negligible exponent cost. All profiles are finite explicit lists; generate them by a counter in base b+1 using poly(b) work per profile (or less). Counts are disjoint: each positive labelled factor has exactly one h. A slot h=0 forces a=1, and because f_i(1)=1 its unique multiplicity contributes exactly 1; omit that variable and witness entirely. For every h>=1 impose the interval 2^h<=a<2^{h+1}. Discard any profile with sum_{i,l,t} p^l h_{i,l,t}>b. Every actual tuple of product <=N satisfies this last bound, so no valid assignment is discarded. A surviving profile may still be infeasible; the count returns zero.

Choose one fixed C sufficiently large for the witness representation of all f_i. To a nonunit leaf assign width w=C(h+2), strictly more than h+1, so the factor, both comparison constants 2^h and 2^{h+1}, and its fixed witness tuple all fit in that width. Every f_i witness and required variable is <=(a+1)^{C'} by hypothesis; enlarge C to cover all. Fixed constants in these descriptions also fit. For a fixed leaf, put its entire bounded-size witness description at this same size, not at the full level of b. Its constraints are the same natural-number relations for every a, and all satisfying tuples lie within the stated bound. Thus the larger library boxes cannot add spurious outside witnesses. All comparisons at the leaf are against constants or between same-level variables. Each fixed witness uses only O_f(1) variable/product/chain/comparison objects; all f_i need not be multiplicative.

Let W_l be the sum of these widths over nonunit leaves of exponent level l. Then

  W_total := sum_l p^l W_l <=3 C sum_{i,l,t} p^l h_{i,l,t} <=3 C b,

since h>=1 implies h+2<=3h. This is the weighted width budget, not just an unweighted statement.

## 6. Product trees and all exponent intermediate widths

For the nonunit factors at each exponent level l, form a binary product tree balanced by leaf count (combine adjacent pairs each round). A node's requested width is the sum of its descendant leaf widths. Its actual positive product is strictly less than 2 to that width because each leaf is strictly less than 2 to its width. Every internal multiplication has uniquely determined output. Encode u*v=w by the chain u*v = w*1, with both product records belonging to that single chain, and put them and w at the result width. Operand widths are no larger than the result width, so after assignment to h(w)=floor(log2(B0/w)) they have levels no smaller than the product level, exactly the allowed direction. All product equations have coefficient mass 1 per side. Each depth consists of disjoint sets of leaves, so the sum of node widths at that depth is <=W_l. The sum of widths of all multiplication nodes, result variables and chain records is O(W_l (1+log(q+1))) (fixed family size absorbed). Number of objects is O(number of leaves). An empty tree is constant 1.

Now x_{J+1}=1 and x_l=(level-l product)*(x_{l+1})^p. Define

  V_l := sum_{r>=l} p^{r-l} W_r.

If V_l=0, x_l is known constant 1 and no variable is required. Otherwise x_l is strictly less than 2^{V_l}. Also

  sum_l V_l <=2 W_total =O_f(b).

Indeed interchange sums and use sum_{l=0}^r p^{-l}<=2. To form (x_{l+1})^p use left-to-right binary exponentiation, not p sequential products. Start with x or 1, and for each subsequent prefix exponent e use squaring to 2e and (if the next bit is 1) multiplication by x to 2e+1. Every intermediate x^d has bit-width budget d V_{l+1}. Across the steps the sum of intermediate exponents d is O(p): successive prefixes e increase by at least doubling, and at most two intermediate exponents occur per prefix, each <= the new prefix. Hence the sum of **all** multiplication, chain and intermediate variable widths for this powering is O(p V_{l+1})<=O(V_l). There are O(log p) objects per nontrivial powering. Products have operands no wider than their result. Combining with the level-l product similarly costs O(V_l), unique.

Choose top size B0 a fixed sufficiently large multiple of b so all assigned widths (<=3 C b, plus constant slack for witnesses/comparisons) are in [1,B0]. Add a final root copy at level 0, with full top width, via x_root*1=x_0*1 at level 0, and impose 1<=x_root<=N. This ensures the constant N fits even for a tiny profile whose natural x0 box would be smaller. The root copy is unique and adds O(b) to S. If all factors are 1, the count is directly 1, requiring no descriptor.

Across every object in a profile we therefore have the concrete bounds

  S=O_f(b(1+log q)),
  T=O_f(R + (J+1)log p +1)=O_f(q log b),

and h_max<=floor(log2 B0), satisfying the level-limit condition. We do **not** assert fixed spread; instead use Sections 2--3 exactly with these S,T. Every actual positive tuple satisfying the product bound fits all compiler boxes by y^{2^{h(w)}}<2^{B0}. Conversely a solution of the described constraints has the imposed leaf lengths and its product and power intermediates are forced by the equations, so the padded boxes do not introduce extra solutions or multiplicity. The top-level bound tests the product exactly, not approximate leading digits. Factor slots are still labelled, so balanced-tree re-association preserves the desired ordered-factor coefficient count. This proves the parsimony mapping for the actual profile.

## 7. Total time and CRT

For component q, one profile count costs 2^{O_f(b(1+log q)/sqrt(log(b+2)))} by (5). The profile count factor contributes log of at most O_f(q log^2 b)=o(b/sqrt(log b)) in the range q<=b^(1/100). Encoding each description and its contexts is polynomial in b; every returned integer count has polynomial bitlength, since each variable is in a box of O(b) bits and there are T=poly(b) variables. Maintain only the count modulo q when summing over profiles. Thus the entire component costs the rate in (1) with q in place of m. No rounding or approximate primality test occurs.

For arbitrary M under promise (R), factor it by trial division by integers up to floor(b^(1/100)) (equivalently use all primes in that range). This is polynomial in b and the encoded bitlength of M. Strip exact valuations; if the residual is not 1 or a found component exceeds (R), the input is outside the promised range (one may reject or use an unrelated general algorithm). Every promised M factors in this scan, since every prime base is <=m. The number of components is at most m, and log M<=m log m, so CRT and the multiplier for all component computations are polynomial in b. Component construction and input exponent residues can all be done before any grouping calls, by O(poly(b)) bit work per exponent bit; only O(log b) bits of each residue remain. Full input encoding time is thereby explicitly separated. Multiplying the maximum component's count time by the polynomial number of components and adding CRT gives (1).

For exact k small, skip Section 4, use k labelled factor slots all at exponent level 0, enumerate their length profiles, and apply exactly the balanced tree and weighted counting above. Then S=O(b(1+log(k+1))), T=O(k), profile cost <=(b+1)^k. For k<=b^(1/100), all estimates still hold (the empty power separately gives 1). Sum exact integer counts across profiles rather than reducing modulo q. The answer bitlength itself is polynomial in b by the variable-box bound. The same grouping bound gives the asserted exact small-k corollary. This is entirely consistent with Tulsyan's product-tree lower bound for k near b/log b: we pay b log k, not an unproved linear-width cost. The modular result applies even to huge k only because the p-adic identity reduces all multiplicities to q per geometrically-sized level.

## 8. Further limits

The analysis improves the previously proposed q=o(sqrt(log b)) range to log q=o(sqrt(log b)) by genuine weighted profile budgeting. It establishes a uniform bound for q<=b^(1/100) even when log q is larger than sqrt(log b), but such a bound is then not subpolynomial in N. Larger input moduli lacking the prime-power promise are outside the theorem. In particular, reconstructing arbitrary b-bit answers by CRT from all allowed small prime powers would need a product with enough bits, which the subpolynomial regime here need not supply. No unrestricted variable modulus or unrestricted integer-valued k theorem is implied.
