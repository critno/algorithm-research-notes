# Exact digit-DP and Boolean-circuit filtering of primes

Private research note, 2026-12-31. This is a mathematical reduction to the existing new deterministic counting engine and Ni's analytic prime indicator; it is not a new counting engine or an independent verification of Ni's formalized result. The main point is that the arithmetic and digit/circuit tests can share the same local bits without paying a circuit for primality or for binary-to-decimal conversion.

Let N>=2 be given in binary and b=bitlength(N). Theorems below count exactly, not approximately, and are deterministic. The bases q>=2 and the number r of prime arguments in Theorem B are fixed constants.

**Theorem A (finite automaton prime count).** Input an explicit deterministic finite automaton with S states, an initial state, acceptance flags and a complete transition table on the base-q digits. Write A for the bit length of that table and its associated encoding. There is one algorithm, uniform over all such automata, that counts primes p<=N whose ordinary (no leading zero) base-q expansion is accepted by the automaton. Put

    lambda=max(1,ceil(log_2(S+1))),
    f=b/(1+lambda).

Its deterministic Turing-machine running time is

    2^{O_q(b/sqrt(log(2+f)))} * poly(A+b).

In particular, every input regime log S=o(b) has an N^o(1) exponential factor (and its ordinary explicit transition table has N^o(1) bits). For each fixed epsilon>0, if log S=O(b^{1-epsilon}), the exponential term is 2^{O_{q,epsilon}(b/sqrt(log(b+2)))}. This includes every DFA with polylog(N) states, and much larger explicit automata; the separate polynomial factor in A honestly accounts for reading the supplied table. For a fixed automaton, digit restrictions like omitting a decimal digit, no repeated adjacent digit, digit-sum residues, exact given digit sum (using O(b) input-dependent states), and any regular language are handled in N^o(1) time. Standard monotone bisection using the count also finds the least accepted prime in any supplied interval, or reports none, with O(b) extra calls. The theorem is for a DETERMINISTIC automaton; it does not silently count distinct accepted words via a nondeterministic automaton with multiple accepting paths.

**Theorem B (Boolean circuit on fixed many prime arguments).** Input a bounded fan-in Boolean circuit C of s gates, whose designated inputs are r blocks of base-q digit encodings of integers p_1,...,p_r<=N, and possibly u additional independent input bits. Use the fixed width of the base-q expansion bound N (leading zeros included, digits encoded in ceil(log_2 q) bits); all q-ary digits arising from actual integers are valid. Let A_C be the explicit circuit encoding size, and H=b+s+u+1. There is one deterministic algorithm that counts ordered tuples of primes and free input assignments on which C outputs 1 in

    2^{O_{q,r}(H/sqrt(log(H+2)))} * poly(A_C+b+u).

In particular for s+u=o(b sqrt(log b)), this is N^o(1) times the polynomial input factor; for s+u=O(b) it has the same b/sqrt(log b) exponent as Ni's unrestricted prime count. This is about the actual circuit gate/wire size, not obtained by pretending an encoding of length Theta(s log s) has length s. If u>0, the result counts free assignments too; it is not a projected count of distinct prime tuples with an existential arbitrary free witness. The r arguments may coincide unless prohibited by C.

Examples from B include palindromic prime counts, binary OR/AND/Hamming-pattern-restricted primes, and prime pairs related by an arbitrary digit permutation or a linear-size Boolean circuit. For a fixed number of digits, reversal uses digit equalities and two prime arguments; to count the conventional variable-length reversal, partition possible lengths (O(b) calls), require the first argument to have that actual length, permit reversal's leading zeros as appropriate, and relate its digits to the reverse of the first. For a prime p<=N, the reversed value is <qN (a constant-factor enlargement of the numeric bound); choose that common bound and restrict the first argument to <=N. By uniqueness of the reversed tuple, these are exact counts of prime inputs, not of all possible factorizations. The theorem does NOT prove the existence of infinitely many palindromic/reversible primes or any asymptotic density formula.

## 1. Source and what is direct vs new

Jiayan Ni, [Exact prime counting and deterministic prime finding in time N^{o(1)}](https://hexagonmath.org/2612.00123v1), Theorem 2.3 (the generic counting-network algorithm from [1]), Section 3 (prime indicator), Sections 5--7 (certified analytic factors and arithmetization), and Theorem 10.4 (fixed-size admissible sums). We reuse these exact analytic estimates, not an unsupported approximation of primality.

The arithmetic compiler used there is Vaibhav Tulsyan's pinned library commit 4193596:
- [ArithLShape.lean](https://raw.githubusercontent.com/xennygrimmato/eth-hamiltonicity/4193596/lean-bridge-anthropic/bridge/EthFollowup/Primes/ArithLShape.lean): two-dimensional Fermat-ring convolution and geometric limb shapes.
- [ArithLParams.lean](https://raw.githubusercontent.com/xennygrimmato/eth-hamiltonicity/4193596/lean-bridge-anthropic/bridge/EthFollowup/Primes/ArithLParams.lean): actual variable limb wire, bit pattern check, cell vertex, contiguous stage clustering, multiplication and carry checks.
- [ArithLNetParsimony.lean](https://raw.githubusercontent.com/xennygrimmato/eth-hamiltonicity/4193596/lean-bridge-anthropic/bridge/EthFollowup/Primes/ArithLNetParsimony.lean): variable reconstruction from limb wires, unique satisfying assignment of auxiliary wires, including patOK_iff_patMatch'.
- [ArithLNetDefs.lean](https://raw.githubusercontent.com/xennygrimmato/eth-hamiltonicity/4193596/lean-bridge-anthropic/bridge/EthFollowup/Primes/ArithLNetDefs.lean), [ArithLNetCount.lean](https://raw.githubusercontent.com/xennygrimmato/eth-hamiltonicity/4193596/lean-bridge-anthropic/bridge/EthFollowup/Primes/ArithLNetCount.lean): local 0/1 tables and actual network U,P bounds.

**Direct older corollary.** Ni's existing arithmetic description already supports arbitrary per-bit masks on a variable (cellOK and patOK_iff_patMatch' in the cited source). Thus counting primes with prescribed arbitrary binary bits is an immediate direct application of its indicator + a length-O(b) mask. We do NOT claim that binary-mask observation as an independent compilation innovation. Likewise exact counting/summing primes in a fixed arithmetic progression is already in Ni's Corollary 10.5.

The extension below supplies a radix-independent bounded-constant arithmetic-network encoding, explicit local DFA links, and actual Boolean-circuit graph attachments at linear shared-bit cost. It is different from naively expressing each digit or state as another full-width arithmetic variable; such an encoding would not meet the linear budget. The generic Ni Theorem 2.3 supports our modified networks directly, but Theorem 10.4 as stated for a fixed finite list of arithmetic objects does not by itself give the growing arbitrary circuits or automata with state-table input. The use of radix-q limbs below is an adaptation of the cited Fermat-convolution design, not a claim that the basic DFT gadget is new.

Background primary research: James Maynard, [Primes with restricted digits](https://link.springer.com/article/10.1007/s00222-019-00865-6), 2019, studies infinitely many primes omitting a decimal digit by analytic number theory; Dartyge et al., [Reversible primes](https://londmathsoc.onlinelibrary.wiley.com/doi/full/10.1112/jlms.12883), 2024, study upper bounds and almost-prime reversals. Their distribution/infinitude results are logically different from exact finite computation. Targeted searches for post-Ni automaton/circuit prime-counting algorithms did not reveal an inspected primary work proving these general compilation bounds. Further literature verification is needed for any public priority or best-known-bound claim.

## 2. The exact prime indicator and its count queries

For n>=2, Ni Lemmas 3.1--3.2 express the prime indicator as

    1_prime(n) = - sum_{d | n, x in U(n), y in U(d)}
                 log(n/d) * (1/log n) * e(x/n) * e(y/d),

where U(t)={0<=u<t:gcd(u,t)=1} with U(1)={0}, and e(v)=exp(2*pi*i*v). Omit terms with n/d=1, since log 1=0. Each of the four analytic factors is evaluated at a normalized rational point in [1,2] with the appropriate logarithm-length bin, exactly as Ni Theorem 5.5. Theorem 5.3 gives uniform approximation error delta_beta=2^{-6 beta-6} at precision beta for these factors; Theorem 6.1 generates all the certified pole/residue tables at that precision in polynomial time. These are the precise external analytic ingredients.

Let r be fixed and let R(n_1,...,n_r,z) be the given deterministic predicate on r positive candidate integers in [2,N] and, for B, u additional Boolean inputs z. For Theorem A take r=1,u=0 and R the DFA predicate. The desired result is the integer

    T = sum_{2<=n_i<=N, z in {0,1}^u} R(n_1,...,n_r,z)
                         * product_{i=1}^r 1_prime(n_i).

For the exact expansion, each n_i,d_i,x_i,y_i has at most N choices, so there are at most N^{4r}2^u base terms across the product (a loose upper bound suffices). Take common certified precision beta=4(r+1)(b+u+1). For each analytic factor the true magnitude on the real evaluation points is <=beta+1: log(n_i/d_i)<=ln N, 1/log n_i<2, phases unit. The approximation has magnitude <=beta+2. Replacing all 4r factors by their approximants changes an individual product by at most 4r (beta+2)^{4r-1} delta_beta by telescoping. Restricting to accepted assignments cannot increase total absolute error. Thus

    |approx(T)-T|
       <= N^{4r} 2^u * 4r (beta+2)^{4r-1} * 2^{-6 beta-6}
       < 1/2

for all sufficiently large b+u, with r fixed. Indeed the base-two logarithm is bounded by 4rb+u+O_r(log(beta+2))-6beta-6. Finitely small parameters can be handled directly. The precise computation of the approximation's real part followed by rounding recovers T exactly.

### 2.1 Exact nonnegative integer query counts

Ni Lemma 5.7 and Section 7.1 expand an evaluator into a signed sum of integer component quotients over its certified poles. Each lies in s_beta^{-1} Z[i], with common s_beta=M_beta*2^{p_beta+t_beta} having O(beta) bits. Partition by the normalized binary-length bins of n_i and n_i/d_i, the d_i=1 cases, chosen pole/component per evaluator and the sign branches. Then expand the product of 4r sums. This is exactly his partitioned expansion (Lemma 7.2, Proposition 7.3) with 4r factors instead of four, and with weight 1 on the arithmetic bases (rather than n). There are beta^{O(r)} resulting queries. Each query has a Gaussian integer multiplier of O(r beta) bits; its inner count is nonnegative. Sum the multiplied integer counts and divide by s_beta^{4r}; then round as above. This takes polynomially many queries for fixed r, even when an explicit circuit or transition table grows.

We use the following actual arithmetic constraints for one query, equivalent to those in Ni Section 7.2/Table 1 and the weight-1 version in Section 8.2:

* n_i=d_i*m_i, 2<=n_i<=N, d_i>=1, m_i>=2; the bin imposes each normalized length.
* 1<=x_i<n_i, 0<=y_i<d_i, with gcd conditions. For gcd(x,n)=1 with 1<=x<n, use the unique inverse a with 1<=a<n and x*a=1+n*c, 0<=c<x. This relation holds exactly iff gcd(x,n)=1, and the inverse and quotient are unique. For gcd(y,d) use the same relation if d>=2, and the separate d=1,y=0 branch has no inverse ambiguity (pin all unused auxiliary values to zero).
* Rational arguments a/q for each of the four analytic slots are those of Section 7.1: m/2^j, n/2^k, (n+x)/n, (d+y)/d. Their numerators and denominators are fixed by the head variables and chosen parameters, and positive.
* With chosen pole U+iV, compute the nonnegative absolute horizontal value |X| from X=U*q-2^{p_beta}*a and enforce the chosen sign branch X<0 or X>=0 by the corresponding equation and strict/weak sign condition. The vertical magnitude is |V|*q. Form D=X^2+V^2 q^2; require D>0. The chosen component quotient is

      kappa = floor(2^{p_beta+t_beta} * q * (|X| or |V*q|) / D).

  Introduce the product numerator through a fixed number of multiplication variables, and enforce the unique quotient/remainder relation numerator=D*kappa+rem, 0<=rem<D. A free integer w with 0<=w<kappa gives exactly kappa choices, including zero choices when kappa=0. All arithmetic intermediate values other than these free multiplicity variables are uniquely determined. Constants from the chosen pole/residue tables are pinned; they are not additional choices.
* There is NO extra free weight-n variable since the count uses weight 1. Across r heads the additional Boolean circuit or DFA is checked on the n_i digits and the specified genuine free input bits; this predicate is independent of the pole choices.

Each copied head and kernel block has a constant number of natural-number variables, comparisons and constant-degree arithmetic operations, with O_r(beta) bits per value, as bounded in Ni Sections 5.4, 7.2--7.3. The above equations themselves make this finite and unique: normalized n,d,m,x,y are bounded by N, polynomial expressions in O(beta)-bit operands have O(beta) bits, and the quotient is bounded by its nonnegative numerator since D>=1. Split any fixed-degree product into a constant number of binary multiplication constraints, with a fresh uniquely determined product variable, and addition/subtraction into signed-sum equality chains of bounded coefficient mass. There are O_r(1) such objects, independent of b,u,s,S. These counts are precisely the inner multiplicity sums of the expansion and do not require a primality-verification circuit.

We now give an actual network implementing these counts, allowing their digit tests.

## 3. Radix-independent arithmetic network of linear budget

This section reproves just the constant-size arithmetic-query compiler needed here, in arbitrary fixed radix q, by adapting the two-dimensional convolution construction in the cited Tulsyan library. We can thus test decimal digits directly.

Use a size parameter L=ceil(C_r beta) sufficiently large that every legitimate head/kernel variable and intermediate value above is less than 2^L; C_r is a fixed absolute-for-r constant, not dependent on automaton or circuit. Let h=ceil(sqrt(L)) be the limb size in base-q digits, let R=q^h, and let d be the least power of two not smaller than ceil(sqrt(ceil(L/h))). Put ell=d^2. Then R^ell>=2^{h ell}>=2^L, per-limb binary length O_q(sqrt L), ell=Theta(sqrt L), d=Theta(L^{1/4}); all parameters are computable by integer arithmetic. Represent every variable as ell digits in radix R (padding with zero limbs), each digit a local integer in [0,R). Constants known from the arithmetic description are converted into radix R by ordinary exact divisions OUTSIDE the counting network, which is polynomial-time because their lengths are O(L). This includes the bound N and binary-length-bin constants, so a comparison to N remains the exact integer comparison even though the internal representation is decimal or another base. There is no conversion circuit on a guessed variable.

### 3.1 Two-dimensional multiplication

Given two represented variables with limbs x_t,y_t, identify exponent t=i+d*j with coordinates 0<=i,j<d. Regard them as polynomials

    X(U,V)=sum_{i,j<d} x_{i+d*j} U^i V^j,
    Y(U,V)=sum_{i,j<d} y_{i+d*j} U^i V^j.

Their ordinary convolution has support 0<=i,j<=2d-2. Compute it by the zero-padded two-dimensional discrete Fourier transform of side length 2d in the ring Z/MZ, where M=2^J+1 and J is a multiple of d chosen so 2^J>ell*(R-1)^2. Such J can be chosen by rounding the bitlength of the right-hand side up to a multiple of d, plus harmless slack; J=O_q(sqrt L). The root omega=2^{J/d} modulo M satisfies omega^d=-1 and omega^{2d}=1. It is a principal root for the transform: for 0<k<2d write k=2^a*k' with k' odd. The consecutive terms in a full geometric sum of omega^{k j} cancel in pairs half a period apart because omega^{k*(2d/2^{a+1})}=(-1)^{k'}=-1; a full length-2d sum is therefore zero. The sum for k=0 is 2d. Since M is odd, 2d is invertible. Consequently the standard DFT inverse formula with negative exponents and division by 2d follows, even though Z/MZ need not be a field.

Apply row DFTs, then column DFTs, multiply componentwise, and apply inverse columns and rows. The convolution is ordinary, not wrap-around, because each support before convolution is d by d in a 2d by 2d padded array. True coefficient is nonnegative <=ell(R-1)^2< M, so every obtained inverse residue in [0,M) equals the actual integer coefficient. Thus this computation is EXACT with O(sqrt L)-bit transform wire labels.

Encode it as a graph of local checks: one check for each row reads that row's inputs and outputs and requires the output DFT values; similarly each column. (Padded input cells are fixed zeros.) Pointwise multiply checks have two input residue values and one output. Inverse column and row checks are analogous, using the exact inverses. Every arithmetic output is determined by its inputs. The forward and inverse row/column families each have O(d) check vertices of degree O(d). The pointwise family has O(d^2)=O(ell) constant-degree vertices. The number of labelled wires is O(ell), each with width O(sqrt L). A local check may compute a short DFT directly by summing, in time polynomial in L; no fast arithmetic complexity inside a table is needed. Total digit/transform bits are O(L), not O(L log L).

Flatten the convolution coefficients C_{i,j} using exponent t=i+d*j. The actual product is sum_t c_t R^t with

    c_t=sum_{i+d*j=t, 0<=i,j<=2d-2} C_{i,j}.

Each t has at most two such pairs because the i interval has length <2d. Flattening uses a constant number of wire reads per output digit position. Coefficients outside the true support are zero (they are fixed by the computed convolution). Unused output coordinates may be omitted from the wires or checked as their uniquely determined values; they are not free variables.

### 3.2 Exact addition, product equations, comparisons and unique carry

A constant-size arithmetic query has a constant number of equations between bounded signed sums of products and linear terms, or constants. For every equation, compute its product convolutions as above (duplicating a deterministic product gadget if used in two equations, harmless since the number is constant). Linear terms are radix-R digits with zeros beyond ell. Let D_t be the signed difference between coefficients on the two sides for position t, t=0,...,2ell-1, supplying zero beyond the product's support. All |D_t| are at most C ell R^2 for a fixed query-dependent constant C. Enforce the unique signed carry chain

    u_0=0,
    u_t + D_t = R*u_{t+1},
    u_{2ell}=0.

A satisfying chain is equivalent to equality of the integers: telescope after multiplying each equation by R^t. Conversely if equality holds, each partial sum sum_{j=0}^t D_j R^j is divisible by R^{t+1} (negative of the remaining terms with higher powers), so there is an integer carry u_{t+1} equal to that partial sum divided by R^{t+1}, unique from recurrence. Bounds follow by induction from |u_{t+1}|<=(|u_t|+C ell R^2)/R: all |u_t|<=C ell R^2/(R-1)=O(ell R) (R>=2). Signed carry labels therefore have O(sqrt L) bits, with a finite range explicitly checked. Each of the O(ell) carry vertices reads a constant number of product/linear coefficient wires and the two carries.

Any comparison of two whole variables or a variable with an integer constant (including n<=N and normalized length-bin constraints) is a deterministic three-state comparison chain (less,equal,greater) scanning limbs from most significant to least. Once differing, the state remains; otherwise compare the two local digit values. Pin the initial equal and require the desired final relation. The states are uniquely determined, and this comparison of radix-R representations is exactly integer comparison. Fixed constants are read from their known digits. A pin/equality is a special case. The valid variable source digits are free choices in [0,R), each integer in [0,R^ell) has exactly one digit tuple. In the prime query the actual n,d,inverse,quotient, etc. constraints of Section 2.1 force every valid value in the intended O(beta)-bit range, so enlarging the digit box introduces no spurious satisfying points. Auxiliary deterministic wires and carries are unique. A free multiplicity variable w<kappa is a genuine arithmetic variable and its allowed choices are precisely the intended multiplicity, not duplicated by digit encoding.

For each variable limb create a source check with a local natural digit value (range constrained) and the needed copies to its product/comparison/carry checks; the number of such arithmetic consumers per limb is O(1) because the arithmetic description is constant-size. All copies required equal to the chosen digit. This is the same source role as AWL.L v i and the actual cell checks in the cited library. We have no hidden arbitrary-arity arithmetic multiplication: expressions with a constant number of factors use intermediate binary product equations, all variables fit the chosen range by the explicit query semantics.

### 3.3 The actual network U,P bill

Use any g>=2 nodes. Each constant-size arithmetic descriptor has only a constant number of stage families, with the sizes and degrees just described:
- source, carry, comparison, and pointwise stages O(ell) vertices of constant degree and O(sqrt L)-bit wire/local labels;
- row/column forward/inverse stages O(d) vertices of degree O(d), same label width.

Partition the vertices of each stage, in their natural index order, into g contiguous blocks (e.g. vertex i in stage of length v goes to floor(i*g/v), if v>0). Each node hosts at most ceil(v/g) members of that stage. In particular a variable's source limbs assigned to one node are contiguous. For every primitive wire with both endpoints in one node, store its value ONCE in that node's setting and check both endpoints on that value. For cross-node wires, store one copy at each endpoint, sharing the wire bit string through an equality interaction. Local source values with no arithmetic consumers also reside just once in their node. This explicitly handles edges whose two primitive endpoints land in the same group, without needing filler copy variables.

For a node, let its setting be the concatenation of all such local values and incident cross-wire copies, with fixed bit widths. Use all bit strings of that setting width as possible settings; invalid range encodings yield local weight zero. Local table W_a is the 0/1 result of all the local check predicates. A pair's interaction Psi_{a,b} is exactly equality of the concatenated local shared-wire copies, with bit width c_{a,b} equal to their total width. It factors in the required form of Ni Definition 2.2 by summing over the shared string theta and using f_{a,b}=1[the node a copy equals theta]. All weights and factor values are 0/1, so B_weight=1. P bounds both setting width and total incident c bits. U counts cross-wire bits twice, and is at most twice the sum of all primitive wire bit widths. This gives the actual bounds

    U_0 = O_{q,r}(L),
    P_0 = O_{q,r}(L/g + L^{3/4}+1).

Indeed each stage adds at most O((v/g+1)*degree*sqrt L) bits to a node, and globally v*degree=O(ell) per stage, while max degree O(d) causes the additive O(L^{3/4}). The number of stages is fixed for fixed r. Any internal wire only decreases the shared U and does not worsen the incident bound, and isolated local values are included. Weight/edge readers are uniform polynomial-time in the descriptor bits, L,g and any additional explicit input: enumerate the finite stage/wire layouts and incidence lists, and verify each local DFT/carry/comparison with ordinary polynomial-bit arithmetic. There is no materialization of 2^P settings. Graph equality ensures all global wire values are consistent; by the deterministic stages/carry proof every desired integer-query assignment has exactly one extension to all arithmetic wire values. Thus the network value is exactly the inner integer count before the additional DFA/circuit predicate.

## 4. Attach a DFA with only block-boundary state bits

Choose one candidate variable n (or any fixed number of them if wanted). Its ell radix-R limbs (each h base-q digits) sit at a source stage partitioned contiguously among nodes in Section 3.3. To read its ordinary canonical base-q digits, process the limbs from most significant to least, extracting the h base-q digits of each known limb by repeated exact division and reading those digits most significant first, including internal leading zeros within a limb. The full padded digit string has h*ell symbols. Use an augmented DFA with one extra nonaccepting start state s_*: it stays at s_* on digit zero; on first nonzero digit d go to delta(original_initial,d), then obey the original transition table exactly. Because n>=2, at least one nonzero digit occurs. This skips all and only leading padding zeros, and treats every subsequent zero as an ordinary digit. If instead the requested language is defined on a fixed-width padded representation, simply skip the excess high positions (known number) and use the ordinary DFA on its prescribed width. Integer comparison to N remains as in Section 3.

Each nonempty block of the source stage belongs to a single node and contains a consecutive high-to-low digit substring. At that node apply the DFA's transition through precisely these local digits, linking the entering and leaving DFA states. Add only one shared state string of lambda bits between each pair of consecutive nonempty blocks (lambda as in statement, increased by at most a constant if needed after adding s_*). Their cluster order is monotone in limb index, hence each nonempty node occurs once in this path, with at most two such strings. The first state is fixed to s_* (or fixed-width initial); the last is checked for acceptance. For one-block input use no shared state edges at all. State label ranges are checked locally; all new state labels and the final state are uniquely determined by n's digits, as the automaton is deterministic. Thus an accepted n contributes exactly one DFA-state extension, a rejected n none. Empty clusters need no transition or label.

For a fixed number of prime arguments the same construction also handles a deterministic multitrack automaton reading their equally padded base-q expansions in parallel (alphabet q^r with r fixed): each variable source stage uses the same limb indices, the same block split and radix, so aligned symbols are simultaneously local. For ordinary variable-length words, define a fixed padding convention or encode the needed leading-start flags; either is an explicit deterministic state transition. We state Theorem A for a single canonical word for clarity.

Every local transition is computed by looking up the explicit input table for each local digit, polynomial-time in L and A even with naive lookup; the input table is part of the reader context. No giant automaton-to-Boolean circuit conversion is assumed. The additional bit bounds are

    U_DFA=O(g*(lambda+1)),
    P_DFA=O(lambda+1).

The bit-width of these new edges need not equal an arithmetic limb width; they are simply the bits in the full concatenated equality strings in the generic network of Definition 2.2. All settings/weights remain 0/1, and parsimony holds when adding the accepted-language restriction to the exact arithmetic query count. This works genuinely for q=10 and any other fixed q; no guessed integer's binary-to-base-q conversion occurs outside the network.

## 5. Attach an arbitrary linear-size Boolean circuit

For B, regard the r integers' base-q digits as a fixed width equal to the number of base-q digits of N (or another stated bound), padding on the left as usual. The source stages provide each of those digits: a local radix-R limb value determines its h fixed-width base-q digits by exact division and hence their ceil(log_2 q)-bit encodings. The number of input digit bits is O_{q,r}(b). The circuit has bounded fan-in (say 2) and explicitly specified Boolean gates, constants, wiring and output. If a bounded gate type is used with a fixed truth table this changes constants only. Sizing by s gates suffices because the total input-pin occurrences is O(s+1), including the designated acceptance output.

Control large fan-out so a digit's home cluster is not charged for arbitrarily many outgoing copies. For each original wire value with f downstream occurrences, use a binary copy tree distributing that value to its consumers, with O(f+1) bounded-degree vertices; each copy check requires its outputs equal its input. An unused source/gate output can remain local, fixed by its source or gate. A consumer gate check holds its input bits and its produced output bit and requires the Boolean truth table relation. The circuit output is constrained to 1 at its designated output/sink. For free input bits (u of them), each has an independent local bit source, including unused inputs if the user asked to count them; distribute their outputs by the same tree trick. Associate each genuine prime input bit with its one local radix-R digit-source check and link it once to its copy tree (or its sole consumer); extraction of that bit from the exact base-q limb digit is a local deterministic computation. A source limb may supply O_q(h) such bits, but each bit supplies at most one new cross-edge occurrence, not all its consumers. If a fixed input bit occurs multiple times, the copy tree is what enforces equality across all uses.

The total number of gate/copy/free-input vertices and bits on their new wires is O_{q,r}(b+s+u). Assign those new bounded-degree vertices to the g nodes by round-robin in any deterministically enumerated order. New internal wires reside once locally; cross wires use the two endpoint copies and equality, concatenated onto their existing node-pair equality strings. Because checks are balanced and bounded degree, their bit burden per node is O((b+s+u)/g+1). The extra outgoing digit-source bits on each node are bounded by O(h*(ell/g+1))=O(L/g+sqrt L), times the fixed r,q, from the contiguous source-stage layout. This handles both huge fanout of a single input and arbitrary wiring across source groups. Therefore, on top of the arithmetic base of Section 3,

    U_circuit=O_{q,r}(b+s+u),
    P_circuit=O_{q,r}((b+s+u+L)/g+sqrt L+1).

No g^2 padding of bit labels and no circuit-size-by-input-width multiplication is required: add the actual shared bits to the network definition, rather than forcing each new Boolean wire into a full arithmetic word. The local table check and reader context are constructed by ordinary polynomial-time graph traversal, indexed bit extraction and truth-table evaluation. Acyclicity of the Boolean circuit and directed copy trees gives exactly one extension of all gate and copy values for each input assignment, irrespective of repetitions or crossings of different wires. Thus the output test restricts T exactly with no multiplicity. With free input bits, their different assignments are deliberately counted separately.

A direct fixed predicate expressible as a constant number of arithmetic equations may already fit Ni's admissible sums (e.g. an affine relation or one arithmetic progression). The key extension here is handling arbitrary supplied digit-level circuits at actual linear gate/bit budget and arbitrary input syntax, including discontiguous bits and digit permutations, rather than just those constant arithmetic descriptions.

## 6. Uniform grouping time and input lengths

Use generic network Theorem 2.3 of Ni directly, rather than Theorem 2.6 with a new unproved constant spread parameter. The generic theorem has a uniform level sequence K_l, K_{l+1}<=K_l^{C_0}, and e_l=O(1/sqrt(log K_l)). We use adaptive K choices that depend on the actual bit budgets, not the encoding length of the input.

**A, with an input-dependent automaton.** Here L=O_q(b) since r=1,u=0. Let the input's state-width lambda and f=b/(1+lambda) be as stated. If lambda>=b, simply enumerate integers <=N, test primality exactly by trial division or a sieve, and evaluate the DFA; this takes 2^{O(b)} poly(A+b), which equals the displayed bound when f<=1. This is a fallback for very large explicit state tables, not a claim of subpolynomial-in-N cost independent of their size.

Otherwise f>=1. Select the largest available clique level K<=max(K_0,floor(min(b^{1/40},f^{1/16}))), and set g=3K^8. The cap is cheaply computed by integer root and rational comparisons. It is at least f^{1/40} up to a constant, because f<=b and 1/16>=1/40. The growth bound K_{l+1}<=K_l^{C_0} implies log K=Omega(log(2+f)) with an absolute constant (the bounded small-f, small-cap case uses K_0). Also K=O(b^{1/40}) and K=O(f^{1/16}) uniformly. The sequence is constructible in polynomial b time, since the first value past the cap is polynomially bounded by that growth relation and its specification provides polynomial-time level generation.

The DFA state-width contribution is thus g*(lambda+1)=O(f^{1/2}*(lambda+1))=O(b). Combining Section 3 and Section 4 yields

    U=O_q(b),
    P=O_q(b/g + b^{3/4} + lambda + 1),
    gP/K = O_q(b/K + K^7*b^{3/4} + K^7*(lambda+1))
          = O_q(b/K + b^{37/40} + b/f^{9/16}).

Since K grows at least a fixed positive power of f up to harmless constants, every term here is O(b/sqrt(log(2+f))). This includes both f bounded and f growing as slowly as desired. The leading clique exponent e_l U is O_q(b/sqrt(log(2+f))) by the lower bound on log K.

**B, with a circuit.** Use H=b+s+u+1, L=O_r(b+u+1)=O_r(H). Choose the largest available K<=max(K_0,floor(H^{1/40})) and use g=3K^8. This gives log K=Theta(log(H+2)). From Sections 3 and 5,

    U=O_{q,r}(H),
    P=O_{q,r}(H/g+H^{3/4}+1),
    gP/K=O_{q,r}(H/K+H^{37/40})=o(H/sqrt(log(H+2))).

The context and table time are polynomial in the actual gate-list/bit encoding length A_C and H, not exponential in the number of local settings.

**Both cases.** Weight bound B_weight=1. All shared widths, P and grouping-size parameters are polynomial in b (case A in the network branch) or H (case B). In Ni Theorem 2.3, write

    lambda_group=ceil((U+gP/K)/K^2),
    B'_weight=ceil(2gP/K)+g^2.

The clique exponent e_l K^2 lambda_group is bounded by e_l(U+gP/K+K^2); the other main term is 2gP/K. The logarithm of the clique polynomial overhead is O(K^2 log V)=O(V^{1/20}log V), and log(K^g)=O(V^{9/40}log V), where V=b in A and V=H in B, each lower order relative to V/sqrt(log V). Note log(2+f)<=O(log(b+2)), so this also bounds the lower-order terms in A even if f is small. Table/reader time tau is polynomial in V and the explicit input (A or A_C), even if A is larger than polynomial in b; the generic grouping theorem has only a multiplicative fixed-polynomial dependence on these costs, not a factor tau in the main exponent. Thus each count query has the respective time

    A: 2^{O_q(b/sqrt(log(2+f)))} * poly(A+b),
    B: 2^{O_{q,r}(H/sqrt(log(H+2)))} * poly(A_C+b+u).

All counts have at most O_r(beta+u+1) bits: genuine arithmetic variables are constant-many O(beta)-bit integers; gate and DFA extensions are unique, and the free Boolean inputs add u bits. Summing beta^{O(r)} counts with O_r(beta)-bit coefficients and exact rounding preserves the time bound. The certified table generator is polynomial in beta<=O_r(V). This procedure uses the uniform grouping/clique machine with polynomial overhead for finite-alphabet Turing simulation as in Ni Section 2.1; since the actual contexts may include the explicit input of size A, this overhead is polynomial in A+V plus the computed resources, and can be absorbed into a fixed polynomial input factor and constant in the exponential bound. We have accounted for the actual bit budget rather than replacing Ni's input length by an unproved linear encoding of the explicit circuit/automaton.
This proves both stated theorems. The exact finite tests accompanying this note exercise the general-radix DFT and integer flatten/carry, quotient/Bézout uniqueness, DFA block transitions and digit order (leading zeros), and bounded-degree circuit attachment/parsimony. They are not a rerun of the externally formalized analytic tables or clique engine, whose theorems are explicitly reused.
