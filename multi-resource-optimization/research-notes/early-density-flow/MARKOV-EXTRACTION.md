# Deterministic recovery under a graph-only proposal of non-negligible feasible mass

December 25, 2026. Research draft. New deterministic construction, conditional on proposal mass. This uses a separate hyperbolic-cross approximation in uniform norm and a scalar exact no-wrap guard, not the transport LP's path sampler. No universal mass statement for the graph-Markovization of a transport LP is claimed.

## Theorem

Let a layered H-step graph (or a polynomially-sized finite-state path automaton) carry a prescribed rational Markov law on its permitted edges, and d nonnegative rational additive costs, budgets normalized to 1. Suppose total probability of true-valid s-t paths under that law is at least gamma>0. Then a deterministic algorithm finds an s-t path with each load <=1+epsilon in (C/epsilon)^{O(d)} poly(input,1/epsilon,1/gamma) time. The good paths may individually be far rarer than gamma; it is their JOINT mass that counts. Thus gamma>=exp(-O(d)) suffices for fixed epsilon when d=O(log m). For a uniform distribution on all paths in a layered graph, rational transitions proportional to counts of completions are computable by ordinary DAG counting; so a feasible fraction >=1/poly(m) is enough. If gamma unknown, halve its guess until the verified algorithm succeeds. The general transport proposal depends on its full latent point q and thus is not automatically a graph-only law to which this theorem applies.

We prove a stronger additive sandwich estimator. Define a rational score approximating within delta a [0,1]-valued function of the path which equals 1 for every true-valid path and is 0 on every (1+epsilon)-invalid path. Its expectation, conditional on any fixed prefix, is deterministically computable in (C/epsilon)^{O(d)} poly(input,1/delta) time under the prescribed proposal. The filter need not be an indicator in the allowed augmentation band.

## Lifting and no-wrap equality

We can first condition/renormalize the proposal on paths avoiding edges with any c_ei>1, preserving all originally true-valid paths and only increasing their probability. For a DAG this conditional law is computable by backward survival probabilities. Remove zero-continuation states. Alternatively below include the flag of an overlarge edge as an extra two-state rejection condition. Choose integer M=ceil(10^4(H+1)/epsilon), A_ei=ceil(M c_ei), and for an entire path let X_i=sum_e A_ei as an integer, T=sum_i X_i. True-valid implies every X_i<=M+H. If every X_i<=M+H+w where w=floor(epsilon M/8), actual path load <=1+epsilon. Choose prime 16M<p<32M; Z_i=X_i modulo p, with representative r_i taken in consecutive integers [-3M,p-3M-1], seam strictly below the target. Since X_i>=0, each X_i-r_i is a NONNEGATIVE multiple of p: if r_i is negative the first possible nonnegative lift is r_i+p, otherwise it is r_i. Consequently T=sum_i r_i iff NO coordinate wrapped to a different representative. This uses nonnegativity, not just bounded final scalar total.

Take an integer q>2(d H M+d p), e.g. 4 d H M+4 d p+1. Orthogonality of the q scalar characters gives the exact equality test
  1_{T=sum r_i}= (1/q) sum_{j=0}^{q-1} exp(2 pi i j(sum r_i-T)/q),
since the scalar difference has magnitude <q. The scalar modulus q is polynomial in input and need not be prime.

## Univariate plateau and a uniform sparse product approximation

Let b on residues be a rational C^3 smooth plateau in the rescaled integer coordinate r_i: b=1 on [0,M+H], b=0 outside [-w,M+H+w], 0<=b<=1. For example take b(x)=rho((x+w)/w)rho((M+H+w-x)/w), where rho(u)=0 for u<=0, 1 for u>=1, and otherwise the integral of v^4(1-v)^4 from 0 to u normalized by its integral on [0,1]. Sample this real rational-piecewise polynomial at integer representatives. Its support is separated from both sides of the chosen seam; periodic smooth extension and finite difference bounds are uniform.

The ideal endpoint score is
  G(X)=1_{T=sum_i r_i} prod_i b(r_i).
It equals 1 on all true-valid paths, and positive score implies all X_i=r_i<=M+H+w, hence the required augmentation. We only need a uniformly accurate finite expansion, not polynomial-coefficient exactness here.

For the jth scalar character write j p/q = n_j + sigma_j with n_j a nearest integer and |sigma_j|<=1/2. Factor
  b(r) exp(2 pi i j r/q)
     = exp(2 pi i n_j r/p) h_sigma(r),
  h_sigma(r)=b(r) exp(2 pi i sigma r/p).
On the support away from the periodic seam, h_sigma has uniformly bounded kth derivatives in the rescaled period coordinate r/p of order O_k(epsilon^{-k}) for k<=3. Thus the normalized finite Fourier coefficients (signed frequency n) satisfy
  |hat h_sigma(n)| <= min(1,C epsilon^{-3} |n|^{-3}) for n!=0.
Indeed the third forward difference in integer steps is bounded by C/(epsilon p)^3 by applying the fundamental theorem thrice, including at support edges where the extension is C^3; divide its DFT by (exp(2 pi i n/p)-1)^3 and use |exp(2 pi i n/p)-1|>=4|n|/p. Therefore uniformly in j,
  sum_n (1+epsilon |n|)|hat h_sigma(n)| <= A=(C/epsilon)^3
after increasing the absolute constant (using the convergent signed sums of 1/n^2,1/n^3).

Use the common hyperbolic cross Lambda={alpha: prod_i(1+epsilon |alpha_i|)<=L}, L=8A^d/delta. Then the absolute omitted coefficient mass of the product prod_i h_sigma(r_i) is <=A^d/L<=delta/8, by multiplying absolute Fourier coefficients and using the threshold. This gives a UNIFORM approximation independent of r. Its cardinality <=L²(1+2/epsilon)^d=(C/epsilon)^{O(d)} delta^{-2}, and recursive enumeration with zeros extension is polynomial in that count and p. The center frequencies n_j are factored separately, so their potentially large size adds no dimension exponent. This univariate modulation is why the scalar equality guard is inexpensive.

For each (j,alpha) the remaining phase on a physical path is the character
  exp(2 pi i [q sum_i (n_j+alpha_i)X_i - p j T]/(p q)).
Its argument is an ordinary scalar linear statistic of the edge increments modulo pq. The coefficient is (1/q) prod_i hat h_sigma(alpha_i). Taking the real part and summing all q|Lambda| terms approximates G uniformly by <=delta/8, because the q character components are averaged.

## Rational conditional expectations

Approximate the p phase values in each of the discrete transforms of h_sigma, its Fourier coefficients, and the pq character lookup table by rationals with sufficiently many bits. The table has size pq polynomial in H,d,1/epsilon and entries bounded by 1. E.g. the same fixed-argument pi computation and Taylor with explicit remainder as in the finite transport note. Uniform coefficient absolute error xi<=delta/[100 d (1+|Lambda|)] after the elementary transforms, combined with |hat h_sigma|<=1, gives total error <delta/2 after multiplying d factors and averaging over q. One may use an extra factor 2^d in the denominator to absorb loose intermediate complex-norm bounds; its logarithm is O(d). Thus there is an explicitly evaluable real RATIONAL score Gtilde with |Gtilde-G|<=delta on every path. Cost precision depends logarithmically on 1/delta and on the term count. No algebraic LP or exact roots of unity are needed.

For each term separately compute the conditional expected value of its rational character table from every vertex and every current accumulated residue mod pq. This is a standard scalar finite-state backward DP: each physical transition adds its precomputed scalar residue q sum_i(n_j+alpha_i)A_ei-p j sum_i A_ei mod pq; last layer reads the table. The complex real and imaginary components are two rational functions; every weighted sum uses the prescribed rational graph-only transition probabilities. Exact bit complexity stays polynomial by the common denominator argument for layered rational Markov chains (product over input transition denominators suffices for one supported trajectory's denominator). A poly-sized deterministic finite-state device controlling the graph transition law can be folded into the vertex label. Combining all table values with the fixed rational coefficients yields conditional expected Gtilde at any proposed next actual state/prefix. Time/memory is polynomial in pq, q|Lambda|, graph size and bit lengths.

Choose delta<=gamma/4. Initial expected Gtilde>=gamma-delta>delta. At each stage choose any positive-probability outgoing action with conditional expected score at least the current average; the finite rational DPs find it. Final score >delta forces G>0, hence a genuine augmented path. Validate actual rational totals before return. If no good mass guarantee is known, guesses gamma=1,1/2,... may be tried and the actual output verified; under the promised positive mass this bound on time follows geometrically (one can stop on the first verified success). This argument does NOT require estimating the optimal trajectory or storing a d-dimensional integer counter: one scalar residue DP per spectral term is enough.
