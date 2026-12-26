# A conditional dynamic dichotomy for fixed ordered weighted path norms

Supplement to DYNAMIC-TOP2-BOUNDED-TREEWIDTH-OMV.md, December 26, 2026.

## The result

Let lambda=(lambda_1,lambda_2,...) be a fixed sequence of nonnegative nonincreasing coefficients, lambda_1>0, independent of the graph size. A finite sequence w of nonnegative edge weights is evaluated by
  Phi_lambda(w) = sum_{h>=1} lambda_h w_(h),
where w_(h) are the weights sorted nonincreasingly and padded by zeros. For fixed finite length this is a symmetric ordered weighted norm (on all real vectors use absolute values). The problem is the minimum Phi_lambda over s–t directed paths under online single-edge weight updates, fixed topology and terminals.

**Theorem.**
- If lambda is constant (positive multiple of the sum norm), or lambda_2=0 (positive multiple of the maximum norm), exact dynamic optimization on a supplied fixed-width decomposition admits polylogarithmic updates and scalar queries.
- For every other such fixed sequence of rational coefficients, the OMv conjecture implies no polynomial-preprocessing exact dynamic algorithm with both amortized update and scalar query O(N^{1/2-epsilon}) for any fixed epsilon>0. This holds even on a fixed directed two-terminal series-parallel DAG, nonnegative integer weights O_lambda(sqrt N), fixed s,t, and all s–t paths of a fixed constant length depending only on lambda. Here N is vertices plus edges. A corresponding statement for fixed real coefficients holds in the comparison-arithmetic model with those finitely many constants available exactly, conditional on OMv in that computational model; no arbitrary real-constant bit-model assumptions are needed for the rational result.

Thus there is a sharp *conditional polylogarithmic-vs-polynomial barrier* for all fixed ordered weighted norms, not just Top-2. We do not claim a matching square-root upper bound for each hard sequence. The exact dynamic Top-2 upper bound is proved independently in the companion manuscript. A general symmetric norm need not be an ordered weighted norm and is not covered by this dichotomy. Sequences permitted to depend on graph size are also not covered by this fixed-sequence theorem.

## 1. Positive cases

For the sum objective, use ordinary min-plus DP; for maximum objective use min-max DP. On a supplied bounded-width decomposition of fixed topology, the feasible-path finite-state factor tree has O(N) nodes, each local table of size O_w(1), and weights at their individual edge introduction factors. This is the interface constructed in the companion Top-2 theorem. After a point weight edit, only one local table changes. Maintain a binary-tree DP by heavy-light decomposition: at each node, the light-child DP(s) fixed at their current values, its transfer from the heavy-child state to its parent state is a constant-size matrix over the min-plus or min-max semiring. For a node without a heavy child use its base vector. Along each heavy path, compose transfers by a standard segment tree; semiring matrix multiplication is associative (min distributes over + or over max in their respective cases), all matrices constant size. The path product together with the bottom base vector gives the DP table at the top of the heavy path. Updating one local matrix changes a segment-tree product in O_w(log N). If the path-top value changes, it is a changed light child at the next parent path; update that parent's local transfer and continue. On a rootward traversal there are O(log N) light edges by subtree-size halving. Therefore O_w(log^2 N) worst-case weight updates suffice, with the root scalar available in O_w(1), using O_w(N) storage and preprocessing. Multiplying all selected weights' ordinary sum or maximum by the fixed constant lambda_1 does not affect the optimum path. This is standard finite-state dynamic tree DP, not a novelty claim for these positive cases.

## 2. OMv background

Use Online Boolean Matrix-Vector Multiplication with a Boolean n x n matrix M, arbitrary polynomial preprocessing permitted, and n online Boolean column vectors v, each product Mv required before seeing the next. Henzinger, Krinninger, Nanongkai, Saranurak, STOC 2015, https://arxiv.org/abs/1511.06773 and primary full text https://people.csail.mit.edu/virgi/6.s078/papers/omv.pdf (Theorem 2.2) formalize the OMv-based prohibition of strongly subcubic online time even with polynomial matrix preprocessing. The reduction below uses only single-edge weight updates, O(n^2) updates and O(n^2) queries total, on a TTSP graph with N=Theta(n^2).

There are two exhaustive hard cases.

## 3. Case A: a strict drop at some index k>=2

Suppose lambda_k>lambda_{k+1}, k>=2. Put alpha=lambda_{k-1}, beta=lambda_k, gamma=lambda_{k+1}. Then alpha>=beta>gamma>=0 and alpha>0. All are fixed constants.

Choose positive integers Delta,q such that
  alpha*q - gamma*Delta > alpha,
  beta*Delta - alpha*q > alpha.                         (A1)
They exist: choose a rational q/Delta strictly between gamma/alpha and beta/alpha, then multiply its numerator and denominator by a sufficiently large constant. Choose A = (q+2Delta+2)n+2. For ell=1..n, define two-edge-choice weights
  a_{ell,j} = A-q*ell-M_{ell,j},
  b_ell = Delta*ell.
For row query i, use selector weight x_i=Delta*i. All weights are nonnegative, and a_{ell,j}>max(b_ell,x_i) for all choices.

The graph is the same basic four-edge-path gadget as Top-2: n parallel column branches j, each consisting of a gate followed in series by n parallel two-edge paths ell with weights (a_{ell,j},b_ell). After the column branches join, append the adjustable selector edge of weight x_i. Gate weight zero means v_j=1; otherwise it is G, chosen below. Prepend k-2 forced common edges each of weight H>G, where G,H exceed all other weights. The graph is simple TTSP DAG, with every s–t path containing exactly k+2 edges (k-2 forced, gate, a, b, selector). Its size is Theta(n^2) because k is fixed. The forced edges contribute constant
  K = H * sum_{r=1}^{k-2} lambda_r
(empty sum zero for k=2).

For an active column, the sorted remaining weights are a, max(b,x), min(b,x), 0. Therefore the nonconstant objective of choice ell for row i equals
  F_{ell,j}(i) = alpha*(A-q*ell-M_{ell,j})
             + beta*Delta*max(ell,i)
             + gamma*Delta*min(ell,i).
At ell=i,
  F_{i,j}(i) = T_i - alpha*M_{i,j},
  T_i = alpha*(A-q*i) + (beta+gamma)*Delta*i.             (A2)
For ell<i the difference from F_{i,j}(i) is
  (i-ell)*(alpha*q-gamma*Delta)
     + alpha*(M_{i,j}-M_{ell,j}) > 0
by (A1). For ell>i it is
  (ell-i)*(beta*Delta-alpha*q)
     + alpha*(M_{i,j}-M_{ell,j}) > 0.
So the unique best choice inside that column is exactly ell=i; no dependence on another row's bits can spoil the threshold.

Choose integer G larger than every a,b,x and larger than max_i(T_i)/alpha (both bounds O_lambda(n)); set H=G+1. For a disabled column, gate G is the first weight after the forced H edges. All further terms nonnegative. Its objective is thus at least K+alpha*G>K+T_i, regardless of choice. Hence on the whole graph,
  OPT_lambda < K+T_i  iff  (Mv)_i = 1.
An all-zero vector is handled automatically: all paths then have objective above this threshold. All weights, including H, are O_lambda(n) nonnegative integers; if lambda has irrational fixed coefficients, the choice of integer slope constants still exists but exact threshold arithmetic is understood in the stated real arithmetic model.

## 4. Case B: the only drop is at the first coefficient, with positive tail

If there is no strict drop at any k>=2, lambda_2=lambda_3=...=beta. If beta=0 this is the maximum norm, and if lambda_1=beta the sum norm. Otherwise alpha=lambda_1>beta>0. The objective is beta times the sum plus (alpha-beta) times the maximum. This seemingly simple interpolation is itself hard.

Choose positive integers Delta,q satisfying
  beta*(q-Delta)>beta,
  alpha*Delta-beta*q>beta.                             (B1)
They exist by selecting a rational q/Delta in (1,alpha/beta) and scaling by a sufficiently large constant. Set B0=q*n+1 and A=B0+Delta*n+1. Now use
  a_ell=A+Delta*ell,
  b_{ell,j}=B0-q*ell-M_{ell,j},
  x_i=A+Delta*i.
Then 0<=b_{ell,j}<min(a_ell,x_i) for all ell,i,j. Use the same n parallel column branches with gate and n two-edge choices, then common selector edge; no forced prefix is needed. Active gate weight zero. At row i, an active path's sorted weights are max(a_ell,x_i), min(a_ell,x_i), b_{ell,j}, 0. Its value is
  F_{ell,j}(i)=alpha*max(a_ell,x_i)
                  + beta*min(a_ell,x_i)
                  + beta*b_{ell,j}.
For ell=i this equals T_i-beta*M_{i,j}, where
  T_i=(alpha+beta)*(A+Delta*i) + beta*(B0-q*i).
For ell<i the difference from ell=i is
  (i-ell)*beta*(q-Delta) + beta*(M_{i,j}-M_{ell,j})>0.
For ell>i it is
  (ell-i)*(alpha*Delta-beta*q) + beta*(M_{i,j}-M_{ell,j})>0.
Both are strict by (B1). As above choose integer G beyond all active weights and with alpha*G>max_i T_i. Disabled branches cannot pass the row threshold. The graph answer is <T_i iff (Mv)_i=1. All weights O_lambda(n), and appending no forced prefix means every path has exactly four edges.

Together Cases A and B exhaust all fixed nonincreasing nonnegative sequences except the sum and max cases. The fact that the second case is hard means merely requiring a positive sum and maximum coefficient does not restore compositional exact dynamic tractability.

## 5. Complexity and scope

Preprocess the n-by-n matrix into the fixed graph of size N=Theta(n^2), and run the hypothesized dynamic data structure preprocess of polynomial time. Each online vector updates n gate weights; then for each row i change one selector weight and query the scalar optimum. Compare to K+T_i or T_i as appropriate to recover the output bit for that row. Across n vectors, O(n^2) updates and O(n^2) queries suffice. If both operation times were O(N^{1/2-epsilon}), their total online time would be O(n^{3-2epsilon}), contradicting OMv. Constants depending on lambda are harmless as lambda is fixed once and for all. For rational coefficients, only a constant finite subset of lambda enters the construction; choose a common denominator, so all thresholds and objectives of this instance are O(log N)-bit rational/fixed-scale integer values. The lower bound holds in the ordinary RAM model of OMv. For randomized bounded-error queries, amplify O(log n) times to bound total simulation error. It is not an unconditional lower bound.

The same rectangular p x q construction, replacing n in all coefficient-dependent base sizes by p, gives the update/query tradeoff lower bound U=O(N^{a-epsilon}),Q=O(N^{1-a-epsilon}) impossible for any fixed 0<a<=1/2, as in the Top-2 companion paper, via polynomial-preprocessing rectangular OMv.

The threshold gap in these reductions is a fixed positive coefficient while total value grows linearly with p. Hence this hardness is fully compatible with a (1+epsilon) approximation for fixed epsilon>0. It concerns exact scalar optimal cost, not path-output length. It does not require topology changes, graph edge deletions or unbounded weights.

## 6. Checks and references

The reduction is elementary and explicitly independent of the earlier growing-k construction. Classical ordered weighted norms and k-sum shortest path objectives are prior definitions; the new contribution here is the exact dynamic dichotomy under OMv using the two weight-choice patterns above. For static partial sums see "The partial sum criterion for Steiner trees in graphs and shortest paths," EJOR, https://www.sciencedirect.com/science/article/abs/pii/S0377221796001130. Primary HKNS conjecture and theorem links above. Targeted prior Top-2 dynamic literature screen from the companion manuscript did not locate these dynamic lower bounds; extensive novelty search remains advisable before external publication. Private research only.

Numeric verification: for 400 random nonincreasing nonnegative integer coefficient sequences (including deliberately generated first-drop-only positive-tail sequences), random matrices/vectors and dimensions n<=10, exhaustively evaluated sorted path weights for 1,869 row tests, including 1,051 Case A and 818 Case B checks. All matched the Boolean row products. This tests finite exact integer slopes and threshold decoding; the proof handles general fixed rational coefficients by scaling. The all-zero coefficient sequence (identically zero functional, not a norm) is a trivial zero-objective case, and lambda_2=0 with lambda_1>0 is covered by the max-norm branch. If no s-to-t path exists, return infinity using separate feasibility; the hard instances always have paths.

