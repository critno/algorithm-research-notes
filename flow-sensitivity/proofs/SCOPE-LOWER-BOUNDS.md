# Scope lower bounds for small-flow compact oracles

These are elementary information-theoretic barriers; no priority claim. They explain why the new linear-in-n (for fixed lambda,f) deletion-only UNWEIGHTED fixed-pair oracle does not automatically generalize.

## Mixed insertions: lambda zero, two updates

Take arbitrary bipartite directed graph A->B encoding an arbitrary r x r bit matrix, two isolated terminals s,t. Original maxflow lambda=0. For query pair (a_i,b_j), insert edges s->a_i and b_j->t. Updated maxflow at least 1 iff matrix bit ij=1. Graph has Theta(r) vertices and 2^{r²} possible encodings. Exact oracle answering all such insertion queries therefore needs Omega(n²) bits (also randomized bounded-error data structures by standard indexing lower bound). For original lambda=1 add a separate fixed unit s->t arc; query reveals whether flow becomes2. Hence any n-linear space bound depending only on fixed lambda and two arbitrary insertions is impossible. This is consistent with quadratic algebraic sensitivity oracles.

## Exact minimum-cost value: lambda one, two edge failures, small integer costs

Take two length-L internally disjoint directed paths P=(P_1,...,P_L), Q=(Q_1,...,Q_L) from common start r to common end z, add unit s->r and z->t so original maxflow exactly1. All backbone costs zero. All cross arcs P_p->Q_q exist, cost M((L-p)+q)+b_pq, where M=2 and b_pq independent binary bits. No Q->P arcs. Costs nonnegative O(L), unit capacities. For interior indices i,j, fail P_i->P_{i+1} and Q_{j-1}->Q_j. P-only and Q-only paths blocked. Every s-t path crosses once P_p->Q_q with p<=i, q>=j; all such choices feasible. Unique minimum dominant term attained p=i,q=j, because every other pair raises M((L-p)+q) by >=2 and bits differ <=1. Thus updated maxflow is1 and minimum cost reveals b_ij. Theta(L²) independently encoded bits, n=2L+O(1), hence Omega(n²) bits for exact min-cost maxflow value oracle even original lambda=1 and f=2, nonnegative integer costs O(n). Interior indices omit only O(L) bits. This also bounds exact shortest path distance sensitivity (same unit bottleneck), so weighted transport cannot be inferred from fault-tolerant unweighted reachability preserver.

These do not rule out flow-difference reporting without optimizing weighted cost, approximate cost, or deletion-only unweighted oracle.


Attribution: the two-insertion matrix-entry lower bound is a fixed-pair specialization of Choudhary–Kumar–Saggi, Theorem 9.1(a), arXiv:2609.01283v1 (https://arxiv.org/html/2609.01283v1#S9); positive baseline flow uses extra parallel padding arcs. No novelty claim for this barrier.
