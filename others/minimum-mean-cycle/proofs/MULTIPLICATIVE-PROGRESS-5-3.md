# Multiplicative active-edge progress: 5/3 refinement

Short addendum to WEAK-ED-HYBRID-SCC-7-4.md; no new algorithmic
black box. The previous upper bound on number of pruning batches
N/(phi H0) is loose.

Let H be active internal arcs just before a batch. If H'<H/2
after partition, freezing alone removes >H/2. Otherwise, as in
§5 of the 7/4 supplement, each verified sampled witness is
destroyed, and each original edge receives at most polylog N
sampled occurrences. At least c phi H'/polylog N distinct
edges leave the active measure (by internal deletion, or newly
crossing freezing). Since H'>=H/2, each nonterminal batch
satisfies

    H_next <= (1 - c' phi/polylog N) H.

This argument includes paths using newly frozen crossing edges,
because none use PREVIOUSLY frozen edges. Therefore the number
of successful batches until ANY positive stopping threshold is
O(phi^{-1} polylog N), by geometric decay, independent of H0.
Light decomposition-only batches obey the same bound (or O(log N)).
Expected O(1) retries per success remain as previously proved.
Consequently total global matching + HLLZ threshold-test time
is O_eta'(N^{1+a+eta'+o(1)}), rather than the weaker exponent
2+a-b+eta'.

Choose reciprocal-integer phi=Theta(N^{-2/3}), and stopping
threshold H0=ceil(N^{2/3} log^C N) for a sufficiently large
absolute C (if this exceeds N stop immediately). This ensures
phi H' >= polylog N in any sampling batch so both sample-count
and congestion success probabilities remain as in the proof.
Global sparse exceptions k=|distinct tails of S| <=
N^{1/3} polylog N. Stop, and final hybrid tester treats remaining
cyclic SCCs at total active internal size O(H0), not as exceptions.

Total accounting:
- Weak decomposition + compressed full matching setup:
  N^{1+o(1)}/phi = N^{5/3+o(1)}.
- Origin sampling and birthday routing: N^{3/2+o(1)}.
- Oracle batches: O_eta'(N^{5/3+eta'+o(1)}).
- Local 0/1 transit Karp: H0^2 = N^{4/3+o(1)}.
- Hybrid final DP with B=sqrt(N/max(1,k)):
  N^{3/2} sqrt(max(1,k)) <= N^{5/3+o(1)};
  N H0 <= N^{5/3+o(1)};
  k H0 <= N^{1+o(1)};
  k^3 <= N^{1+o(1)}.
All other proof and model details from WEAK-ED-HYBRID-SCC-7-4.md
unchanged. For every fixed eta>0 choose eta'<eta and absorb
subpower/polylog factors, yielding the conditional exact Las Vegas
strongly polynomial time O_eta((n+m)^{5/3+eta}) on arbitrary real
mean-cycle inputs (or time in {0,1} with no zero-time cycles).
No HLLZ parallel algorithm required at all (only ordinary
numeric nearlinear negative SSSP and classical Dijkstra).
Still conditional on correctness/bounds of Matoya weighted
matching and HLLZ negative SSSP public sources.

