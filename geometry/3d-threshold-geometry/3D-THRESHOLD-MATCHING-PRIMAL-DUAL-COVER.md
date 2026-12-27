# Minimum vertex cover / primal-dual certificate from bulk geometric packing

Use the cardinality packing construction in 3D-THRESHOLD-MATCHING-FPTAS.md. While running phases, save the best feasible fractional vertex cover encountered at phase starts, as follows. Let L_j=alpha_(j−1) at each phase j>0, and L_0=2delta at initial phase. All true edges have price at least L_j at phase start (the preceding phase cleared every edge of price <=L_j; for the first, all prices are exactly 2delta). Hence y_v=ell_v/L_j is feasible for the full implicit graph's fractional vertex-cover LP, with objective D_start/L_j. Let U be the minimum of these objectives, saving one achieving vector y. This needs O(n) scan per phase, which is covered by the packing runtime. In particular U>=OPT, by matching-cover weak duality. If the graph has no edges, the algorithm can detect this by the exact common-threshold decision and just return empty matching/cover.

During any phase, D is nondecreasing and D>=D_start>=U L_j. Every chosen edge price is <=alpha_j<=(1+eta)L_j (true also at initial phase). Thus sequentially interpreted increment changes D by <=eta(1+eta)D/U. The same product calculation as in the main theorem gives

    D_final <= n delta exp(eta(1+eta)K/U).

At termination D_final>=OPT>=1 for a nonempty graph, so K>=U ln(OPT/(n delta))/(eta(1+eta)). Maximum load F_actual satisfies the prior bound. Its normalization is a feasible fractional matching, hence K/F_actual<=OPT. The same logarithmic inequalities as in the main proof give

    (1−2eta)U <= K/F_actual <= OPT <= U.

Consequently U<=OPT/(1−2eta), a near-optimal dual certificate for the actual implicit graph. Unlike just observing an approximate objective, the saved vertex variables cover every original threshold edge, not merely the sampled support. No additional geometric search is needed to verify theorem correctness because phase maximality proves feasibility.

Round this fractional cover to an integral one of no larger cardinality: for t uniformly in (0,1), take red vertices with y_v>=t and blue vertices with y_v>1−t. Every edge uv has y_u+y_v>=1, thus if its red endpoint fails the first inequality then its blue endpoint strictly meets the second. The expected number selected is sum_v min(1,y_v)<=sum_v y_v=U. Find a best t deterministically by sorting the breakpoints y_red and 1−y_blue inside (0,1) and evaluating counts on each open piece; the objective is constant inside a piece, and at least one such piece has value <=its average U. Midpoints avoid equality ambiguities. This costs O(n log n), and the obtained vertex cover is valid for EVERY genuine threshold edge. Its size is at most OPT/(1−2eta), so with eta=epsilon/20 it is a (1+epsilon)-approximation to minimum vertex cover by bipartite König equality. The matching output of the sparse support HK step is at least (1−eta)K/F_actual and hence size >=(1−eta)(1−2eta) U. Thus the two outputs provide a tangible integral matching/vertex cover gap certificate.

Both results share the same expected Õ(n epsilon^-4) bulk geometric work and are exact-valid combinatorial outputs (no missing radius edges in the cover, no extraneous edges in the matching). This does not imply an exact minimum cover or exact max matching.
