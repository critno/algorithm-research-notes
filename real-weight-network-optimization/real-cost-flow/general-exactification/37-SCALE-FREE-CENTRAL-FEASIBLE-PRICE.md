# Scale-free central feasible prices for difference constraints

27 December 2026. Companion to 36-SCALE-FREE-CENTRAL-FEASIBLE-FLOW. Exact field arithmetic, arbitrary real edge lengths. This is a feasible-polytope theorem, not an oracle for minimum cost flow.

## Theorem

Let a directed multigraph contain inequalities p_u-p_v ≤ c_e. Suppose a feasible price p0 is supplied. Fix an anchor o and a finite real M≥0. Restrict to prices satisfying |(p_v-p0_v)-(p_o-p0_o)|≤M. There is a deterministic strongly polynomial algorithm that finds a feasible price p_c in this box such that, simultaneously for every original inequality e,

r_c(e) ≥ max_{p feasible in the box} r_p(e) / ((n+1)(m'+1)),

where r_p(e)=c_e-p_u+p_v, and m'=m+2(n-1) counts the augmented constraints. Algorithmic cost is O((m+n)log(m+n)) comparisons/arithmetic and one signed-length single-source shortest path (or difference-constraint feasibility) instance of O(m+n) size with no negative cycles. In particular with a strongly polynomial nearlinear signed real SSSP engine, time is nearlinear. Without that engine Bellman-Ford is a deterministic strongly polynomial fallback. No numeric bisection or dependence on M's magnitude is involved.

For a residual difference-constraint system of an already known optimal primal solution, this yields a central optimal dual price in its prescribed box. It identifies exactly which residual inequalities can have positive slack in the box. It does not discover the optimal primal solution.

## 1. Slack graph

Change variables to h=p-p0 and h_o=0. The inequalities are h_u-h_v≤r_e^0, r_e^0≥0. Append dummy star arcs o→v and v→o with right hand side M, expressing the box. Let G_t contain arcs with r_e^0≤t. For each augmented arc e=u→v define

β_e = min {t≥r_e^0 : u,v belong to the same SCC of G_t}.

The star ensures existence, including M=0. For self-loops define β_e=r_e^0. Equal thresholds are inserted atomically.

All β can be found using offline incremental SCC merge times. One divide-and-conquer implementation recurses on sorted threshold indices. At a median, compute SCCs using all records already active plus the lower half. For a queried arc whose own activation is at most the median and whose endpoints lie in one SCC, recurse before the median within that SCC. Arc queries activating later and internal to the median SCC immediately have β equal to their own activation. Other unresolved queries recurse after the median with SCCs contracted, keeping all crossing edges (including already active ones) and dropping loops. For earlier recursive calls keep only records internal to the requisite SCC; records assigned to the later side have endpoints in different SCCs. Process a threshold batch as one index. At each depth every physical arc record appears in at most one child subproblem, and total nonisolated vertices are at most twice the record count; isolated queries and loops can be discharged immediately. Thus the total SCC work is O((m+n)log(m+n)). This is the same filtration procedure as in the primal center theorem, but with ascending rather than descending weights.

## 2. Upper bound

For any feasible h, a directed simple reverse path v→u in G_{β_e} gives h_v-h_u≤(n-1)β_e by summing its constraints. Therefore the feasible slack on e is r_e^0+h_v-h_u≤nβ_e. The weaker (n+1)β_e bound allows all degenerate cases. Self-loops have constant slack. If β_e=0 every feasible slack on e is zero.

## 3. Witness

If β_e=r_e^0, baseline h=0 already has slack β_e. Otherwise let S be the set reachable from v in the graph with arcs r_e^0<β_e. It contains v but not u, since e itself is present at that strict threshold and a reverse path would contradict minimality. Define h=β_e 1_S, subtracting a common constant if necessary to make h_o=0.

An arc crossing S→outside has right hand side at least β_e by reachability closure. All other arcs have h_tail-h_head≤0, or zero. Hence this h satisfies all augmented inequalities, including the box. Its slack on e is r_e^0+β_e≥β_e. This proves existence of one witness for each arc, and the average of these m' witnesses and the baseline has slack at least β_e/(m'+1) on every augmented arc.

Crucially, the algorithm never constructs all these witnesses or their reachability sets.

## 4. Recover a simultaneous center

Tighten each constraint to h_u-h_v≤r_e^0-β_e/(m'+1). The averaged witness proves feasibility of the tightened system. Reverse the graph if required by shortest-path sign conventions, add a zero-length supersource, and compute shortest distances. The associated potentials solve the inequalities. Normalize h_o=0. Tightened star constraints imply the original box. Return p_c=p0+h.

The guarantee follows from Sections 2 and 3. All operations are comparisons, additions, subtractions, and divisions by the positive integer m'+1. Exact zero tests work without perturbations.

If M=0, the only permitted normalized potential is baseline and the statement holds. If no price box is imposed, some slacks are unbounded whenever there is no reverse path in the full graph; the finite-factor comparison is then necessarily false. One may separately report such arcs, or bound the price range deliberately. For optimal duals associated with a known primal, residual path shortest distances provide a bounded feasible witness; one can choose M to include that witness and all desired bounded duals, but no claim is made about arbitrarily translated disconnected components.

## 5. Optimal-face application and what it does not imply

Let x0 be an exact optimal flow for real costs and finite bounds. Its residual graph has a feasible price p0. The inequalities consist of one nonnegative reduced cost for each available residual direction. Because used interior arcs admit both directions, these two inequalities force equality. For any feasible price in this residual system, complementarity with x0 holds, so it is an optimum dual price. The above theorem therefore computes a central optimal dual in a chosen bounded box.

Together with the primal central feasible flow theorem, there are now scale-free certificates on BOTH sides of a known optimal face. For example, supplied an exact optimum for a rounded cost proxy with unchanged real b and bounds, compute its primal and dual face centers. Let the actual cost perturbation be bounded by ε per arc and let p_c be the proxy dual center. Every simple sign-conformal cycle in any true optimum minus a proxy optimum has nonpositive actual cost. Its proxy reduced costs are nonnegative, and the sum of actual perturbations has magnitude≤nε. Consequently a direction with proxy slack>nε is never used in the difference; the corresponding bound is attained in every true optimum. Centralizing the proxy dual makes this fixing rule insensitive to an arbitrary dual tie choice: if any boxed optimal proxy dual has slack>(n+1)(m'+1)nε, then the central price fixes that direction. The primal central flow likewise makes the small residual-direction capacities meaningful across all proxy optima. The joint all-scale bridge certificate then uses these actual capacities and the cheap residual graph.

This is a progress criterion, not a global iteration theorem. If every nonzero boxed proxy slack is O(poly(N)ε), or cheap-cycle support has no recoverable robust bridge, neither criterion guarantees any fixed fraction. The still-missing interface is to select a scale and a proxy solution, or reuse its optimizer under safe fixes, so that the sum of live graph sizes is subquadratic. An arbitrary real-cost optimal face cannot simply be supplied without solving the original problem.
