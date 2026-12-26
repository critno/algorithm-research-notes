# Single-edit sensitivity of maximum matching in interval graphs

## Theorem

Given N positive-length half-open intervals with distinct vertex IDs, form their interval graph by strict overlap. After deterministic O(N log^2(N+2)) preprocessing and O(N log(N+2)) words of storage, the exact maximum matching cardinality after deleting any one existing interval is reported in O(1), and after inserting any arbitrary new interval (real endpoints) in O(log^2(N+2)). Every query is an independent hypothetical edit to the same static instance. The algorithm maintains neither explicit new match edges nor a cumulative dynamic graph; extension to multiple cumulative edits remains open in this note.

The static greedy used below is the left-reflected variant of Rightmost Matching (RMM), attributed to Moitra–Johnson in Mertzios, Nichterlein and Niedermeier, A Linear-Time Algorithm for Maximum-Cardinality Matching on Cocomparability Graphs, SIAM J. Comput. 2018, https://mertzios.net/papers/Jour/Jour_Linear-Matching-Cocomparability.pdf . We use the known exchange argument and develop a new single-edit comparison mechanism. A targeted search did not identify this exact oracle; do not claim exhaustive novelty. Dynamic convex bipartite matching is a different graph class (Brodal et al., MFCS 2007, https://cs.au.dk/~gerth/papers/mfcs07matching.pdf).

## 1. Static priority greedy

Order intervals by (finish, ID), called priority, smaller first. At each step choose the remaining interval x of least priority, remove it, and if possible pair it with the remaining overlapping interval y of least priority, also removing y. If none, x is unmatched.

Proof of optimality for completeness. The neighbors of x among remaining vertices all contain some sufficiently close point before its finish, since their starts are below f_x and their finishes are at least f_x; hence these neighbors form a clique. Let y be smallest-priority neighbor. In an optimum matching, if x or y is unmatched one can put xy in place of a single incident edge (or add if both unmatched); this preserves or improves cardinality. If both are matched to a,b different from each other, replace xa,yb by xy,ab. We have f_a>=f_y because a is a neighbor of x and y is smallest, and f_b>=f_x because x is overall first. Overlap xb is not needed. Since yb is an edge, s_b<f_y<=f_a. Since xa is an edge, s_a<f_x<=f_b. Thus a,b overlap and the replacement is valid. Therefore some optimum contains xy. If x has no neighbor it is isolated. Induct after removals to prove the greedy maximum, including tied finishes.

Let step j have leader h_j and partner p_j (null if unmatched), for j=1,...,T. Denote remaining set before step j by R_j; R_{T+1}=empty. For each vertex v let tau(v) be its removal step. Leaders increase strictly in priority. Greedy can be computed in O(N log N) using a balanced tree of remaining vertices in priority order with subtree minimum-start aggregate: given leader h, remove it and find the first remaining vertex with start < f_h. Every remaining finish >=f_h, so this condition exactly means overlap. Remove found partner, repeat. Store the static matching count K.

## 2. Auxiliary queries

A. For integer step j and any interval x with priority lower than all of R_j, return the minimum-priority neighbor z in R_j, or null. Because all R_j finishes >=f_x, overlap iff s_z<f_x. Thus query minimum priority among vertices with tau(z)>=j and start(z)<f_x. Build a segment tree over removal steps; each node stores its vertex records sorted by start and prefix minimum priority. The O(log N) canonical suffix nodes each answer in O(log N) by binary search. Time O(log^2 N), space O(N log N), construction O(N log^2 N). The same query works when x is an already removed leader and all of R_j have later priority.

B. For any extra interval v not in R_j, find the earliest baseline step k>=j where either the leader has priority greater than v (so v should itself become a leader before that step), or the leader has priority lower than v, overlaps v, and its baseline partner is null or has priority greater than v. Leaders are increasing. The first type is a suffix boundary found by binary search. For the second, the conditions are the contiguous range of leaders with priority<v and finish>s_v (within step suffix j onward), and partner priority>v. This equivalence uses f_h<=f_v, so overlap iff s_v<f_h. Treat null partners as infinity. A segment tree over leader indices with maximum partner priority finds the first qualifying step in O(log N) by searching this index range for maximum>v. Choose earliest of both types. Tied finishes use ID order exactly; no priorities are ever equal unless the vertex is identical, which cannot be extra and remain baseline present.

## 3. Coupling one edit by a signed token

Compare greedy execution on modified and baseline instance. Align after any number of complete baseline steps, processing modified steps as needed. The invariant is that the remaining modified set is either exactly baseline R_j, or R_j minus one vertex v (missing token M), or R_j plus one vertex v (extra token P). Maintain accumulated difference delta of number of pairs already added in the two executions. At any alignment, if sets are identical, all future greedy choices coincide, so only delta remains. A signed token never multiplies.

### Missing token

Suppose modified remaining set R_j minus v, j<=tau(v). Until baseline step t=tau(v), all leaders and chosen partners are unchanged: removal of a nonchosen vertex cannot alter either greedy least selection. Jump directly to step t.

- If v=h_t (leader): the baseline removes v and possibly partner p_t. The modified algorithm can perform no step at this alignment and simply retain all its current remaining vertices. After baseline step t, its remaining set equals R_{t+1} plus p_t if a partner existed, otherwise equals R_{t+1}. In the former case delta decreases by one and extra token p_t is born at time t+1; in latter delta is unchanged and token disappears. Deferring additional modified greedy actions until the next baseline step is valid because no modified action has been taken, and its remaining set is exactly identified.
- If v=p_t (partner): modified leader h_t is present. Its replacement partner is the earliest neighbor in R_{t+1}, since baseline R_t consists of R_{t+1} plus h_t,p_t. Use query A with x=h_t and j=t+1. If none, modified leaves h_t unmatched; after baseline step t sets agree, delta decreases by one. If z exists, both executions add a pair and modified removes z, so delta unchanged and missing token z continues after baseline step t.

### Extra token

Suppose modified remaining is R_j plus v. Query B locates the first possible divergence step k>=j. Before it the two greedy executions choose exactly the same leaders and partners, since the additional v can only change the least leader or improve a chosen partner. If none exists, all baseline steps finish identically and only v remains unmatched, so token disappears, delta unchanged.

- If k is first type, v is earlier in priority than the next baseline leader. Process v as modified leader before baseline step k, choosing earliest neighbor in R_k via query A. If none, discard v and sets agree (no count difference). If z exists, modified adds one pair, delta increases by one, and new remaining equals R_k minus z, i.e. missing z at exactly the same baseline step k.
- If k is second type, v is not earliest, and baseline leader h_k instead chooses v because it overlaps and is preferred to baseline partner. Both remove h_k, modified removes v. If baseline partner p_k exists, modified keeps it, so after step k it has extra token p_k at time k+1, delta unchanged. If no partner, sets agree and delta increases by one.

These cases exhaust possible divergences. They prove the single signed-token evolution and preserve exact matching counts. Baseline step alignment need not use physical finish times, only the priority greedy order.

## 4. Canonical state graph and preprocessing

A missing token v only depends on its vertex, not current time j<=tau(v), since it waits harmlessly until its fixed removal step. All internal extra tokens are born exactly after their own baseline removal step, i.e. P(v) starts at tau(v)+1. Thus there are only 2N internal abstract states, M(v) and P(v) for every base vertex, each with one successor state or terminal and an integer count increment in {-1,0,1}. Initial arbitrary extra v not in the base can use the same transition formula from step 1; its successor, if any, is internal.

Compute the successor and increment of every internal state by the explicit cases and auxiliary queries. This costs O(N log^2 N). The state graph is acyclic under the baseline time key: M(v) at tau(v) can transition to P(p_t) at the same tau (which conceptually starts just after it), or M(z) at a strictly later tau. P(v) begins after tau(v), so any internal successor has strictly later tau. Therefore evaluate total future count increments in decreasing tau, and within one step evaluate P before M. A terminal successor contributes zero future increment. This obtains one value Delta_M(v) and Delta_P(v) per vertex. Combined with K, deletion of v returns K+Delta_M(v) directly; insertion of arbitrary v evaluates its first extra-token transition from j=1 and adds stored future increment of its internal successor. By greedy optimality, these are exact cardinalities.

The insertion and deletion differences necessarily lie in {0,1} and {-1,0}, respectively; intermediate increments may oscillate. All arithmetic ordinary integers, all endpoints comparison-only. No need to reconstruct the changed greedy pair set to return value.

## 5. Caveat for cumulative dynamic extension

The one-edit oracle depends on static removal times and leader/partner choices. Multiple missing/extra tokens can interact without reducing the number of tokens. For example a missing partner's alternative might itself already be missing, or two extra tokens might compete for the same baseline leader. Thus simply running the precomputed single-token paths independently is not valid. Some interactions annihilate tokens, but not all; a general bound on repeated nonannihilating interactions is not proved here. This is a sensitivity oracle, not a fully dynamic exact algorithm.


## Tests

A JavaScript simulator of the signed-token transition cases (auxiliary queries implemented by direct scans) compared the resulting count with recomputing greedy on 2,000 random interval families, up to 40 vertices, including tied endpoints and nested intervals. Each family tested three random single deletions and three arbitrary insertions: 12,000 independent edits, no mismatch. The longest observed token trajectory had 37 states. This validates the coupling logic, not the optimized range data structure.

