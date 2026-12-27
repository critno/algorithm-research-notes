# One-sided threshold witnesses, bichromatic threshold connectivity, and exact Hausdorff distance in R^3

## 1. Main results

Let R and B be finite point sets in three-dimensional Euclidean space, n=|R|+|B|. For supplied radius r, define the bipartite threshold graph with red-blue edges precisely when distance is <r, or <=r for the closed version.

1. In Las Vegas expected Õ(n) time, return for EVERY red vertex a genuine blue neighbor in this threshold graph, or correctly indicate that none exists. This cost does not depend on the number of true edges, which may be quadratic. This is a common-threshold witness algorithm, NOT the unrestricted all-red exact nearest-blue optimization problem.
2. Exact connected components and a spanning forest of the same bichromatic threshold graph are computable in Las Vegas expected Õ(n) time, without listing all edges.
3. For arbitrary real-coordinate finite nonempty R,B, exact directed Hausdorff distance

       D(R,B)=max_{x in R} min_{y in B} ||x-y||

   and symmetric max(D(R,B),D(B,R)) are computable in Las Vegas expected Õ(n) time, with an attaining red-blue nearest pair from the appropriate direction. In fact any single specified order statistic of the per-red nearest-blue distances is computable in the same bound (partial/robust Hausdorff). No numeric binary search or bounded bit-length assumption.

Arithmetic/comparison real-field model with random bits; squared distances and witnesses suffice to avoid square roots. These are theoretical polylog factors, large with the current geometric basis, not an implementation claim. The results are randomized, not deterministic.

The geometric basis is Cheng–Mo–Ding, *Euclidean Minimum Spanning Trees in Three Dimensions in Near-Linear Time*, arXiv:2612.39536v1, https://arxiv.org/html/2612.39536v1 (December 23, 2026). In particular their BCP, crossed-chain theorem/endpoint test, and Appendix D geometric cover. They give near-linear Las Vegas EMST, BCP, threshold decision, single-linkage clustering and constant-MinPts DBSCAN (Corollary 10). They do not in that corollary claim arbitrary one-sided threshold witnesses or Hausdorff. Their uncolored EMST result is not new here. In companion 3D-OUTPUT-SENSITIVE-NEAR-PAIR-REPORTING.md we proved sparse-exception marking and shifted-anchor reporting and derived a sampled-graph primitive preserving isolated edges. This note uses that primitive and the exact BCP as subroutines; it does not independently reprove their main geometry. The additional degree algorithm below is different from simply running the output-sensitive near-pair reporter with q=n.

Historical context: exact planar Hausdorff via Voronoi diagrams is classical; Alt et al.'s 3D-related work and later developments address more general finite simplex sets. The discrete-point case is distinguished from curves, meshes, ball-union coverage under translation, and continuous Hausdorff. The 2023 paper *The Complexity of the Hausdorff Distance*, Discrete & Computational Geometry, https://doi.org/10.1007/s00454-023-00562-5, discusses exact decision complexity and point-set algorithms. Chubet et al., *Approximating the Directed Hausdorff Distance*, CGT 2025, https://doi.org/10.57717/cgt.v4i2.62, concerns approximation, not the exact theorem here. A focused check of primary work did not locate a prior exact near-linear discrete 3D Hausdorff algorithm. Do not claim priority over all unpublished work.

## 2. Required primitive

On arbitrary sampled subsets X,Y at the chosen common radius, let S(X,Y) return only genuine threshold edges and include every edge whose two endpoints have sampled degree one. It may return additional edges. If one side of this sampled graph has maximum degree d0, its expected cost is Õ((|X|+|Y|)(1+d0)). Even without that condition, its expected cost is bounded by a fixed polynomial.

This is Section 3 of the companion point-pair reporting proof. Recall why: split into constantly many neighboring small-cube products per point, apply Appendix D's geometric cover. Every mutual-nearest pair is retained because Lemma 21 only compares distances from each endpoint to other points of the opposite color, and Lemma 27 eliminates a candidate only by a strictly closer alternative to that endpoint. Isolated true edges are mutual nearest, including closed-threshold ties. On the output crossed-chain products, the shifted-anchor/sparse-exception algorithm reports all true edges. Product membership total is Õ(|X|+|Y|); even if a pair is in many products, total true-edge occurrences are at most d0 times the membership on the low-degree side. Directly listed pairs and close cube products obey the same bound. Deduplicating trial outputs ensures a clean hit flag per vertex.

Consequently if in one side the original degrees are bounded by d and the opposite side is sampled independently with probability <=1/(2d), then with probability 1-n^{-A}, for arbitrarily chosen fixed A and suitable constant, the sampled max degree on this side is O(log(n+2)). This is a binomial tail bound over all vertices. The average cost of the primitive over the sample is Õ(expected sample size +1), plus n^{-A} times a fixed polynomial to account for the exceptional sample. This statement remains valid if the other side's sampling probability differs greatly. The low-degree side need not be the same side on which we want to detect hits.

Exact Bernoulli subsets at probabilities of form 1/(2 times a power of two) are generated in expected Õ(sample size+1), without scanning every original vertex in every trial. Section 4 of the companion proof gives the explicit recursive nonempty-Bernoulli array sampler using powers (1−p)^length, conditional child nonemptiness, exact field operations and fair bits; per trial overhead included. Keep active point lists in arrays; reset hit-count arrays once per probe batch or use lazy timestamps. Only returned true pairs need be inspected for hit flags.

## 3. One-sided witness algorithm

Set h0 to a power of two >=n and <=2n, L=ceil(log_2(n+2)). Initially all red vertices are active; keep the entire blue set unchanged. The success-analysis invariant at descending dyadic scale a=h0,h0/2,...,1 is:

    each active red vertex has at most a true blue neighbors.

This is trivially true initially. Blue degrees refer ONLY to the active red set, so they can decrease during the algorithm. We cannot cap them by a: a blue vertex may have many more red neighbors than a. The algorithm explicitly addresses that asymmetry.

If a red vertex acquires any genuine witness, remember one such blue vertex; at the end of the current scale remove all reds that have acquired a witness. Keep the red set fixed within the current scale's probe batches, to avoid any dependence of later trial distributions on intermediate output. At the next scale restart all blue degree estimates. A red removed in one scale has a valid final answer, because the blue set never changes.

### 3.1 Estimate large blue degrees at current red-degree cap

For each power of two t in {a,2a,...,h0}, perform M=ceil(C a L) independent trials:

* sample each active red with probability 1/(2t);
* sample each blue with probability 1/(2a);
* call S on the samples, and count one hit for each blue vertex incident to at least one reported true edge in this trial.

For a blue vertex y of active degree d_y, condition on y being included. If d_y lies between t/2 and t, probability exactly one red neighbor is sampled is

    d_y/(2t) * (1−1/(2t))^(d_y−1) >=1/8.

That one neighbor has active red degree <=a. The event no other blue neighbor of this red is sampled has independent conditional probability >=1/2, because all other blue selections are independent of the red sample and the selection of y. Thus y has a reported incident edge with conditional probability >=1/16 (the sampled edge is isolated at both ends and S must return it). Conversely if d_y<t/128, the conditional probability of any hit is <=d_y/(2t)<1/256, regardless of all other properties of S.

Consequently with blue inclusion 1/(2a), a hit count threshold M/(128a) distinguishes the high interval [t/2,t] from below t/128 with failure n^{-A}, after increasing C, by standard binomial Chernoff upper/lower bounds. The guarantees use respectively isolated-witness and any-neighbor sample events; independence of trials is enough, and each trial uses fresh internal random bits. Mark a scale high for y when its observed hit count exceeds threshold (rounding threshold to an integer or direct comparison equivalent).

Define U_y = a if y has no high scale, and otherwise U_y=min(h0,max(a,2 * largest high scale)). This is a dyadic upper-bound candidate. On the joint good estimation event:

    max(a,d_y) <= U_y <= C0 max(a,d_y).

Indeed if d_y>a, its dyadic ceiling t lies in [a,h0] and d_y lies in [t/2,t], so t is high. When d_y<=a the lower bound follows even if no high scale. Any high t must have t<=128d_y, giving constant factor for the upper bound, and clipping to h0 cannot destroy the lower bound. The upper estimate is always between a and h0, even on a bad history. Note that y with zero active degree cannot get a false genuine-edge hit.

**Cost.** At every one of these trials, active red neighbors in the sample have expected degree <=a*(1/(2a))=1/2, regardless of the trial parameter t or the true blue degrees. Thus the red side is the low-degree side of S with overwhelming probability. At a fixed scale t, expected sampled volume plus trial count is

    O(L (|R_active| a/t + |B| + a)) = Õ(n),

since t>=a and a<=2n. There are O(log n) scales. The one-sided sampled cost lemma gives Õ(n) per outer scale. This bound is not based on sparse true output: even a fully dense threshold graph is allowed. Only the sampled red degrees have to be low. The small exceptional sampled-degree costs are negligible with A large.

### 3.2 Bucket blue degree upper bounds and hit every heavy red vertex

Partition the blues into at most L+O(1) buckets B_b of equal dyadic U_y=b, where a<=b<=h0. Keep the current set of active reds fixed throughout all buckets. For a nonempty bucket B_b, make N_b=ceil(C b L^2) independent trials, with red inclusion probability 1/(2b) and inclusion probability 1/(2a) for blue vertices in B_b. Call S in each sample. Record for every returned red-blue edge one genuine witness for its red vertex (any choice suffices). No need to output or retain other edges beyond counting and deduplication inside the primitive.

Suppose active red x has degree d_x>=a/2. Its neighbors are distributed into at most L+O(1) buckets, so some bucket B_b contains d'_x>=a/(C1 L) of them, with d'_x<=a. Conditional on x being included in a trial of this bucket, probability exactly one of these neighbors is included is at least

    d'_x/(2a) * (1−1/(2a))^(d'_x−1) >= 1/(4 C1 L).

Conditional on that selected neighbor y, absence of every other selected red neighbor of y has independent probability >=1/2, since d_y<=U_y=b on the good estimate event. This gives conditional isolated-hit probability >=1/(8 C1 L), and unconditional probability >=1/(16 C1 b L) in a trial. After N_b=Theta(b L^2) trials, probability x receives no witness is at most exp(−Omega(L))=n^{-A} with C large. Union bound over all active reds. Thus on the good event every vertex with d_x>=a/2 obtains a witness. Other lower-degree reds can also receive witnesses, which only helps.

**Cost is the central point.** The red side again has expected sampled max-degree per vertex <=1/2, because blue inclusion is 1/(2a); hence S is cheap in expectation on each sample. The blue side also has expected degree <=1/2 on good histories by the estimates, although not needed for this work bound. Total expected sample volume for this bucket is

    O(L^2 (|R_active| + |B_b| b/a)),

and invocation overhead is absorbed: summing b over nonempty dyadic buckets is <=2h0, and each bucket has b<=h0, so the total number of invocations over all buckets is Õ(n). Summing volume, the red term repeats O(log n) times, while

    sum_b |B_b| b/a = sum_y U_y/a
      <= C0 (|B| + sum_y d_y/a)
      = C0 (|B| + sum_x d_x/a)
      <= C0 (|B|+|R_active|).

This is the key improvement over repeating a high-blue probe against all red points. It uses the active RED degree cap a, not any bound on the total number of threshold edges or on the maximum blue degree. Thus all bucket trials together cost expected Õ(n) on good histories, even when many blue vertices have very high degree. Low sample-degree exceptions are charged by the primitive's polynomial fallback bound as before.

Now remove every red with a stored witness, including any obtained already during degree-estimation trials. Every removed answer is exact. On the good event all remaining red degrees are <a/2, because all red vertices of degree >=a/2 were hit. Retaining all blue vertices does not change the remaining reds' degrees, so the invariant holds at next scale a/2. Repeat until the scale a=1 has completed; then remaining red degrees are zero on the good event. If the active red set or blue set is empty, terminate its probing immediately.

### 3.3 Certification, failures, and Las Vegas runtime

After the stages, verify that no still-active red has a true threshold neighbor in B by one exact static 3D BCP optimization/decision (Cheng–Mo–Ding). If so, report all accumulated valid witnesses and mark the remainder as having no neighbor. If the verification finds an edge, restart the whole attempt with fresh random choices. Do not return negative results before the verification. Because every recorded witness has an exact verified distance, there are no false-positive answers in any attempt, even if a degree estimate is badly wrong.

There are O(log n) outer scales, and at each scale O(log n) estimates with O(a L) trials each plus O(log n) buckets with O(b L^2) trials each. The total number of all trials is polynomial (indeed Õ(n)); even in erroneous histories all b and a<=h0. Every probe classification and heavy-red guarantee is valid with high probability conditional on the prior good history, using fresh samples in the current batch. Choose constants so a union bound gives failure probability n^{-A'} for arbitrarily large fixed A'. All sampled-graph primitive work always has a fixed polynomial worst expected bound; hence after the first classification or localization error, expected remaining attempt work conditional on its history is at most a fixed polynomial in n. Choose A' larger than this polynomial degree by at least two. Prior to the first error, the unconditional expected costs conditional on the previous good history were proved Õ(n) per scale above, without conditioning on the success of the current batch; rare high sampled degrees have already been separately accounted. If the current estimation fails, the subsequent bucket phase falls in the bad-history bound rather than the good-volume bound. This gives unconditional expected Õ(n) for each attempt. Verification always costs expected Õ(n), also when the answer is positive, because the source's exact BCP optimization is near-linear expected on all inputs.

A good attempt certainly completes and passes verification. For n sufficiently large its probability is bounded below by a fixed constant (in fact tends to one); tiny n can be handled directly. Independent retries therefore terminate almost surely with expected Õ(n) total time. This proves the one-sided threshold witness theorem.

Threshold r=0 is handled separately: strict graph empty, closed graph has equality-neighbor groups by sorting. Coincident same-color points can either be left as distinct labels within the threshold graph or coalesced, perform the algorithm on distinct representatives and replicate witnesses; we may coalesce here because one per red position is sufficient, and a blue representative finds exactly the same neighbors. For connectivity below, duplicate coordinate vertices of the same color can expand via their genuine common witness if such a witness exists; if not, each remains isolated. The squared-threshold implementation when given a witness pair uses the scale from the maximum coordinate difference, as in the companion top-k addendum.

## 4. Exact bichromatic threshold connectivity

We want all connected components of G_r, not of the uncolored complete threshold graph; red-red and blue-blue edges are absent. Start with singleton DSU components. In each phase, create a balanced binary tree over the current component labels. At each internal node with child label groups L and R, form the products

    red vertices in L x blue vertices in R,
    red vertices in R x blue vertices in L.

Every pair with endpoints of distinct component labels lies in exactly one appropriate sibling product (the node is the labels' least common ancestor). At each level each original vertex belongs to at most one product of its color, ignoring empty products. Thus total product membership is O(n log n). Construct by sorting/DSU and traversing the tree in Õ(n).

For every nonempty product run the one-sided witness algorithm in BOTH directions, treating first one side as queried and then the other. This yields a witness incident to every vertex of that product that has some true edge in that product. In particular every DSU component that has any true edge leaving it has at least one outgoing edge among all reported witnesses; every witness is a true edge between distinct current labels. Union all reported edges, storing those that actually merge distinct DSU sets. These stored edges are a forest and are subedges of G_r. A component having no crossing edge is already a full connected component of G_r and cannot be joined to any other in a later phase. Every nonisolated current component is joined to at least one other by the collected edges, so the number of unfinished components after the phase decreases by a factor of at least two. Therefore O(log n) phases suffice, or stop when no crossing edges are reported. Exactness follows because all stored edges are real and termination certifies no true edge crosses the surviving components. Expected cost Õ(n) per phase by summed conditional one-sided bounds; final forest has at most n−1 edges. Unlike the ordinary uncolored threshold connectivity via the existing EMST, this restricted bichromatic graph ignores all same-color edges and is the intended new application.

## 5. Exact Hausdorff and any single rank of nearest distances

Assume both R and B nonempty. Write d(x)=min_{y in B} ||x-y||^2. We seek max d(x), or any kth smallest/largest d(x) among red labels. The numerical d(x) values are not given and need not have a finite-bit bound.

Maintain a subset U of red vertices containing the desired rank, with target rank adjusted relative to U. Choose a uniformly random pivot x in U, and directly scan all of B to find one exact nearest blue point y and T=||x-y||^2=d(x). In O(|B|) operations we know both T and the witness pair (which supplies a scale for field-model geometric subroutines). Run one-sided strict threshold witnesses on U x B at T, and closed witnesses at T. These identify, exactly and simultaneously,

    U_<  = {z in U: d(z)<T},
    U_=  = {z in U: d(z)=T},
    U_>  = {z in U: d(z)>T}.

The strict/closed algorithms only need to tell whether each red has such a neighbor, so they do not compute all the d(z). If the desired rank lies in the equality block, return T and the pivot pair. Otherwise retain the appropriate strict subset and subtract eliminated ranks as in Quickselect. Recurse until returning an actual attained squared distance. For the maximum there is an even simpler version: closed witnesses remove all U_< and U_=, and if U_> is nonempty repeat on it; the last pivot T is the maximum. The same pair is a nearest witness attaining this directed Hausdorff value. Empty inputs can be handled by the standard convention chosen by the application.

Correctness is deterministic conditional on exact one-sided classifications, which are Las Vegas. The expected number of pivots is O(log |R|) for every target rank. For example, conditional on current |U|=u, with probability at least 1/2 a random pivot has a rank in the middle half of an arbitrary fixed total ordering refining the distances. Then whichever strict subset survives has size <=3u/4 (ties only remove more). The expected number of rounds to shrink by a constant factor is bounded by a constant, and O(log n) such reductions suffice. Each round, conditional on current U and chosen pivot, takes expected Õ(|U|+|B|)=Õ(n), including the exact computation of pivot nearest distance. Thus expected total is Õ(n). No search over coordinate magnitudes or bits, no unbounded parallel parameter simulation, and no approximation.

The ordinary directed Hausdorff distance is the square root of max d(x), which may be represented exactly by that squared value and its realizing pair, or computed if square root is a permitted output operation. The symmetric Hausdorff value is the maximum over directions, so run twice. Partial/outlier-robust directed Hausdorff corresponds to a chosen rank of these per-red minima. This algorithm does NOT return all ranks at once and does NOT directly give all exact red-to-blue nearest neighbors: solving all ranks by repeated selection would lose the near-linear bound. It is the aggregate/one-rank query that avoids repeated independent minimization.

## 6. Summary of what is new

The companion output-sensitive method charges to every actual close edge. Here that is not acceptable: the threshold graph may be dense even when the desired answer has one witness per point. The new invariant is an upper bound a only on the number of blue neighbors of an ACTIVE RED point. We can estimate the large blue degrees in time near-linear even if they are far above a, using asymmetric probes whose low-degree sampled side is red. After grouping blue vertices by their estimated degrees, the total number of expensive blue samples across the groups is bounded by the identity sum_y d_y = sum_x d_x <= a|R_active|. Thus one-sided witnesses cost near-linear without ever reporting the dense graph. Once this primitive is obtained, component-label product decomposition and randomized rank selection give the stated exact applications.

The geometry still relies heavily on the three-dimensional crossed-chain theorem, and deterministic derandomization is open here. Replacing the common threshold by an independent radius for each red point is not justified by the proof: the endpoint test linearization acquires an extra query-dependent coefficient, and the marking theorem uses a common threshold for its red-arm geometry. Thus an all-nearest-neighbor optimization claim would exceed our results.
