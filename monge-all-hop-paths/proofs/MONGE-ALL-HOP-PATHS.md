# All hop counts and all destinations in sparse-core Monge DAGs

Private research proof, December 26, 2026. This is a new application of the persistent single-crossing-envelope machinery: the profile coordinate is the **number of edges**, not an input endpoint. Unlike the arbitrary-chain product core theorem, profile subtrees may shift coordinates. We claim implicit storage and value/witness queries, not a bound on the mixed-difference core of the resulting endpoint-by-hop matrix.

## Statement

Vertices are 0,...,N−1, with a finite real weight A(i,j) on every forward edge i<j. We maximize path weight; negation gives the minimum-weight (concave Monge) version. Assume the anti-Monge inequality whenever all four edges are forward:

    A(i,j)+A(i',j') >= A(i,j')+A(i',j)
    for i<i'<j<j'.

The input is condensed: the first forward row A(0,j), the adjacent forward weights A(i,i+1), and κ nonzero adjacent mixed differences

    d(i,j)=A(i,j)+A(i+1,j+1)−A(i,j+1)−A(i+1,j)
    for i+1<j.

All d>=0. Equivalently we may be supplied an N×N finite anti-Monge matrix in its ordinary condensed representation, with κ its entire core size.

Define

    D_v(h) = maximum weight of a path from 0 to v with exactly h forward edges.

The feasible domain is (v,h)=(0,0), or 1<=h<=v<=N−1. We construct a deterministic static oracle with

    preprocessing time O((N+κ) log^3(2+N)),
    storage O((N+κ) log^2(2+N)),
    arbitrary feasible (v,h) value query O(log(2+N)),
    explicit optimal h-edge witness O(h log^2(2+N)).

Infeasible queries return −infinity immediately. All h values for one fixed v may instead be enumerated in O(v+log N) time. A single build answers every terminal and every length, without any dependence on a numeric weight range or on h in preprocessing. Exact real addition, subtraction, and comparison suffice, plus ordinary O(log(N+κ))-bit indexing operations. The result does not require integer weights. A nonzero fixed source is handled by restricting to its suffix. It is not an arbitrary-source oracle from one build.

For κ=O(N) or near-linear, this is a near-linear-size representation of a quadratic DP table, useful for many exact-length queries, all cardinality optima in weighted interval stabbing, and sparse mixed-difference segmentation costs. It is not asserted faster than the best single-query exact-k algorithm on dense oracle-given Monge DAGs.

## 1. Optional finite anti-Monge completion of the triangular input

Keep the supplied nonnegative mixed differences at valid cells i+1<j, and set d(i,j)=0 at every other cell of the (N−1)×(N−1) density matrix. Set A(0,0)=0. Preserve each supplied A(0,j), j>0. For i<N−1 define the missing left boundary by

    A(i,0)=A_original(i,i+1)−A(0,i+1)−sum_{a<i,b<i+1} d(a,b).

The i=0 formula is consistent. Set A(N−1,0) arbitrarily. Complete the whole matrix by

    A(i,j)=A(i,0)+A(0,j)−A(0,0)+sum_{a<i,b<j}d(a,b).

It is anti-Monge because all its adjacent mixed differences are nonnegative. The adjacent forward entries are correct by construction. For any i<j<N−1, its horizontal difference A(i,j+1)−A(i,j) is

    A(0,j+1)−A(0,j)+sum_{a<i}d(a,j),

which also holds for the original triangular input by telescoping valid mixed differences: a+1<=i<j. Thus every forward entry is correct inductively. No new nonzero density was introduced.

The sums for all adjacent boundary entries can be computed by bucketing each supplied density d(a,b) at integer event t=max(a+1,b). Exactly when i>=t it appears in the needed prefix rectangle a<i,b<i+1. A linear bucket/prefix sweep costs O(N+κ), as does grouping all densities by column. The same bucket scheme gives A(i,i+1) from full condensed input if necessary.

Take W>=1 bounding the absolute value of every finite completed matrix entry, for instance one plus max absolute first-row entry plus max absolute first-column entry plus |A(0,0)| plus the sum of all d. This uses only O(N+κ) arithmetic. If the original full matrix is supplied, no completion is needed.

## 2. Hop-count single-crossing lemma

For 1<=i<j and 1<=h<k<=i, we have

    D_i(h)+D_j(k) >= D_i(k)+D_j(h).                    (1)

Proof: choose optimal k-edge path p_0=0<p_1<...<p_k=i and optimal h-edge path q_0=0<q_1<...<q_h=j. Align them by *remaining edge count*, comparing p_{k−h+r} to q_r for r=0,...,h. At r=0 the first is strictly greater (k>h); at r=h it is strictly smaller (i<j). Choose a crossing step r<h with

    p_{k−h+r} >= q_r,
    p_{k−h+r+1} <= q_{r+1}.

Replace these two edges by swapped heads: p_{k−h+r}->q_{r+1} and q_r->p_{k−h+r+1}. Both are valid forward edges, since the original p edge was forward and q_r<=p_{k−h+r}<p_{k−h+r+1}<=q_{r+1}. The anti-Monge inequality (or equality for tied row/column endpoints) says the new two-edge score is at least the old score. Exchanging the remaining tails creates a k-edge path to j and an h-edge path to i: the aligned suffix lengths were equal. Their combined score proves (1).

Consequently D_j(h)−D_i(h) is nondecreasing in h across their common feasible domain. Note that no monotonicity of an individual D_i(h) is needed. The lemma can be viewed as the standard Monge ordering of exact-link dynamic-programming values; we supply the short exchange proof to state precisely what the envelope data structure needs.

## 3. Finite score extension for incompatible hop domains

We use a common integer coordinate domain h=0,...,N−1. Let P=(4N+4)W, constructed by repeated additions or repeated doubling. Define finite profiles f_i as follows:

    f_0(h)=−P h.
    f_i(h)=D_i(h),          1<=h<=i, i>0.
    f_i(0)=D_i(1)−P,        i>0.
    f_i(h)=D_i(i)−P(h−i),   h>i, i>0.

For i<j, the difference f_j(h)−f_i(h) is nondecreasing on the entire common domain:

* For i>0, h=0 and h=1 have the same difference. The genuine overlap 1<=h<=i follows from (1).
* Between i and j, f_i decreases by P per step, while every genuine change of f_j lies in [−2NW,2NW]. Therefore the difference is nondecreasing, including the step from i to i+1.
* After j, both decrease by P per step.
* For i=0, the step from h=0 to 1 raises the difference by 2P; the remaining genuine steps and tail follow exactly the preceding argument.

Every artificial coordinate value is at most NW−P. Every genuine value is at least −NW. Thus even after adding any offset A(i,j) of absolute value at most W, an artificial candidate strictly loses to a genuine candidate whenever one exists.

For a destination j>0 and 0<=h<=j−1, there is always a genuine predecessor profile at coordinate h: i=0 for h=0, and i=h for h>=1. Therefore

    D_j(h+1)=max_{i<j} [f_i(h)+A(i,j)],    0<=h<=j−1.  (2)

The false finite extension is never interpreted as a real path and is masked out for all user queries.

## 4. Ordered envelopes and persistent profile ropes

Consider an arbitrary ordered subset of earlier indices i, with arbitrary real offsets t_i. If index sets L,R are separated (every i in L smaller than every i' in R), let

    F_L(h)=max_{i in L} [f_i(h)+t_i],
    F_R(h)=max_{i in R} [f_i(h)+t_i].

The set of integer h with F_R(h)>F_L(h) is a suffix, possibly empty. Indeed if F_R wins at h0 choose a right witness i' achieving it. For every i on the left, f_i'−f_i is nondecreasing, so that same i' continues strictly beating every left candidate for all later h. Thus the maximum H=max(F_L,F_R) is obtained by a single splice: a prefix of F_L and a suffix of F_R. Ties favor the left side (smaller index). This uses arbitrary offsets, not only true A columns.

Store each profile as a persistent balanced concatenation tree (rope) of its N finite score values. A deterministic AVL rope provides length-indexed access, split at an arbitrary length, concat, and immutable range views in O(log N) worst-case time and O(log N) copied nodes per split/join. A whole-rope constant addition is an immutable lazy root tag (O(1)). Store real score values, not absolute-coordinate jump labels: we must shift a whole subprofile by one hop later. This is why the near-linear storage proof is by copied nodes rather than distinct absolute jump labels.

Leaves represent singleton scores or arithmetic runs with step −P. All run arithmetic can use the precomputed table P·r for integer 0<=r<=N (linear additions). A run split computes the suffix's first score using this table; no multiplication of arbitrary reals is needed. Each internal node stores length, AVL height, children and a lazy additive tag; when path-copying for split/concat, push that tag to copied children only. Query accumulates tags along its O(log N) path. The number of leaves never exceeds the represented sequence length, so height O(log N) even with compressed runs.

Merge two ordered envelopes by binary searching the first h with F_R(h)>F_L(h), using O(log N) score evaluations per binary search step. It takes O(log² N) time. Use at most two splits and one concat to form the prefix/suffix splice, using O(log N) extra immutable rope nodes. Handle no crossing or crossing at 0 by directly reusing one root. There is no need for common alignment of the two rope trees.

The primitive is a variant of previously used persistent crossing-envelope operations for weighted range LIS and Monge multiplication; the novel coordinate and recurrence here are the hop-count profiles and their shifted construction.

## 5. Online column sweep with sparse updates

Use an outer segment tree on predecessor indices 0,...,N−1. At the beginning of processing destination j, exactly indices i<j are active and their offsets are exactly A(i,j). Each nonempty outer node stores the score rope for the envelope of its active leaves. Its root is thus

    H_j(h)=max_{i<j}[f_i(h)+A(i,j)].

An empty node is handled separately; there is no need to represent an all-negative-infinity rope. Range-add to all active leaves in an outer subtree adds a scalar to its envelope and records an ordinary outer lazy tag. An interval range-add touches O(log N) canonical/partial nodes and merges O(log N) ancestor envelopes. A new leaf insertion also merges O(log N) ancestors. Use Section 4 for each merge. Consequently each contiguous range-add or insertion costs O(log³ N) time and O(log² N) fresh nodes. Make the outer tree persistent as well, path-copying the touched nodes. When pushing lazy tags during an insertion, apply them to existing nonempty children only; the new leaf receives its explicitly prescribed offset, never historical increments.

Initialize f_0 as one arithmetic run and activate predecessor 0 at offset A(0,1). If N=1 we are done.

At destination j:

1. Save the current persistent outer root as the witness history for j.
2. By (2), the length-j prefix of H_j, at old coordinates 0,...,j−1, consists exactly of the genuine scores D_j(1),...,D_j(j). Construct f_j by slicing that one prefix rope, concatenating the singleton D_j(1)−P in front, and appending the arithmetic run D_j(j)−P,D_j(j)−2P,... if needed to reach total length N. The score sequence has simply been shifted one position. This costs O(log N) time and copied nodes.
3. Save f_j's root for queries. If j=N−1 stop.
4. For old active leaves i<j, advance their offsets from A(i,j) to A(i,j+1). The condensed formula gives

       A(i,j+1)−A(i,j)
         = A(0,j+1)−A(0,j) + sum_{a<i} d(a,j).

   Thus make one whole-root addition of the first-row change and, for each supplied nonzero d(a,j), one suffix addition to active i>=a+1. Ignore an empty suffix; inactive leaves stay inactive. These are exactly the permissible ordered-envelope operations.
5. Activate the new predecessor leaf j with immutable profile f_j and offset A(j,j+1) (already supplied or extracted in Section 1).

This reestablishes the invariant for j+1. The recurrence proof inductively establishes every saved profile, with no dependence on an unknown future optimal path.

Across the entire sweep there are O(N) insertions/whole-root updates and at most κ suffix updates. Each creates O(log² N) fresh nodes and costs O(log³ N) time. Profile slicing, initial bucketing, and history root arrays are within those bounds. This proves the claimed preprocessing and space.

## 6. Queries and witnesses

Value: reject invalid (v,h) by checking the domain. For valid coordinates look up the h-th score of saved f_v in O(log N). For all h at one v, obtain the contiguous genuine slice h=1,...,v, then traverse its rope leaves, enumerating arithmetic runs output-sensitively. This costs O(v+log N).

Witness for v>0,h>=1: use the saved outer root for destination v and evaluate child envelopes at coordinate h−1. In every nonempty pair of children, take the larger score, preferring the left on ties; account for inherited outer lazy tags. There are O(log N) levels, each with two O(log N) profile accesses. The reached active leaf gives a predecessor i<v attaining (2). It is genuine by Section 3. Record edge i->v and recurse with (i,h−1). The process terminates at (0,0) after h steps, and reversing the edge list gives an exact optimal path. Time O(h log² N). The returned path is only one optimal witness; no uniqueness claim.

## 7. Weighted interval stabbing equivalence (application)

Fix a forward interval [s,t], s<t. For s<=i<j<=t, telescoping the upper-triangular density gives

    A(i,j) = sum_{u=i}^{j−1} A(u,u+1)
             − sum_{u=i+1}^{j−1} A(u,u)
             − sum_{i<=a<b<=j−1} d(a,b).

This formula uses also the densities d(a,a+1) and diagonal A(u,u), which exist in the chosen finite completion; with triangular completion they are simply determined by zero missing densities and computed boundary entries. It is the result of inserting every intermediate point and subtracting the corresponding triangular mixed differences. Verify by induction on j−i or telescoping adjacent rectangular differences.

For a monotone s->t path, let X be its selected internal vertices. Its score is therefore a fixed baseline

    sum adjacent A − sum internal A(u,u) − sum all relevant d

plus sum_{u in X} A(u,u), plus d(a,b) for every pair a<b whose interval of candidate cut points [a+1,b] is hit by X. Indeed d(a,b) is lost exactly when a,b are in the same gap between successive path vertices; a selected cut at a+1,...,b prevents that.

Thus selecting exactly h−1 internal vertices is equivalent to maximum-weight stabbing of a family of κ' weighted discrete intervals, with additive point rewards. Conversely, given arbitrary signed point rewards c_u and nonnegative interval weights w_[l,r], define the corresponding d(l−1,r)=w, set A(u,u)=c_u, and choose adjacent forward edges arbitrarily (e.g. zero). The recurrence above defines anti-Monge forward edge weights and yields exactly the stabbing objective up to a common baseline. One can construct the needed first-row and adjacent boundary in O(N+κ') time: for A(0,j) use prefix sums of diagonal terms and bucket d(a,b) by b+1, with adjacent entries given. Densities with l=r are adjacent cells d(a,a+1); those are not determined by the strict triangular data, but their contributions can instead be absorbed into the additive point reward and fixed baseline. For a full finite anti-Monge completion preserving all these densities, set A(0,0) and each A(i,i) from the desired c_i, then choose A(i,0) by the condensed formula at (i,i); choose first row A(0,j) from the telescoping expression with A(u,u+1)=0. The resulting adjacent and diagonal values are correct by the same telescope. This gives a full condensed representation with κ' nonzero densities. Endpoints can be included as dummy vertices outside candidate indices.

We obtain near-linear preprocessing in the number of candidate points and supplied intervals, with queries for optimum coverage under any exactly-k cardinality, and witness sets. In particular all optimal cardinality values for one fixed terminal are output in O(N) after the build. This also solves signed point-reward versions. It does not assert efficient arbitrary interval-subrange queries without rebuilding for a new left endpoint.

## 8. Related work and scope

Classical: Wilber's concave least-weight subsequence / Monge DAG shortest path, and Aggarwal–Schieber–Tokuyama, Finding a minimum-weight k-link path in graphs with the concave Monge property and applications (Algorithmica 1994), use path exchanges and parametric search. Primary author page: https://research.ibm.com/publications/finding-a-minimum-weight-k-link-path-in-graphs-with-the-concave-monge-property-and-applications . The older report explicitly describes the layer DP and SMAWK O(hN) bound: https://digital.library.unt.edu/ark:/67531/metadc1317498/ .

Recent single-query algorithms include https://arxiv.org/abs/2408.00227 (Finding a Shortest M-link Path in a Monge Directed Acyclic Graph) and the November 2026 deterministic O(N log(min{h−1,N−h}+2)) algorithm for fixed-link shortest paths in concave Monge graphs: https://borowiecki.dev/pdf/2611.37194. These solve one specified hop count under O(1) weight evaluation, including dense implicit weight functions. Our result targets a different regime: supplied sparse mixed differences, **all counts and destinations from one source** by one build. Do not claim a better bound for one count in the dense setting.

The condensed input representation and two-factor core-sensitive multiplication are from Gawrychowski–Gorbachev–Kociumaka, Core-Sparse Monge Matrix Multiplication, ESA 2025, https://arxiv.org/abs/2408.04613 . Multiple maxima and transition trees go back to Russo, Multiplication algorithms for Monge matrices, TCS 2012, DOI 10.1016/j.tcs.2011.12.068. Single-crossing persistent weighted-profile techniques are prior in Korogi, arXiv:2610.20983, and Koo–Moschetti, https://arxiv.org/html/2611.37563v1 . The latter's Lemmas 20–21 include a closely related lazy scalar envelope primitive. The direct hop-coordinate shift and sparse forward-column sweep are the new mechanism here; it does not require any claim to invent the underlying single-crossing data structure.

A focused primary-source search did not locate the same near-linear single-source all-hop/all-destination oracle for sparse supplied densities, but novelty remains subject to a broader literature check.

## 9. Sanity check

On 30,000 randomly generated signed-boundary integer anti-Monge matrices with N=2,...,16, brute-force cubic DP verified inequality (1) by checking adjacent hop differences for every pair of terminals, with zero mismatches. This is a small correctness diagnostic, not the proof; the exchange and finite extension are exact for arbitrary reals. No implementation performance claim is made.



### Additional primary source for the interval application

Janez Brank and Tomaž Hočevar, *Concavity of cardinality-constrained interval stabbing and interval cover problems*, arXiv:2611.34089v1 (25 Nov 2026), https://arxiv.org/html/2611.34089v1 . They prove concavity in the number of stabbing points by integral LP relaxation and use that to justify Lagrangian optimization. Their problem is exactly maximum-weight intervals stabbed by at most k points with positive interval weights. The present near-linear all-cardinalities oracle is algorithmic rather than a new concavity claim, and allows signed additive rewards on a supplied discrete candidate set. Their §2 notes that for positive interval weights and unrestricted real stabbing locations it suffices to use the distinct left endpoints; sorting/compressing them maps each interval to a consecutive discrete interval. Hence our oracle also solves that usual unrestricted-real-point version after O(m log m) coordinate processing. Exact k and at most k agree there by padding unused points, up to the number of distinct candidates. Do not confuse with the transpose problem of choosing k intervals to cover maximum-weight points.

For signed point rewards, at-most-k queries can also be answered in O(log N): augment each persistent rope node by its maximum score. Arithmetic-run maxima are at endpoints, scalar addition shifts the maximum, and split/concat maintain child maxima. Query the genuine prefix h=1,...,min(k+1,v) by ordinary aggregate range maximum, and recover an attaining h with an additional O(log N) descent. The same augmentation supports best arbitrary hop-range scores. The stated construction and storage asymptotics are unchanged.


### Faster witness reporting by parallel winner ropes

The O(h log² N) witness bound in the main statement can be improved to O(h log N) with no preprocessing/space change. Alongside each outer envelope store a second persistent rope of the smallest attaining predecessor index at every hop coordinate. At an outer leaf this is the one constant run containing its own active index. A uniform offset addition does not change the winner rope. When merging child score envelopes at the computed crossing c, form the companion winner rope by exactly the same prefix/suffix splice (ties favor the left, hence the smallest original index). It takes only O(log N) time and copied nodes in addition to the score splice; constant-run leaves have O(1) access/split arithmetic. Save the root winner rope for every destination before activating it. A predecessor query now uses one O(log N) positional lookup in that saved winner rope instead of descending the entire persistent outer tree. The artificial-coordinate dominance proof is unchanged. In fact the outer tree need no longer be persistent, because saved immutable score/winner ropes alone suffice; mutable outer bookkeeping only improves constants. Thus the stronger theorem is preprocessing O((N+κ)log³ N), space O((N+κ)log² N), value O(log N), witness O(h log N).



## 10. Both lower and upper monotone jump-length constraints

The same oracle works for a staircase-restricted forward DAG. Retain the supplied finite anti-Monge weight function on all forward pairs, but permit only edges

    i -> j    with L(i)<=j<=R(i),

where L,R are nondecreasing integer sequences, L(i)>i, and an outgoing interval is either nonempty or belongs to a final suffix of vertices with no outgoing edges. Assume that the reachable endpoints from source 0 at each exact hop count form an integer interval (empty counts terminate the process). A convenient sufficient condition, covering arbitrary constant minimum/maximum jump lengths d<=j−i<=D, is that consecutive nonempty outgoing intervals overlap or touch:

    L(i+1)<=R(i)+1.

Then the union of outgoing intervals of every consecutive set of vertices is itself an interval, even after discarding the final no-outgoing suffix. Initialize the reachable interval at hop zero as [0,0] and iteratively replace it by its union of outgoing intervals. Each next nonempty interval [ell_h,r_h] can be computed in O(1) from the smallest and largest outgoing-capable vertex of its predecessor interval and L,R. There are at most N counts. The left endpoints ell_h strictly increase. The right endpoints r_h are nondecreasing as long as the next interval is nonempty: r_h=R(p) for a predecessor p<r_h from the preceding interval; if the current interval starts at or before p it contains p, otherwise every current outgoing-capable predecessor is greater than p and has outgoing maximum at least R(p). Hence the counts for which any reachable vertex i belongs to [ell_h,r_h] form a contiguous interval [a_i,b_i], and their endpoints are nondecreasing in i among reachable vertices. In fact a_i is first h with r_h>=i (for reachable i), and b_i last h with ell_h<=i. A two-pointer sweep finds all these bounds, excluding unreachable i by an empty range. Source has [a_0,b_0]=[0,0].

The path exchange of Section 2 still preserves legality. At its crossing put q<=p<p'<=q', where p->p' and q->q' were legal. For the swapped q->p', lower feasibility follows from p'>=L(p)>=L(q) and upper from p'<=q'<=R(q). For p->q', lower follows from q'>=p'>=L(p) and upper from q'<=R(q)<=R(p). Thus the two new paths have the same required hop counts and no smaller total score. This proves ordered differences of D_j(h)−D_i(h) on their common feasible domain.

For each reachable i, define an extended finite profile on all h=0,...,N−1 by the genuine D_i(h) on [a_i,b_i], a slope +P before a_i anchored at D_i(a_i), and a slope −P after b_i anchored at D_i(b_i). Unreachable i is never activated. Source is again the singleton genuine score zero. Since both a_i and b_i are nondecreasing as i grows, the pairwise difference f_j−f_i for i<j remains nondecreasing everywhere: below both feasible intervals both slopes are +P; when just the earlier profile is genuine the later slope is +P; in genuine overlap use the crossing proof; when just the later is genuine the earlier slope is −P; in a gap between disjoint feasible ranges the slopes are −P and +P; above both they are −P. Each genuine one-step difference has magnitude <=2NW<P, so all boundary transitions are covered. Artificial scores are again at most NW−P.

Now at column j maintain precisely the previously computed reachable predecessors i having L(i)<=j<=R(i), instead of all i<j. Each i is activated once at j=L(i) and deactivated once just after j=R(i). The active eligible set is a contiguous range in the original indices before omitting unreachable vertices; even if it were not, the outer updates act on active leaves only. The sparse suffix additions advancing A(i,j) to A(i,j+1) are unchanged. Insert a leaf with its actual offset A(i,L(i)); precompute all these insertion offsets by a column sweep of a Fenwick tree of density rows, using A(i,j)=A(i,0)+A(0,j)−A(0,0)+prefix_density(i,j). This costs O((N+κ)log N) additions. Deactivation sets a leaf empty and rebuilds its O(log N) envelope ancestors. Lazy tags are pushed only to existing active children as before.

For a reachable destination j, the current envelope H_j(h)=max over legal active i of f_i(h)+A(i,j) gives genuine D_j(h+1) for h in [a_j−1,b_j−1]; each such h has a legal genuine predecessor by reachability, and artificial competitors strictly lose. Slice precisely this interval of H_j, concatenate the slope-+P prefix and slope-−P suffix to place the scores at coordinates a_j,...,b_j, and save the profile. There is no profile construction for unreachable j. Save the corresponding winner rope for exact path reporting.

Both activation and deactivation have the same asymptotic cost as insertion. Thus the preprocessing O((N+κ)log³ N), space O((N+κ)log² N), random value query O(log N), and O(h log N) reporting are unchanged. This provides an all-h/all-terminal oracle for bounded-length Monge segmentation. The statement is deliberately restricted to contiguous exact-hop reachability (or the sufficient outgoing-interval overlap/touch condition). Arbitrary missing edges, arbitrary nonmonotone L/R, and unreachable hop holes within a destination's range are not covered by this extension.



### Stronger version: no outgoing-overlap or contiguous-layer assumption is needed

The above convenient assumption can be removed entirely. Let each candidate forward predecessor i have permitted endpoints [L(i),R(i)] with both integer sequences nondecreasing and L(i)>i. The interval may be empty, anywhere. The crossing exchange remains legal exactly as proved above for any two existing edges. This alone implies the necessary feasible-hop structure.

**Contiguity at one terminal.** Suppose a reachable i>0 admits an h-edge path Q and a k-edge path P from 0, with k>=h+2. Put d=k−h−1>=1 and align p_{d+r} with q_r for r=0,...,h. Initially p_d>0=q_0, finally p_{k−1}<i=q_h. Choose a crossing step and exchange its two heads and remaining tails as in Section 2. Legality follows from both monotone bounds (the same nested-edge argument), and the new path lengths are d+h=k−1 and k−d=h+1, both to i. Thus h+1 is feasible whenever h and some k>=h+2 are feasible. Induction fills every count between the minimum a_i and maximum b_i. Source i=0 has exactly count zero. This proof uses only legality, not weights.

**Ordered feasible endpoints.** For reachable 0<i<j, if a_i>a_j, take a_i and a_j edge paths to i and j. The remaining-edge alignment of Section 2 swaps their lengths, gives an a_j-edge path to i, and contradicts minimality. If b_i>b_j take b_i and b_j edge paths and similarly get a b_i-edge path to j, a contradiction. Therefore a_i<=a_j and b_i<=b_j for reachable i<j, including source trivially.

**Compute the bounds.** Sweep destinations j in increasing order. Activate each already computed reachable i at j=L(i) and remove it after j=R(i), clipped to [0,N−1]; skip empty intervals. All events can be bucketed by integer endpoint. A min heap on a_i and a max heap on b_i with lazy expiration, or ordinary balanced multisets, give the smallest and largest among currently legal reachable predecessors. If no predecessor exists, j is unreachable. Otherwise a_j=1+minimum a_i and b_j=1+maximum b_i. This is the exact minimum/maximum path length recurrence, O(N log N) including all events. The combinatorial argument has now proved the entire interval is feasible even if exact-hop reachable endpoint sets themselves have holes. No need to compute layers or require adjacent outgoing intervals overlap/touch. One may compute these bounds before the score sweep or simultaneously.

Consequently the extended profiles, envelope sweep, and time/space/query bounds in Section 10 apply to **every** nondecreasing-interval forward legality predicate L(i)<=j<=R(i), including empty outgoing intervals in arbitrary positions and varying min/max jump lengths. Only the global weight function's finite anti-Monge condensed representation and the monotonicity of both legal bounds are needed; no extra reachability assumption. This paragraph supersedes the more restrictive sufficient scope in the first part of Section 10.



## 11. A genuinely online append-only version without a known weight bound

The large finite penalty P is convenient but unnecessary. Replace each scalar stored score by a lexicographically ordered pair of an integer and a real. Addition/subtraction is componentwise; adding an edge offset A(i,j) means adding pair (0,A(i,j)). For the genuine feasible interval [a_i,b_i] define

    f_i(h)=(0,D_i(h))                               if a_i<=h<=b_i,
    f_i(h)=(−(a_i−h),D_i(a_i))                     if h<a_i,
    f_i(h)=(−(h−b_i),D_i(b_i))                     if h>b_i.

Every genuine score strictly wins against every artificial score, under every real scalar offset. When i<j, both feasible bounds are nondecreasing. The one-step differences of the integer leading coordinate of f_j−f_i are always nonnegative, by the same leading-slope ordering (+1,0,−1) from Section 10. Where that difference does not change, either both profiles are on the same synthetic side (both real anchors constant), or both are genuine (the hop-crossing lemma gives nondecreasing real difference). Thus the full pair difference in lexicographic order is nondecreasing. All single-crossing envelope arguments extend literally.

There is no need for a fixed common stored coordinate horizon. Each profile stores its score rope from 0 through b_i inclusive; subsequent entries are implicit with integer step −1 and constant real anchor. For an envelope over a nonempty active set S, put B=max_{i in S}b_i. At h=B, the winner must have b_i=B and is genuine; at h>B, precisely those same maximum-b_i candidates have maximal integer leading coordinate −(h−B), and their real anchors plus offsets are unchanged. Hence its winner is identical to the winner at B for every h>B. Such an envelope also stores only coordinates 0,...,B and one implicit tail with integer slope −1. Its companion winner rope has a constant implicit tail. The synthetic prefix below a_i can be stored as one arithmetic-run leaf with leading step +1 and fixed real anchor.

To merge envelopes of differing lengths, let B be the larger stored last coordinate. Extend the shorter rope(s) to B by concatenating one arithmetic tail run (and one constant winner run); immutable cost O(log N). Binary search for the crossing on 0,...,B. There can be no new crossing after B because both envelopes then have the same leading slope −1 and constant real anchor. Perform the same prefix/suffix splice. Integer arithmetic on hop-coordinate offsets is exact with ordinary word operations, and only real addition, subtraction and comparison are needed on the secondary score. No magnitude bound, numeric precision parameter, or future N is required.

For the complete forward DAG, at stage j when destination j arrives, the old currently active predecessors are 0,...,j−2 from column j−1. Input consists of A(0,j), the adjacent edge A(j−1,j), and that new column's valid nonzero densities d(a,j−1) for a+1<j−1. Advance old offsets by the first-row change plus the sparse suffix additions, exactly as in Section 5. Then append the newly available predecessor j−1, using its saved f_{j−1} and the supplied adjacent weight. The true H_j is now ready; create f_j by taking the genuine scores H_j(0),...,H_j(j−1), shifting them one coordinate, and adding its synthetic first singleton. Save score and winner ropes. For j=1 this is just activation of source f_0 with its adjacent edge. The process never needs the below-diagonal matrix or future columns.

Use an ordinary mutable AVL outer search tree on predecessor indices instead of a fixed-length segment tree, augmented with immutable subtree-envelope roots and scalar lazy tags. Appending the largest index, arbitrary suffix addition, or activating/deactivating a given existing index touches O(log(current N)) path/canonical nodes. Push pending offsets to existing children before rotations, and recompute the O(log N) affected envelopes, including rotated-node summaries. This preserves all stated operation costs with height O(log N). The winner ropes saved at old destinations do not change.

Therefore with streamed sparse columns, one new destination and all its exact-hop scores can be appended in worst-case

    O((1+number of new nonzero densities) log³(2+current N))

time and O((1+new densities)log² N) new immutable space. Value O(log N), winner reporting O(h log N), and all old queries remain valid. This is a worst-case per-append bound for the complete forward DAG; there is no rebuilding or fixed universe promise.

For monotone staircase legality, retain the earlier feasible interval and activation/deactivation method; one can maintain all already born row offsets (including currently inactive rows) under the same uniform/suffix adds, using a second augmented tree storing point values/tags. A new row is initialized by its supplied adjacent weight A(i,i+1); later activations then obtain its current column offset by a point lookup. Each legal activation/deactivation event costs O(log³ N); many events may occur at one destination, but there are only O(N) total. If the future L(i),R(i) are supplied when i becomes known, their endpoint events can be queued by ordered maps. The total setup remains O((N+κ)log³ N), and per-append cost includes the number of actual activation/deactivation events. Unlike the complete-forward case it is not claimed O((1+new densities)log³ N) worst-case without this event term. The reachability min/max heaps supply contiguous ordered genuine hop bounds, so the symbolic pair extension works unchanged. This variant is also online in the numeric weights.

This lexicographic extension is optional for the static theorem but offers the cleanest proof when arithmetic model/weights may vary over time.



## 12. FPT extension to signed near-Monge cores and negative interval weights

Suppose a finite forward weight matrix is specified in full condensed form, but some mixed differences are negative. Let q count negative cells d(a,b)=−c<0 with a+1<b (the genuinely relevant nontrivial forward-rectangle violations). Other negative cells a+1>=b may be arbitrarily numerous. We obtain a deterministic exact all-hop/all-destination oracle in

    O(2^q (N+κ) log³ N) preprocessing time,
    O(2^q (N+κ) log² N) space,
    O(2^q log N) value query,
    O(2^q log N + h log N) optimal h-edge witness time.

Here κ is the total signed core count. More precisely replace 2^q by B=product_b(r_b+1), where r_b is the number of distinct negative nontrivial density row positions in column b. The same monotone-interval forward legality predicate as Section 10 can be imposed.

To prove this, write A=A_plus−sum c·I(i>a)·I(j>b), where A_plus has the same first row/column but every negative density replaced by zero. This is just the condensed identity for a matrix entry. On forward edges i<j, when a+1>=b and i>a, necessarily j>b. Hence those nontriviality-excluded negative cells contribute ordinary row offsets −c·I(i>a), which can all be absorbed into A_plus without affecting anti-Monge structure.

Consider one remaining negative cell (a,b), a+1<b, c>0. Its negative term is on the rectangle i>a and j>b. There are two path-class representations.

**Case 0:** delete all vertices a+1,...,b, and subtract c as a row offset from every i>b. On any retained forward edge, if i>a then i>b (the gap was deleted), and j>i>b; conversely if i>b then the rectangle condition holds. Thus the row offset exactly equals the original negative term on all retained edges.

**Case 1:** forbid all edges from i<=a to j>b, and subtract c as a column offset from every j>b. On any legal edge with j>b, its predecessor satisfies i>a, so the rectangular negative term equals the column offset. This forbidden crossing predicate simply caps the upper legal endpoint at b on the prefix i<=a; the function R_defect(i)=b there and +infinity afterwards is nondecreasing. Taking the minimum with an existing nondecreasing upper bound preserves monotonicity. Lower bounds are unchanged.

Every original path from 0 belongs to at least one of these classes: if it ends at t<=b, choose case1, since it cannot use a forbidden crossing. If it ends at t>b, examine its unique edge i->j crossing b (i<=b<j). If i<=a, the increasing path never visits a+1,...,b (all such vertices would have to precede that crossing's tail or follow its head), and case0 applies. If i>a, case1 applies because no other edge can cross b. The class restrictions do not change scores of any surviving path, regardless of its length.

Take one choice for every negative cell. In this branch delete the union of the case0 gaps, impose all case1 upper caps, and combine all prescribed row/column offsets. On every surviving legal edge the resulting anti-Monge weight equals the original, since the per-cell identities add exactly. The original source 0 is never deleted. The remaining vertices retain their order; map original legal lower/upper bounds to the first/last retained rank in the permitted range. These mapped bounds are nondecreasing, even when a range is empty, and edges stay forward. A path survives iff all its edges satisfy these restrictions and all its vertices are retained.

The condensed representation of the retained A_plus submatrix has at most its original number of positive core entries: each new mixed difference is the sum of original differences in the disjoint rectangle between consecutive retained row/column coordinates. Every original positive density inside the retained span goes into exactly one such bucket. The new first row/column is obtained from the old first row/column (source 0 survives); add all branch row/column offsets to the boundaries. Contributions of densities outside the retained span do not appear. Compression and bucketing take O(N+κ) time per branch by indexing the consecutive-rank gaps, with integer sorting or accumulated maps. All branch weights are now anti-Monge and legality is monotone staircase, so the preceding theorem builds an oracle. Deleted endpoints are infeasible within that branch. For every original target and hop count, maximize the branch answers: every original path belongs to some branch by the per-cell choices, and every survivor is a real original path of equal score. Take the winning branch's witness. This proves exactness and bounds.

**Shared-column improvement.** Fix a negative column b and sort its negative row thresholds a_1<...<a_r. If a path crosses b with predecessor i, the set of case1 thresholds a_l<i is a prefix of that list. If no crossing occurs because its terminal is <=b, all case1 choices are valid. Therefore enumerate only the r+1 choices of a prefix of case1 and suffix of case0 for this column. Every original path is still covered. All case1 caps and case0 deletions are processed exactly as above. Independent columns give B=product_b(r_b+1)<=2^q branches. This is especially useful when a few right endpoints carry many negative intervals.

**Application.** In the weighted discrete interval stabbing reduction of Section 7, an interval [l,r] with negative weight w produces a negative density at (l−1,r). Singleton negative intervals can simply be absorbed into signed point rewards (equivalently their density is in the excluded a+1=b class). Thus the all-cardinalities stabbing problem with q negative nonsingleton intervals, arbitrarily many positive intervals, and arbitrary signed point rewards has the above FPT near-linear preprocessing. Real unrestricted candidates can be reduced to discrete sign-pattern cells: unlike purely positive intervals, restricting only to left endpoints is not sufficient for negative intervals. One may use all distinct interval endpoints and one representative in each open gap between consecutive endpoints, plus outside gaps if needed, yielding O(m) candidate types; this preserves all membership patterns. If selecting at most k points with no location-dependent reward, duplicates in one type never help, so one representative suffices. For exact k with arbitrary real locations and signed intervals, unused points can be placed outside all intervals, so it is equivalent to at-most-k in the usual unbounded domain. For a genuinely discrete candidate universe with signed point rewards, exact k is directly covered by the stated reduction. No concavity is asserted in the signed case; indeed Brank–Hočevar exhibit its failure. The oracle obtains every optimum despite that failure, at a cost exponential only in the number of negative nonsingleton intervals (or improved shared-right-endpoint branch count).

This is a parameterized extension, not an unconditional near-linear all-hop oracle for arbitrary signed dense or sparse Monge violations.



## 13. Proper interval MWIS: every cardinality, and a hard boundary for general intervals

An additional concrete graph application simplifies the setup by one logarithm. Let weighted intervals I_1,...,I_n form a proper representation (no strict containment, identical intervals may be tie-ordered consistently). Sort them so both left and right endpoints are nondecreasing. For closed intervals, an earlier interval i is disjoint from later j exactly if right_i<left_j; for a half-open scheduling convention use the corresponding non-strict condition. Thus i->j is legal for j>=L(i), where L(i)>i is the first compatible later index and L is nondecreasing. Add a dummy source 0 compatible with all, and put forward edge weight A(i,j)=w_j, the possibly signed real vertex weight of interval j. This is a separable anti-Monge matrix with zero nontrivial core. A path of h edges from 0 ending at j is exactly an independent set of h intervals whose last interval is j, with its exact total weight. Use the ordered hop profiles, feasible intervals, and symbolic extension established above.

At destination j, the legal active predecessors form an expanding prefix, omitting unreachable leaves. Since L(i) is nondecreasing, newly activated profiles arrive in increasing original index order. Because A(i,j) depends only on the destination, there are no sparse suffix updates or relative offset changes at all. Maintain just one persistent score/winner envelope of the active prefix, adding each new profile by a single ordered one-crossing splice. Query its genuine slice shifted by one and add the new vertex weight to construct f_j as before. Separately maintain another envelope of every profile from indices 0,...,j (including source for empty set), also by one ordered splice per arriving vertex; save these roots. The latter answers the maximum-weight independent set of exactly h intervals in the prefix 1,...,j, rather than forcing j itself. Its winner rope identifies the last interval of an optimal set, after which the earlier predecessor ropes recover the remaining intervals.

There are O(n) splices total, each O(log² n) time, O(log n) copied rope nodes, with no outer tree. Hence sorting plus deterministic O(n log²(2+n)) preprocessing, O(n log(2+n)) stored words, O(log n) exact-cardinality or cardinality-range weight query for every prefix or last-interval condition, and O(h log n) reporting of an optimal h-set. In particular the whole optimum-vs-cardinality curve of the full proper interval graph is explicit in O(n) time after the build. This is also append-online under a valid common endpoint order (activation-event cost charged once per interval). Unrestricted weighted MWIS itself is classically linear in a sorted interval representation; the extra object here is the full all-cardinality family, with prefix queries.

A parameterized corollary for a supplied deletion set X of size p whose removal leaves a proper interval representation: enumerate every independent S subset of X, forbid X\S, and delete core intervals that meet S. The remaining intervals are still proper. Use the preceding oracle and add w(S) at cardinality h−|S|. Maximizing over the 2^p branches gives exact all-cardinality weighted MWIS of the original interval graph in O(2^p n log² n) setup plus O(2^p log n) value queries. This is conditional on the supplied proper core/deletion set; no recognition or finding-small-X algorithm is asserted.

### Max-plus convolution reduction for general intervals

The proper-interval condition is a meaningful frontier: computing all exact-cardinality MWIS values in arbitrary interval graphs would solve general max-plus convolution with linear-size input reduction, even for two simple split-interval components and positive weights.

Given arbitrary arrays a_0,...,a_m and b_0,...,b_m, let W>=1 bound their absolute values, L=2W+1, and choose C>(2m+2)L+4W. For array a create m pairwise disjoint base intervals B_l=[3l,3l+1], 1<=l<=m, each weight zero. For j=0,...,m create a special interval

    S_j=[3j+2, 3m+3],   weight C+a_j−Lj.

All specials contain the common right endpoint 3m+3 and are mutually conflicting. Special S_j is disjoint from exactly B_1,...,B_j (at j=m it is disjoint from every base), and meets every later base. Their weights are strictly positive and strictly decreasing with j because L>2W.

For any cardinality 1<=k<=m+1, an independent set can choose at most one special. If it uses S_j, it must have j>=k−1 to fill its remaining k−1 positions by base intervals. The best such special is therefore exactly S_{k−1}, and its positive weight beats any base-only set. Hence the graph's exact-cardinality optimum is

    F_a(0)=0,
    F_a(k)=C+a_{k−1}−L(k−1),    1<=k<=m+1.

Make the analogous b-gadget, translated far enough along the line to be disjoint from the a-gadget. The union is represented by 4m+2 intervals. For every total K=2,...,2m+2, a feasible choice using nonempty sets from both gadgets exists; its total is at least 2C−2W−2mL. A choice with one gadget empty has weight at most C+W, strictly smaller by our choice of C. Hence its exact-cardinality optimum F(K) satisfies

    F(K)−2C+L(K−2)
       = max_{i+j=K−2, 0<=i,j<=m} (a_i+b_j).

Thus one all-cardinality computation yields all 2m+1 max-plus convolution entries. The reduction takes O(m) operations; if a,b are polynomially bounded integers, L,C also have O(log m) bits. To make all vertex weights strictly positive without changing the reduction, add the same positive constant to every vertex, and subtract its product with K from the queried result. To make the at-most-cardinality version equally hard, choose a larger shift B=2C+2W+1. Before the shift all achievable exact-cardinality optima lie in [0,2C+2W], so after the shift the optimum is strictly increasing with cardinality until the maximum possible one. Thus at-most-K and exact-K agree, and the same decoding applies. If connected input is desired, add a single long universal interval meeting both components with weight zero (or the same shift); at K>=2 it cannot be selected, so all decoded values are unchanged.

This proves an explicit linear-size reduction, not an unconditional quadratic lower bound. Max-plus convolution is equivalent to min-plus convolution by negation. Under the standard MinConv conjecture (Cygan, Mucha, Węgrzycki, Włodarczyk, ICALP 2017, https://arxiv.org/abs/1702.07669), there is no O(n^{2−epsilon}) algorithm that outputs every exact-cardinality MWIS value in general interval graphs, nor an oracle whose setup plus n such queries is truly subquadratic. The lower does not rule out fast *one specified* cardinality algorithms; the reduction explicitly needs all K. The proper-interval theorem is unaffected: the special intervals strictly contain one another and an arbitrary number of bases, so its gadgets are necessarily outside the promised proper representation.

The related-work search located standard linear uncardinalized MWIS on interval graphs (e.g. McConnell et al., Certifying Algorithms, Comput. Sci. Rev. 2011), and the classical cardinality-constrained Monge DAG literature cited earlier. It did not locate the same all-cardinality/prefix proper-interval oracle or this explicit all-cardinality interval-graph convolution reduction; broader novelty checking remains appropriate. Do not conflate the cardinality constraint here with the separately named distance-k-independent-set or k-colorable-subgraph problems.



### Signed interval stabbing: conditional hard boundary even with two negative right endpoints

A related linear-size MaxConv reduction directly concerns the signed interval-stabbing extension, and shows why a parameter only counting distinct negative columns cannot give near-linear dependence on input size.

Use the same arbitrary arrays a_0,...,a_m and b_0,...,b_m, W,L,C as in the MWIS reduction. For array a use candidate positions 1,...,m+1. For each j add the suffix interval [j,m+1]. Define R_i=C+a_{i−1}−L(i−1), i=1,...,m+1, and assign the first interval weight R_1, each subsequent interval weight R_j−R_{j−1}. The first weight is positive, all later weights negative, and all negative intervals share the very same right endpoint. For a nonempty selected subset of these positions, with maximum position i, the hit intervals are exactly the prefixes of this list with j<=i. Their total weight telescopes to R_i. Among sets of k distinct candidate points the feasible maxima are i>=k, and R_i decreases strictly, so optimum is R_k. The empty set has value zero.

Place the b-gadget on a disjoint translated region, with its own common right endpoint. For exact K distinct candidate points, 2<=K<=2m+2, the same sufficiently large C argument forces a nonempty choice in both regions. Thus the combined signed-stabbing optimum at cardinality K is

    F(K)=2C−L(K−2)+max_{i+j=K−2}(a_i+b_j).

This already reduces MaxConv to exact all-cardinality signed stabbing on an explicit candidate universe. Unlike the proper MWIS lower, it uses no graph representation.

It also applies to ordinary at-most-K stabbing with unrestricted real positions. In the constructed union, place a positive singleton interval of reward B at every integer candidate position, where B is strictly larger than the sum of absolute weights of all original suffix intervals in both regions. (It is polynomially bounded for polynomially bounded integer arrays.) For any choice with fewer than K points, select another unused candidate: its singleton reward B exceeds every possible loss from changing coverage of original intervals. If a K-point choice contains a noncandidate location, replace that location by any unused integer candidate, gaining B and losing at most the same absolute-sum bound. There is always an unused candidate for K<=2m+2. Therefore every optimum is realized by K distinct integer candidate locations, and the shift in its score is exactly BK. Subtract BK and the displayed baseline to recover MaxConv. The singleton rewards introduce no new negative right endpoints, so there are only TWO distinct right endpoints of negative-weight intervals in this reduction.

Consequently, under the MinConv conjecture, solving all cardinalities of arbitrary signed weighted interval stabbing in truly subquadratic time is hard already under this two-negative-column restriction, including the standard at-most-cardinality version on the real line. Our signed-density FPT factor product_b(r_b+1) therefore cannot generally be replaced by f(number of negative columns) times near-linear input size (if setup plus all queries is included). The same obstruction holds for the all-hop oracle on signed condensed forward weights, through the interval-stabbing equivalence of Section 7. This does not contradict the positive-weight oracle or claim an unconditional lower bound.



## 14. Arbitrary source and destination under bounded cross-density width

The fixed-source theorem can be lifted to a parameterized all-pairs exact-hop oracle. Here the original forward DAG is complete (no extra staircase legality). Build a balanced binary decomposition of index intervals [l,r], splitting into consecutive nonempty L=[l,m], R=[m+1,r]. Define rho as the maximum number of nonzero mixed differences *inside the cross submatrix A[L,R]* over all these balanced cuts, namely cells with l<=a<m and m+1<=b<r. The ordinary first-row/column and triangular condensed representations are as above.

**Theorem.** Given a finite anti-Monge forward weight array with N vertices, κ supplied nonzero densities, and the balanced cross-core width rho, there is a deterministic oracle for every source s, destination t>s, and exact number k of forward edges, with

    setup O((rho+1)(N+κ) log^4 N),
    space O((rho+1)(N+κ) log^3 N),
    value query O((rho+1) log² N),
    explicit optimal k-edge witness O((rho+1)log² N + k log N).

Set s=t,k=0 score0 and reject infeasible lengths outside 1<=k<=t−s. If rho and κ/N are polylogarithmic, this is near-linear preprocessing/space and polylog query for all triples (s,t,k), rather than the fixed-source case. The width parameter refers to the supplied density representation, not the number of actual graph arcs (which is quadratic). General rho can be linear or larger, so do not claim an unparameterized near-linear arbitrary-source oracle.

### Cross rectangle is separable by groups

At a balanced cut, partition L into maximal consecutive row groups such that no cross-submatrix nonzero density has its row boundary inside any group. Equivalently split just after every a which occurs in some cross-core cell. Similarly partition R by column boundaries b of cross densities. There are at most rho+1 groups of either kind. Rows in the same group differ across the entire cross submatrix by a constant (telescoping zero mixed difference between them); the same holds for columns in a group.

Put j0=m+1=min R and i0=m=max L. For each group g of left indices choose any i_g within it, and for each group h of right indices choose any j_h. Define

    C(g,h)=A(i_g,j_h)−A(i_g,j0)−A(i0,j_h).

Then for all i in g and j in h,

    A(i,j)=A(i,j0)+A(i0,j)+C(g,h).              (3)

Indeed changing i within g leaves A(i,j)−A(i,j0) unchanged; changing j within h leaves A(i_g,j)−A(i0,j) unchanged. The matrix C in group order is anti-Monge, since it is a submatrix of A minus separable row and column terms.

For analysis also define the residual on all cross pairs

    C(i,j)=A(i,j)−A(i,j0)−A(i0,j).

It is nondecreasing in i, because j>=j0 and A is anti-Monge; it is nonincreasing in j, because i<=i0 and A is anti-Monge. It agrees with the group constant in (3). These extra one-sided monotonicities are important for the hop allocation proof.

### Left and right virtual endpoint oracles

For row group g=[a_g,b_g], retain original left vertices l,...,b_g and one virtual sink of index j0 (a copy of the actual first right vertex). Use their original forward edge weights, and allow an edge into that sink only from an index i in g; intra-left forward edges unrestricted. An exact-hop path from s within this trimmed left domain to the sink has optimum L_g(s,p), which includes the virtual edge weight A(i,j0). A source s>b_g has no such path. Reverse the retained vertex order and transpose the weights: this is anti-Monge again (transpose and reversal of both axes preserve its sign). The virtual sink becomes a new source, permitted to jump initially to the first |g| real vertices in the reversed domain; all other forward edges are complete. Thus the reversed legality satisfies the monotone interval condition (source upper bound |g|, other upper bounds full last index; standard forward lower bounds). Use Sections 1–11 to build one all-hop oracle from that source, answering L_g(s,p) for every original s and p.

For col group h=[a_h,b_h], use virtual source i0 and real right vertices a_h,...,r. Permit the first jump only to group h (again a prefix of these retained right vertices), then all forward edges. Use original weights, so R_h(t,q), from virtual source to t in q edges, includes A(i0,j). This is another monotone-staircase fixed-source all-hop oracle with anti-Monge weights. A destination t<a_h has no such path.

For arbitrary original s<t choose their lowest balanced node whose children separate them (unique). Every s->t path lies inside that parent interval and has one crossing edge i->j, with i in L and j in R. Replacing the crossing by separate virtual edges i->j0 and i0->j gives two partial paths of lengths p and q with p+q=k+1, original total length k. Equation (3) gives original total score exactly their sum plus C(g,h). Conversely any feasible virtual paths at those lengths concatenate after removing the virtual vertices, using the real crossing i->j, which always exists in this complete-forward problem. Therefore with fixed total k and candidate p, q=k+1−p,

    Q(p)=max_{g,h} [ L_g(s,p)+C(g,h)+R_h(t,q) ],        (4)

where infeasible terms are omitted. The answer is max_p Q(p). The feasible p interval is

    max(1, k+1−(t−m)) <= p <= min(k, m−s+1).

Every integer in this interval is feasible by choosing suitable distinct forward vertices on each side; it is nonempty for 1<=k<=t−s. The virtual group representation does not remove any such real path.

### Concavity of Q(p) (the key allocation lemma)

Although a maximum of arbitrary concave functions need not be concave, Q has a special path-exchange proof. Fix p1<p2−1 in the feasible interval. Choose optimal real paths X,Y for allocations p1,p2, respectively. Their virtual right lengths are q1=k+1−p1, q2=k+1−p2, so q1>=q2+2. Denote actual cross endpoints by (i_X,j_X),(i_Y,j_Y).

Consider the two virtual left paths with common real start s and virtual end j0. Let P be Y's longer p2-edge one and Qshort X's p1-edge one. Align them with offset d=p2−p1−1>=1, comparing P[d+r] to Qshort[r] for r=0,...,p1. Initially P[d]>s; finally P[p2−1]=i_Y<j0. Select a step r where the order reverses from >= to <= and swap the two heads and tails, as in the hop interpolation proof. The new left paths have lengths p2−1 and p1+1, and their combined virtual-edge score is at least the old combined score by anti-Monge. The p1+1 path uses P's remaining tail, and its last real vertex is i_Y (its first tail vertex lies no later than P[p2−1], so that last real vertex remains). The p2−1 path uses the shorter path's tail:
* if this tail contains a real vertex, its last real vertex is i_X;
* if the exchanged shorter edge was its final edge into j0, the new last real vertex is P[p2−2]>=Qshort[p1−1]=i_X, by the crossing row order.
Thus call its exit i'_X>=i_X in both cases, while the p1+1 exit is unchanged i_Y. These virtual paths need not stay in their original group restrictions after the swap, but each is valid in the original full left domain with a virtual edge to j0; the newly attained exit simply determines its group. The group partition covers every such exit.

Perform the symmetric operation on the **reversed** virtual right paths, with common real start t and virtual end i0 in reversed order. The longer q1 path is X's, the shorter q2 is Y's, and align with offset q1−q2−1. Exactly the preceding argument in reversed coordinates gives new right lengths q1−1 and q2+1, no smaller combined virtual score, with the q2+1 path's original entry unchanged j_X and the q1−1 path's original entry j'_Y<=j_Y. Again grouping is applied after the exchange, so the original source-group restrictions are not a hindrance.

Combine left p1+1 to i_Y with right q1−1 entering j'_Y, via their actual crossing. Combine left p2−1 to i'_X with right q2+1 entering j_X. Both are valid real k-edge paths. Their combined virtual scores did not decrease, and their residual corrections compare as

    C(i_Y,j'_Y) >= C(i_Y,j_Y),
    C(i'_X,j_X) >= C(i_X,j_X),

by the two residual monotonicities after (3). Thus their real combined score is at least Q(p1)+Q(p2). Since each new path has the respective allocation, the optimum satisfies

    Q(p1+1)+Q(p2−1) >= Q(p1)+Q(p2).

In particular consecutive second differences are nonpositive. This proves discrete concavity of Q on its entire feasible integer interval, with no hidden assumption about which groups maximize (4). It is the same virtual-edge crossing argument that proves concavity of one fixed-terminal exact-hop profile, but now doing both sides and using the residual monotonicities to repair the real crossing costs.

### Query and construction bounds

For a fixed p, compute all feasible left row-group scores L_g(s,p) and right col-group scores R_h(t,q) by O((rho+1)log N) scalar profile queries. Discard infeasible rows/columns; the remaining submatrix of C is anti-Monge. Add these scalar group scores to rows/columns and find its maximum, with a witnessing pair, by SMAWK in O(rho+1) evaluations, or ordinary monotone divide-and-conquer row-max search in O((rho+1)log(rho+2)). The latter suffices here because group counts <=N. With O(1) stored C entries this is O((rho+1)log N) time total. Binary search the first nonpositive adjacent gain of the concave Q(p): O(log N) fixed-p evaluations, yielding O((rho+1)log² N) value time. Ties can use any maximizing allocation, for example the first one found. For a witness retrieve that group's two exact-hop witnesses, drop virtual endpoints, and join the real crossing edge. This costs O(k log N) extra, since p+q=k+1.

To build each parent node's data, first extract its contiguous principal submatrix in condensed form. Its internal densities are directly bucketed from the global sorted record list, and first row/column values can be computed by an ordinary exact 2D prefix-sum core oracle in O(log² N) per boundary value (or offline Fenwick dominance). Across balanced nodes each vertex/density belongs to at most O(log N) such parent squares. For a group-specific oracle, its vertex list is a submatrix of the parent with at most one extra virtual representative already from that parent. Compress the retained index list and sum original positive density records into rectangles between consecutive retained ranks; each density contributes to at most one rectangle, and boundary values can be extracted from the parent first row/column and density prefix sums. Thus each has size O(parent vertex count + parent core count), regardless of how many omitted indices there are. For reversed-left orientation, transpose and reverse both coordinates; the new first row/column come from the original last column/row, obtainable by a linear prefix sweep of density row/column sums (and any needed boundary query). This is within the group's preprocessing budget. All nonzero densities stay nonnegative.

At most 2(rho+1) group-specific all-hop oracles are built at each parent. Their total setup is O((rho+1)(N+κ)log^4 N), storage O((rho+1)(N+κ)log^3 N), summing the single extra balanced-decomposition depth. Precompute the C(g,h) table from representative entry queries. Its size per parent is at most (rho+1) times the parent vertex count since each group count is at most that side's number of vertices. Its total time/space, including O(log² N) representative value accesses if needed, are within the same bounds. The balanced node separating endpoints can be found in O(log N) by the ordinary decomposition search.

This is a distinct extension of the fixed-source oracle to arbitrary exact-hop intervals. It uses no guide machinery, no precision parameter, and only the complete-forward anti-Monge weight function. It is not claimed for the full staircase legality variant: concatenating shifted virtual endpoints in the concavity argument could violate additional crossing-edge bounds. Extending that case would require separate proof. Nor does it assert efficient arbitrary-range signed interval stabbing with all partially intersecting input intervals; the direct interval-cost relation here concerns genuine forward path entries with arbitrary endpoints.



## 15. Abstract explicit-edge theorem: ordered nested-edge exchange DAGs

The essential combinatorial property is weaker than a complete Monge matrix or a staircase of permitted edges. This gives a simpler standalone algorithm for explicit sparse graphs.

Let G be a weighted DAG on ordered vertices 0,...,N−1, every arc directed forward. Assume the following **nested-edge exchange condition**: whenever two arcs u->v and x->y exist with strict nesting u<x<y<v, the swapped arcs u->y and x->v exist, and

    w(u,y)+w(x,v) >= w(u,v)+w(x,y).           (E)

For a minimum-weight problem reverse the inequality. If starting vertices or ending vertices coincide, the swapped arcs are the same arcs and equality is automatic; strict nesting is the only required case. The promise is on this given topological order and the supplied weights. We do not claim to recognize a suitable order or verify the promise within the oracle preprocessing. A graph with no strictly nested pair in its given order satisfies (E) vacuously, and an anti-Monge weight array restricted to a monotone-interval staircase satisfies it by Section 10.

**Theorem.** For an explicitly given graph satisfying (E), with N vertices and M arcs, construct all exact-hop optimum scores from source 0 in deterministic O((N+M)log² N) preprocessing time and O((N+M)log N) space, O(log N) value or arbitrary hop-range query, and O(h log N) optimal h-edge path reporting. Negative real edge weights are allowed. This requires no full matrix or condensed mixed-difference representation. Incoming arcs may be sorted by predecessor using integer counting/grouping (or ordinary sorting within the claimed time). Parallel arcs, if present, may be replaced by their maximum weight per endpoint pair; assume the resulting simple graph satisfies (E).

Proof: every path crossing used in Sections 2 and 10 occurs at arcs of the form p->p' and q->q' with q<=p<p'<=q'. If both outer inequalities are strict, these are precisely nested arcs (q->q' contains p->p'), so (E) provides the valid no-worse head swap. If either inequality is equality, the arcs after swapping are simply the originals, and head swapping exchanges tails legally at a common endpoint. Thus all three earlier elementary crossing arguments apply verbatim without any monotone-neighborhood assumption:

1. For terminals i<j and common feasible h<k, align a k-edge path to i and an h-edge path to j by remaining edge count; swap at the reversal from later first path to earlier first path. It proves D_i(h)+D_j(k)>=D_i(k)+D_j(h).
2. For one terminal i with feasible h<k−1, align k-edge and h-edge paths with offset k−h−1. Swap at the reversal to create lengths h+1 and k−1, proving its feasible counts form a contiguous interval [a_i,b_i].
3. For reachable i<j, the same remaining-edge exchange contradicts an earlier terminal having strictly larger minimum or maximum feasible count. Thus a_i<=a_j and b_i<=b_j.

The feasible extrema can be computed explicitly in one topological pass over arcs: a_j=1+minimum a_i and b_j=1+maximum b_i over reachable predecessors, with source extrema zero and unreachable vertices skipped. This is O(N+M), independent of weights.

Use the symbolic lexicographic score extension of Section 11 on each feasible count interval. The three properties establish nondecreasing profile differences for all reachable ordered vertices, including artificial prefixes/tails. Every genuine predecessor score strictly dominates artificial ones. At destination j, take its list of reachable incoming neighbors i in increasing order. Merge their score profiles f_i+(0,w(i,j)) sequentially into one ordered envelope H_j. Each merge between accumulated smaller-index sites and the next larger-index site has a single crossing, so costs O(log² N) and O(log N) copied rope nodes, along with the companion winner rope. There is no outer tree or suffix-add step for explicitly listed arcs. Empty predecessor list means unreachable; otherwise every coordinate h−1 with a_j<=h<=b_j has a genuine predecessor and H_j(h−1) equals D_j(h). Slice precisely this genuine subrope, shift by one coordinate, add its synthetic prefix, and keep the implicit synthetic tail. Save the score and winner roots.

Every incoming arc is processed once in O(log² N) time and O(log N) fresh space. The O(N) profile constructions fit the bound. A prefix maximum aggregate gives hop-range queries as before, and each saved winner rope gives the exact chosen predecessor in O(log N). Recurse h times to report a path. This proves the theorem. For online arrivals in the given order with all incoming weighted arcs provided and (E) maintained, per appended vertex the same bound is O((1+indegree)log² N) time and O((1+indegree)log N) new storage.

The condensed sparse-density theorem is still necessary for the dense-but-compressed case: explicitly enumerating the arcs of an N×N Monge matrix would already cost Θ(N²). The above theorem isolates the combinatorial reason the hop profiles are ordered and expands the usable graph model when only a small explicit arc set is provided.



### Linear verification of the nested-edge promise in a supplied order

The preprocessing need not blindly trust condition (E) when arcs are explicit. It can verify it in O(N+M) time after sorting each outgoing row by destination; we still do not find a suitable order.

Ignore rows with no outgoing arc. Let S_u be a nonempty row's set of successors, with minimum ell_u and maximum r_u. For two nonempty rows u<x, the unweighted head-swap closure in (E) is equivalent to:

* ell_u<=ell_x and r_u<=r_x;
* their membership lists agree on the common interval [ell_x,r_u] if it is nonempty.

Necessity of the first condition: if ell_x<ell_u, the arcs u->ell_u and x->ell_x are strictly nested and the swapped arc u->ell_x is missing; if r_u>r_x, the arcs u->r_u and x->r_x similarly require a missing x->r_u. Both contradictions use x<its successor, so are strict forward nesting. Necessity of the second condition: any y in S_x within [ell_x,r_u) forms a nested pair with u->r_u and therefore also belongs to S_u; if y=r_u it belongs already. Conversely any v in S_u inside (ell_x,r_u] forms a nested pair with x->ell_x and belongs to S_x; equality at ell_x is automatic. This establishes equality of the overlap lists. Sufficiency is immediate: any strictly nested successors y<v lie in this overlap and therefore belong to both rows.

It suffices to check these conditions on consecutive **nonempty** rows. Their min/max monotonicity propagates to every row pair. Given nonadjacent rows u<x, every integer column j in [ell_x,r_u] lies in each intermediate nonempty row's successor interval, by the ordered endpoints. Equality of membership across each adjacent overlap thus propagates to the two far rows. This proves all unweighted closure conditions.

On an adjacent nonempty pair u<x whose common list is S, the weighted exchange condition is precisely that

    w(x,j)−w(u,j)

is a nondecreasing sequence over common successor columns j in increasing order. Check only consecutive common columns. For a nonadjacent pair of rows and two common columns y<v, the unweighted property just proved places y,v in every intermediate nonempty row. The difference between far rows is the sum of adjacent row differences, each nondecreasing on these two columns; hence the weight inequality for the far pair follows. Conversely checking all pairs obviously includes adjacent ones.

A merge scan of two sorted adjacent outgoing lists tests min/max and overlap equality, and the weighted differences on their common members, in time linear in the two list lengths. Each row participates in at most two scans, so total O(N+M). This is a certificate check, not a recognition algorithm for unknown vertex order.

An additional structure consequence: let C be the globally occurring successor columns (some nonempty row contains each). Every nonempty row S_u is exactly C intersected with [ell_u,r_u]. Indeed for any j in that interval that occurs in another row, it lies in the overlap of the two successor intervals, so agreement forces inclusion in S_u. After restricting to the source-reachable induced graph, every retained vertex except the source occurs as a successor from a retained row; the nested exchange property survives induced subsets. Hence on its compressed reachable order the unweighted legal successors of each nonempty row are contiguous and both extrema are nondecreasing. The explicit theorem still contributes the faster input-sensitive O((N+M)log² N) algorithm and needs no finite anti-Monge completion or condensed representation of the partial weights.



## 16. Minimum-core finite completion of a column-convex partial Monge matrix

This companion lemma removes the assumption that a full finite matrix is supplied in the compressed staircase theorem. It also stands alone for rectangular partial matrices.

Let W be a partial p×q anti-Monge matrix of finite specified real entries. Assume that, after ignoring globally empty rows, the specified rows in each particular column form a consecutive interval (possibly empty). The columns specified in a row need not be consecutive for this completion lemma. Let the nonempty original row indices be u_1<...<u_s. For each consecutive nonempty pair u_l,u_{l+1}, list their shared specified columns j_1<...<j_t; define known row differences v_r=W(u_{l+1},j_r)−W(u_l,j_r). They are nondecreasing by the partial anti-Monge property. Let κ be the number of STRICT increases v_{r+1}>v_r across all such lists.

**Lemma.** There is a finite full anti-Monge completion A preserving every specified entry and having exactly κ nonzero mixed differences. No finite full anti-Monge completion can have fewer. Its condensed representation can be constructed from O(p+q+κ) real-word records (defined below) in O((p+q+κ)log(2+p+q)) time and O(p+q+κ) working/storage words. From explicitly listed entries, extract the records by scanning sorted specified columns of adjacent nonempty rows using O(p+q+M) time for M specified entries (ordinary sorting if necessary).

Proof of existence: for each pair u_l,u_{l+1} define a nondecreasing step function g_l(j) over ALL original columns. If no shared specified column exists, take g_l=0. Otherwise extend the known differences v_r by constant v_1 before the first shared column, constant v_r from j_r through just before j_{r+1}, and constant v_t after the last shared column.

Define desired full adjacent-row differences z_i(j)=A(i+1,j)−A(i,j). At row i=u_l put z_i=g_l for each l<s, and set z_i=0 at all other adjacent rows (including globally empty row gaps and beyond first/last nonempty rows). Thus the total completed difference across consecutive nonempty original rows is exactly g_l. All z_i are nondecreasing in j; their positive changes are precisely the κ nonzero mixed differences of the completed matrix. We need not expand a long row gap: put its difference at its first adjacent row only.

For each column j with any specified entry, let u be its first specified row and choose top boundary A(0,j)=W(u,j)−sum_{i<u}z_i(j). For an empty column choose A(0,j)=0. Finally set A(i,j)=A(0,j)+sum_{a<i}z_a(j). The completed matrix is anti-Monge by the nondecreasing z. In every specified column, known row indices are a consecutive run in the nonempty-row order. Between each successive known pair the completed difference agrees with the original known difference at this common column. Starting at the anchored first row, telescoping reproduces all specified entries. There are exactly κ positive mixed differences: a strict increase between j_r,j_{r+1} is placed at the single cell (u_l,j_{r+1}−1), of value v_{r+1}−v_r; all other density cells vanish.

Proof of minimality: in any finite full anti-Monge completion, for consecutive nonempty rows u_l,u_{l+1} and successive shared columns j_r<j_{r+1}, their known difference increase equals the sum of nonnegative mixed differences over rectangle [u_l,u_{l+1}) × [j_r,j_{r+1}). If that increase is strictly positive, the rectangle contains at least one nonzero density. Rectangles for different consecutive nonempty row pairs are disjoint in row index; for successive shared-column pairs of the same row pair they are disjoint in column index. Therefore charge at least one distinct density per known strict increase, giving lower bound κ. Our construction attains it exactly.

Condensed construction: the records need only be (i) first shared difference v_1 for each nonempty pair having any overlap, (ii) κ positive changes with their next shared column coordinates, (iii) for each occurring column its first specified row and weight, plus nonempty row list. These reconstruct all specified weights by the telescoping above; lists/legality are represented separately. Initial values z_i(0) are given by the v_1 (or zero), and sparse density records are precisely the strict changes. To find top boundary A(0,j) for each column anchor u, sweep columns j in increasing order and maintain in a Fenwick tree of row indices the density increments that occurred at columns strictly below j (equivalently step changes at next shared col <=j). Then sum_{i<u}z_i(j) is the prefix sum of initial values plus one row-prefix Fenwick query. This costs O((p+q+κ)log(2+p+q)) arithmetic/index work; first column A(i,0) follows from a plain prefix sum of z_i(0) and A(0,0). All numbers stay exact arbitrary reals. For explicitly supplied entries, retrieve first column anchors in one pass and merge-scan adjacent sorted row lists to extract changes; each row list is scanned at most twice. No dense completion is materialized.

### Application to compressed partial staircase weights

For monotone-interval forward legality L(i)<=j<=R(i), ignore empty outgoing rows. The specified rows in any column form a consecutive run in that row order (both interval endpoints nondecreasing). Thus the lemma applies to partial anti-Monge weights specified solely on legal edges. We may receive just L,R and the partial condensed records of the lemma, with κ changes among row-difference profiles (not necessarily explicit M arcs). Complete them in sparse condensed form with exactly κ core, keep L,R as legality, and use the all-hop theorem. The main bounds are unchanged. For explicit (E)-verified graphs, the global-successor-column corollary of Section 15 ensures the same column-contiguous property, and κ<=O(M).

This answers only finite **core-minimal completion**, not filling undefined entries with sufficiently terrible values to make them automatically forbidden by arbitrary matrix-search queries. Our undefined numbers may be arbitrary and are never accepted as legal DAG edges. This distinction matters: prior partial Monge search structures (e.g. Chan SODA 2021 and submatrix query work via implicit filling) need to preserve optimizing minima/maxima when undefined entries become explicit; ours optimizes the nonzero-density representation instead. General partial Monge matrices without column-convex specified-row structure need not admit a completion; no such assertion is made here.

