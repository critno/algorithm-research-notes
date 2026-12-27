# Faster deterministic fully-online dynamic skyline counting in even dimensions

## Theorem and scope

For every fixed integer d≥3, in the real comparison/arithmetic model, there is a deterministic exact fully online data structure for an arbitrary set of at most N distinct points in R^d, with insertions/deletions of individual points and queries of the number of maximal points. With logarithmic factors hidden, preprocessing and live space are Õ(N), amortized update and worst-case query are

    Õ(N^{(d−1)/(d+1)}).

A query can instead be answered in O(1) by recomputing and storing the count after every update, at the same amortized update bound. Nonnegative or arbitrary real point weights are supported if the requested statistic is the sum of weights of maximal points.

For odd d=2k−1 this recovers the existing semi-online exponent 1−1/k and the deterministic fully-online canonical-blocker theorem in the preceding note. For even d=2k≥4 it strictly improves the straightforward phase/orthant-decomposition exponent k/(k+1)=d/(d+2) to (2k−1)/(2k+1). In particular, the 4-dimensional problem drops from Õ(N^{2/3}) to Õ(N^{3/5}), while the inherited ordinary OMv lower remains N^{1/2−o(1)}. No matching even-dimensional lower bound is claimed.

### Prior work and attribution

- Ce Jin and Yinzhan Xu, *Tight Dynamic Problem Lower Bounds from Generalized BMM and OMv*, STOC 2022, https://arxiv.org/abs/2202.11250 (Section 5.1, Lemma 5.3, Proposition 5.4, Theorem 1.10). Their semi-online odd-dimensional skyline count uses explicit union of downward orthants. They explicitly ask for the correct exponent in even dimensions d≥4.
- Sujoy Bhore, Subhash Suri, Jie Xue, Xiongxin Yang, and Jiumu Zhu, *Near-Optimal Dynamic Data Structures for Maximum Depth and Klee’s Measure of Boxes*, ICALP 2026, DOI 10.4230/LIPIcs.ICALP.2026.34, https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.ICALP.2026.34 . We use its grid-and-active-direction refinement and the charging argument underlying its Lemma 11. Our argument below gives the relevant self-contained specialization; the point-set counting statistic is not a product Lebesgue measure, and does not follow automatically from its continuous Klee theorem. In particular, its Fact 13 product-of-uncovered-measures identity is false for arbitrary red distributions.
- Our new ingredient is that for downward orthants (rather than arbitrary boxes), the uncovered cross section of the remaining one-direction slabs is ONE box. For each local refined subcell, keep an ordered list along the last coordinate, with a dynamic prefix sum of real red-point weights and a single clipped box query for a partially cut list interval. This supports arbitrary red-weight changes as well as arbitrary new/deleted orthants, and enables fully-online batching.

## 1. The small-blocker problem

Fix a red point set R of at most N records, represented in a dynamic d-dimensional orthogonal range-sum tree. Red records can activate/deactivate, or change weight, one at a time, at any time. Let A be a set of at most b downward orthants Q(q)={x:x_i≤q_i for all i∈[d]}, with insertions and deletions.

We wish to count (or sum weights of) red records not lying in the union of A. Define p=d−1, r=ceil sqrt(b) and h=ceil sqrt(b). The small-blocker structure below has:

- arbitrary red activation/deactivation/weight edit in polylog(N+b) time;
- orthant update in Õ(b^{p/2}) amortized time;
- exact weight query in Õ(b^{p/2}) worst-case time;
- Õ(N+b^{(p+1)/2}) live space.

The input red distribution is arbitrary; it need not be uniform, a product measure, or an antichain.

### Ordered coordinates and boundary convention

Use an ordered coordinate line per axis, permitting ±infinity sentinels and comparison cuts directly AFTER a key. Then "≤q" and ">q" are represented exactly, including equal values. All interval endpoints in this note may be open/closed cuts rather than numerical midpoints. Standard augmented orthogonal range trees work with these keys. Thus no rounding, floor, coordinate spread, or bounded integer assumption is used.

For the small-blocker structure, arbitrary ties are addressed by replacing each axis key of a red point by (coord_i,0,ID) and that of a blocker by (coord_i,1,ID), lexicographically. IDs are unique within each role. Every red point is below or equal to a blocker in the perturbed comparison if and only if its numerical coordinate was below or equal to the blocker's original coordinate: all red keys at a given numerical coordinate precede all blocker keys at that coordinate. Blocker keys are distinct, so quantile balancing is possible. Cut after the blocker key, rather than introducing a numerical epsilon. This role-specific convention is used only for red-vs-blocker coverage; the base point-vs-point and new-point-vs-point dominance structures use the original weak coordinatewise order with self excluded, or the globally consistent tie perturbation in Section 6. Reinsertions can receive new IDs. Neither red-red nor blue-blue comparisons from this role-specific symbolic model are used to infer actual skyline maximality.

## 2. Grid, good and bad blockers

The grid is fixed during a minibatch of at most h orthant changes. At a minibatch start, partition each of the first p coordinate axes into at most r consecutive intervals (slabs), so every slab contains O(b/r+1) current blocker endpoints. The grid has at most r^p cells C=I_1×...×I_p, extending through the full last axis.

During the next h orthant insertions/deletions, any slab contains at most

    H=O(b/r+h+1)=O(sqrt b)

live blocker endpoints. We rebuild this entire grid and all its summaries after this many blocker changes. Red-weight changes do not advance minibatch time. A grid with fewer than r nonempty slabs or empty old blocker set is allowed. Artificial partition cuts can be represented symbolically so every endpoint belongs to exactly one slab.

For each q, and each first-axis slab, Q(q) covers every point in earlier slabs, may partly cover its own slab, and covers none of the later slabs. We conservatively regard q as partial in its own slab even if the particular red set happens not to meet both sides.

Inside C:
* q is absent if at least one C-axis slab is later than q's slab;
* q is good if every C-axis slab is earlier than q's slab;
* q is bad otherwise: the projection meets C and in at least one first coordinate its endpoint belongs to C's slab.

A good q covers all first p coordinates inside C and covers last coordinate z≤q_d. Thus all good q in C together are simply z≤g_C, where g_C=max q_d over good q (−infinity if empty). Maintain a dynamic orthogonal range-maximum tree on the first p coordinates of A, with q_d as payload. Query g_C by requiring all q first-coordinate slab indices strictly above the respective current C index. We can implement this directly with comparison cuts on original keys, or with the current integer slab-index vector. No explicit lists of good blockers are required. Rebuild the integer index tree when the grid changes.

Let B_C denote the bad blockers of C, and h_C=|B_C|. Every bad blocker has an endpoint in at least one of the p slabs of C, so h_C≤pH. Store explicit per-cell bad lists. A single q belongs to at most p r^{p−1} such lists, enumerated by fixing any partial-axis slab equal to q's and enumerating all earlier-or-equal slab choices in other axes. Use a fixed choice of first equal axis to suppress duplicates. Hence constructing all bad lists from scratch costs O(b r^{p−1} polylog b), not O(b r^p). A single blocker update can change just these boundary cells; enumerate the same choices on insertion/deletion. Notice this remains true when most good blockers cover almost every grid cell.

## 3. Refining one cell

For C choose a permutation σ of its p axes. For every q∈B_C, let its active axis be the FIRST under σ in which q is partial. Insert a cut directly after q_i in each other partial axis i. Do not cut for q in its own active axis. Intersect all these cuts with C, forming disjoint rectangular subcells J.

Write η_{σ,C,i} for the number of bad blockers that charge (introduce a cut in) axis i. Define

    P_{σ,C}=product_i (1+η_{σ,C,i}).

The number of subcells is at most P_{σ,C}; multiple equal cuts can simply be deduplicated. Choose the permutation minimizing P_{σ,C}, and write P_C for its value. The p! choices cost O_d(1+h_C) to evaluate because d is fixed.

Inside each refined subcell J, any blocker from B_C is either absent or has no restriction in all first p axes EXCEPT possibly its active coordinate i. Indeed, all its non-active partial axes were cut at its endpoint, while its nonpartial axes already cover all of C. In the present case q restricts its active coordinate to x_i≤q_i and the final coordinate to z≤q_d. It is fine if the active coordinate happens also to cover all of J or none of J; we can still use the same slab representation and clip all subsequent boxes to J.

This is the decisive difference from arbitrary boxes. Slice J at a fixed z. Among all applicable bad blockers with q_d≥z, keep the largest threshold t_i(z)=max q_i whose active direction is i (−infinity if none). The uncovered first-coordinate slice is precisely

    Γ_J(z)= J intersect product_i (t_i(z), +infinity).

This is ONE axis-parallel box, possibly empty. The formula depends only on union of downward half-slabs. No statistical independence of red coordinates is needed.

## 4. Local profile and dynamic red counts

Sweep z from −infinity to +infinity. Initially every applicable blocker is active. At the cut directly after q_d, remove q. Its active-axis maximum is maintained in a balanced multiset. All these t_i(z) values are constant between consecutive last-coordinate cuts from B_C. We use the same sorted list of all B_C final-coordinate cuts for every subcell J (including cuts of inapplicable blockers, which cause no change). There are at most h_C+1 half-open intervals Z_1,...,Z_L, covering the entire line.

For each J and Z_j, store the p-dimensional rectangle Γ_{J,j} and the scalar

    w_{J,j}= weight_R(Γ_{J,j} × Z_j),

using one red range-sum query for each nonempty box. Store the weights in a Fenwick tree (or balanced sum tree) indexed by j. Explicitly scanning B_C for each J, deciding whether each q is present and in which direction, sweeping its final-coordinate endpoints and updating axis maxima all costs O((1+h_C) polylog(N+b)) per subcell. Thus the full profile of C constructs in Õ((1+h_C) P_C) time and space. Store the axis cut lists of the refinement and an array/dictionary of J indexed by their interval choices. Locating such a J requires O_d(log(b+2)) comparisons.

### A red point changes

Update the global red range-sum tree. Independently find the red point's unique grid cell C by the axis slab lists; find its unique refined subcell J by the local axis cuts; find its unique interval Z_j by the final-coordinate cuts. Determine whether the point lies inside Γ_{J,j}. If it does, add the weight change to precisely this Fenwick entry. Otherwise no local summary changes. This is polylogarithmic time independent of b's polynomial factors. The geometric partition in C depends only on B_C, never on red weights. Maintaining this invariant includes red edits that occur between any two orthant edits.

### Evaluating one local subcell

For the contribution of J after ALSO removing good blockers, count points in the local uncovered profile with z>g_C. All intervals Z_j wholly above g_C contribute a Fenwick suffix sum; all wholly below or equal to it contribute zero. There is at most one interval Z_j straddling the cutoff after g_C. For that interval, compute the clipped count

    weight_R(Γ_{J,j} × (Z_j intersect (g_C,+infinity)))

by ONE query to the global red range-sum tree. If no good blocker exists, use the sum for all entries. If the threshold matches a stored cut, there is simply no straddling interval or an empty piece. Thus this query costs polylog(N+b) per J, for arbitrary g_C, even if g_C arose from a new orthant not present when the local profile was built. No scanning or materializing arbitrary threshold slices, no assumptions on red coordinates.

Sum these contributions over all J in all C. Every red point is present in exactly one such J and one last-coordinate interval; no double counting occurs. For each point, belonging to both the bad-uncovered rectangle and z>g_C is equivalent to avoiding all blockers. Computing g_C once per C from the current global blocker tree and then evaluating each J takes Õ(sum_C P_C). We can store a global total and recompute it after each blocker or public original-point edit if constant-time queries are desired.

## 5. Charging lemma

For axis i and slab a, let γ_i(a) be the number of current blocker endpoints in that slab. For distinct axes i,j let γ_{ij}(a_i,a_j) count blocker endpoints having both respective slab indices. Then

    γ_i(a)≤H,
    sum_{a_i} γ_{ij}(a_i,a_j)=γ_j(a_j)≤H.

Fix a cell indexed by a=(a_1,...,a_p) and a permutation σ. Every q charging axis i is partial both in i and in some earlier axis j<σ i. Consequently,

    η_{σ,C,i} ≤ sum_{j<σ i} γ_{ij}(a_i,a_j).

The resulting product estimate is the downward-orthant specialization of ICALP 2026 Lemma 11.

**Slice bound.** For any fixed axis t and slab a_t, choose one fixed ordering σ starting with t. Then

    ∑_{C : C_t=a_t} P_{σ,C} = O_d((r+H)^{p−1}).

Proof: Relabel σ as 1,...,p and fix a_1. The first factor is 1. For each i>1, bound 1+sum_{j<i}γ_{ij} by sum_{j<i}(1+γ_{ij}). Expand the product into (p−1)! terms, each choosing one j(i)<i. Each term is the product of factors 1+γ_{i,j(i)}(a_i,a_{j(i)}), forming an increasing-index rooted dependency tree. Sum over a_p first. It appears in its own factor only and the sum is ≤r+H, independent of a_{j(p)}. Repeat backward for all i>1. Each term contributes at most (r+H)^{p−1}. Constant many terms give the desired bound. (If fewer than r slabs in any axis, replace r by an upper bound.) □

Since P_C is the minimum among permutations, this inequality bounds the sum of actual local subcell counts even if the selected permutations differ among cells. Summing over r possible slabs on one fixed axis gives

    sum_ALL C P_C = O_d(r (r+H)^{p−1}) = O_d(b^{p/2}).

A blocker update changes B_C only for cells in the union of p slices indexed by its own endpoint slabs (regardless of whether the blocker also fully covers other cells). Since h_C≤pH, the total cost of recomputing all such bad-cell profiles is

    Õ(sum_{affected C}(1+h_C)P_C)
      ≤ Õ((1+H) * p * (r+H)^{p−1})
      = Õ(b^{p/2}).

For disposing old summaries, apply the same bound to BEFORE-update endpoint counts and old minimum permutations; they also satisfy H. The temporary memory of old plus new affected data is bounded by a constant factor of the global live bound. Maintaining global blocker tree, explicit bad lists and the coordinate partitions takes no more than this bound; enumerating even all r^p cells for a public blocker edit would cost only O(b^{p/2}).

**Global space and grid rebuild.** Summing local profile sizes over all cells costs

    Õ(sum_C (1+h_C)P_C) = Õ((1+H) r(r+H)^{p−1}) = Õ(b^{(p+1)/2}).

Generating all bad-list memberships costs Õ(b r^{p−1})=Õ(b^{(p+1)/2}). Partitioning by sorting costs Õ(b), and rebuilding the independent blocker tree costs Õ(b). Combined with the red range tree, this gives live space Õ(N+b^{(p+1)/2}), and grid rebuilding time Õ(b^{(p+1)/2}) without re-reading all N red records. Because rebuild occurs once per h=Θ(sqrt b) actual blocker changes, charging its cost to those changes gives Õ(b^{p/2}) amortized. At the beginning of an outer phase A is EMPTY: its one-cell/no-blocker structure can initialize in polylog time; alternatively spend the full allowed grid rebuild charge within Õ(N) setup since b^{d/2}<N at the eventual setting. If the phase ends before h blocker changes, discard its intermediate structure; unfinished minibatch need not rebuild.

This proves the complete small-blocker theorem.

## 6. Fully-online skyline

Apply the deterministic deletion-only base mechanism from DETERMINISTIC-FULLY-ONLINE-SKYLINE-COUNTING.md; for completeness the essential proof is repeated.

Divide updates into phases of b original operations. Initially let B consist of every live point. During the phase, a point inserted after the start joins A, and deletion removes it from the appropriate set; a point deleted from B and subsequently reinserted joins A with a new membership identity. B is deletion-only and A has at most b live points. Construct independent ordinary dynamic orthogonal range trees on all B points and all A points, and a red range-sum tree on the active maximal points M(B).

**Canonical deletion witness.** Build a fixed d-dimensional orthogonal range tree over the starting B records. At each target x∈B decompose its strict dominator query (excluding self) into O(log^d N) disjoint canonical nodes of the fixed tree. For distinct tuples one may use axis-i lexicographic keys (coord_i,coord_1,...,coord_d): a strict numerical inequality stays strict, and when individual coordinate values tie a coordinatewise smaller distinct tuple precedes the larger tuple in the globally consistent lexicographic order. Thus each actual other dominator has strictly larger perturbed keys in every coordinate, and one strict all-coordinate orthant excludes self. Conversely a strict perturbed dominator cannot violate original weak dominance. Alternatively split the exclusion of self into d disjoint queries without perturbation. For every canonical node v keep its live count L_v and a reverse list of all targets whose decomposition includes v. For a target x, maintain f_x, the number of its decomposition nodes with L_v>0. Then f_x=0 iff it has no live dominator in B. Registering all lists takes Õ(N) time and space.

Deleting a live point y decrements the live count of all canonical nodes containing y (at most O(log^d N) membership nodes). Whenever such a count reaches zero, decrement f_x for each registered target x; if x is live and now f_x=0, activate x as a red point. If y was red, deactivate it. Each node empties at most once in the phase, each registration is processed at most once, and every target becomes maximal at most once. Hence these operations, including the induced red point changes, cost Õ(N) total over a phase. No future deletion time needed.

The maximal points of the full set A∪B are exactly:

1. the points of M(B) outside the union of Q(q), q∈A;
2. those points of A having no other dominator in A∪B.

The first contribution uses the new small-blocker structure with red set M(B). The second contribution is evaluated by enumerating the ≤b points of A and testing domination with the two ordinary range trees in Õ(b) time (exclude self). For d≥3, p=d−1≥2, so b≤b^{p/2}. Weighted counts sum the correct point weights.

Per full phase:
* base reconstruction and all base-deletion witness events: Õ(N);
* at most b small-blocker updates, each amortized Õ(b^{p/2});
* extra red point updates: already included in Õ(N) by the polylog red interface.

Each query costs Õ(b^{p/2}), and amortized update costs Õ(N/b+b^{p/2}). Choose

    b = ceil N^{2/(d+1)} = ceil N^{2/(p+2)}.

Both terms become Õ(N^{(d−1)/(d+1)}). Additional small-blocker space Õ(b^{d/2})=Õ(N^{d/(d+1)}) lies below N; red/base trees and registrations cost Õ(N). Initial setup is Õ(N). Recompute global count after each update for O(1) query if desired, since the added cost is within the same update bound. If N denotes a known maximum live size, all statements hold directly; an ordinary doubling/halving capacity epoch with hysteresis can make bounds use current size up to constant factors. A capacity-change rebuild costs Õ(N) and occurs after Ω(N) point updates (except a constant-size base case), thus does not increase the amortized bound. The entire method is deterministic and valid against adaptive update/query sequences.

## 7. Why this improves even dimensions, and what remains

The explicit union method pays b^{floor(d/2)} each time, since it constructs all relevant boundary corners/boxes of an arbitrary union of b orthants. Balancing phase rebuild gives exponent floor(d/2)/(1+floor(d/2)). In even dimension d=2k, that is k/(k+1). Our dynamic summaries do not construct a single-time full boundary of all orthants: they maintain good-prefix truncations of local bad profiles. Each new/deleted orthant alters only a union of boundary slices, while global count relies on one clipped range count per refined subcell. Their aggregate number is b^{(d−1)/2}, smaller by sqrt b when d is even. In odd dimension, the explicit decomposition exponent already equals this value.

The bound is strictly improved, not matched to a new lower. The Jin–Xu odd-dimensional lower applies to even d by adding a redundant coordinate. For d=2k this forbids Õ(N^{(k−1)/k−ε}) under OuMv_k, and the new upper is N^{(2k−1)/(2k+1)}. For d=4 this narrows the exponent interval from [1/2,2/3] to [1/2,3/5]. The remaining gap may need a different approach. The result is for global maximal point counting (or weighted total), not counting maximal points of a restricted arbitrary query subset. It does not automatically solve continuous Klee measure or arbitrary discrete-box coverage: arbitrary slabs leave unions of intervals per axis, and their cross-product complement need not be one rectangle; the arbitrary-red-weight local primitive would then become a different hard problem.

## 8. Potential extension

The same rectangle-profile data structure directly gives small-blocker total weights per orthogonal query window as long as query restricts to the whole set of active red points already included in the Fenwick summaries. For arbitrary window queries, the complete Fenwick weights do not reflect the extra restriction and cannot directly be reused; this is explicitly left open rather than claimed. If a red update changes a weight rather than activation, the same one-entry update works, even at arbitrary negative weights. The original skyline weighted sum needs only exact additive arithmetic.
