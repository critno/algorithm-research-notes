# Weighted Tree k-Center in Linear Time: Continuous and Discrete Centers

## 摘要与统一主定理

输入是一棵 n 点树，非负实数边长，需求点有任意正实权 w(v)，k≥1 是输入的一部分。在精确 real RAM 上，最小化 max_v w(v) d(v,S)，其中 S 至多含 k 个中心。下列两个研究证明均给出确定性的 **O(n) 时间、O(n) 空间**，恢复最优半径与相应中心：

- 连续中心：S 允许取树边内点。
- 离散中心：S 只允许取原树顶点。

以前的 O(n log n) 一般算法见 Wang–Zhang（SoCG 2018），固定 k 的线性算法见 Bhattacharya–Das–Dev（ISAAC 2019 / TCS 2022）；嵌套分块思想来自 Gawrychowski 等（ESA 2017）。

## 共用的证明框架

固定半径 λ，把需要覆盖需求 v 改写为刺穿半径 λ/w(v) 的连通球。树上刺穿数等于不相交球的最大装包数。通过规范装包，将每个挂接侧枝归纳成一个基数和一个最相关候选；在主链上变成有序区间装包。所有涉及 λ 的端点和比较都是仿射式。通过嵌套分块、上一尺度的快速决策 oracle 和中位数消解成批比较，最终自适应确定最优半径。

两个模型的关键差异是离散模型必须存在实际设施顶点。连续模型直接用两道几何边界控制相关前后缀；离散模型再将这两道边界投影到真实顶点序列，从而同时限制候选区间及合法设施顶点的扫描。仅复用候选表不足以保证线性：第二章的两次归并和联合摊还消除这一额外重复成本。二者分别给出完整证明，不把连续版简单取整作为离散版的推论。

- [第一章：连续线性时间证明](#continuous-proof)
- [第二章：离散线性时间证明](#discrete-proof)

两章保留独立推导的原始编号和文献出处。旧版离散 O(n log* n) 证明仍保留。理论稿尚无独立同行评审或完整工业实现。

<a id="continuous-proof"></a>

# 第一章　连续中心

# Weighted continuous tree k-center: exact deterministic linear time

# Part I. Ball packing and affine comparison layers

## Scope and prior work

Input: a tree of (n) host vertices, nonnegative real edge lengths, a set of demand vertices with positive arbitrary real weights (w_v), and an integer (k\ge1). Choose at most (k) arbitrary points of the continuous geometric tree minimizing (\max_v w_v d(v,S)). Zero-demand structural vertices are permitted. The real arithmetic/comparison model includes exact addition, subtraction, multiplication/division, and comparisons. The algorithm below returns the exact optimum and centers in deterministic (O(n\log^* n)) time and (O(n)) space (discard previous preprocessing when new stage completes). In particular it improves the general weighted continuous (O(n\log n)) algorithm of Wang and Zhang [SoCG 2018, DOI 10.4230/LIPIcs.SoCG.2018.72, arXiv:1705.02752] without requiring a bounded number of weights or fixed (k). Wang–Zhang Section 1.2 explicitly identified the inability to build sorted implicit matrices with weighted vertices as an obstacle to a linear-time algorithm, and even conjectured an Omega(n log n) lower bound. The comparison-layer pipeline below avoids those matrices. Focused primary source screening found the fixed-k linear ISAAC 2019 result and its TCS 2022 version, but no later general sub-sorting arbitrary-k theorem. For fixed (k), Bhattacharya–Das–Dev already obtain linear time [ISAAC 2019, TCS 2022 DOI 10.1016/j.tcs.2022.01.005]. It is essential not to confuse this problem with the *vertex-prize* weighted dispersion objective of Gawrychowski, Krasnopolsky, Mozes and Weimann [ESA 2017, DOI 10.4230/LIPIcs.ESA.2017.40, arXiv:1706.09185], where a different lower bound holds. Our use of their unweighted dispersion fragment/accelerated parameter-search strategy is explicitly credited; the new feature allowing arbitrary radius slopes is the work-efficient comparison-layer strategy rather than sorting numeric distances.

## 1. Exact stabbing–packing duality

Write (r_v=1/w_v>0). For a parameter λ, demand (v) is covered iff a center lies in its closed geometric ball (B_v(λ)=\{x:d(v,x)\le\lambda r_v\}). Balls are connected subtrees. The minimum number of stabbing points equals the maximum number of pairwise disjoint balls. Proof: root the tree and let (t_B) be the unique point of a nonempty subtree (B) nearest the root. Choose a remaining ball (A) for which (t_A) has maximum root depth, place a stabbing point at (t_A), and remove all balls containing it. Any remaining ball (B) intersecting (A) would contain (t_A): for an intersection point (z), both topmost points lie on the root-to-(z) path, and (t_B) is above (t_A). Thus the chosen balls are pairwise disjoint, their topmost points stab all balls, and the cardinalities agree. Closed balls (B_u,B_v) are disjoint iff (d(u,v)>\lambda(r_u+r_v)). Hence the decision problem is whether the maximum packing cardinality is at most (k).

For a ball with demand center (u) and a host attachment point (x), define its clearance (c_x(u)=d(x,u)-\lambda r_u). It contains (x) iff clearance is nonpositive. For two balls whose demand centers lie in components separated by (x), compatibility iff their clearances at (x) sum to a strictly positive value. If their path does not go through (x), compatibility still implies the sum of clearances at (x) is strictly positive (the walk via (x) is no shorter).

## 2. Canonical packing summary and linear decision

Root the tree. For any hanging subtree attached at (x), define a canonical packing: maximize cardinality (p); among those, maximize the minimum clearance at (x), with any fixed deterministic tie rule. There is at most one selected ball of nonpositive clearance at (x), called its candidate. The other balls are certain. A summary stores (p), the candidate identity if one exists, and the certain identity with minimum positive clearance (if one exists). No full selected set is necessary for decision.

To combine child summaries at a parent, shift each clearance by the child attachment distance. Reclassify the optional child candidate if its clearance becomes positive. All certain balls from different children are mutually compatible. Include the parent's demand as another candidate (if it has one). Among all child candidates and the own candidate choose one of maximum clearance (C\le0). Let (a>0) be the minimum certain clearance over the union. Include that candidate iff (a+C>0) (empty certain union means (a=+\infty)). This yields a canonical maximum packing.

Proof: For each child with canonical size (p_i), its maximum certain count at the parent is at most (p_i), or at most (p_i-1) if its canonical minimum at the parent is nonpositive. This follows from the definition of maximal minimum clearance. Denote these upper bounds by (s_i). Any packing has at most one candidate at the parent. The union constructed contains exactly (\sum s_i) certain balls. If it accepts a candidate, count is optimal and the candidate has maximum possible clearance among packings achieving this count, since the source child then has all (p_i) balls. If its best candidate is infeasible, a blocking certain of clearance (a) cannot come from a child with a nonpositive candidate (a_i), because its internal compatibility gives (a>-a_i\ge-C). Thus the blocker is a child that contributes all (p_i) certain balls. Any packing with (\sum s_i+1) balls would use all those certain counts and a candidate of clearance at most (C), and cannot improve the blocking child's minimum clearance; contradiction. The minimum clearance of the chosen certain union is optimal among equally large all-certain packings, because the blocker is from a full-size child, while any candidate-bearing child's certain minima exceed (-C\ge a). If there is no candidate, all child sets are full-size and the same claim is immediate. This proves the invariant. Scanning child summaries and own vertex in constant work per incident edge gives (O(n)) decision.

At the final exact numeric parameter, obtain actual center locations in O(n) time by Wang–Zhang's FTEST0, Section 2.1, Algorithm 1 (https://arxiv.org/html/1705.02752). Their method directly places centers greedily in a top-rooted tree, and the authors explicitly state it reconstructs an optimal k-center solution once the optimal lambda is known. We use this known routine only for reporting, not any of their parameter-search machinery.

## 3. Canonicalization at a fixed spine

A fragment has top attachment (a), and optionally a lower boundary (b) (the hole). Its spine is the (a\)-to-(b) path. Off-spine branches (and singleton demand balls centered on the spine) are groups, each attached at a spine point (x). Fix their canonical packings. Every globally maximum packing, with the best minimum clearance at (a), can be transformed into one containing all certain balls of every group and an arbitrary subset of their candidates.

To prove, canonicalize groups successively. For one group at (x), let (p) be its maximum count, let (a_0) be its minimum canonical clearance, and let (s) be the number of certain balls. Every outside ball interacts through (x). If the current solution uses (p) of this group's balls, replace by the canonical set, preserving compatibility and improving its minimum clearance at the top. Otherwise it uses at most (p-1). If an outside ball (E) blocks any canonical certain with clearance (c>0), its clearance (e\le-c) is strictly smaller than (a_0): when (a_0\le0), internal compatibility gives (c+a_0>0); otherwise this is automatic. Delete (E) and insert the complete canonical set in place of the old group set. The count does not decrease. Every other outside ball (Y) was compatible with (E), hence (c_x(Y)+e>0), even when its path to (E) did not pass through (x). Thus every new group ball is compatible with (Y). Its clearance at the top is at least (d(a,x)+a_0>d(a,x)+e\ge c_a(E)). If (E) came from a previously canonicalized group, it necessarily was that group's optional candidate (a certain ball cannot reach another spine attachment). Thus earlier canonicalizations remain valid.

If no outside ball blocks any certain, insert the certain set. If its own candidate is absent or also compatible, insert the whole canonical set, which increases count (impossible for optimal). Otherwise an outside (E) blocks the candidate (a_0\le0), and (e\le-a_0). Every canonical certain has clearance (> -a_0\ge e), so replacing the old group by the certain set preserves the minimum clearance at the top because (E) remains. Its count (p-1) is at least the old count. This also maintains previously canonicalized groups. This proves the claim.

In particular the groups' certain balls can be treated as an immutable baseline. The candidate ball centered at (u), attached at spine distance (x) from the top, with side distance (y=d(u,x)), intersects the spine in the interval
\[
I_u=[L_u,R_u]=[x+y-\lambda r_u,x-y+\lambda r_u].
\]
These coordinates may extend beyond the physical spine; no truncation is performed. For candidates of distinct groups, their balls are disjoint iff these intervals are disjoint. For candidates at the same attachment, they overlap (both contain the attachment). All candidate intervals are nonempty. The top clearance is (L_u), the hole clearance is (D-R_u), where (D=d(a,b)). A certain ball at a given attachment has side clearance (>0), so does not intersect other certain balls.

Remove every candidate conflicting with any certain. It suffices to know only the nearest certain at each attachment: for a candidate at (x), the minimum clearance of a certain above is computed through (\min_{x_j\le x}(y_j-x_j-\lambda r_j)), and below through (\min_{x_j\ge x}(y_j+x_j-\lambda r_j)). A same-group certain may be tested via the spine despite the distance via the attachment possibly being longer; it was already internally compatible, and so always passes. The resulting candidates form ordinary interval packing.

Any interval containing another candidate interval can be deleted, since it can be replaced by the contained interval without harming the packing or decreasing top clearance. Keep a deterministic representative of duplicates. The remaining intervals have strictly increasing left and right endpoints in order of their centers (x). Greedily choose the rightmost remaining interval, then the rightmost interval whose right endpoint is strictly below its left endpoint, and so on. This is maximum cardinality and maximizes the minimum left endpoint among maximum packings: replacing a last chosen interval by the rightmost available one only increases its left endpoint, preserving all earlier intervals; then induct. Combine with baseline certain balls. This yields a canonical full-spine summary, or a summary for any prefix of its candidate list.

## 4. Work-efficient parallel affine comparison lemma

The key new primitive does not need sorted weights or sorted slopes. Suppose all off-spine branch summaries for a caterpillar have already been fixed on an open parameter bracket (J). The candidate identities, attachment distances, and counts are fixed; their clearances and interval endpoints are affine in λ. Then the full-spine summary and all prefix summaries of the pruned candidate list are computable using (O(s)) total work and (O(\log(s+2))) sequential layers of affine comparisons, where (s) is the number of attachment groups. All other computation can be sequential, provided it uses no unresolved comparison of real values depending on λ. In particular, the relevant resource is comparison depth, not ordinary PRAM depth.

* First reclassify each group's candidate at the attachment by comparing clearance to 0. Any transition to certain updates its nearest-certain identity in constant work; the former candidate was its minimum clearance. Include own demand groups.
* Find nearest certain above/below every attachment using two prefix/suffix minimum scans of the affine quantities in Section 3, including equal attachment positions in both (batch same-position groups first). Balanced tree upsweep/downsweep uses linear work and logarithmic comparison layers. Compare the candidates to these minima and remove collisions in one layer. Top and bottom nearest-certain identities are likewise simple reductions.
* Candidates in spine order have centers ordered (x_i\le x_j). The identity (L_i+R_i=2x_i) implies that, for (i<j), (L_i\ge L_j) entails (R_i\le R_j), hence (I_i\subseteq I_j); symmetrically (R_i\ge R_j) entails (L_i\le L_j), hence (I_j\subseteq I_i). Thus compute prefix maxima of (L) and suffix minima of (R) to delete all intervals containing some other. Handle duplicates by deleting later equal intervals. Precisely, delete index (i) if an earlier (j<i) has (L_j\ge L_i), or a later (j>i) has (R_j<R_i), or (R_j=R_i) and (x_j>x_i). For the last two tests a suffix minimum of ((R_j,-x_j)) suffices. Every deletion has a strictly contained witness or an identical interval of earlier index, so containment chains end in a surviving representative. Two scans give linear comparison work and logarithmic layers.
* After deletion, both (L_i) and (R_i) are strictly increasing. For each (i), compute (p(i)=\max\{j:R_j<L_i\}) (0 if empty), by merging the two ordered endpoint arrays. Since (L_i\le R_i), (p(i)<i). A deterministic parallel merge of two sorted lists of total length (s) with linear work and (O(\log(s+2))) comparison layers is elementary: create output cuts at multiples of (\lceil\log_2(s+2)\rceil), compute their two-list co-ranks by simultaneous binary searches, each (O(\log s)), then merge each output chunk sequentially in parallel. Order left endpoints before equal right endpoints to enforce strict disjointness. This uses (O(s)) comparisons. All comparisons are affine.
* Now all (p(i)) are known integers and fixed. Process (i) in increasing order with count (q_i=1+q_{p(i)}). The first two (topmost) chosen candidate intervals of its greedy packing are copied from the prefix (p(i)), appending (i) if fewer than two were present. This takes linear work and no parameter-dependent comparison. Merge baseline certain minima when needed; in parallel compare the first candidate clearance to 0, and the relevant first/second candidate clearance to the baseline. The first two candidates plus the minimum permanent certain are enough because at most one selected ball has nonpositive top clearance. This final work is linear and constant comparison layers.

The work bound counts all preprocessing and all comparison uses, including temporary arrays. The same lemma works if one requires only the full summary; endpoint prefixes then help compute it but can be discarded. A root-to-hole spine can be forced as the first heavy path of a rooted fragment without increasing heavy-depth beyond (O(\log s_{host})): outside that designated path, use ordinary heavy-child decompositions. Bottom-up process heavy paths at each depth, each attachment using the already summarized hanging paths. Summed over all their lengths, each host vertex and each light edge contributes only (O(1)) groups. Consequently all parameter-dependent comparisons required to preprocess a fragment of host size (b), including all summaries on its top spine, can be executed with (O(b)) work and (O(\log^2(b+2))) affine-comparison layers. The heavy layers can be processed simultaneously across independent fragments. At each heavy level, ordinary sequential pointer/index computation (including prefix DP) is complete before starting the next level, but this does not create extra parameter-dependent comparison rounds.

## 5. Jumping over an inactive fragment

All comparisons made during Section 4 are now fixed throughout a bracket (J); this fixes group summary identities, pruned candidate identities/order, shortest-prefix predecessors, counts, and topmost two candidate identities for every prefix. The values themselves remain affine and are evaluated at the query parameter. Store also the permanent certain count and the two nearest certain identities at the top and minimum clearance at the hole. Only the nearest certain at the top is actually needed (all remain positive), but two is harmless.

A query supplies the canonical summary from the hole group. Its certain balls are compatible with every permanent fragment certain (positive clearance at their own attachments). Let (D) be spine length, and (c_v>0) the minimum certain clearance at the hole, (+\infty) if no certain. The fragment candidates that are compatible with these certain balls form a prefix (P), characterized by (R_i<D+c_v), found by binary search in the already sorted (R) list. The hole candidate, if any, has clearance (c_u\le0). We test two choices:
* Drop it: use prefix (P).
* Keep it: allowed iff it is compatible with all permanent fragment certain, tested against their nearest clearance at the hole. Use the subprefix of (P) with (R_i<D+c_u), found by binary search.

In both cases include all fixed certain counts; add one for a kept hole candidate, and use the prefix count (q_i). Compare the two alternatives by count, then by minimum clearance at the fragment top. Their top summary is obtained by combining the first two selected candidate identities of the prefix, the minimum permanent certain, the hole's candidate if kept, and the hole's minimum certain. All clearances translate by the attachment distance; only constant comparisons are needed. The general canonicalization proof in Section 3, with the hole treated as just another group at (D), proves exactness. If there is no hole, return the full precomputed summary directly. Query costs (O(\log(b+2))), includes the case of an empty candidate list. Inactive fragments form a contracted rooted tree and these queries can be evaluated bottom-up; active fragments instead run the original linear subtree aggregation with the incoming hole summary. If the partition has (O(n/b)) fragments of size (O(b)), and at most (O(n/b^2)) active fragments, full decision costs (O((n/b)\log(b+2))).

## 6. Resolve affine comparison layers by batched feasibility tests

Maintain a bracket containing the exact optimum λ*. We can compare λ* to an explicit nonnegative number (t) using ordinary feasibility at (t) and optionally at the infinitesimal just below (t). All comparisons in the decision routine are affine in λ, so the latter is exactly obtained by lexicographic evaluation of constant and first-order term; one can do the same with compressed decision if (t) is inside its validity bracket. If feasibility holds at (t) but not just below, λ*=t and stop. If not feasible at (t), then (t<\lambda^*). If feasible just below, then (t>\lambda^*). Handle optimum zero initially with the ordinary decision. All other thresholds outside the bracket are known. An initial finite upper bound is any one-center covering radius, augmented by 1.

In one affine comparison layer there are (h) comparisons and at most (h) finite roots in the open bracket. Compute them explicitly. Choose median by deterministic linear-time selection, compare λ* to it by feasibility, discard the impossible side (ties terminate if equality). Resolve every discarded comparison sign. Repeat until at most (P) roots remain unresolved, or until none when (P=0). The total non-feasibility work is (O(h)), because the remaining root set shrinks geometrically, and feasibility calls are (O(\log(2+h/(P+1)))). A comparison whose affine expression is identically zero is evaluated by fixed tie rules. If roots are duplicated, a single median test resolves all copies or terminates. All comparisons outside the bracket are resolved at once.

For fragment preprocessing we may mark entire fragments active when they contain an unresolved comparison. This discards at most (P) fragments per layer. Comparisons in active fragments are then no longer needed. For those remaining, proceed to the next comparison layer, using the updated bracket. Independent fragment preprocessing uses only (O(n)) total non-feasibility work, as the sum of comparison objects and all non-comparison operations is linear.

## 7. Single-level construction (already sub-sorting)

Use the good partition of Gawrychowski et al. [ESA 2017, Lemma 2], obtainable in (O(n)) time: (O(n/b)) rooted fragments each of size (O(b)), with top boundary and optional descendant hole. Convert host degree to binary by zero-length dummy vertices with no demand. The good partition lemma applies to the resulting (O(n)) hosts. Process all fragments by Section 4, using (O(\log^2 b)) parallel affine-comparison layers. In each layer allow (P=\lfloor n/b^4\rfloor) unresolved roots, mark their fragments active. The full linear decision resolves the layer using (O(\log(b+2))) calls. Consequently preprocessing uses (O(n\log^3(b+2))) time and (O(n)) space, and at most (O(n/b^2)) fragments are active (if (P=0), no active fragments). After this, the compressed decision costs (O(n\log(b+2)/b)) on the current open bracket.

Now run the full-tree symbolic pipeline of Section 4, over ordinary heavy paths, with no holes except the usual branch inputs. Use (P=0) for all comparison layers. There are (O(\log^2 n)) layers and (O(\log n)) compressed decision calls each. All work outside those calls is (O(n)). If no queried threshold is equal to the optimum, all comparisons in the full-tree packing algorithm become fixed throughout the open bracket, which is impossible since a strictly infeasible lower bound and strictly feasible upper bound still enclose λ*. Thus equality is found (or a final feasible boundary is the exact answer; under strict three-way bracketing, equality necessarily occurs). Pick (b=\lceil\log^4(n+2)\rceil) capped appropriately by (n); total (O(n(\log\log(n+2))^3)) time, (O(n)) space. This establishes genuine sub-sorting for arbitrary radius slopes already with only one fragment level.

## 8. Multi-level acceleration to (O(n\log^* n))

We need no difficult linear-time reuse analysis of the 2017 dispersion paper. Rebuild an independent good partition at each stage from scratch, but use the previous stage's faster decision to resolve the new fragments. Let the first block size (b_0) be a sufficiently large absolute constant and set
\[
b_{j+1}=\left\lceil 2^{b_j^{1/8}}\right\rceil
\]
until block size reaches (B=\lceil\log^4(n+2)\rceil), capping the last step at (B). Choose (b_0) so sequence grows at least by factor 2 and all constant inequalities below hold. For smaller (n), fixed constant or direct cutoff bounds suffice. There are (O(\log^* n)) stages: for large (x), two successive transformations dominate (2^x), since (2^{x^{1/8}}/8) eventually greatly exceeds \(\log_2 x\); explicitly (f(f(x))=2^{2^{x^{1/8}/8}}\ge2^x) for sufficiently large (x). Thus at most a constant number of stages per exponential tower level.

At stage (j+1), the same symbolic preprocessing with unresolved quota (n/b_{j+1}^4) uses (O(\log^3(b_{j+1}+2))) calls to the earlier compressed decision, which costs (O(n\log(b_j+2)/b_j)). The product is
\[
O\left(n\frac{\log(b_j+2)}{b_j} b_j^{3/8}\right)
=O(n/b_j^{1/2}),
\]
for sufficiently large constant (b_j); it sums to (O(n)) over stages. Independent partition construction and all symbolic computation exclusive of tests cost (O(n)) each stage, hence (O(n\log^*n)). Keep earlier fragment records while preprocessing the next partition, then free earlier ones. Brackets only narrow, so the earlier decision remains valid for all threshold tests in later preprocessing. Final stage uses size at least (B), as in Section 7, and complete symbolic full-tree optimization costs (O(n)) outside decisions and (O(n\log^3 n\log B/B)=O(n)) within calls. Exact center locations can be produced by a known numeric linear feasibility/center-reconstruction routine at the final optimum. This proves the stated bound.

## 9. Motivation for nested reuse

ESA 2017 Section 4 removes the remaining log-star factor for unweighted dispersion via nested fragment reuse, updating only relevant affixes of pruned caterpillars. Several facts survive the arbitrary radius slopes in our interval formulation: a node pruned across a fragment seam must be an interval containing the seam; intervals containing the seam overlap the first/last local interval, so they lie in the corresponding interesting affix. One may ignore keeping a hole candidate if its left endpoint is no farther right than the rightmost surviving fragment candidate's left endpoint (replace it with that candidate). Hence the jump summary need only inspect an affix and its preceding predecessor. Also, whenever two lists of affine functions are already ordered throughout a bracket, one can represent their crossing roots by two sorted matrices even if slopes differ. For predicate (f_i(\lambda)<g_j(\lambda)), store the first point in the closed bracket where the predicate holds (or upper sentinel for never; lower sentinel if already true), and similarly for its complement. Nested sets across row/column imply the two matrices are monotone; each actual crossing root occurs in one of them. Part II below gives the complete nested barrier and affix implementation, without requiring these crossing matrices.

## References

H. Wang and J. Zhang, An (O(n\log n))-Time Algorithm for the k-Center Problem in Trees, SoCG 2018, DOI 10.4230/LIPIcs.SoCG.2018.72, https://arxiv.org/abs/1705.02752.

B. Bhattacharya, S. Das and S. Dev, fixed-k linear weighted tree k-center, ISAAC 2019 / Theoretical Computer Science 2022, DOI 10.1016/j.tcs.2022.01.005.

P. Gawrychowski, J. Krasnopolsky, S. Mozes and O. Weimann, Dispersion on Trees, ESA 2017, DOI 10.4230/LIPIcs.ESA.2017.40, https://arxiv.org/html/1706.09185 . Sections 3.1–3.4 and 4 establish the good partition and unweighted accelerated parametric-search approach; the arbitrary affine comparison pipeline above is new relative to that paper.


---

# Part II. Linear-time nested caterpillar reuse

This part refines Part I to O(n) time, with no change to the input model or objective. All definitions and the affine comparison primitive from Part I remain in force. The proof covers the continuous case; the discrete companion separately gives the sub-sorting bound.

Use the canonical ball packing and work-efficient affine-comparison method from the continuous log-star proof. Credit Gawrychowski, Krasnopolsky, Mozes and Weimann, Dispersion on Trees, ESA 2017 (https://arxiv.org/html/1706.09185), especially Section 4's nested good partitions and affix reuse. New here is arbitrary weighted-ball clearance, the affine comparison-layer implementation, and the two monotone barriers that give robust affix reuse even with arbitrary radius slopes and certain-ball collisions. Wang–Zhang SoCG 2018, https://arxiv.org/html/1705.02752, explicitly identified weighted implicit sorted matrices as the obstacle to linear time and suggested a sorting lower bound; we do not construct those matrices.

## Good partitions and the hierarchy (explicit convention)

For completeness, a good partition of a rooted binary tree into O(n/s) fragments of O(s) vertices is obtained as follows, for any integer scale s>=1. Call a vertex large if its rooted subtree has at least s vertices. Large vertices induce a rooted tree; its leaves have disjoint rooted original subtrees, each of size at least s, so there are O(n/s) large-tree leaves and hence O(n/s) large-tree branching vertices. At the leaves of this large tree, detach their small child subtrees as individual fragments and leave the large leaf as a singleton junction if needed. Make every large-tree branching vertex a singleton junction. The remaining large vertices form O(n/s) unary chains; attach to each chain vertex its small off-chain subtree, of size <s. Each resulting item has size at most s. Break the chain into consecutive pieces by accumulating at least s vertices, except for its terminal remainder. Each piece has size <2s and the total number of pieces is O(n/s). These pieces are ordinary one-hole fragments (a rooted subtree with a lower rooted subtree removed), small hanging subtrees are no-hole fragments, and singleton junctions may have two child boundaries and are combined by the constant-time local packing rule. This convention makes explicit the singleton junctions used in Lemma 2 of Gawrychowski et al. (ESA 2017). If no vertex is large, use one fragment. The construction is a constant number of tree traversals and hence linear.

Apply this repeatedly to the contracted rooted binary tree of old fragments, at contracted size parameter a constant times B^4/b^4. One-hole fragments are unary nodes, no-hole fragments are leaves, and junction nodes are single original vertices of degree two in the contracted rooted tree. Thus new ordinary fragments are unions of old fragments and have one or zero holes; new junctions remain singleton original host vertices. Choosing a sufficiently large absolute partition constant at each level gives at most O(n/B^4) new fragments, with each original size at most C^j B^4 after j levels. Since the scale grows as B=2^(b^(1/8)) from a sufficiently large constant, C^j<=B for every such level (increase the base constant to absorb finitely many initial levels). Hence size O(B^5). The partition construction costs O(n/b^4) per level, sums linearly, and has no boundary-count exception because actual merges stop with B<=n^(1/8). These properties are precisely the nested-partition properties needed below. Singleton junctions are handled by a constant-time local canonical packing merge; if they lie on a larger spine, any other branch is a separately summarized hanging group. The original degree can first be reduced using zero-length dummy edges without demand, preserving distances and not creating new distinct center locations.

## 1. Coordinates, fragment summary, and barriers

Root the original tree; let depth(x) be weighted distance from root. Every fragment spine follows an ancestor–descendant path, so use **absolute root-depth coordinates** on it. A candidate ball centered at u with spine attachment x has
    L = depth(x) + c_x(u) = depth(u) - lambda r_u,
    R = depth(x) - c_x(u) = 2 depth(x) - depth(u) + lambda r_u.
These endpoints are affine in the parameter lambda; their mean is the fixed attachment coordinate. A permanent certain ball at attachment x has clearance c>0 and contributes the two affine bounds depth(x)+c and depth(x)-c. All candidates remaining in an inactive fragment are geometrically nonempty intervals, compatible with all permanent certain balls, and have strictly increasing L and R in spine order (duplicates are pruned deterministically). All permanent certain are pairwise disjoint. Their count and nearest certain identity to each boundary suffice for exterior interactions.

Define the two **barriers** of this fragment:
    A = min(min_i R_i, min_certain (depth(x)+c)),
    B = max(max_i L_i, max_certain (depth(x)-c)).
An empty minimum/maximum is +infinity/-infinity. The first and last surviving candidate and the nearest permanent certain to top/hole determine A and B in constant comparisons, after shifting the recorded clearances by the boundary coordinate. If the top/hole coordinates are a<=b, then A>=a and B<=b.

Call a fragment fresh if A>=B. Then every candidate contains a point in [B,A], because every L_i<=B<=A<=R_i. Therefore every nonempty candidate prefix has greedy packing count 1, and its best interval is its last one. Fresh fragments need no per-candidate prefix DP records.

For any nonfresh fragment define its **effective prefix affix** to be intervals with L_i<=A, and its **effective suffix affix** to be intervals with R_i>=B together with the last interval with R_i<B if any. The latter extra interval is the predecessor. Candidate lists are maintained as ordered balanced binary sequence trees (subtree counts, predecessor/successor pointers), supporting prefix/suffix cuts, ordered concatenation, and endpoint binary search in logarithmic time. The roots store baseline counts and the two nearest permanent certain identities (top and hole), and A,B as selected affine quantities. Fresh blocks need only the candidate list. A nonfresh block stores, for every effective suffix node i, the greedy count q_i for candidates through i (not including the permanent certain count) and the first selected interval f_i in its packing; if that first interval contains the top a, store the second selected interval too, if it exists. This suffices for a top canonical summary because at most one selected candidate can contain a, and any subsequent chosen interval has positive top clearance. Effective prefix affix nodes require no q record for their old-block local solution, since L_i<=A<=R_first implies their whole prefix is pairwise overlapping and hence has count 1.

All stored identities, order, counts, and sign decisions are fixed throughout the current parameter bracket; their real values remain affine in lambda. An actual summary at query lambda computes them numerically. Keep the original tree and demand data to reconstruct centers at the end by FTEST0 of Wang–Zhang.

## 2. Why the effective suffix suffices for every jump

Let hole coordinate be b. Its supplied canonical solution has nearest certain clearance v>0 (or infinity), and optional candidate clearance u<=0 (if present). Every fixed certain ball inside the fragment is compatible with hole certain balls. The surviving candidate prefix compatible with all hole certain satisfies R_i<b+v. Since b>=B, this prefix's last interval, if nonempty, is a stored effective suffix node (possibly its extra predecessor). In particular the full list's last interval is always represented.

If keeping the hole candidate, set L_ext=b+u. It is only allowed if compatible with every fragment permanent certain, requiring L_ext>depth(x)-c for each. We may also assume L_ext>max_i L_i, without losing lexicographic optimum:

* If the last candidate is compatible with the hole certain, and L_ext<=L_last, then replacing the retained hole candidate by that last fragment candidate preserves cardinality, preserves compatibility with all selected earlier fragment candidates (their R<L_ext), and cannot decrease top clearance. It also preserves compatibility with all hole certain and all fragment certain. On equality choose the dropped-hole alternative, so it is safe to ignore keeping.
* If the last candidate was excluded by hole certain, then R_last>=b+v, so L_last=2 depth(attachment_last)-R_last<=b-v. Internal compatibility of the hole candidate with its hole certain gives u+v>0. Hence L_ext=b+u>b-v>=L_last.

Thus if keeping the hole candidate can improve the answer, its cutoff L_ext is strictly larger than B. The prefix of compatible fragment candidates when retaining it has R_i<L_ext as well as R_i<b+v; binary search obtains its last index in the effective suffix. Retrieve q_i and its first/conditional-second witness or, for a fresh block, the trivial one-interval summary. Test the drop/keep cases by total count then top clearance; combine baseline count and nearest certain identities as in the continuous log-star proof. Complexity O(log(size+2)) per inactive fragment. The effective suffix records alone suffice, not all prefixes. Empty candidate list is immediate.

## 3. Combining consecutive old spines without scanning their interiors

Consider a new spine formed by concatenating old blocks (possibly including singleton blocks for newly summarized hanging groups and expanded old active fragments). All coordinates are absolute, so there is no translation of lists. Before merging, each old block has its own pruned sorted candidate list and fixed certain summary. All certain over all blocks remain fixed and mutually disjoint; their total count sums. Candidate collisions with certain in the same old block were already eliminated. Cross-block candidate deletions are computed **against all the old candidate lists before any deletions**; this is important for future witness repair.

For each old block j, find:
* maximum L among candidates in strictly earlier blocks, via a prefix maximum of each block's last L;
* minimum (R,-attachment coordinate) among candidates in strictly later blocks, via a suffix minimum of each block's first R (tie refinement within duplicate coordinate groups as in the log-star proof);
* maximum (depth(x)-c) among earlier permanent certain, and minimum (depth(x)+c) among later permanent certain, by corresponding scans of their extrema.

Any interval of j contains an earlier candidate iff its L is no larger than the earlier maximum L. It contains a later candidate iff its R is larger than the later minimum R, or equal and the later attachment coordinate is larger. The identity L+R=2 depth(x), with nondecreasing attachment order, proves both. Equal identical intervals keep the earlier one. Collisions with earlier certain occur iff L<=the earlier maximum depth(x)-c, and with later certain iff R>=the later minimum depth(x)+c. All these deletions are therefore a prefix and a suffix of j's old list. Compute their endpoints by binary search, with the comparison layers synchronized across all old blocks. Prefix/suffix scans have O(number of blocks) work and logarithmic affine-comparison depth in the new fragment size; binary searches have O(number of blocks * log old block size) work and logarithmic depth. If removals overlap, the list becomes empty.

Deleting containment and collision candidates against original lists is valid even if a containing interval is removed in favor of another interval that itself collides: any interval containing a smaller candidate that collides with some certain also collides with that certain. Indeed collision is equivalent to the pertinent endpoint reaching beyond its certain clearance bound; containment only increases reach in both directions. More generally containment chains end in either a surviving candidate or a colliding candidate, and in the latter case the whole chain is colliding. The containment tie order is acyclic (strict containment or equal interval of earlier index). Thus no possible maximum packing is lost. After cuts, concatenate surviving lists by length-aware balanced-tree joins, O(log new fragment size) each. The combined list is again in geometric L/R order. All removed candidates were in the old (possibly unstable) prefix L<=old top or suffix R>=old hole: an external earlier candidate or certain has its relevant L or depth(x)-c no greater than the old top, and a later candidate or certain has R or depth(x)+c at least the old hole.

Compute the new baseline nearest certain identities to each boundary by minima of the old summaries translated by how far the boundary lies along the spine. Compute new A,B from the surviving first/last and these minima. The barriers are monotone over the merge:
    A_new <= A_old and B_new >= B_old for every child block.
Proof: all certain survive. If a candidate was deleted by containment, a contained interval has larger/equal L and smaller/equal R. If it was deleted by collision with a certain at x of positive clearance c, its endpoints obey L<=depth(x)-c and R>=depth(x)+c. For collision to the right the R inequality is direct and L=2 depth(attachment)-R <=depth(x)-c; for collision to the left the L inequality is direct and R>=depth(x)+c. Following containment chains reaches a survivor or a collision witness. Thus every deleted candidate's L is dominated by some new B contribution, and its R by some new A contribution. This proves monotonicity even if no candidates survive. No previously nonfresh block can become fresh on a containing spine.

Every surviving later interval of the merged spine has L>B_old for any strictly earlier old block: otherwise it is contained-pruned by the earlier block's original maximum L, or collides with its certain. Conversely any surviving earlier interval has R<=A_old of every later old block, with equality only harmless for duplicate ties (a certain inequality is strict). As a result at most one nonfresh old block can contribute any interval to the new effective prefix, and at most one can contribute to the new effective suffix excluding the extra predecessor. E.g., if nonfresh old block j contributes a prefix interval, then any later survivor has L>B_j>A_j>=A_new, hence cannot contribute. The symmetric argument applies to the suffix. The extra suffix predecessor may contribute one extra block/node.

The new effective prefix uses only child effective prefixes. The new suffix uses only child effective suffixes including predecessors. The monotone barriers give this except possibly the extra predecessor: if an old interval i was below old B and before its old predecessor z, then z cannot be cut from the old suffix (R_z<B_old<=old hole); if z is cut from the old prefix then i is cut too. Thus whenever i survives, z also survives, lies below new B>=old B, and prevents i becoming a new predecessor. In consequence a surviving record that ceases to be relevant (not in either affix) cannot later reappear in an affix on larger nested spines.

## 4. Repairing greedy counts and witnesses of affix nodes

If the new block is fresh, no per-node repair is necessary: every prefix is at most one selected candidate as before. Otherwise iterate over all surviving effective prefix and suffix nodes of its old blocks. For a fresh old block use its entire surviving list where needed, with local prefix count 1. A nonfresh old block already stores suffix counts and their first/conditional-second witnesses, and old prefix counts are 1. We need temporarily repair old affixes even if their nodes become irrelevant in the new block; later retain only new suffix records.

First determine the **previous-block predecessor** for every surviving old-prefix anchor i (L_i<=A_old). All candidate intervals earlier than i in the same old block overlap it since their R>=R_first>=A_old>=L_i. Hence a prior compatible interval, if any, belongs to a strictly earlier block. Its last valid index in such a block belongs to the earlier block's old suffix or its predecessor because L_i>B_earlier; this follows from the cross-deletion property above. Thus the global prior predecessor is in the union of old effective suffixes (with predecessors). After pruning, this union's R list is sorted on the new spine, and the prefix-anchor L list is also sorted. Merge these two lists by the linear-work, logarithmic affine-comparison-layer merge primitive to find, for every prefix anchor i, the last suffix-list node j with R_j<L_i. It is guaranteed to precede i's block, as argued. Use empty sentinel if none. This merge need not inspect any interior nodes.

Process old blocks in spine order. All prior-block suffix counts and witnesses are known. For its surviving effective prefix anchors i, their new prefix greedy solution consists of the prior greedy solution ending at the found predecessor, followed by i. This gives q_global(i) in constant integer work. Store first witness and second witness only when the first contains the new top, as explained below. All these anchor repairs resolve only one further affine-comparison layer (top classification) if necessary.

For a surviving old-effective-suffix node i, let its old greedy prefix count be q and its first chosen interval be f. Its old greedy chain after f is unchanged until reaching the first pruned node: only prefix/suffix of the old candidate list were cut, and i survives. There are two cases.

1. f survives. No earlier interval in the old block can be compatible with f by definition that f is the first of its old greedy chain. If L_f<=A_old, f lies in the old effective prefix; its repaired prefix solution just computed includes f and optimal preceding-block intervals. If L_f>A_old, then A_old is necessarily the minimum depth(x)+c of a permanent certain (since f has no compatible old predecessor and hence L_f<=R_first). Every previous surviving interval is compatible with all old permanent certain, so R_prev<A_old<L_f; therefore its global predecessor is simply the last surviving candidate of the entire preceding blocks. Build the repaired prefix at f by appending f to that entire preceding prefix. In both subcases append the old tail of q-1 selected intervals after f; no old internal ranks change. Thus q_global(i)=q-1+q_global(f).

2. f was cut. It cannot be in a pruned suffix because i>=f survived; so it was pruned from the old unstable left prefix and L_f<=old top. If q=1 then i=f would have been deleted; hence q>=2. The old second chosen interval g is stored (f was a candidate w.r.t. old top), and g survives: L_g>R_f>=attachment(f)>=old top excludes a left cut, while a right cut removing g would also remove i. Any previous surviving interval j satisfies R_j<=R_f, even though f was removed, since otherwise j with earlier center would contain f and would have been marked for deletion in the containment-against-original-lists pass. Therefore R_j<=R_f<L_g, so all preceding surviving candidates are compatible with g. Nor is there any surviving compatible old predecessor of g: f was its old last compatible predecessor and cutting it from a prefix cuts all earlier ones. The new prefix solution prepends the entire previous-block greedy solution to the old chain without f, starting at g; count q_global(i)=q-1+q_previous.

First/conditional-second witnesses of concatenated solutions are maintained in constant work. If the preceding prefix is nonempty, take its first, and if needed its conditional second; if it had only one candidate and requires a second, use the first retained old interval. If the preceding prefix is empty, take the first retained old interval. In case 1, if that interval contains new top then it also contained the old top, hence the old conditional second was stored. In case 2 the first retained old interval g has L_g>old top>=new top, so it is positive and no second witness needed. All needed top containment decisions compare an affine L to a fixed depth. They can be batched by first performing the integer count/witness structural repair using a conservative optional pair: carry the first and an already known valid next if available. Then decide which pairs to keep in one parallel layer; a missing next with total count>1 is possible only when the known first is positive at new top. This ensures no dependence of the count repair on unresolved classification at successive blocks. In other words, compute first and second-if-available for every needed node using only old stored pairs and preceding known structural pairs, then simultaneously resolve the new-top sign to discard second data for positive first. The proof above inductively guarantees a missing second is never needed for a nonpositive first.

The last surviving interval of every old block belongs to its old effective suffix if nonempty or the old predecessor: a suffix removal only removes intervals with R>=old hole>=B_old, hence the predecessor below B_old survives unless a left cut deletes it together with all earlier intervals. Thus the entire preceding-prefix witness needed in both cases is always known by the time the next block is processed. This also covers a completely empty old list.

All affine comparisons in this repair are the anchor/suffix merge and at most constant additional layers; all counts and pointer propagation otherwise use O(number processed affix nodes) work without parameter comparisons. At completion retain only new effective suffix's repaired records; its membership and extra predecessor are found by binary search using the new barrier. Effective prefixes again need no permanent q records, only interval identities. This constructs a valid new compressed jump structure.

## 5. Amortizing affix work

Use the nested good partitions of ESA 2017 Lemma 4: at scale b_j the number of fragments is O(n/b_j^4), each contains O(b_j^5) original vertices, and the next partition contracts the current fragments and repartitions that tree. We use growth b_{j+1}=min(B_final,ceil(2^{b_j^(1/8)})) with B_final=ceil(log(n+2)), starting from a sufficiently large constant scale; the same proof gives size O(b_j^5) because the accumulated constant factor alpha^j is dominated by b_j. For the capped last step choose B_final or just stop at the previous scale if too close; one may instead allow uncapped overshoot to the next scale if it exceeds n, then use whole-tree final symbolic optimization with prior query. For cost bounds below the only potentially problematic term with a capped small growth ratio is the repeated-affix charge n*b^5/B^4. Avoid such a capped merging step: use the first **uncapped** b_j that is at least log(n+2), provided it is <=n; otherwise the prior b_j is already sufficiently large (for n sufficiently large, if 2^{b_j^(1/8)}>n, then b_j>(log n)^8, which is >log n, contradicting first crossing). Thus uncapped b_j reaching log n is at most n for asymptotically relevant n. Good partition may have a single fragment at final scale; if b_j^4>n, original tree itself is a good fragment (size <=b_j^4, count 1, replace n/b_j^4 by 1). In that case the total count-based bounds with prospective B can instead use a terminal whole-tree symbolic computation at previous scale if previous b_j is already >= (log n)^(something sufficient); see Section 7 for an explicit cap-safe choice. No capped step with B close to b is needed.

The affix repair scans each old candidate record only if it belongs to a fresh block merging into a nonfresh one or to a nonfresh block's effective affixes. A surviving candidate record's nonfresh status never reverts along a nested spine. Charge the first fresh-to-nonfresh scan to the record (once). For a nonfresh record scanned in current merge, if it ceases relevant, charge to irreversible loss of relevance; if deleted, charge to deletion. If it remains relevant, by Section 3 it must lie in one of at most two contributing **nonfresh** old blocks per new spine, plus its one extra predecessor. Each such old block has O(b^5) records since records are represented demand identities, at most a constant per original host vertex. Thus repeated surviving nonfresh-affix work in one scale is
    O(number of new blocks * b^5) = O(n b^5 / B^4)
for scale b to B (or O(b^5) if only one new block). Under exponential-root growth this sums to O(n/b) per ordinary step. All initial demand-record creations are O(n); later creations from newly summarized hanging groups and active pieces are addressed in Section 6 and total O(n). Hence total affix scans O(n).

Cross-pruning and joining costs O(number old blocks * (log b + log B)) independent of affix lengths, plus every marked active piece's explicitly expanded size. Since old fragment count is O(n/b^4) and log B=O(b^(1/8)), these costs sum O(n). This also covers binary search to determine barrier affix membership and metadata, and constructing nested partitions on contracted fragment trees.

## 6. Hanging subtrees and newly active pieces; exact reduced-ball semantics

We must not reconstruct all original off-spine vertices at each scale. An old inactive fragment whose spine now lies entirely off the larger fragment's designated spine is about to be summarized as part of a hanging subtree. Use its existing representation to build a reduced metric tree: keep its two boundary vertices and the projection vertices of its surviving candidate intervals, in spine order, joining by their original distances. Keep at most two permanent certain representative balls, namely nearest to each old boundary, and their projection vertices, inserted into this coordinate list. Represent each retained ball by an artificial twig of length equal to the original distance of its demand center to its projection vertex, with original inverse weight r at its leaf. The boundaries are attached to adjacent old fragments in their original order. Deleted interior spine vertices are not needed for continuous candidates; distances between retained attachment vertices remain exact. The old fragment's full permanent certain count stays as an additive fixed counter, not merely the count of its two representatives. For exact bookkeeping, count each distinct retained certain representative once as an obligatorily selected record, and assign the additive counter (old permanent certain count minus number of distinct representatives). This avoids double counting and lets ordinary packing cardinality include represented certain balls. Baseline representatives are always selected: they begin at their own synthetic leaf, become positive at their projection on the skeleton, and cannot be deleted by any higher-level candidate exchange.

This representation is exact for all choices of surviving candidate balls. Inside the old fragment every candidate is already compatible with all permanent certain and same-group artificial via-spine distances can only be larger (for distinct groups via-spine distances are exact). Every outside demand center interacts with old balls through one of the two old boundaries; compatibility with all old permanent certain is exactly compatibility with the nearest representative at that boundary, because its side clearance is positive and distances through the boundary add. Thus omitted baseline certain impose no further restrictions on outside balls. Their minimum clearance to any external attachment is likewise represented by one of the two boundary minima. All permanent certain representatives from distinct blocks are mutually compatible, since they are positive at their respective projections along the reduced host tree. This reasoning permits treating retained old candidates as the only optional demand balls, and baseline count plus representatives as a fixed selected set. A retained candidate can be chosen or omitted freely subject to compatibility. Every such choice lifts by including the original baseline certain of each old block and the selected original candidates; conversely Section 3 of the log-star proof canonicalizes arbitrary external packings to this representation. A newly summarized hanging subtree's attachment is external to every old block it contains (nested boundaries), hence its optimal minimum-clearance witness also agrees with the true original baseline set.

At an internal skeleton point of this reduced tree, an omitted certain may have smaller clearance than both representatives. No claim of preserving summaries at all internal original points is necessary. We solve the **reduced** packing optimization, which is exact as a set system on optional balls with fixed baseline counter and external minimum-clearance witnesses. To run the affine heavy-path pipeline, attach representative twigs only as leaves and never use them as heavy edges; forcing skeleton spines rather than leaf edges changes heavy-depth by at most one. Each representative is positive at its projection and at all other skeleton points, hence it always remains a certain and can never be removed by the canonical group exchange (a ball blocking a certain must reach the attachment). Its fixed count is carried by the integer counter of its originating block; hidden baseline balls require no additional compatibility tests. This executes the same greedy-summary algorithm with existing certain constraints and additive counters. The canonical exchange proof and interval pipeline allow this case: fixed certain are already mutually disjoint, can never be the deleted outside candidate, and their minima suffice. The total count output equals hidden baseline count plus selected optional demands; the reported nearest certain identity at the final attachment is exact. If duplicate representatives coincide, retain one constraint witness but the additive counter unchanged. Therefore collapse of an entire newly hanging subtree yields just its two summary identities and its total count, with no loss.

To construct a new fragment, use the old contracted fragment tree. The old fragments whose top/hole lie on the new spine remain as existing blocks; all old fragments in each hanging component are expanded **only into the reduced representation** above. Previously active old fragments are expanded into their original host subtrees (there are few). Run the symbolic heavy-path pipeline on every hanging component of these reduced trees to obtain its canonical summary. These create at most a constant number of new records per hanging component, inserted as singleton blocks at its attachment on the new spine; where an old active block lies on the new spine, force its own top-hole path and preprocess it directly via the same original-host pipeline into a small caterpillar block. New hanging groups and active pieces do not create extra global depth beyond O(log B) inside a size-O(B^5) larger fragment. New singleton blocks may share coordinates; the deterministic interval tie rules already cover this.

Work is O(number expanded reduced records + original size of active old fragments). Every candidate record expanded into a hanging subtree ceases to be a record of a larger spine; all but at most one selected candidate identity and a nearest certain identity collapse into the new counter. Charge expanded records to their permanent disappearance, considering the new summary records new creations. New summary creation counts at most O(number old fragments) per scale; explicitly expanded active pieces have total host size O((n/b^9)*b^5)=O(n/b^4). Thus total such work and record creation is O(n). If a new fragment becomes active because a comparison was left unresolved, abandon its tentative representation and retain its original host fragment for numeric decision; any expansions/scans that cannot be charged to permanent removal are bounded by this active new fragment's size. With active quota in Section 7, total such exceptional size at each scale is O(n/B^4), summing to O(n). Empty/hole-free fragments are treated as ordinary leaf blocks, and all original host vertices remain available for final center reporting.

## 7. Comparison scheduling, exact time bounds, and final optimization

Start at a sufficiently large absolute constant b_0. Nested partition Lemma 4 of ESA 2017 gives O(n/b^4) fragments each of size O(b^5) (unless n small, handle directly). At the base level run the log-star symbolic preprocessing, using the ordinary O(n) numerical packing decision; constant b means a constant number of feasibility calls. At every later level b->B use the old compressed decision which costs O((n/b^4) log(b+2)) on the current bracket, plus the same order for old active fragments (see below).

Within a larger fragment, each operation of the off-spine symbolic pipeline and the affine affix merge uses only O(log^2(B+2)) parameter-comparison layers overall: off-spine heavy decomposition depth O(log B), each heavy path O(log B) affine-comparison layers; active old pieces likewise; cross-block extrema scans and binary searches O(log B) layers; sorted affix merge O(log B); constant extra sign and barrier membership layers. All purely structural/index/count work runs sequentially in between those layers as necessary. All comparisons in one such layer across independent larger fragments can be batched. An affine comparison root explicitly computed inside the bracket is resolved by the old compressed decision. Repeated median selection shrinks unresolved roots geometrically with total linear nondecision work. Stop a layer when at most floor(n/B^12) roots remain, and mark every involved larger fragment active. There are at most O(log^2 B) layers, hence O(n/B^9) active larger fragments for sufficiently large B (if quota 0, none). This is exactly the required invariant: each active fragment size O(B^5), hence total active host size O(n/B^4). Its decision can use ordinary bottom-up packing at received hole summary. Inactive jumps cost O(log B); full compressed decision at the new layer is O(n log(B+2)/B^4).

Each layer takes O(log(B+2)) old feasibility tests: if h=O(n) comparisons and quota floor(n/B^12), then log(2+h/(quota+1))=O(log(B+2)); if quota 0 then n<B^12 and same bound holds. The comparisons may be fewer, no issue. Outside calls their total cost is the actual linear-amortized work of Sections 3–6, since each comparison object resolved by geometric median filtering is examined O(1) total times. Even in a stage containing many active large fragments the extra expanded host size is bounded by the quota. The worst ordinary stage has O(n) comparison objects except constant overhead, which suffices for test count.

Use uncapped growth B=ceil(2^(b^(1/8))) while b<log(n+2), but **if prospective B would exceed n^(1/8)**, stop preprocessing at b and use the final whole-tree symbolic calculation directly. Indeed in this case b^(1/8) >= (log_2 n)/8 minus an irrelevant constant, so b>=Omega(log^8 n), which already greatly exceeds the target log n. For asymptotically large n, before first crossing of b>=log n the prospective B cannot exceed n^(1/8); this rule merely prevents small-size edge cases. If b reaches log(n+2), stop preprocessing. Thus every actual merge has B superpolynomial in b, B<=n^(1/8) (so n/B^4>=sqrt(n) and partition size bounds have no one-fragment exception), and no problematic cap close to b. Constants b_0 and finitely many small n can be absorbed by direct algorithms. Number of scales is O(log* n), but by choosing b_0 sufficiently large, growth doubles each time and B dominates every fixed power of b. Time for feasibility calls at one scale is
    O(log^3 B * n log b / b^4)
    = O(n log b / b^(4-3/8))
    = O(n/b^2),
which sums to O(n). Ordinary partition/joins/scan work is O(n) **across all scales**, by Sections 5–6. Old/new data structures are freed as soon as no longer needed; candidates stored once per live fragment, affix witnesses constant-size, structural trees linear-size, and temporary arrays linear in processed records. The original tree plus at most two consecutive live fragment partitions and their reduced representations occupy O(n) memory.

After the final compressed test is available with b>=Omega(log(n+2)), run the full-tree symbolic pipeline on the original tree (Section 4 of log-star proof), now with quota 0. It uses O(n) ordinary work and O(log^3 n) compressed feasibility calls at O(n log b/b^4) each, total O(n) because b>=log n. All comparisons made in a bracket of the exact optimum can be resolved by median threshold tests with three-way feasibility/infinitesimal below evaluation as in the earlier proof. If equality were never detected, the full-tree packing cardinality would be fixed throughout a strict open bracket containing both feasible and infeasible values, contradiction. Thus the exact optimum is recovered. Run known Wang–Zhang FTEST0 once at it to output centers in O(n).

This completes O(n) deterministic time and O(n) workspace for general continuous weighted tree k-center, without assuming bounded slope diversity or fixed k.

## Verification scope

The following fixed-parameter checks were run on independently generated small instances. They support the combinatorial invariants but do not substitute for the asymptotic proof or independent human review.

* 50,000 multi-block caterpillar tests, including exact endpoint ties and duplicate spine coordinates, checked the monotone barriers, affix closure, and all repaired greedy chains against direct recomputation. Both geometric and discretized compatibility were tested.
* 100,000 tests checked the cross-block extrema prefix/suffix deletions against direct all-pair containment and candidate-certain collision deletion.
* 7,000 small random trees were exhaustively enumerated for maximum ball-packing cardinality and best clearance, comparing the original set system with canonical fixed-certain groups, in both continuous and discrete models.
* 5,000 random partitioned spine trees were tested against exhaustive packing enumeration after replacing each old block's certain baseline by two nearest-boundary representatives plus the fixed count. Both continuous and discrete models were tested.

These tests concern the mathematical primitives; no claim is made here of a production implementation or independent peer review. The exact discrete sub-sorting algorithm is given separately.


<a id="discrete-proof"></a>

# 第二章　离散中心

# 离散带权树 k-center 的线性时间候选证明

**研究稿，2026-12-26。** 本文给出一个自包含的算法及证明，尚未经独立同行核验。文中的「顶点」始终指允许放置设施的树顶点及同位置的零长副本。证明中的辅助树只用于推导状态公式。

## 定理与突破口

设 $T$ 有 $n$ 个顶点，边长为任意非负实数。各需求位于顶点，权重 $w_u>0$ 任意，可允许无需求的结构顶点。给定整数 $k\ge1$，有确定性算法在 $O(n)$ 时间、$O(n)$ 空间内求得

\[
 \lambda^*=\min_{S\subseteq V(T),\,1\le |S|\le k}
         \max_{u\text{ 有需求}} w_u\,d(u,S)
\]

和一组达到它的原树顶点。空需求集的值约定为零。采用精确实 RAM，实数只用四则运算和比较，另有通常的数组索引和计数。没有对 $k$、权重种数、权长比或精度的限制。

已有本地离散稿用一轮线性工作把主链的全部端点与全部顶点归并。即使候选的重复处理已受控制，重新扫描全部合法设施仍可能在每个尺度花费线性工作。本文消去这项费用的办法如下。

1. 保留几何端点 $L,R$ 处理包含和外部约束。设 $A$ 为最小的右约束，$B$ 为最大的左约束。用链上实际顶点分别向下、向上取邻，得到 $P=\lfloor A\rfloor_H$ 和 $Q=\lceil B\rceil_H$。仅当 $P\ge Q$ 才整块免做前驱修复。
2. 候选和顶点各有同一对边界限定的前缀、后缀。跨块前驱只求一个秩，即后一个区间的左端点所能到达的最浅顶点 $t$。前一区间与它分离当且仅当 $R<t$。求全部需要的 $t$ 时，所需顶点都在旧块的顶点前后缀内。
3. 如果新块需要修复，则在所有已经修复过的子块中，至多一个还能向新前缀贡献顶点，至多一个能向新后缀贡献顶点。候选有同样的界，外加一个前驱。这给出两类记录的联合线性摊还。
4. 主链转为侧枝时，把原来保存的整条物理链及每个顶点的局部输入展开一次。已经折叠的侧枝保持折叠。这样无须证明删掉某些合法设施后离散装包保持不变。

第 1–3 节给出固定参数语义和从头计算的方法。第 4–7 节是离散复用的核心。第 8–10 节给出数据结构、嵌套分块和端到端调度。第 11 节说明来源。

## 1. 一个数值状态，同时给出装包和中心

固定 $\lambda\ge0$，记 $r_u=1/w_u$，需求 $u$ 对应闭顶点球 $D_u=\{z\in V(T):d(u,z)\le\lambda r_u\}$。不相交的需求球称为一个装包。任何覆盖都至少需要与任何装包的大小相同的中心数。下面的递推同时构造达到下界的覆盖。

将树定根，记 $d(x)$ 为根深度。可先收缩零长连通块，同一点只保留最大权重，记下原顶点代表。再用零长边和无需求副本将出度化为至多二，所得树大小记为 $N=O(n)$。零长副本具有相同距离，任何解都能投回原树并去重。以下允许主链坐标相等。

### 1.1 状态及过边

对球 $D$ 和接口顶点 $x$，定义
\[
 c_x(D)=
 \begin{cases}
 d(u,x)-\lambda r_u,&x\in D,\\
 \min_{z\in D}d(x,z),&x\notin D .
 \end{cases}
\]
含 $x$ 时保留几何余量，不含时记录到**实际入球顶点**的最近距离。即使有零长边，第二种情形也严格为正。

若两个球的球心间路径经过 $x$，两球不交当且仅当两个 $c_x$ 之和严格为正。两正、两非正的情形直接可见。一正一非正时，从含 $x$ 的球心到另一个球内任意点必经 $x$，检查后者离 $x$ 最近的顶点即可。另有一个不要求路径经过 $x$ 的单向事实，若 $E$ 含 $x$ 且 $Y$ 和 $E$ 不交，则 $c_x(Y)>-c_x(E)$，否则三角不等式使 $Y$ 的最近点也在 $E$ 中。

一组在 $x$ 挂接的需求，其状态 $(p,m)$ 取最大装包数 $p$，再在大小为 $p$ 的装包中最大化最小 $c_x$，所得值为 $m$。空组用 $(0,+\infty)$。球按全树定义。组内球心通往外部的路径均过接口。对从子顶点 $x$ 到父顶点 $y$ 长为 $e$ 的边，大小不变，$m$ 变为
\[
 U_e(m)=
 \begin{cases}
 e+m,&m>0\ \text{或}\ e+m\le0,\\
 e,&m\le0<e+m.
 \end{cases}
\]
最后一行中，父顶点已不入球，最近入球点是子顶点。这个变换对单球成立且单调不减，故与有限集合上的取最小和取最大可交换，适用于最优状态。

### 1.2 同点合并

将各子树状态提升到 $x$，把本点需求作为 $(1,-\lambda r_x)$ 加入。各非空组的球心分处不同下支或就在 $x$。计算
\[
 s=\sum_i(p_i-[m_i\le0]),\quad
 C=\max_{m_i\le0} m_i,\quad D=\min_{m_i>0}m_i .
\]
若无正项取 $D=+\infty$。有 $C$ 且 $C+D>0$ 时返回 $(s+1,C)$，其余返回 $(s,D)$。

**证明。** 对组 $i$，正间隙球最多取 $p_i-[m_i\le0]$ 个，由最优状态的定义得出，且其规范最优装包恰好有这么多正球。各组这些球可以同时取，此外全局最多有一个含 $x$ 的球。要达到 $s+1$，该球所在组必须满足 $m_i\le0$ 且取满 $p_i$ 个，故它的间隙至多为 $C$。每个 $m_i>0$ 的组也须取满，其最小间隙至多为 $m_i$。

取提供 $C$ 的规范装包中的非正球。所有 $m_i\le0$ 的组的规范正球间隙都严格大于 $-m_i\ge-C$，这是上面的单向事实。因此 $C+D>0$ 时确能取到 $s+1$，且最小间隙最优。若 $C$ 存在但被拒绝，提供 $D$ 的满组阻止取到 $s+1$。此时规范正球并集最小间隙为 $D$，任何同样大的全正装包必须取满提供 $D$ 的组，带非正球的装包也不能改进。无 $C$ 时所有组均取满，结论直接成立。空组按约定处理。证毕。

### 1.3 恢复中心

数值递推时可同时保留已经放下的中心，维护以下不变量。

- $m>0$ 时已有 $p$ 个中心覆盖全部组内需求，到接口的最近中心距离为 $m$。空组遵循无穷约定。
- $m\le0$ 时已有 $p-1$ 个中心，均离接口严格大于 $-m$。所有尚未覆盖的需求都能到达接口，且从接口再走至多 $-m$ 的任意顶点仍能覆盖它们。至少一个待覆盖球在接口的几何余量恰为 $-m$。

过边时若 $m\le0<e+m$，在子顶点放一个中心，其他情形直接上传。同点合并时，所有含待覆盖需求的组中最小余量为 $-C$。若 $D\le-C$，最近的已放中心覆盖全部待覆盖需求。若 $D>-C$，提供 $C$ 的组内至少一个余量恰为 $-C$ 的需求仍未被覆盖，因为组内原来未覆盖且其他组到它必经接口。此时全部已放中心都离接口严格大于 $-C$。这验证了两个不变量，包括跨边后余量和最近距离的更新。最后若根有待覆盖需求，在根放一个中心。所得中心数等于根装包数，故可行当且仅当该数不超过 $k$。一次遍历花费 $O(N)$，只在最终参数需要实际输出中心。

## 2. 将主链化为带固定约束的离散区间

主链是从祖先到后代的一条路径，首末顶点深度记为 $a,b$，它的全部顶点深度按路径顺序组成 $H$。后文也用 $x$ 表示挂接点的深度。各个非链向下分支在其挂接点有一个已提升的状态，本点需求也作为单独的组。链尾的外来输入可在查询时作为另一组。下文给出与逐顶点递推等价的整链计算公式。

### 2.1 每个非空组只需一件代表

把每个 $(p_i,m_i)$ 的 $p_i-1$ 计入独立加数，只留下 $(1,m_i)$。这不改变任何非空输入的第二坐标，且只使输出的第一坐标减少总加数。原因是过边不看计数，同点公式只在 $s$ 里使用计数，非空组经合并后仍非空。

固定参数，给每个 $(1,m_i)$ 作如下数学实现。

- 若 $m_i\le0$，在挂接点 $x_i$ 放一个半径 $-m_i$ 的球。它是候选，其未截断区间为
  \[
       L_i=x_i+m_i,\qquad R_i=x_i-m_i .
  \]
- 若 $m_i>0$，在 $x_i$ 接一条长 $m_i$ 的私有边，末端只有一个半径为零的球。它是固定约束，记作 $(x_i,c_i)$，其中 $c_i=m_i$。

两个构造在挂接点的状态恰为 $(1,m_i)$。第 1 节对任意固定非负半径都成立，故在这棵辅助树上做装包并加回总加数，得到原问题的精确状态。私有叶子只为证明服务。它们没有进入 $H$，算法也不会将中心放到这些叶子上。这样不需假定某组被省略的内部球对任意选取方案都没有作用。

有一个最优装包包含全部固定约束。若某个私有叶球缺席，加入它，必要时删掉唯一一个覆盖该叶的已选球。删掉的只能是候选，它也覆盖挂接点，在链首的间隙不大于 $x_i-a$，私有叶球的间隙是 $x_i-a+c_i$。交换不降低字典序目标，也不会删掉其他私有叶球。于是常数基数为
\[
 K=\sum_{i:p_i>0}(p_i-1)+\#\{\text{固定约束}\}.
\]
固定约束的两个极值记为
\[
 U=\min_{\rm fixed}(x+c),\qquad V=\max_{\rm fixed}(x-c),
\]
空集分别取 $+\infty,-\infty$。固定约束在链首的最小间隙为 $U-a$。

### 2.2 删减和顺序

候选 $i$ 碰撞一个固定约束 $(x,c)$ 当且仅当
\[
 L_i\le x-c\quad\text{且}\quad R_i\ge x+c .
\]
当 $x\le x_i$ 时只须第一式，当 $x\ge x_i$ 时只须第二式。两候选相交当且仅当它们在 $H$ 中有共同覆盖的顶点。若交点是私有叶子，则二者也都覆盖它的挂接点。

删除碰撞候选。再删除几何区间包含另一个候选区间的候选，相同区间保留顺序最早者。较小区间有不大的右端点、不小的左端点，将大区间换成它保持不交，亦不降低链首间隙。若以后延长主链或添加固定约束，包含关系仍在。若较小者撞上固定约束，较大者也必撞上。故可在任何旧删减的基础上继续删减。

按挂接点顺序排列候选，同点固定次序。恒等式 $L_i+R_i=2x_i$ 表明，对 $i<j$，若 $L_i\ge L_j$，则 $i$ 被 $j$ 包含，若 $R_i\ge R_j$，则 $j$ 被 $i$ 包含。删减后 $L,R$ 都严格递增，每个挂接点至多一个候选。使用原始顺序一次性打删除标记即可，因为严格包含和相同区间保留最早者所形成的替换链不会成环，终点是幸存者或碰撞者。

### 2.3 单向取秩和贪心证书

定义 $\lceil z\rceil_H$ 为 $H$ 中不小于 $z$ 的最小坐标，$\lfloor z\rfloor_H$ 类似。下文只在结果存在时使用。重复坐标的取值相同，顺序查询分别取第一、最后一个副本。对任一候选，定义
\[
 t_i=\lceil L_i\rceil_H,\qquad
 F_a(i)=\begin{cases} L_i-a,&L_i\le a,\\t_i-a,&L_i>a.\end{cases}
\]
$t_i$ 存在且不超过 $x_i$。$F_a(i)$ 是在链首的真实间隙，随 $L_i$ 单调不减。对 $j<i$，两候选不交等价于
\[
                         R_j<t_i.                 \tag{1}
\]
因为 $t_i$ 是 $i$ 能覆盖的最浅顶点，$L_j<L_i$。右端点始终可以保留为几何数。式 (1) 也适用于任意按左端点排序的这类两区间，只要后一个区间确实含有 $t_i$。

对截至 $i$ 的候选前缀，每次取最末候选，再转至
\[
 \pi(i)=\max\{j:R_j<t_i\},\qquad q_i=1+q_{\pi(i)},\qquad q_0=0 ,
\]
空前驱取 $0$。将任一非空最优装包中最末候选换为 $i$ 保持与更早各项不交且不降低最小链首间隙，归纳即证贪心最优。正序写出这条贪心链，记首项为 $f_i$。整个前缀的输出为
\[
 \bigl(K+q_i,\ \min(U-a,F_a(f_i))\bigr),          \tag{2}
\]
空链把 $F$ 取为 $+\infty$。这里的 $K,U$ 对应全部常数贡献，前缀仅限制可选候选。后续合并中，若存在第二项且 $L_{f_i}\le a$，还需记第二项 $g_i$，这是为了修复首项被删的情况。

## 3. 从头计算的仿射比较程序

始终在含 $\lambda^*$ 的开区间 $J$ 内工作。一个比较层中的每个测试都是两个已知仿射式之差的符号，所有测试在本层开始时已经确定。层间可以运行任意无需未知符号的顺序工作，计入总时间。下文「固定」指结果在当前整个 $J$ 上一致。第 10 节说明如何缩小 $J$ 或暂停个别块。正的 $m$ 是某个固定距离，非正的 $m$ 是仿射式。过边以及最小、最大和符号判断在结果固定后都保持这一性质。

涉及 $h$ 个顶点和组的主链可用 $O(h)$ 工作和 $O(\log(h+2))$ 个仿射比较层从头求值。

1. 提升各组并分类。按位置批处理同点输入，用前缀最大 $x-c$、后缀最小 $x+c$ 排除固定约束冲突。计算 $K,U,V$。前后缀极值可用平衡归约树向上归并、向下分发。
2. 对候选做前缀最大 $L$、后缀最小 $(R,-x)$。更早的 $L$ 不小于本项时删本项，更晚的 $R$ 严格较小或相等而 $x$ 较大时也删本项。这实现第 2 节的并列规则。
3. 归并幸存的 $L$ 与 $H$ 得 $t$，再归并 $t$ 与 $R$ 得 $\pi$。第一步相等时允许该顶点，第二步相等时禁止此前驱。已固定的 $\pi$ 是整数索引，按序递推计数和前两项只需线性普通工作。统一比较链首符号并计算式 (2)。

所用的两有序表归并有一个直接实现。每隔 $\lceil\log_2(h+2)\rceil$ 个输出位置设切口，各切口并行二分确定左边取自两表的个数，利用稳定并列次序使分割唯一。一次二分仅比较切口两侧的相邻元素，代价 $O(\log(h+2))$。各段同时顺序归并，每段长 $O(\log(h+2))$。总工作线性，仿射比较层数对数。表用顺序数组，从平衡序列树抽取子段的代价在第 8 节单计。

将树按可见顶点数作重链剖分，先解各轻子树，按重链层次并行。每个轻边使规模至少减半，每个顶点和每个侧输入只计常数次。大小为 $h$ 的树可用 $O(h)$ 工作和 $O(\log^2(h+2))$ 个比较层求根状态。可见树上预先给定的侧枝状态同样适用。若指定一条首尾链为第一条链，余下各侧树再按通常重链处理，只增加一次链层次。


## 4. 顶点边界和任意链尾输入

一个单出口块拥有从 $a$ 到 $b$ 的完整主链，链尾以下接一棵外部子树。出口边本身不属于链，先把外部状态沿该边提升到 $b$。块内所有已知组处理完后，保留完整的物理顶点表 $H$、删减后的几何候选表 $I$、$K,U,V$ 以及第 8 节说明的原位组状态。保留以下四个边界量。
\[
 \begin{aligned}
 A&=\min(U,\min_{i\in I}R_i),& B&=\max(V,\max_{i\in I}L_i),\\
 P&=\lfloor A\rfloor_H,& Q&=\lceil B\rceil_H .
 \end{aligned}                                                \tag{3}
\]
空表按正负无穷处理。$A\ge a$、$B\le b$，故取邻总有结果。无穷时分别取 $b,a$。$A,B$ 由表首尾和两个固定极值给出，均为选中的仿射式或哨兵。$P,Q$ 通过仿射式与顶点深度的二分比较固定。

若 $P\ge Q$，称为**简单块**。这等价于 $H\cap[B,A]\ne\varnothing$。每个候选都覆盖 $Q$，故每个非空候选前缀只选最后一项，免存逐项贪心证书。若 $P<Q$，称为**分离块**，此时有
\[
          a\le P<B,\qquad A<Q\le b .                   \tag{4}
\]
即使 $B\le A$ 也可能发生 (4)。例如主链仅有 $0,10$ 两顶点，候选区间为 $[-6,6],[4,16]$，则 $A=6,B=4,P=0,Q=10$，两个候选可同时选入。

对每个块定义四个有序子表和一个额外候选。
\[
 \begin{array}{ll}
 I^-=\{i:L_i\le P\}, & I^+=\{i:R_i\ge Q\},\\
 H^-=\{z\in H:z\le P\}, & H^+=\{z\in H:z\ge Q\},\\
 z_I=\text{最后一个满足 }R_i<Q\text{ 的候选（若存在）},&
 \widehat I^+=I^+\cup\{z_I\}\quad\text{（忽略空项）}.
 \end{array}                                                  \tag{5}
\]
简单块的两个候选子表都等于全表，顶点子表之并也为全表。对分离块，只有 $\widehat I^+$ 需为每项保存 $q,f$ 及必要的 $g$。$I^-$ 内的前缀都只选末项，因为 $P$ 是所有这些候选共同覆盖的实际顶点。两类子表允许重叠。

### 4.1 查询

给定数值 $\lambda\in J$ 和已提升到 $b$ 的状态 $(p,m)$。空输入直接用全前缀。其余情况均把 $p-1$ 计入加数。

- $m>0$。新添一个固定约束。加一份固定计数，把 $U$ 临时改为 $\min(U,b+m)$，取 $R_i<b+m$ 的最长前缀套用 (2)。因 $b+m>Q$，非空时末项必在 $\widehat I^+$。
- $m\le0$。先求舍弃外来候选的方案，即在全部内部候选上用 (2)。记 $L_e=b+m$。只有当 $L_e>B$ 才需再试保留它。若 $L_e\le V$，它已撞上固定约束。若 $L_e\le L_{\rm last}$，在任一保留方案中可将它换成最后一个内部候选。该内部候选不可能已选，因为它覆盖的最浅顶点也被外来候选覆盖。所有其他已选项只能位于外来候选的严格上方，且换入项的链首间隙不小。因此舍弃方案已足够。
- 当 $L_e>B$ 时，外来候选与固定约束相容。求 $t_e=\lceil L_e\rceil_H\ge Q$，取 $R_i<t_e$ 的最长前缀，其非空末项也在 $\widehat I^+$。在 (2) 的计数上加一，第二坐标再与 $F_a(e)$ 取小。两种方案依次最大化计数、最小间隙，完全平手时舍弃外来项。

这里 $R_i<t$ 的最长前缀末项落在 $\widehat I^+$ 的理由是 $t\ge Q$，所有 $R_i<Q$ 的候选均通过。即使 $t=Q$ 也需要额外的 $z_I$。查询只作常数次有序表搜索，包含给选中首项 $f$ 临时查 $\lceil L_f\rceil_H$。**无须为每个旧首项预先保存它在新主链上的顶点秩。** 大小为 $h$ 的块查询用时 $O(\log(h+2))$。


## 5. 拼接主链时保持两道几何边界

把一条新主链写为依次相接的旧块，各块物理顶点不重叠。相邻块间只有原树的一条边，没有漏掉任何中间顶点。所有位置用绝对根深度。新引入的顶点和组先作单顶点块。旧块的 $H$ 表连接后就是新 $H$，不对坐标重排。

### 5.1 同时截断

对每个旧块 $j$，用块级前、后缀扫描求更早各块的最大 $L$ 和最大 $V$，更晚各块的最小 $(R,-x)$ 和最小 $U$。扫描只需旧表末项或首项以及固定极值。在每个旧候选表上删去

- $L$ 不大于更早最大 $L$ 或最大 $V$ 的前缀，
- $R$ 不小于更晚最小 $U$，或有更晚候选的 $(R,-x)$ 严格小于本项的后缀。

两端可交叠。**所有比较均对本轮截断前的旧表进行。** 第 2.2 节的包含、碰撞及传递论证说明删减精确。各表内部 $L,R$ 严格递增，二分就能确定截断范围，拼接后仍严格递增。左删项必有 $L\le a_j$，右删项必有 $R\ge b_j$。$K$ 求和，$U$ 取小，$V$ 取大。

### 5.2 边界单调与贡献块数

用撇号表示新块的量。对每个旧块 $j$ 有
\[
                  A'\le A_j,\qquad B'\ge B_j.          \tag{6}
\]
所有固定约束保留。删去的每个区间要么包含一个见证区间，后者的 $L$ 更大或相等、$R$ 更小或相等，要么碰撞一个固定约束 $(x,c)$，从而同时有 $L\le x-c,\ R\ge x+c$。沿包含链追到末端即证 (6)。此外，由截断使用的原表极值，
\[
 \text{更晚的幸存项均有 }L>B_j,\qquad
 \text{更早的幸存项均有 }R\le A_j .                  \tag{7}
\]

若 $j$ 是分离块，(4) 保证 $A_j<b_j,\ B_j>a_j$。延长路径不会在旧链内部插入顶点。于是
\[
                     P'\le P_j<Q_j\le Q'.              \tag{8}
\]
具体地，新添的右侧顶点都大于 $A_j$，左侧顶点都不超过 $P_j$，故向下取邻不可能增大，另一侧对称。这个论证只对分离子块需要成立。它说明含分离子块的新块必为分离块。

有三个直接推论。

1. 来自旧分离块的新前缀记录一定在该块的旧前缀中，后缀同理，这是 (8) 的直接推论。对简单子块，候选前后缀均为全表，顶点取并集即可，**不要求简单子块的单侧顶点子表单调**。
2. 额外候选也不会使失去相关性的记录复活。若旧分离块有 $R_i<Q_j$ 且 $i$ 严格早于旧额外项 $z_I$，那么只要 $i$ 幸存，$z_I$ 也幸存。右删碰不到 $R_{z_I}<Q_j\le b_j$，左删若碰到它也必删掉 $i$。且 $R_{z_I}<Q'$，故 $i$ 不会成为新额外项。相同理由说明各旧块截断后若非空，最后一项必在旧 $\widehat I^+$ 中。
3. 一个新块的 $I'^-,H'^-$ 合起来至多由一个旧分离块以及若干旧简单块贡献。事实上在任一旧分离块 $j$ 后方，候选满足 $L>B_j>P_j\ge P'$，顶点坐标至少 $b_j\ge Q_j>P'$。右侧的 $I'^+,H'^+$ 对称，在 $j$ 前方有 $R\le A_j<Q_j\le Q'$，顶点坐标至多 $a_j<Q'$。额外项至多再贡献一个记录。

后文的「相关」对分离块指候选在 $I^-\cup\widehat I^+$，顶点在 $H^-\cup H^+$。对简单块全表相关。


## 6. 两次归并解决全部跨块秩

新块若为简单块，第 5 节已完成拼接。只在新块为分离块时做以下工作。称每个幸存的旧 $I_j^-$ 项为锚点。对每个锚点 $i$，需要求新主链上 $t'_i=\lceil L_i\rceil_{H'}$，以及 $\pi'(i)$。全体锚点已按 $L$ 排序。

**引理 1（顶点范围）。** 在所有旧相关顶点的有序并集中取 $\lceil L_i\rceil$，结果就是 $t'_i$。即使有的旧块已无候选，也要保留其相关顶点。

**证明。** 锚点来自块 $j$。因为 $L_i\le P_j$ 且 $P_j$ 是一个真实顶点，$t'_i\le P_j$，且搜索不必越过锚点的挂接点。若选中顶点在本块，它就在 $H_j^-$。若在更早块 $d$，由 (7) 有 $t'_i\ge L_i>B_d$，故它在 $H_d^+$。有相同深度时可固定选第一个满足条件的顶点。证毕。

**引理 2（前驱范围）。** 对每个锚点 $i$，最后一个满足 $R<t'_i$ 的幸存候选若存在，必在某个严格更早块的旧 $\widehat I^+$ 中。

**证明。** 本块每项 $R\ge A_j\ge P_j\ge t'_i$，更晚项也不能是前驱。在更早的简单块中所有项均相关。对更早的分离块 $d$，$L_i>B_d>a_d$。任何新链上不小于 $L_i$ 的顶点，其坐标都至少是 $Q_d$，因为旧块内部没有插入顶点，左侧新增顶点不超过 $a_d$，右侧新增顶点不小于 $b_d$。故 $t'_i\ge Q_d$。若前驱的 $R<Q_d$，它必为旧额外项，否则第 5.2 节的幸存性使更晚的旧额外项也满足条件，矛盾。其余情形属于 $I_d^+$。证毕。

算法先将锚点的 $L$ 表与相关顶点表归并，再将结果 $t'$ 与幸存的旧 $\widehat I^+$ 的 $R$ 表归并，两次均用第 3 节的并列次序。$H^-,H^+$ 重叠时每个顶点列一次即可。第二次归并不需要把 $R$ 吸附到任何顶点。工作量为旧相关记录总数加块数的线性量，比较层数为新块大小的对数级。**两次归并只为锚点服务。** 其他记录能否修复由下一节证明。


## 7. 贪心链的修复

先说明一个局部事实。旧块内两项的相交性在延长主链后不变。若它们在左方新增顶点相交，两者原来都含旧首顶点。右方同理。等价地，对后一项 $i$，$L_i>a_j$ 时 $t'_i=t_i$，$L_i\le a_j$ 时它在旧块内本来就没有兼容前驱。

以块为单位从上至下处理。每个截断后非空的块都把它最后一个幸存候选的全局贪心链证书传给后续块，空块传递原证书。上下文中「前面整段」指严格更早各块的全部幸存候选构成的前缀。此节计数只计可选项，$K$ 另行相加。

**锚点。** 对每个幸存锚点，取引理 2 找到的前驱的已修复链，在末尾接上锚点即可。无前驱时从空链开始。引理 2 保证没有同块依赖。简单子块的全部幸存项均已处理。

**旧后缀。** 现在考虑旧分离块 $j$ 中幸存的 $i\in\widehat I_j^+$，已经作为锚点处理的项可以跳过。取其旧贪心链的长度 $q$、首项 $f$ 及有条件保存的第二项 $g$。右删不会删掉这条链的任何项。左删部分均覆盖 $a_j$，链中至多一项被左删，若有则一定是 $f$。链中相邻的幸存项之间，旧的最后兼容前驱仍然是新的最后兼容前驱，因为块内相交性不变，且其他块未在中间插入项。

- **$f$ 幸存且 $L_f\le P_j$。** $f$ 已有锚点证书。把原链中 $f$ 后的 $q-1$ 项接到该证书后。
- **$f$ 幸存且 $L_f>P_j$。** $L_f>a_j$，所以 $t'_f=t_f>A_j$，最后一个严格不等式来自 $P_j=\lfloor A_j\rfloor_{H_j}$。按 (7)，前面整段每一项都有 $R\le A_j<t'_f$。$f$ 在本块内本来就没有兼容前驱。把原来长 $q$ 的链接到前面整段的证书后。
- **$f$ 被删。** 必有 $q\ge2$ 且 $L_f\le a_j$，所以保存了 $g$。旧链满足 $t_g>R_f\ge a_j$，推出 $L_g>a_j$，故 $g$ 幸存且 $t'_g=t_g$。本块中 $g$ 原来的最后兼容前驱为 $f$，删掉 $f$ 也删掉了它以前的所有项。第 5 节针对旧表截断，保证前面整段的每一项 $R\le A_j\le R_f<t_g$。把原链去首后长 $q-1$ 的尾段接到前面整段的证书后。这里使用的是 $R_f<t_g$，几何不等式 $R_f<L_g$ 未必成立。

第 5.2 节说明新 $\widehat I'^+$ 所需的每个幸存项已经被处理，且每个旧块最后的幸存项有证书。因此按上述次序处理得到恰好与从头计算相同的贪心计数和首项。

**如何在常数时间接链。** 证书只含长度、首项，以及长度至少二且首项覆盖当前链首时必须有的第二项。不展开中间的尾段。若接在前面的链非空，首项沿用它的，第二项沿用其第二项或在它长度为一时取后段首项。若前面为空，使用保留的旧首项和旧第二项。具体在第一种情形，若修复后的锚点链只有 $f$，需第二项时取原链的 $g$，若已有更早项，所需首两项都在修复后的锚点链里。若以幸存的 $f$ 打头且它覆盖新链首，就也覆盖旧链首，故所需 $g$ 已保存。若以去首后的 $g$ 打头，$L_g>a_j\ge a'$，无需原第三项。

顺序修复时，有第二项就携带，缺少时保留空标志，上述讨论保证这个空标志不会出现在必须有第二项的地方。全部修复完再并行判断 $L_f\le a'$，即可决定保留哪些第二项。判断旧 $f$ 是否幸存、是否在旧前缀只需和已知的表段边界比较固定次序，具体见第 8 节。因此这一轮从上至下的依赖链不增加与块数成正比的参数比较层。


## 8. 嵌套分块、物理链和数据结构

### 8.1 明确的分块约定

把有根二叉树划成互不相交的连通块。一个块至多有一条从上方进入的边。向下没有出口的称闭块，有一个出口的称单出口块，有两个出口的只能是单个原树顶点，称分叉点。单出口块的主链从其根走到出口边的**父端点**，包含两端。连接处不重复端点。收缩所有块后仍为有根二叉树。

有 $M$ 个节点的收缩树按正整数 $t$ 分组时，若 $M<t$，整体成一个闭块。否则有至多 $8M/t$ 个新块，每块至多 $2t$ 个旧节点，构造用时 $O(M)$。证明如下。子树大小至少为 $t$ 的点构成大点树。其叶数 $\ell\le M/t$，二叉分叉数至多 $\ell-1$。把叶和分叉点单列，叶下至多 $2\ell$ 棵小子树各成闭块。剩下的至多 $2\ell-1$ 条一子链上，每个大点连同旁边的小子树作为一个重量至多 $t$ 的单元。自上而下累计达到 $t$ 就切块，末段允许不足，共至多 $M/t+2\ell$ 块，合计满足所述上界。收缩树中有两个向下出口的旧节点本来就是原树单顶点，故新的双出口块仍是单顶点。单列的一子节点沿用原有单出口主链。整个构造只需子树计数及常数次遍历。

以下取起始尺度 $s_0=256$，之后总令 $S=s^2$。$N<s_0$ 可直接用第 3、10 节的未压缩算法。基层以 $t=8s_0$ 对原树分组，此后只要 $S\le N$ 就以 $t=8s$ 对旧收缩树分组。每个实际尺度 $s$ 满足
\[
  \#\text{块}\le N/s,\qquad \text{每块原始顶点数}\le s^{3/2}.   \tag{9}
\]
基层有 $16s_0=s_0^{3/2}$，递推用 $16s\cdot s^{3/2}\le s^3=S^{3/2}$。若 $M<t$，整体成块时也有 $1\le N/S$。最终 $s>\sqrt N$。平方增长使重复扫描的代价可求和，且不需要构造指数塔或对输入实数取整。

### 8.2 哪些顶点需要展开

称已在 $J$ 上成功预处理的块为已解块，因比较配额暂停的称为活动块，配额见第 10 节。已解闭块只存根状态，分叉点直接套用同点合并。对已解单出口块，**在每一个物理主链顶点，另外永久保留该点的本地输入**，包括自身的需求及所有已经提升到该点的非主链子树状态，不含来自主链下一顶点或外部出口的输入。每点常数个。此记录不受候选截断影响。已解主链的查询结构和这些本地输入可以分别使用。

构造一个新单出口块时，其主链在收缩树上所经过的每个旧单出口块都沿整条旧主链穿过，首尾方向不变。经过的旧分叉点成为单顶点块，另一支在新块内，先求该支状态。若新块是闭块，则按以下侧枝算法处理全块。新的双出口分叉点直接保留。

**侧枝算法。** 在要折叠的每棵侧树上，展开其中已解旧单出口块的完整主链，把已存的本地输入挂回原顶点。已解闭块直接提供一个输入。旧分叉点恢复为单顶点，活动块恢复原始顶点和边。以各块间的实际边连接。在这个可见树上执行第 3 节的重链算法，输出根状态，必要时再提升一条边。此过程精确，因为被隐藏的每一棵树只通过一个顶点传入第 1 节的足够状态，而所有仍有两个接口的通路都保留了原来的全部设施顶点。即使重链方向在不同层改变，也可以按逐顶点递推验证所得状态。任何已经截断的候选所对应的本地输入同样在场。无须将旧候选几何端点当成新的顶点。

旧活动块在新主链上时，保留它的原始首尾路径，按同一算法解它的侧树。新主链上的新顶点逐个成为单顶点块，先合并本地输入即可，或按第 2 节保留多个本地组再作同点删减。单顶点有 $P=Q$，故为简单块。其余主链旧块直接复用。最后做第 5–7 节的拼接。所有侧树同时处理，只有一次从侧树到新主链的依赖。基层可从全体单顶点开始进行相同操作。

**展开费用。** 除活动块的恢复外，一旦物理链顶点作为侧树的一部分被从头计算，就不再出现在以后任何主链上。原因是新块对外唯一的向下通路已经确定，侧树没有出口。它将一直隐藏在一个单接口状态里。闭块也无从变回主链上的一段。已解闭块的接入、分叉点、本轮新侧枝摘要只需每个旧收缩节点常数工作。若旧活动块恢复后重新开始记录生命周期，所有新记录数都计入该活动块的原始大小。活动块原始大小之和的界见第 10 节。


### 8.3 可执行的记录访问方式

物理顶点序列和候选序列分别使用平衡的有序序列树，例如可按位置分裂、按序拼接的 AVL 树。节点含子树大小、首尾记录，叶子保留原记录标识。按有序键二分或按位置分裂、拼接各用 $O(\log(h+2))$，顺序提取连续 $l$ 项用 $O(l+\log(h+2))$。即使用逐层拼接实现分裂多花一个对数因子，第 9 节的预算也足够。分裂和拼接均可只复制改动路径，使旧尺度仍可用于参数判定。树高、大小、旋转以及按已给定切口进行的拼接都不依赖参数。

用一次深度优先遍历的先序编号作为祖先链上的固定顺序，零边也不影响它。相同物理顶点的候选在初次单点删减后至多有一个。截断后旧 $f$ 是否还在、是否位于旧 $I^-$，用其顺序号和旧块的幸存段、前缀末项比较，空段单判。贪心证书另设按记录标识直接访问的槽位。旧后缀证书保留至本轮所有判定结束。抽出的锚点和后缀项用临时槽位保存新证书，跨块前驱在归并中直接得到其引用。新后缀表段由新 $Q$ 二分确定，额外项取相邻前驱。可以用两代数组或带轮次的槽位，仅初始化实际写入的记录。没有每轮清空 $N$ 个槽位的工作。

同一新块中，跨块扫描、截断、拼接、算新边界和定位表段先完成，确定为分离块才抽取旧相关记录。所有平衡树抽取用固定段边界，每块只抽取常数段。比较层归并使用抽取后的紧凑数组。未解的仿射式只在各块同步的二分、极值扫描、两表归并和常数次统一分类中比较。预先排好次序的拼接本身无需仿射比较。新的顶点表中不能因为某段候选为空而省略这段物理顶点。

活动块恢复时，从原始根遍历至出口边为止，借分块时保留的实际边标识识别出口。无需把每个顶点逐层写上新块编号。原树和旧块判定所用的数据在本轮结束前保持可用。

**层调度的普通工作。** 对每个新块，先按轻边深度把可见重链放入桶。每一深度内的归约树按高度组织，二分线程和归并小段只在还有下一步时才加入下一层队列。每个队列项分别对应一个实际比较、一次已计费的局部步骤或一个子程序的开始、结束。无未知比较的顺序步骤在产生下一批比较前一次做完。可以对每条链使用与自身长度对数成正比的调度开销，因为它不超过该链长度的常数倍。不同块只需在各全局层合并待判数组，失败的块停止排队。这样没有在每个比较层重扫全部可见顶点或全部旧证书的费用。


## 9. 两类记录的联合摊还

先把可行性调用排除在外。第 10 节将保证尺度 $s$ 的活动块原始大小总和至多 $O(N/s)$，活动块的创建和恢复都可按这个界另计。旧活动块带来的新单点块可以按每个顶点 $O(\log^2(S+2))$ 收费。即使本轮在新活动块上做了部分尝试，其工作量也不超过该块原始大小乘相同的对数平方因子，以新活动块的总大小计费即可。以下只考虑连续成功的复用段。

1. **收缩树和表操作。** 每次 $s\to S$ 中，每个旧块或恢复出的单点做常数次有序表操作、块级扫描及调度。允许计到每块 $O(\log^2(S+2))$，合计
   \[
                     O\bigl((N/s)\log^2(S+2)\bigr).
   \]
   这也覆盖每层检查各新块是否有待处理操作，实际的逐项比较和侧树内部遍历另计。由于 $S=s^2$，上述费用跨层求和为 $O(N)$。

2. **记录总数。** 初始物理顶点、本地输入和候选总数 $O(N)$。每次新侧枝挂接、新分叉点并入主链、旧活动块恢复各引入常数乘相应处理量的新记录，按第 8.2 节和活动规模界，合计 $O(N)$。已解链转入侧树的线性展开按它离开主链的事件收费。若活动导致生命周期重启，旧生命到此结束，重启按恢复大小另计。因此可以对每一代记录单独摊还。

3. **只扫描旧相关段。** 新块简单时无逐项修复。新块分离时，扫描各旧块相关候选和相关顶点，每条记录只作常数工作，含两次归并、证书读取和写回。对从简单块进入分离块的记录，按首次进入收费。(8) 保证沿存活的同一主链生命周期至多一次。对来自分离块的记录，若本轮被删或失去相关性，按该不可逆事件收费。物理顶点失去相关性后仍留在树中供数值查询，但由 (8) 不再成为扫描对象。候选额外项不复活的证明见第 5.2 节。

4. **仍然相关的重复扫描。** 对于在新分离块里继续相关、且来自旧分离块的记录，第 5.2 节说明两个前缀至多涉及一个旧分离块，两个后缀至多涉及一个旧分离块，另有至多一项。每个旧块共有 $O(s^{3/2})$ 个顶点和候选。因此本轮这项工作不超过
   \[
       O\left(\frac{N}{S}(2s^{3/2}+1)\right)=O(N/\sqrt{s}).    \tag{10}
   \]
   即使同一条记录反复付费，这一整项也跨层求和为 $O(N)$。

这就是去除重复线性项的地方。若把每轮的 $H'$ 全部展开做取秩，第 4 项将无法限制那些已经失去相关性的物理顶点。仅限制候选数不足以推出 (10)。

## 10. 参数判定和总复杂度

### 10.1 精确三路比较

先用第 1 节判断零。若可行，直接返回。否则取一个原树顶点的单中心代价加一为上界，维护含 $\lambda^*>0$ 的开区间 $J$。$\lambda^*$ 可达到，且固定参数可行性随半径单调。

对 $J$ 内一个显式正阈值 $\tau$，若在 $\tau$ 不可行，则 $\lambda^*>\tau$。若可行，再判断 $\tau-\varepsilon$ 的左极限，可行时 $\lambda^*<\tau$，不可行时 $\lambda^*=\tau$，立即结束。左极限用仿射式在 $\tau$ 的值和一次项的相反数作字典序比较，不选数值步长。一个固定输入的执行路径有限，所有几何判断是仿射比较、已定次序或常数比较，故此法给出足够小正 $\varepsilon$ 下的真实结果。压缩判定也适用，因为 $\tau$ 在其有效开区间内部。无穷只作哨兵。

一层有 $h$ 个待判仿射比较。常量、恒等和区间外的根直接处理。其余各有一个可用除法显式算出的根。反复以确定性线性选择取中位数，作三路比较，若未结束则收缩 $J$、固定被排除一侧及所有相同根的比较。直到余下不超过配额 $P_0$ 个根。每轮未决数量至少减半，普通工作合计 $O(h)$，调用数 $O(\log(2+h/(P_0+1)))$。将有残余比较的**新块整体**标为活动，之后不依赖该块的任何暂定结果。其他新块彼此独立，因为预处理单出口块本来就不读取外来输入。不同层和不同轮中 $J$ 只会缩小。


### 10.2 各尺度的工作

对尺度 $S$ 的预处理，每层取 $P_0=\lfloor N/S^6\rfloor$。实现时只需通过「剩余根数乘 $S^6$ 是否不超过 $N$」判断停止，不对实数使用取整原语。第 3、5–8 节给出 $O(\log^2(S+2))$ 个仿射比较层，理由是新块大小至多 $S^{3/2}$，所有侧树同时执行一轮重链程序，随后做一次新主链拼接。每个非空新块局部的层级安排都可以并入这个统一上界。一个新块的一次尝试，即使失败，最多作其大小线性倍的逐项工作以及每个输入块的表操作。全树每层比较量至多 $O(N\log^2(S+2))$，配额为零时 $N<S^6$。因而每层判定调用数仍是 $O(\log(S+2))$。

新活动块数至多 $O((N/S^6)\log^2(S+2))$，乘每块大小 $S^{3/2}$，原始总规模为
\[
             O(N\log^2(S+2)/S^{9/2})=O(N/S).
\]
这同时验证第 9 节略去的失败和恢复费用足够小。对已解块用第 4 节的跳转或直接读闭块状态，分叉点用第 1 节，活动块用原始顶点逐点合并，带入下方已算好的状态。收缩树一次自底向上遍历实现完整判定，其时间
\[
                    T(S)=O(N\log(S+2)/S).
\]

基层参数是绝对常数，由普通 $O(N)$ 判定启动，全部费用 $O(N)$。此后在 $s\to S$ 的新块预处理期内始终调用**旧**判定，所以本轮全部调用花费
\[
 O\bigl(T(s)\log^3(S+2)\bigr)
       =O\bigl(N\log^4(s+2)/s\bigr).
\]
在 $s_{j+1}=s_j^2$ 上求和为 $O(N)$。所有中位筛选的非判定工作线性于实际生成的比较总数，已经由第 9 节控制。旧判定不需要在区间缩小时更新任何旧证书。

### 10.3 终局与空间

最后 $s>\sqrt N$。直接在原树上运行一次第 3 节的全树符号程序，配额为零，调用最后的压缩判定。普通工作 $O(N)$，调用总费用
\[
        O(T(s)\log^3(N+2))
         =O(\sqrt N\log^4(N+2))=O(N).
\]
若过程从未命中等号，则根装包数在含 $\lambda^*$ 的开区间上固定。然而区间内既有不可行值，也有可行值，矛盾。故某次三路比较必然返回精确最优半径。在该半径按第 1.3 节进行一次原树数值遍历即可返回实际中心。

原树、局部状态、两代有效表、比较层数组及临时证书共用 $O(N)$ 空间。即使采用改动路径复制，新增树节点和临时记录总量也受线性普通工作约束，判定的工作数组可复用。所有选择均为确定性。二分和归并只作用于路径顺序、删减后端点顺序或已选出的子序列，不排序任意权重或斜率。规模和索引为通常多项式范围的整数，无需位打包、整数前驱字典或对实权值的取整。因 $N=O(n)$，得证。

## 11. 研究关系与范围

- Wang 与 Zhang 的 [SoCG 2018 论文](https://doi.org/10.4230/LIPIcs.SoCG.2018.72) 及其[长版第 5 节](https://arxiv.org/pdf/1705.02752) 给出任意 $k$ 的离散 $O(n\log n)$ 方法，说明非统一点权对有序矩阵的影响，并给出离散中心恢复规则。本文的第 1 节独立证明了同时恢复中心的递推。
- Bhattacharya、Das 与 Dev 的 [ISAAC 2019 论文](https://doi.org/10.4230/LIPIcs.ISAAC.2019.27) 和 [TCS 2022 期刊版](https://doi.org/10.1016/j.tcs.2022.01.005) 的线性结论以 $k$ 固定为前提。本文全程只在判定末尾使用输入 $k$。
- Gawrychowski、Krasnopolsky、Mozes 与 Weimann 的 [ESA 2017 论文](https://doi.org/10.4230/LIPIcs.ESA.2017.40) 及其[长版第 4 节](https://arxiv.org/pdf/1706.09185) 是嵌套分块、用旧判定加速下一层和前后缀摊还的来源。该文的 dispersion 目标与这里的带权覆盖不同。
- 本地原稿《PROOF-CONTINUOUS.md》第二部分给出连续模型的两个几何边界、对原表同时截断、首项被删时的证书修复。《PROOF-DISCRETE-LOGSTAR.md》给出离散间隙及全链顶点归并。本文继承这些思想。新增论证集中在状态的单代表化、顶点取邻后的简单块判据、引理 1–2、候选和物理顶点的联合摊还，以及按本地输入恢复完整物理链。连续模型的线性结论没有被用作黑箱。

本稿给出理论候选证明。没有使用大规模试验作为正确性或渐近界的依据，亦不声称已完成独立审稿或首创性查新。

