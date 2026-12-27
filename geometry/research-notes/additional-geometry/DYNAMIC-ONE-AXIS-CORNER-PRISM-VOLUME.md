# Dynamic continuous volume for one-axis corner prisms in arbitrary fixed dimension

## Local model and result

Fix a bounded axis-aligned domain C=I_1×...×I_p×Z in R^{p+1}, p≥1 fixed. Every input box spans all but at most ONE of the first p coordinate intervals of C. In its one possible restricted axis i, its interval is a prefix or suffix of I_i; the last-axis interval is also a prefix, suffix, or all of Z. Every other axis is full. Orientations can vary by box, and different boxes can restrict different first axes. In 3D these are x-spanning or y-spanning prisms whose cross section in the other two axes is a corner rectangle. Boxes spanning all first p axes are allowed, treated as having a full first-axis prefix on a fixed axis.

There is a deterministic, fully-online structure maintaining the exact Lebesgue volume of their union with O_d(log²(n+2)) amortized insert/delete, O(1) cached total-volume query, O_d(n log(n+2)) space and O_d(n log²(n+2)) preprocessing. It also directly supports exact volume restricted to any last-coordinate interval in polylog time. Arbitrary real coordinates, no prespecified endpoint universe. The method is a product-profile extension of the planar virtual-strip rope.

This is a special family of 3D/higher-dimensional boxes, NOT all congruent cubes. If p=1, it is ordinary planar mixed corner rectangles, and continuous polylog corner geometry already appears in Agarwal SoCG 2010, Lemma 5.1. For p≥2 the proof below maintains products of widths rather than one width.

### Prior connections

- Yıldız and Suri, *On Klee's Measure Problem for Grounded Boxes*, SoCG 2012, https://sites.cs.ucsb.edu/~suri/psdir/socg12.pdf, Sections 3–4, maintain the weighted area/volume of axis-parallel grounded halfspaces under insert-only updates by intersecting monotone gradients via ordered products. Through the height interpretation it is closely related to the same-direction insertion-only specialization here. Our proposed structure handles arbitrary insert/delete, mixed orientations in both restricted directions, and online coordinate cuts.
- Bhore–Suri–Xue–Yang–Zhu, *Near-Optimal Dynamic Data Structures for Maximum Depth and Klee’s Measure of Boxes*, ICALP 2026, DOI 10.4230/LIPIcs.ICALP.2026.34, Fact 13 and Corollary 14, use a product of uncovered widths for one-direction slabs in each cross section and compute last-axis profiles by an offline sweep. The family studied here imposes one-sided intervals in both restricted axes, but supports the entire last-axis volume profile dynamically without a new sweep on updates. Their more general subproblem permits bounded, two-sided intervals; the present proof does not directly handle those.
- Agarwal, *An Improved Algorithm for Computing the Volume of the Union of Cubes*, SoCG 2010, Section 5 Lemma 5.1, gives planar corner area via implicit super-edges; ours extends the virtual-profile technique to products of multiple independent widths.

The purpose of this theorem is a potentially reusable dynamic inner primitive, rather than asserting a new solution to general Klee measure.

## 1. Reduce volume to a product of interval widths

Translate each bounded axis I_i to [0,L_i]. We can ignore measure-zero boundaries for volume; exact numerical cuts may coincide. For fixed z, the active boxes whose restricted first-axis direction is i cover prefixes and suffixes along coordinate i, with all other first axes unconditionally covered. Therefore avoiding all active boxes is precisely the Cartesian product of the remaining free intervals along all p axes. Define four monotone threshold functions for each i:
    f_{i,P}(z) = max{a : active-i x_i-prefix endpoint a, z-prefix condition covers z}   (nonincreasing)
    f_{i,S}(z) = max{a : active-i x_i-prefix endpoint a, z-suffix condition covers z}   (nondecreasing)
    u_{i,P}(z) = min{a : active-i x_i-suffix endpoint a, z-prefix condition covers z}   (nondecreasing)
    u_{i,S}(z) = min{a : active-i x_i-suffix endpoint a, z-suffix condition covers z}   (nonincreasing).
In these definitions, a full z interval is assigned to prefix or suffix with endpoint at the boundary. A full first-axis interval is represented as a prefix endpoint L_i; it makes the free width vanish in every covered z slice. Missing f is 0, missing u is L_i, and actual thresholds clipped to [0,L_i], hence all values finite.

Set f_i(z)=max(f_{i,P},f_{i,S}) and u_i(z)=min(u_{i,P},u_{i,S}). The free slice volume is
    W(z)=∏_{i=1}^p (u_i(z)−f_i(z))_+,
where (t)_+=max(t,0). The complement volume is ∫_Z W(z) dz; desired union volume is volume(C) minus this integral. The formula is valid pointwise away from boundaries by independence of restrictions on each separate coordinate: a box's active slab is full in every other coordinate. This is the same elementary product identity underlying ICALP 2026 Fact 13. The difficulty is maintaining the whole integral without sweeping all currently active endpoint cuts per edit.

## 2. Primary slab tree and basic monotone profiles

Use a balanced primary binary tree on consecutive elementary z intervals separated by all current finite z endpoint cuts and the domain boundaries. A z-prefix blocker is assigned to the leaf immediately ending at its endpoint; a z-suffix blocker to the leaf immediately beginning at it, so prefix/suffix extrema across leaves propagate in the required directions. Multiple equal endpoints use a multiset; interior cuts appear/disappear by splitting/merging one or two elementary leaves. Measure-zero boundary positions can use formal before/after cuts if desired, with numerical length zero across such equal-value cut intervals. Every primary node represents a contiguous z interval J.

Define all 4p local primitive threshold profiles using only blockers assigned inside node's descendant leaves. Each is monotone on J. At a merge of J_L,J_R, every primitive profile changes only on one child, by clipping with a CONSTANT extremum from the other child (max for f, min for u); the other child is unchanged. E.g. for f_{i,P}, left profile becomes max(local f left, max prefix endpoint in right), right unchanged. For u_{i,S}, right becomes min(local u right, min suffix endpoint in left), left unchanged. Other cases symmetric.

Store the primitive profiles as persistent balanced ropes of constant-step blocks with cached integrals (threshold times interval length) and monotone search. Clipping with a constant replaces a contiguous suffix or prefix with one block, then concatenate left/right results. A split/join takes logarithmic time and new nodes, with at most one partly split constant block. Leaf profiles are constants from its assigned blocker multisets. Primitive threshold lookup by z and first/last crossing with a constant are logarithmic. These are ordinary persistent balanced sequence-tree operations from the planar profile proof.

## 3. The finite product-profile family

For each i, define a factor to be one of:
- 1 (complexity 0);
- any of its four primitive profiles f or u (complexity 1);
- any of its four positive widths (u_{i,a}−f_{i,b})_+, a,b in {P,S} (complexity 2).

There are 9 choices per axis. Maintain at every primary node one profile rope for each product of one selected factor per axis:
    P_σ(z)=∏_{i=1}^p factor_i(z),
with complexity c(σ)=sum of factor complexities ≤2p. The number 9^p is constant for fixed p. A product rope represents the integral of P_σ over arbitrary z subintervals of its node. Its blocks form a partition into consecutive z intervals, with cached exact integrals.

A block is either a constant function multiple of interval length, or a **virtual product block**:
    sum_{t=1}^q α_t P_{σ_t}^{child,t}(z)
on a specified z interval, where q=O_d(1), α_t exact scalar constants, each referenced product profile belongs to a CURRENT proper descendant primary node, and each c(σ_t)<c(σ) is STRICTLY smaller than the containing rope's complexity. References point to whole product-rope roots with an associated z interval restriction. They do not create recursive chains with unbounded complexity depth.

### Arbitrary subinterval evaluation of a virtual block

For any subinterval K of its support, compute its integral as the same constant-size linear combination of referenced child product rope range integrals on K. A range integral of a rope uses O(log n) canonical-subtree integral sums (all cached), plus at most two partial block evaluations. Constant blocks evaluate immediately; partial virtual blocks independently invoke a constant number of lower-complexity product queries. Thus, for Q_c the worst time to query a complexity-c product,
    Q_c ≤ O_d(log(n+2)) + O_d(1) max_{c'<c} Q_{c'}.
Since c≤2p is fixed, this is O_d(log(n+2)), not an exponent multiplying at each primary level. The recursion depth is by FACTOR complexity, not by primary tree depth. Splitting a virtual block at a z cut creates two descriptors with the same references and constants and computes their totals by this rule. Concatenation and structural balancing maintain cached integrals with standard O(log n) rope work. 

No product virtual block may reference a child profile of the same complexity: in that case the entire unchanged child SUBROPE is reused directly, as described next. This distinction is essential for the complexity.

## 4. Building every product at a primary merge

For a new parent node, each primitive's merge behavior is known from Section 2. In each child, partition its z interval at all (at most 4p) primitive clipping thresholds. These are each single crossing cuts in a monotone profile (empty/full clip allowed). On each resulting interval, each primitive is either exactly the original child primitive or a constant.

Consider a positive width factor (u−f)_+ after clipping:
- If neither primitive altered, the positive width is exactly the existing child width factor.
- If both became constants, the result is one constant nonnegative width.
- If one became constant c, the width is either (u−c)_+ or (c−f)_+ with remaining child primitive monotone. Split the interval at the single strict positivity cutoff. In the nonpositive part the width is zero; in the positive part it is an AFFINE linear combination of one remaining child primitive and a constant.

Include these additional positivity crossing cuts for all 4p possible width pairs. The total number of subintervals per child is O_d(1), even if original pairs cross many times. Every cut is a primitive threshold-step boundary or an existing primary boundary.

Now fix any chosen product σ. On one subinterval:
1. If all its selected factors remained unchanged, reuse the corresponding clipped piece of the SAME child product rope. Do not create a virtual block referring to same-complexity.
2. Otherwise substitute constants/affine lower-complexity factors as above and expand. There are at most 2^p terms. Each nonzero term is a constant coefficient times a child product consisting of unchanged factors and simplified factors. At least one nontrivial factor simplified: a clipped primitive goes from complexity 1 to constant 0; a clipped width from 2 to primitive 1 or constant 0. Hence every resulting product type σ_t has STRICTLY smaller total complexity than σ. (A factor whose numerical value happened to coincide with a constant can still use that simplification.) If a width became zero, the whole subinterval is zero and use one constant-zero block.
3. Create one virtual product descriptor for this subinterval with these lower-complexity references and evaluate its full integral via Section 3.

Concatenate all these pieces of the left and right child. The result exactly equals the desired product on the entire parent interval. The construction uses O_d(1) rope splits/joins and virtual-block evaluations per product; all 9^p products together cost O_d(log n). Leaves have constant primitive values and all products are constant.

This proof covers simultaneously clipping both endpoints of a pair (possible for opposite monotonicity choices) as well as clipping endpoints in several different factors. It avoids any need to enumerate intersections between child staircases or to materialize the product of many varying profiles.

## 5. Updates, cache, and memory

Insert/delete an input prism: update its assigned primary endpoint leaf multiset; if endpoint cut is newly introduced or removed, split/merge the corresponding one or two slabs. Recompute O(log n) primary nodes using Section 4, including all nodes changed by balanced-tree rotations. Existing immutable child ropes can be reused. Thus O_d(log²(n+2)) update time apart from reclamation, which is amortized by charging each allocated immutable node's one eventual destruction.

At root, the actual f_i is the max of one nonincreasing and one nondecreasing primitive, so the choice between them changes at most once. Likewise the min choice for u_i changes at most once. Locate each of these ≤2p cuts by binary search over primary-leaf ranks, with monotone primitive lookups, in O_d(log²(n+2)). Partition Z into O_d(1) intervals. On each one the free slice W(z) uses one selected width pair per i, hence is a stored product profile; query its integral on that interval. Add these integrals to obtain complement volume and subtract from volume(C). Cache after each edit, giving O(1) global query. For arbitrary last-coordinate subinterval, clip this constant-number partition to the query interval and evaluate the same root product ropes in polylog.

### Space and reference invariant

Permanent rope blocks partition the primary interval at elementary slab boundaries. Every clipped interval and positivity cutoff is on such a boundary (all primitive changes occur there). Thus any product rope at a primary node with g leaves has O(g) blocks. There are O_d(1) product ropes per node, so summed structural size O_d(n log n) over all current primary nodes.

Every virtual block reference belongs to a CURRENT proper descendant primary node's product profile, and its referenced type has strictly lower complexity. Induction: a newly created virtual block at a node references only current child profiles; unchanged/reused pieces come from current child ropes retaining current proper-descendant references. Recompute a changed node only from current child summaries, never its own old product versions. Primary rotations recompute affected summaries bottom-up, so no reference to an obsolete physical primary node's past version is retained. There is consequently no long historical cache of product roots outside the accounted live structures. Reference-count immutable structural nodes and profile descriptors; reclamation is charged to earlier allocation. Temporary old/new node summaries across a primary path still fit O_d(n log n). This gives the nearlinear space bound. Construction from initially empty by inserting n input boxes yields O_d(n log² n) amortized preprocessing.

## 6. Limits and possible use

The primitive is for boxes that are one-direction prefix/suffix slabs on the first p coordinates, times a prefix/suffix interval in the last coordinate. If a restricted first-axis interval can be bounded on BOTH ends, uncovered one-axis domain may have many disjoint components, and it is no longer described by one positive width. If the last-axis interval can have two independent endpoints, child membership no longer propagates as one monotone extremum, and the proof does not apply directly.

The algorithm improves the dynamic form of a restricted inner trellis-like subproblem. It does not automatically solve fully dynamic 3D arbitrary comparable cubes in sqrt time: after a first-axis grid partition, a doubly-partial box forces refinement, and a coarse-cell good blocker can cover many refined subcells. Merely summing all subcell profiles on every good edit can take linear time. One would need a separate cross-subcell aggregate or more global charging argument to exploit this primitive in that larger model.

In p=1 the product profile reduces to the previous virtual strip method, while p>1 truly requires products of positive-part widths. A parallel extension to fixed shallow depth levels may be possible by replacing widths with rank strip functions and combining per-axis total depth vectors; the present theorem claims only exact continuous union volume.
