# Polylogarithmic fully-online discrete Klee measure for comparable planar boxes

## Theorem

Fix constants s_x,s_y>0 and Λ≥1. Maintain a fully dynamic collection of weighted red points in R² and blue closed axis-parallel rectangles whose x-side lengths lie in [s_x,Λs_x] and y-side lengths in [s_y,Λs_y]. Support red/blue insertion/deletion and individual red weight changes. There is a deterministic exact data structure with Õ(n+m) preprocessing/live space, polylog(n+m) amortized time per blue or red edit, and O(1) time per covered-weight query. Here n,m are the live blue/red counts up to capacity factors. Arbitrary signed red weights, arbitrary real coordinates, no floor or coordinate spread required. Unit squares, congruent rectangles, and globally comparable square sizes are included.

The main result is for **discrete** Klee measure (total weight of red points belonging to the union), not arbitrary scale-ratio rectangles. A direct further corollary (best regarded as a natural consequence of established corner-area techniques, not the principal novelty) is exact dynamic continuous union area for the same comparable-box class: the proof uses only additive rectangle weights, so one may substitute ordinary area of clipped rectangles (Section 8). This does not establish such a bound for unbounded-size-ratio rectangles. For arbitrary rectangles, Yıldız–Hershberger–Suri CCCG 2011 gives O(sqrt(m)+log² n) box edits and polylog point edits, and Dallant–Iacono ESA 2022 derives OMv lower bounds for arbitrary-size square variants using unbounded scale ratios. The new upper lies outside that arbitrary-size lower-bound regime. Our earlier cube-root update for comparable planar boxes was valid but is superseded by this polylog construction.

### Main idea

Inside a cell of side widths at most the minimum blue side lengths, every clipping of a blue rectangle is a corner orthant: one prefix/suffix/full interval in each axis. Such orthants have four orientation families. Their lower y-bound is the maximum of a nonincreasing and a nondecreasing staircase; their upper y-bound is the minimum of a nondecreasing and a nonincreasing staircase. Choosing which pair of staircases matters partitions x into at most three intervals. Opposite-monotonicity pairs can be evaluated by finding one crossing. The hard case is two staircases with the SAME monotonicity, which can cross arbitrarily many times.

The new local data structure does NOT enumerate those crossings. It maintains the weighted strip between the same-direction staircases in a persistent balanced rope with virtual blocks. A merge of two x-intervals changes one boundary to a constant over a contiguous prefix or suffix. Instead of expanding the other boundary's staircase on that range, one virtual block stores an interval and a reference to its existing monotone profile, together with the constant threshold. An arbitrary subinterval's total is then a monotone cutoff, one range-sum of the referenced profile, and one ordinary orthogonal range sum. This makes every primary-tree merge polylogarithmic, including red-weight edits.

### Relevant literature

**Important attribution.** Pankaj K. Agarwal, *An Improved Algorithm for Computing the Volume of the Union of Cubes*, SoCG 2010 (DOI 10.1145/1810959.1811000; public author PDF https://users.cs.duke.edu/~pankaj/publications/papers/improved-cube-vol.pdf), Section 5 Lemma 5.1, already gives an O(log² n)-update/O(log n)-query continuous-area structure for corner squares plus bars in a fixed rectangle; its representations use "super-edges" of the opposite staircase, closely related to our virtual blocks. Its global arbitrary-scale sweep uses size-preserving updates and the known universe of squares; those restrictions aren't necessary in our comparable-width grid reduction with a directly online primary slab tree. Nonetheless continuous polylog for comparable boxes should be presented as a natural application of the known local technique, with an alternative, simpler proof here, **not** as the main novel theorem. The separate new ingredient is allowing arbitrary dynamically changing weighted red points with exact cached interval weights and current-descendant persistent references. Our focused literature search did not find that same fully-online discrete comparable-box extension; this is not an exhaustive novelty claim.

Charalampopoulos–Radoszewski–Rytter–Waleń–Zuba, *Computing Covers of 2D-Strings*, CPM 2021, https://doi.org/10.4230/LIPIcs.CPM.2021.12, Appendix A Lemma 46, also observes that the complement of corner rectangles has one interval per vertical column and combines it with side-rectangle clipping. Their local dynamic method explicitly rebuilds all k columns in Õ(k) time after a corner-rectangle edit. Our four-monotone-profile / virtual-block merge is a different mechanism giving a polylogarithmic update independent of grid width, and supports arbitrary real coordinates and arbitrary dynamic red weight measures. This is a targeted prior-art comparison, not an exhaustive novelty claim. The continuous-area specialization in Section 8 is explicitly attributed to the closely related established corner-area structure above.

## 1. Exact local problem

Fix a rectangular coarse cell C=I_x×I_y, with half-open axis intervals. Red weights are maintained in a global exact dynamic 2D orthogonal range-sum tree; all local queries are clipped to C. A local blue orthant is the product of an x-prefix or x-suffix and a y-prefix or y-suffix, permitting full intervals. A full interval can be assigned either orientation with a sentinel threshold that covers the whole cell. Empty clipped pieces are omitted.

Classify by orientation:
- LL: x≤a, y≤b;
- LR: x≥a, y≤b;
- UL: x≤a, y≥b;
- UR: x≥a, y≥b.

The two lower staircases and two upper staircases are

    F_L(x)=max{b : (a,b) in LL, a≥x},     (nonincreasing)
    F_R(x)=max{b : (a,b) in LR, a≤x},     (nondecreasing)
    U_L(x)=min{b : (a,b) in UL, a≥x},     (nondecreasing)
    U_R(x)=min{b : (a,b) in UR, a≤x}.     (nonincreasing)

Use −infinity for missing lower thresholds, +infinity for missing upper thresholds. Full y-prefix threshold +infinity and full y-suffix threshold −infinity are allowed. A red point (x,y) in C is uncovered exactly when

    max(F_L(x),F_R(x)) < y < min(U_L(x),U_R(x)).

All comparisons are exact and strict on the uncovered side. A covered orthant uses closed original-coordinate inequalities.

We first build a dynamic local structure for these four profiles and same-direction pair strips. Its cost is polylog per local orthant edit and per external red-weight delta inside C, polylog for exact uncovered query, and Õ(b+1) space for b live local orthants (global red tree separate). In particular, creating a local structure inside a new cell does not enumerate red points already in that cell: each summary evaluates via orthogonal range sums.

## 2. Ordered x slabs and primary tree

Use comparison cuts BEFORE all red keys at a numerical value a and AFTER all red keys at a, in that order. LL/UL prefix x-bound at a uses the cut after a; LR/UR suffix x-bound uses the cut before a. Numerical coarse cell I_x=[l,r) is bounded by cuts before l and before r; for full x-prefix use the cell's final cut and for full x-suffix its initial cut. Coincident cuts share a bucket, even when many blue endpoints coincide; blue record IDs distinguish individual deletions. The formal cut interval containing all red points at a is nonempty in this ordered model regardless of real-length zero.

Collect the current distinct interior x-endpoint cuts, plus the two coarse-cell boundary cuts. Consecutive cuts partition I_x into elementary slabs, covering every red x key exactly once. Maintain them as leaves of a balanced binary ordered primary tree (e.g. a leaf-oriented AVL tree). A leaf interval has a multiset of x-prefix blockers assigned to its RIGHT cut, and a multiset of x-suffix blockers assigned to its LEFT cut, separately by y orientation. An x-prefix blocker ending at cut t is thus assigned to the slab immediately on its left; all earlier slabs are also covered. Conversely an x-suffix blocker beginning at t belongs to the immediately right slab and all later slabs. This includes boundary sentinels.

Within one elementary slab, all four thresholds determined by just its assigned blockers are constants. No leaf at a red point's coordinate is required. At a new blue endpoint cut strictly inside a leaf, split the leaf at that cut; the original left-cut suffix buckets stay at left child, right-cut prefix buckets stay at right child, newly inserted blockers assigned by the above rule. Deleting the last blocker using an interior cut merges the two adjacent elementary slabs, preserving their remaining outside-endpoint buckets. Other edits just change the relevant endpoint multiset. The primary tree supports these insertion/deletion/split/merge operations by O(log(b+2)) structural changes/recomputed nodes. The number of leaves is O(b+1) independent of red population.

Each primary node represents a consecutive slab interval J. Its profiles F_L,F_R,U_L,U_R are defined using only blockers assigned to those leaves, with the same prefix/suffix propagation definitions. It also stores two strips between local SAME-direction boundaries:
    S_↓(x,y) indicator F_L(x)<y<U_R(x),
    S_↑(x,y) indicator F_R(x)<y<U_L(x).
Their totals are restricted to red records with x in the node interval and y in C. At the root these definitions are the true local-cell quantities.

## 3. Monotone threshold ropes

A profile rope is a persistent balanced ordered sequence tree of constant-threshold blocks covering a consecutive x interval. A block is (x cut interval K, threshold t). For a lower profile its weight is
    A_f(K)=weight_R{x in K, y>t};
for an upper profile its weight is
    B_u(K)=weight_R{x in K, y<t}.
All weights clipped to C. Compute each block weight with one global red range-sum query. The rope's internal nodes cache block weight sum and the endpoint thresholds. The thresholds are monotone across blocks.

Standard persistent rope split/join (e.g. balanced 2–3 or AVL sequence trees with interval-length/end-key metadata) takes O(log(b+2)) new structural nodes, with one possible block split at a requested x cut. Split inside a constant-threshold block creates two descriptors and performs a constant number of global red range sums. Concatenating adjacent profile ropes is valid when their thresholds are in the proper monotone order; equal adjoining threshold blocks need not be coalesced. A block may span many consecutive primary slabs but not more changes than there are original slab boundaries.

Augmented threshold monotonicity permits locating the first/last position with f<t, f≤t, u>t, etc., in O(log b) comparisons/rope descent, returning a primary slab boundary. It also permits finding a profile threshold at arbitrary red x. A weighted profile range query on any subinterval K visits O(log b) canonical rope subtrees and at most two partly used constant blocks; whole subtree weights cached, endpoint pieces evaluated by range sums. Thus such range aggregate costs polylog(n+m). Each threshold rope has at most O(number of primary leaves of its interval) blocks.

### Merging two child intervals

Let J_L precede J_R. Denote a child's local profiles by subscripts L or R. For each orientation separately:
* A decreasing LL suffix maximum, on J_L, becomes max(F_{L,L}, c) where c is the maximum b of LL blockers in J_R; the J_R profile is unchanged.
* An increasing LR prefix maximum, on J_R, becomes max(F_{R,R}, c) where c is the maximum b of LR blockers in J_L; the J_L profile is unchanged.
* An increasing UL suffix minimum, on J_L, becomes min(U_{L,L}, d) where d is minimum b of UL blockers in J_R; the J_R profile is unchanged.
* A decreasing UR prefix minimum, on J_R, becomes min(U_{R,R}, d) where d is minimum b of UR blockers in J_L; the J_L profile is unchanged.

The constants are obtainable from the other child's profile extremum (including missing sentinels). Clipping a monotone profile by one constant changes a contiguous prefix/suffix, perhaps empty/full. Find the affected interval by threshold search; split the rope, replace that interval by ONE constant block (exact range sum), and concatenate the child parts. Each merged threshold rope costs polylog time and structural nodes. These constructions define the correct suffix/prefix values because a blocker from the other child either applies uniformly throughout the first child in x, or applies nowhere there.

## 4. Rectangle-weight strip profiles without expanding crossings

For a same-direction pair (f,u), define
    W(f,u;K)=weight_R{x in K, f(x)<y<u(x)}.
Even when f,u are both nonincreasing, the set {x:f(x)<u(x)} can have arbitrarily many intervals. A method that enumerates all crossings would fail under arbitrary repeated edits.

Instead maintain a separate persistent rope S for this weighted strip. Blocks cover contiguous x subintervals of the primary node interval. A block is one of:
1. **constant pair:** both bounds constant, with direct rectangle count;
2. **virtual lower clipping block:** constant lower bound c, upper bound represented by a reference to a monotone upper threshold rope U;
3. **virtual upper clipping block:** lower bound represented by a monotone lower threshold rope F, constant upper bound d;
4. an empty block, if desired (can be represented by inconsistent constants).

A block covers a fixed x interval, and stores its exact total weight. Its references are to threshold (F/U) profiles, not to other virtual-strip formulas. In particular there is no recursive chain of block expressions.

### Virtual block evaluation

For a virtual constant lower bound c with upper profile u, and any subinterval K of the block, let K' be K intersect {x:u(x)>c}. Since u is monotone, find K' (an interval, possibly empty) by one threshold search. On K', the desired weight is exactly

    W(c,u;K) = B_u(K') − weight_R{x in K', y≤c}.

There is no contribution from K\K'. Obtain B_u(K') by the referenced upper rope's cached range aggregate and subtract one global red rectangle query. This identity holds with signed red weights because it is a pointwise indicator identity. If u=+infinity on some interval, B_u there is its entire red weight; if c=−infinity the subtracted count is zero. Extreme other sentinels are similarly valid.

For virtual constant upper bound d with lower profile f, restrict K to K''=K intersect {x:f(x)<d}. Then

    W(f,d;K) = A_f(K'') − weight_R{x in K'', y≥d}.

Again use one cutoff, one referenced profile aggregate, and one global red query. Equality f=d or u=c correctly gives no contribution. This proves that ANY subinterval of a virtual block is evaluable in polylog time, and a rope split inside a virtual block merely creates two block descriptors with the same reference and recomputed totals. The routine never scans the represented staircase.

A strip rope caches subtree sums of its blocks. Thus arbitrary x interval sum costs polylog: a standard contiguous rope range query visits O(log b) full-subtree aggregates plus at most two partial virtual-block evaluations. Split/concat cost polylog by ordinary persistent balancing, since only a constant number of endpoint blocks are split, and each split block has the above polylog evaluator.

### Merging the decreasing pair (LL, UR)

Suppose children J_L,J_R have local decreasing pair f=F_L, u=U_R, with their correct strip ropes S_L,S_R. In left child, only f changes: f becomes max(f_L,c), where c=max LL threshold from right child. In right child, only u changes: u becomes min(u_R,d), where d=min UR threshold from left child.

For J_L find K={x in J_L:f_L(x)<c}, a contiguous suffix since f_L nonincreasing. Split S_L at its first cut. Keep the unmodified initial part of S_L, discard its old strip suffix, insert ONE virtual lower-clipping block on K with constant c and reference to the unchanged child's upper profile u_L. That block represents exactly the new strip on K; no crossings enumerated.

For J_R find K'={x in J_R:u_R(x)>d}, a contiguous prefix. Replace this prefix of S_R by ONE virtual upper-clipping block with constant d and reference to the unchanged child's lower profile f_R. Keep the rest (equal thresholds need not be changed since they are already correct).

Concatenate the resulting left and right strip ropes. This yields exactly W of the merged node's new pair throughout its x interval. The merge uses a constant number of rope operations and virtual-block evaluations, hence polylog work. It doesn't modify underlying child ropes. There is no requirement that f and u have a unique crossing with each other; only each boundary's comparison to ONE constant must have contiguous affected set.

### Merging the increasing pair (LR, UL)

Mirror the x-order, or equivalently:
* in left child, u becomes min(u_L,d) using right-child UL threshold minimum; affected suffix u_L>d, insert virtual upper-clipping block referencing left f;
* in right child, f becomes max(f_R,c) using left-child LR threshold maximum; affected prefix f_R<c, insert virtual lower-clipping block referencing right u.
Concatenate remaining parts. Identical cost and correctness.

### Leaves

Every elementary slab's local four thresholds are constants computed from its two assigned endpoint multisets. Each of its profile and strip ropes is a single constant descriptor with rectangle weight (unless x interval contains no red points, still a valid zero-mass block). This initializes the inductive invariant.

## 5. Dynamic updates and persistent references

For an external red weight or activation delta, FIRST update the global red range-sum tree, then locate its unique local primary slab, recompute that leaf's descriptors using the updated range totals, and recompute all primary ancestors bottom-up using the above merges. We never evaluate a stale changed-child profile against the new red tree: the merge inputs are the recomputed child or an untouched child whose entire x interval excludes the changed red record. Every untouched primary node interval excludes this numeric red x key, so its profile weights remain valid. If a virtual block references an unchanged descendant's threshold rope, that descendant's interval also excludes the changed x; if it references a changed descendant, its owning primary ancestor is on the recomputed path. New strip ropes always use CURRENT child strip ropes and CURRENT child threshold-profile references. No stale reference to the old state of a changed descendant is carried forward. Blue insertion/deletion changes the relevant endpoint groups and elementary slabs, and the same recomputation applies to all O(log b) affected primary nodes/rotations. Blue updates do not change red weights.

This gives polylog amortized local update time. Ordinary balanced primary-tree rotations can be used because each node summary is a function only of its current child summaries and the global range sums; when a rotation changes a node's children just recompute that node. A leaf split/merge changes a constant number of leaves and O(log b) internal nodes via standard balanced-tree updates. No new red points are scanned. Red numeric x coordinates not coinciding with any blue endpoint lie in a leaf gap and need no new primary leaf.

### Memory proof

At a primary node with g elementary slabs, each threshold rope has ≤g constant blocks. Each strip rope has ≤g blocks too: its blocks form a partition into nonempty contiguous elementary-slab unions, and all permanent splitting boundaries are primary slab cuts. Each rope is balanced with O(g) nodes. Summed across all nodes of a primary tree with O(b+1) leaves and O(log(b+2)) height, their structural size is O((b+1)log(b+2)), even without crediting structural sharing. Each virtual block stores one threshold-root reference.

The possible concern is hidden historical roots. By the inductive merge rule, a strip block stored at a primary node refers only to a threshold profile root of a CURRENT proper descendant primary node: a newly made virtual block references a current child, and inherited blocks reference current descendants of that child. Upon a primary structural change or weight update, recompute every changed node from its current children, so this invariant holds, except for temporary states held during the update. In particular a strip cannot reference an arbitrarily long history of superseded threshold-root versions. To see the induction explicitly, label each virtual block by the primary node D whose current F/U root it references. The block's entire x span is contained in D's interval. In a new primary merge a fresh block is labelled by its immediate child; a reused/split block comes only from a CURRENT child S rope and retains its valid descendant label. A red update recomputes every ancestor of its leaf, bottom-up; all other node intervals exclude the changed x key, hence all their descendant-labelled blocks remain correct. A primary rotation or slab split/merge recomputes every node whose children/interval changed, so an obsolete descendant root cannot leak into the new root's summaries except for structurally shared nodes of a CURRENT threshold profile, which are still counted. This is stronger than merely checking that one virtual block's own x span misses the update, and justifies the use of cached profile weights inside every virtual block. All reachable threshold-profile roots are among the currently counted structures (or temporary O(log b) node versions), and threshold ropes themselves contain only constant blocks, never strip references. Sharing of structural subtrees is included in the O(g) per rope bound. Queries may create a constant/logarithmic number of ephemeral split descriptors and release them immediately.

Use reference counting or an equivalent immutable-rope reclamation scheme. Every allocated rope node/descriptor is reclaimed at most once; the total work to deallocate old structures is therefore charged to their allocation (amortized). Temporary memory from the O(log b) rebuilt primary nodes and old versions is within Õ(b+1), using at worst O(b) profile size per changed node; full old and new current trees likewise fit. Thus local live space Õ(b+1).

## 6. Evaluate total uncovered red weight in the cell

At root all four boundary profiles correspond to the full active local orthant collection. Because F_L is nonincreasing and F_R nondecreasing, the predicate F_L≥F_R is true on an initial segment of the x-ordered primary slabs and false thereafter; tie convention favors F_L. Likewise U_L nondecreasing and U_R nonincreasing imply U_L≤U_R is true on an initial segment and false thereafter; tie convention favors U_L. Use binary search on primary-leaf ranks, with threshold lookups in the two ropes, to locate each crossing cut in polylog time (lookup/select are logarithmic). Missing/infinite bounds cause no exception. These two cuts partition the root interval into at most THREE subintervals. In each, one specific lower f and one specific upper u are globally selected.

If f,u have the same monotonicity (F_L,U_R or F_R,U_L), query its stored S_↓/S_↑ strip rope on this subinterval for exact red weight f<y<u.

If f,u have opposite monotonicity, {x:f(x)<u(x)} is a single prefix or suffix of the ordered slabs (possibly empty/full). Find the clipped corresponding interval K by a further binary search over slab ranks. On it f<u, so
    W(f,u;K) = A_f(K) + B_u(K) − weight_R{x in K}.
To verify: if y lies strictly between f and u it contributes to both A_f and B_u, giving 2−1=1; if y≤f only B_u contributes and if y≥u only A_f, giving 1−1=0. Thus two profile range sums and one ordinary rectangle count suffice. On the rest, f≥u means no uncovered points. All boundary equalities handled strictly, including thresholds −infinity/+infinity.

Add the at most three contributions. The local uncovered query takes polylog time independent of the actual complexity of union boundary or the number of staircase intersections. Subtract from total red weight of C (one global range count) to get local covered weight. Cache after each edit if desired.

This closes the fully dynamic mixed-orthant local theorem for d=2.

## 7. Global comparable rectangles: no floor, no red copies

Choose s_x,s_y as the common positive lower bounds on rectangle side lengths. Maintain sparse immutable coarse cells in each axis, as proved in DYNAMIC-DISCRETE-KLEE-CONGRUENT-BOXES-ALL-D.md:

- Allocate disjoint half-open intervals of length exactly s_i (long), or fill a whole short gap of length<s_i (short). A short interval permanently touches two existing long neighbors. Never relocate a created interval within an epoch. A short cell arises only by filling an entire finite gap of width <s_i. Neither neighbor can already be short, since an old short was filled up to both its existing neighbors, leaving no adjacent gap. Thus each short is permanently flanked by long intervals and two shorts are never adjacent.
- Any interval of length ≤Λ s_i intersects O(Λ+1) allocated intervals: the disjoint length-s_i long cells intersecting it number at most floor(Λ)+2 up to endpoint ties, and short cells must have a long separator. This bounds cells inserted by the walk as well, since all remain in the final partition and intersect the requested interval. To ensure a new blue rectangle's entire closed projection covered by allocated intervals, walk along its projection and fill missing gaps. In a gap [L,R), for an unallocated x choose start min(x,R−s_i) if finite R and gap length≥s_i, x if unbounded right, or fill the short finite gap. This uses comparisons and addition/subtraction only. The walk includes the final closed endpoint even if equal to an allocated cell's right cut.
- A clipped box in a coarse cell of widths ≤s_i is a prefix,suffix, or full on each axis, since its side length ≥s_i forbids both box boundaries strictly inside that cell.
- Each box belongs to a constant number of coarse product cells, and a newly allocated interval cannot create additional membership for any previous live box (its projections were already completely allocated when inserted). Instantiate only products actually touched by some rectangle, not the full Cartesian grid.

For each touched product cell maintain the local mixed-orthant structure above and its cached covered weight. Empty historical cells may retain a constant record with zero covered weight. A blue update visits O((Λ+1)^2)=O(1) such cells, updating their clipped orthants and cached counts. A newly touched cell needs only its local one-slab empty profile: no red enumeration since its weights come from global 2D range sums. Delete a box from its recorded cells; no old cell boundary moves.

A red edit updates the global red range tree and locates its unique coarse axis cells by ordered predecessor search. If either coordinate unallocated or no product structure exists, it cannot be covered by any live blue box. Otherwise recompute the local slab and ancestors as above and update its cached covered weight. Maintain one global sum of cached cell covered weights. All coarse product cells are disjoint, so additivity gives the desired statistic, O(1) query.

The number of allocated historical cells can grow with total past blue insertions. Reset the coarse grid at a blue capacity epoch after Θ(n_capacity) blue insertions, or when the live blue count changes by a constant factor (doubling/halving hysteresis, handle n=0/constant separately). At an epoch restart discard local structures and reconstruct from currently live blue rectangles with the same global red range tree (no red scan). Each rectangle inserted into the fresh structure costs polylog as above; rebuild and disposal costs Õ(n_capacity), charged over the Ω(n_capacity) blue operations that prompted the threshold/capacity change. Red-only updates never allocate coarse cells or trigger rebuilding. Space per epoch: O(n_capacity) historical touched cells, O(n) live clipped orthants, and the sum of local polylog space is Õ(n_capacity). With capacity factor matching live count up to constant and initials, plus global red structure this is Õ(n+m). New blue insertions allocate constant cells; all dynamic comparison trees and exact range-sum queries cost polylog in n+m.

This completes the deterministic polylog exact fully dynamic comparable-rectangle discrete Klee theorem.

## 8. Continuous area corollary and relation to subsequent directions

For the same comparable-size class of planar rectangles, the exact continuous union area has a direct polylogarithmic amortized dynamic algorithm too. In every profile and virtual-block equation above, replace weight_R(K×Y) by ordinary two-dimensional Lebesgue area of the rectangle K×Y clipped to its coarse cell, equal to the product of its side lengths. The identities were pointwise indicator identities and the queried pieces are disjoint x intervals, so integrating them preserves exact equality, independent of point mass. All coarse cells are bounded; symbolic before/after endpoint cuts have the same numerical coordinate for length computation and measure-zero cuts are harmless. Every rectangle clipped into its coarse cells is still a corner orthant. No global red range tree or red updates are required; all elementary rectangle weights take constant field operations. The same profile merges, virtual block evaluation, root crossings, coarse-cell updates, space/rebuild accounting and global additive total apply unchanged. This gives deterministic exact polylogarithmic amortized insertion/deletion, Õ(n) preprocessing/space, and O(1) continuous union-area query for the fixed comparable-side regime (including unit squares). It does NOT claim arbitrary-size rectangle union area in this time, which has distinct known lower bounds. If presenting the discrete theorem in a paper, cite this as an elementary specialization of the same grid/staircase approach and prominently credit Agarwal's prior corner-area structure (Lemma 5.1). It is not the primary novelty claim.

The important local theorem holds for four mixed orientations in R² because every boundary can be expressed as one of four monotone staircases, and parent merges clip only ONE boundary in each child. It is not a claim that the signed-vertex forests of the higher-dimensional skyline proof extend automatically to mixed orientations. Higher-dimensional same-direction boundary profiles do not have a simple single interval cutoff against a scalar; their cross section is a genuine multi-dimensional skyline product. Also arbitrary-length rectangles can interact with a large number of coarse cells or clip into two-sided intervals along axes, so the comparable-box assumption remains essential to this global reduction. The proof neither contradicts arbitrary-scale lower bounds nor relies on any purported continuous theorem to handle discrete weights; the previous paragraph is the independent direct area specialization.
