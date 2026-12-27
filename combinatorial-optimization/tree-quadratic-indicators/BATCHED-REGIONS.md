# Batched-regions addendum: O(n log n) arbitrary-tree indicator QP

This strengthens the complexity of the accompanying arbitrary-tree regional kinetic theorem, **without changing its optimization model, arithmetic oracle, correctness mechanism or witness recovery**. The model remains arbitrary real SPD tree/forest sparsity, arbitrary c,λ, exact continuous x and binary indicators z, bounded-degree real algebraic root/QE operations. The original O(n log² n) proof (or conservative O(n log³ n)) using a single range-tagged sequence tree is a simpler independent implementation. Here we use a separate balanced rope per region during one parent step, batch splitting/joining and entropy charges. No additional experimental timing claim is made; the existing reference tree tests exercise the same deletion logic, not implementation of this optimization.

**Theorem.** Under that model the static arbitrary-tree optimizer takes O(n log(n+2)) arithmetic/comparison/algebraic operations and O(n log(n+2)) persistent words, and returns the entire optimal x,z,value. The implicit profile lookup uses the augmented O(log n) boundary search of the main proof, not a rank-query-inside-binary-search implementation. The argument below identifies the extra implementation costs that are unnecessary in the O(n log² n) proof, and accounts for them.

## 1. The stronger global deletion budget

Write R_u for the number of final active occurrence records of F_u. For a nonleaf vertex u let S_u count the input occurrences after splitting the heavy profile at the union of light breakpoints, before any Gaussian cleanup. Then

    S_u ≤ R_h + sum_{v light}(R_v−1) ≤ sum_{v child} R_v.

For a leaf use S_u=1 (dummy zero profile). Let D_u count actual occurrence removals during Gaussian cleanup, and C_u count true removals/replacements during the optional constant insertion (including replacing a partially clipped record by fresh fragments). Let I_u be the number of new IDs introduced by that constant insertion, I_u≤3. We have exactly

    R_u = S_u−D_u−C_u+I_u.

All equal-adjacent canonicalizations, if implemented at all, may be counted as Gaussian removals retaining an existing piece; the main proof shows adjacent distinct combined source polynomials cannot transform to identical neighboring winners and no such extra-ID operation is necessary. Summing the above inequality over all vertices telescopes each child R_v once against its own final R_v. Thus

    sum_u (D_u+C_u) ≤ 3n + number_of_leaves − sum_roots R_root ≤4n.     (A)

This is much stronger than bounding removals by all light-side splits. Splitting records can make O(n log n) structural replacement IDs overall, but these **split edits** are processed in one batched partition per node. In contrast all actual Gaussian eliminations and indicator trims/covered-record deletions incur only O(n) individual O(log n) operations globally. This is the key scheduling distinction.

## 2. Entropy accounting

For a parent u define b=n_h, A=sum_{v light} n_v (zero for a path vertex), n_u=1+A+b. Let

    Phi_u = n_u log n_u − sum_{v child} n_v log n_v.

The Phi telescope to O(n log n). If A>0, every light n_v ≤ n_u/2. Hence Phi_u≥sum_light n_v log(n_u/n_v)≥A log 2, and also

    sum_light n_v log(A/n_v) ≤ Phi_u,
    A log((A+b)/A) ≤ Phi_u.

Consequently both A+sum_light n_v log(A/n_v) and A[1+log(2+b/A)] are O(Phi_u). There are no assumptions about balance of the original tree beyond the maximum-size heavy choice.

Let k be the number of light breakpoints at u. By the profile size bound k=O(A). Expressions

    O((k+1) [1+log(2+b/(k+1))])

are O(Phi_u) whenever A>0, using monotonicity in k and A≥1. If A=0 use O(log n) as a per-node base charge (needed anyway for indicator and value searches). Summing Phi_u and this per-node base is O(n log n).

## 3. Light sum: Huffman merge of sorted event lists

Each light child has a sorted active profile in its argument. In-order traversal of its persistent tree with lazy tags costs O(R_v) and produces an initial (left-tail) polynomial and a sorted list of pairs (scaled breakpoint coordinate, polynomial coefficient difference between the two adjacent pieces). Scale each breakpoint into x-coordinate and its affine/quadratic coefficients by the positive w_uv. The sum L is obtained by summing initial polynomials and merging the sorted event lists, adding simultaneous coefficient changes. It has a genuine upward derivative jump at every distinct event, since all constituent jumps strictly positive.

Instead of sorting all events together, merge the light event lists using a Huffman-style schedule by their **structural weights n_v** (two smallest first). Every intermediate list's length is at most twice the sum of its contributing weights (plus harmless constant per leaf), so its linear merge work is O(weight). The standard optimal weighted binary merge cost is at most sum_light n_v(1+ceil log₂(A/n_v)), by the prefix-code/Kraft upper bound and Huffman optimality. Constructing the merge schedule costs O(deg(u) log(deg(u)+2)); over the whole tree this is O(n log n). Thus all light-side list traversals and merges are O(sum Phi_u+n log n)=O(n log n). We still query each child's value at zero in O(log n), total n−number of roots queries.

## 4. Batched partition of the heavy profile

At node u, take the existing persistent heavy rope and the sorted array of k cuts t=w x at light breakpoints. Do not apply k independent global rank queries and splits. Use divide-and-conquer on the median cut:
- In a current ordered subsequence find the median cut in the implicit argument ordering (adjacent full quadratics determine the finite boundary by their unique positive-derivative crossing). Carry its exterior argument endpoints and external label bounds from ancestors. Augment the ordinary BST predecessor search with subtree first/last polynomials and the carried predecessor, as in the main proof. Search and split cost O(log(s+2)) on s current records.
- If the cut lies at an existing boundary, partition the sequence there. If inside an occurrence, replace it by two records of the same heavy polynomial with new immutable labels between its exterior neighbors; clip its left/right source intervals at the cut. For a replaced record of label k0, allocate left label (k_prev+k0)/2 and right label (k0+k_next)/2 using the immediate predecessor/successor labels *inside the current subproblem* (use its fixed exterior label bounds at an endpoint). Retire k0 and reserve its value as the permanent separating label of these two recursive subproblems: all future keys in the left subproblem must stay below k0 and all in the right above k0. For a cut between existing records reserve their label midpoint as the separating bound instead. Thus later nested cuts in either sibling cannot collide even if its boundary fragment is replaced several times. Initially exterior bounds are 0 and 1. No reserved separator is assigned to a record. The rational denominator bit length grows at most linearly in the total O(nlog n) structural insertions. The split record may itself have been introduced by an earlier ancestor cut; this causes at most two fresh IDs per cut and no scan. Within a recursion subsequence no two identical fragments are adjacent, since the sibling boundary separates them. Its actual outer source endpoints may be cuts rather than full-polynomial crossings; carry those exact endpoints.
- Recurse on the disjoint left/right record subsequences with the corresponding half of the cut array. At a recursion leaf (one region) keep the resulting persistent rope as an independent root, together with its two exact original source-domain endpoints (possibly infinite). Do **not** join these regions yet.

At any recursion depth d there are at most 2^d subproblems; total records across them O(b+k) because heavy profile count O(b) and at most O(k) split fragments overall. By concavity of log, total split/join/navigation time and new nodes on that depth is O(2^d log(2+(b+k)/2^d)); summing over depths gives O((k+1)[1+log(2+b/(k+1))]). The sorted region roots are recorded directly in an array at their known recursion-leaf indices, so no repeated list concatenation copying. Their immutable sourceRoot_R versions and source endpoints remain available throughout Gaussian cleanup; any new live record can query its source interval there even after neighboring records are deleted. Across all nodes the partition cost is O(n log n) by §2.

The reverse operation after cleanup is to concatenate the surviving nonempty region ropes in their original order along this same balanced split-recursion skeleton (an empty branch returns its other argument). At each level their total surviving records remains O(b+k); standard join costs and the same Jensen/geometric sum give the identical batched bound. This is preferable to sequentially joining every region onto a potentially large accumulated heavy profile.

## 5. Boundary metadata eliminates k expensive initial queries

Augment each balanced sequence-tree subtree with the first and last, say, five records' immutable IDs/labels and current full quadratic coefficients as constant-size metadata, in addition to subtree max θ and lazy tags. An entire Gaussian tag updates those polynomials in O(1), and split/join pulls them from child metadata in O(1). No asymptotic change.

For each region rope after partition, its first/last few **exact source intervals** can be read without an individual logarithmic lookup: the exterior endpoint is its carried cut (or infinity); neighboring internal boundaries are the positive-derivative crossings of the neighboring full heavy quadratics available in the stored first/last metadata. The first/last four records' intervals suffice for all following boundary operations and are computed by O(1) crossings. If the region is short, first/last metadata overlap; handle as a single short list. Store a small cache of these source intervals and full polynomials at region ends. The original sourceRoot_R and explicit region domain are immutable until cleanup finishes.

Only the first and last two centered triples' fields in a region may have changed during partition. Indeed a changed heavy ID is a fragment at a regional end; it affects the center at that end and its immediate inner neighbor, never a farther internal triple. At a cut coinciding with an old boundary no ID splits, but the end center crosses regions and must be invalidated. Set the first/last middle fields to sentinel (cross-region or no triple at global ends), and rebuild any same-region cert at the immediate inner neighbor from its source intervals in the constant-size cache. For ropes of length ≤4, handle all their fields directly. All unchanged farther internal triples retain valid old θ. Updating these O(1) boundary fields per region costs O(log(s_R+2)) new nodes/time for region size s_R; by Jensen

    sum_R log(s_R+2) = O((k+1)log(2+(b+k)/(k+1))).

This is covered by the batch partition bound, not a separate k log n term. The same count holds after cleanup, when at most O(1) boundary fields per surviving region will be rebuilt. All threshold constructions are constant-size algebraic solves; their needed source endpoint values are already in the cache.

## 6. Cleanup using independent region roots and boundary tasks

Keep the nonempty region roots in a doubly linked list in source order. Their numeric max finite θ is stored at each root, so a region due test costs O(1) (compare root max with A_R). A due event retrieves its maximizing middle record ID directly, removes that record, and rebuilds the O(1) affected neighboring triple fields. Use sourceRoot_R for O(log n) lookup of any source record interval needed after a deletion. Refresh the region's first/last source caches (constant many lookups), and queue its still-present region task and affected boundary tasks.

For a cross-region event, queue an *adjacent pair of region IDs*, rather than an arbitrary triple requiring global identifier lookup. Validate that the two nonempty roots are still consecutive with their list pointers in O(1); discard stale tasks. At such a boundary the only potential cross-triple centers are the last record of the left region and the first record of the right region. For each, retrieve its two actual neighbors from end metadata of the region roots and their linked neighbors. A triple can span three regions if a middle root is a singleton; all required records and source intervals are still within constant many linked roots/cached ends. Check direct restricted crossover inversion using the regional kernels in O(1). If neither due, done; if due, delete the offending middle record, with O(log n) update/rebuild cost, refresh caches and enqueue newly affected boundaries. If a whole region becomes empty, unlink it and enqueue its new adjacent region pair. The other old pair tasks become stale. A deletion can alter only constant many boundary triples/tasks; each initial region and boundary is enqueued O(1) times at setup, and every further task is charged to a deletion. There is no O(log n) lookup for each initial cross event.

All internal triple threshold fields that become invalid due to a deletion or change to a cross triple are overwritten locally. Region task max sees only valid same-region θ values, cross fields sentinel. Newly adjacent triples within a region use the immutable original source intervals (with gaps if necessary), and same-region threshold construction is constant algebraic work plus O(log n) source lookup. All these repeated costs are charged to actual removals.

The actual cleanup retains the exact soundness/completeness proof of the main regional theorem: old valid same-region threshold tests are valid by common-kernel global lower bound; cross tests direct; no missing event when region and boundary queues empty. This addendum changes only representation of already-partitioned ranges and their boundary work, not the conditions for deletion.

Total queue/test costs at a node O(k+1+D_u), plus O(D_u log n) record operations/queries (initial boundary setup separately charged to batched partition). By (A), all true cleanup deletions cost O(n log n) globally.

## 7. Transform and rejoin, then constant insertion

When cleanup ends, every surviving region root has max θ<A_R (all cross fields sentinel). Apply its kernel to the entire root as one lazy polynomial+Möbius tag in O(1), rather than splitting a global tree repeatedly. There are O(k+1) roots. The transformed full polynomials at their ends are updated in constant time. Each remaining root's internal fields are correct for its valid triples.

Cross-region certificates now need fresh construction from the stable transformed envelope. For each adjacent nonempty root pair, use stored transformed first/last polynomial metadata to obtain the actual global sequence neighborhoods near that boundary. At most constant many record pointers across linked roots are needed (even if several are singletons). Compute the actual output interval of every one of the two cross-center triples by taking adjacent full-polynomial positive-derivative crossings. These are new *output* domains, not the earlier source-domain cache. Every recomputed threshold comes from these correct stable intervals; the main proof proves these are all active after cleanup. Set numerical fields of those boundary centers to their newly computed θ. Deduplicate centers occurring at both boundaries of a singleton if desired. Cost O(1) algebraic work plus O(log(s_R+2)) field updates per end of root R. Total covered by the same Jensen batch entropy bound in §5.

Join the nonempty transformed roots using the median partition recursion skeleton (§4) to produce one persistent stable profile J_u. Do not need to retain the temporary region list after this join, except persistent nodes if still reachable.

Optional constant insertion uses the O(log n) implicit convex sublevel search in main proof. Any fully covered records and trimmed old IDs can be removed individually (O(log n) each), ordinary adjacency updates at the final new boundary, and the ≤3 new records plus their local fields created. This costs O((1+C_u)log n) and hence O(n log n) globally by (A). No optimization of this surgery is needed. The resulting F_u root is stored for recovery and may serve as the next heavy child.

## 8. Total and exact scope

Combine:
- O(n log n) entropy-charged light event merges,
- O(n log n) entropy-charged batched heavy median partitions/joins, region-boundary field updates and associated persistent copies,
- O(n log n) total true removals and changed-neighborhood operations by (A),
- O(n log n) per-node indicator and evaluation searches,
- O(n) parent/region scalar setup plus total O(n log n) constant-size region tasks/transform tags.

This proves O(n log(n+2)) total field/comparison/bounded-degree algebraic operations and O(n log(n+2)) persistent words. The number of newly introduced record IDs via splitting remains O(n log n), but does not force O(log n) work per ID: they are exactly the median-batch split fragments and local boundary certificates above. Only globally O(n) actual Gaussian/constant deletions use the individual logarithmic update charge. Persistent all-node root references and light traversals share the same asymptotic memory budget; temporary region roots and caches require only their current sizes. The main proof's optimal x,z,value reconstruction and polynomial encoding-length arguments apply unchanged. Exact algebraic model remains the stronger fixed-degree root/QE model, not field+sqrt-only for arbitrary trees.

This O(n log n) statement is a static result. It relies on the augmented-tree O(log n) implicit boundary search and the batched split/join implementation detailed here. The original O(n log² n) regional proof remains a simpler valid implementation if one does independent region range operations or does not use the light-list Huffman merge. Neither the reference test nor these amortization lemmas claim an actual optimized runtime benchmark.
