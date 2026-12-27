# Guarded capacity bands and SCC-local approximate improving circulations

## Main result

Let G=(V,E) be a residual min-cost circulation instance (possibly obtained from a capacitated transshipment at a feasible primal point). All arc costs and capacities are arbitrary reals, with nonnegative finite or infinite capacities. Assume a finite minimum; remove zero-capacity arcs. Put M=n+m+64. Given a potential p feasible on the infinite-capacity arcs, write r(a)=c(a)+p(tail)-p(head), and define

    H = sum_{a finite} u(a) max(-r(a),0).

The best nonnegative improvement D is minus the minimum residual circulation cost, so 0<=D<=H. For any fixed eta in (0,1/4), there is a deterministic algorithm returning a feasible improving circulation with gain at least

    (1-eta) D - eta H,

using only O(M log M) additional arithmetic/comparison operations, and O(1/eta) independent batches of bounded-integer-capacity, arbitrary-real-cost MCF calls, whose total graph size in each batch is O(M), with capacity bound M^{O(1/eta)}. The arithmetic bound hides the fixed eta factor and dynamic-tree logarithms. A uniform almost-linear integer-capacity real-cost solver therefore implies an almost-linear strongly polynomial additive-gap improvement algorithm, for fixed eta. This is not yet a relative-gap optimizer or a complete strongly polynomial arbitrary-real min-cost flow algorithm.

More generally, if supplied 0<T<=D with H/T<=M^C for fixed C, choose the guard and rounding precision using H/T. The same construction gives gain at least (1-O(eta))D with polynomial integer capacity bound still M^{O((C+1)/eta)}. The missing efficient general gap bracket is discussed at the end.

## 1. Normalize and clip capacities

Reduced costs preserve all circulation costs. If H=0, p certifies no negative cycle, and the zero correction is optimal. Otherwise, for every positive-cost arc replace u(a) by min(u(a), H/r(a)), including positive-cost infinite arcs. This retains an exact optimum: among all optima choose one of minimum total flow; it decomposes into at most m strictly negative simple directed cycles (subtract the path bottleneck until some support edge disappears; if a cycle were positive or zero, remove it to improve the objective or secondary total flow). Its total positive reduced-cost contribution is at most the total negative contribution, which is at most H. Each positive arc therefore carries <=H/r(a) in that optimum. All finite capacities now satisfy

    |r(a)| u(a) <= H.

All remaining infinite arcs have cost zero. A feasible correction in the clipped instance is also feasible in the original residual graph. Opposite residual copies of one original variable may be used simultaneously: their cancellation preserves cost and yields an original feasible correction.

Let theta = eta/16. For the additive theorem take T=H; for the relative theorem use the supplied lower bound T. Set B >= M^10 H/(theta T), a real guard ratio, polynomial in M under the hypothesis. All following comparisons and arithmetic avoid logarithms of unbounded numerical inputs.

## 2. Bands, guard blocks, and deterministic shift

Sort positive finite capacities increasingly. Make greedy bands: the next anchor a is the smallest unused capacity, and the band includes all remaining caps <B*a. Consecutive anchors satisfy a_next>=B*a. Split into runs whenever a_next>B^2*a; within a run adjacent anchor ratio is <=B^2.

Choose an integer L >= 4/theta. For each of the L possible shifts, partition each run into consecutive blocks of at most L bands, by cutting at a fixed residue class of the band index modulo L. There are also forced cuts at run ends. For a cut within a run, mark the final two bands of the lower block as guard bands (mark the entire block if shorter). No guard is needed at a run end: its successor's anchor is >B^2 times its final anchor; nor at the top of the capacity list. A block may have no unmarked bands, in which case skip its local solve.

For an exact minimum-total-flow optimum z*, decompose it into at most m strictly negative simple cycles with coefficients lambda_i. Assign cycle i to the block containing its smallest finite capacity along the cycle. There is at least one finite arc on every negative cycle. For any fixed cycle, at most 2/L of the shifts mark its minimum band as guard. Thus for some deterministic enumerated shift the total gain of the omitted cycles is <=(2/L)D. We choose the best actually evaluated circulation over all shifts, so no randomization is needed.

For a block j with unmarked bands, let l_j be its smallest finite capacity (including guard), D_j its greatest capacity in an unmarked band, and h_j the minimum finite capacity in any higher block, infinity if none. If h_j finite, D_j<h_j/B. Moreover every capacity of this block is <B^{2L+1} l_j, since its at most L bands are in one run. This last inequality is the crucial uniform integer-capacity bound.

## 3. Independent local problems

Process blocks in descending capacity order, with all infinite zero-cost arcs already activated. For each block j, call all previously activated arcs HIGH, and all original arcs in block j FINITE. Lower arcs are not available. Give HIGH arcs infinite capacity and cost zero, regardless of original costs. Each FINITE arc keeps cost r(a) and receives capacity

    U_j(a)=min((1-theta) u(a), M D_j).

The comparator consisting of the retained optimum cycles assigned to this block, multiplied by (1-theta), is feasible: each cycle coefficient <=D_j, there are at most m cycles, and the original cap bound is respected. Every such cycle survives the availability rule. Its surrogate cost differs from its true cost only on HIGH arcs.

Contract SCCs of the HIGH graph (free infinite zero-cost transport inside each SCC). In the contracted graph, add the FINITE block arcs. Discard all arcs between distinct SCCs of this augmented graph: every arc in a circulation belongs to one SCC. The remaining subproblems are independent, one for each new SCC, plus self-loops of FINITE arcs already within an old HIGH SCC. Every HIGH inter-SCC arc is an original arc, not a transitive shortcut. This is the essential difference from a generic reachability cover.

Solve these local min-cost circulations exactly after rounding their FINITE capacities down to integer multiples of

    delta_j = theta T l_j / (H M^6).

Use an optimum of minimum total flow among primary optima. Infinite HIGH arcs may be capped at the total rounded FINITE capacity (or a strict larger bound): every strictly negative simple cycle needs a FINITE arc, so a minimum-total optimum uses at most this total on any one HIGH arc. All local integer capacities are <=poly(M,H/T)*B^{2L+1}. A lexicographic min-total secondary objective is permissible for the generic integer-capacity real-cost solver; alternatively remove positive-support zero-cost cycles using a residual optimum potential and dynamic-tree path-min cancellation.

Rounding error: a minimum-total optimum of an unrounded local instance decomposes into at most its arc count strictly negative simple cycles. Reduce each cycle coefficient by delta_j, floored at zero. Any used FINITE arc loses at least delta_j or all its flow, so satisfies the newly rounded cap. Lost improvement <=delta_j times arc-count times maximum simple-cycle absolute cost. Since all FINITE |r|<=H/l_j and HIGH cost zero, the total over all local instances of a block is at most M^2 delta_j H/l_j <=theta T/M^4. This bound holds even without uniqueness. Skipped blocks contribute no chosen flow.

## 4. Linear aggregate local graph size

Activate every original arc of block j after its solve, including skipped blocks and guard arcs. The SCC partitions of the HIGH graph coarsen monotonically. Any HIGH inter-SCC arc available in a local subproblem is inside an SCC formed by adding the current FINITE arcs, so its endpoints are permanently in one HIGH SCC after this block. It can never be an inter-SCC arc in a later local solve. Every FINITE arc is presented exactly in its own block; if it crossed new SCCs and was discarded, it may subsequently appear once as a HIGH inter-SCC arc at its first merger. Every original arc is used at most twice. In fact a FINITE arc internal to the augmented SCC has no later inter-SCC use, so all nontrivial solver records are charged once, but the factor two is enough.

All blocks and activation times are known before any solving. Compute the offline incremental SCC merge hierarchy by the standard midpoint divide-and-conquer: compute SCCs with active edges at the middle time. For the earlier recursion, split into those SCCs using only their internal earlier-active edges. For the later recursion, contract those SCCs and retain only cross-component arcs, including newly activated arcs. An earlier-active edge goes to one of these two branches; a later-activated internal edge is omitted from hierarchy construction since its endpoints have already merged. At each recursion depth the total edge volume is O(M); isolated vertices can be ignored except for their identity, and the leaves produce a laminar merger forest with at most n-1 nontrivial merger nodes. Precompute ancestor/LCA links. For each original arc (u,v) with activation block t, determine the first merger time of its endpoints from their LCA, or never if different final SCCs. Its unique local use is at max(t,merge-time), with a FINITE self-loop if activation occurs after merging; if no merger, it never belongs to a circulation. Map endpoints to their HIGH components immediately before that block by ancestor search. This lists all subinstances in O(M log M) arithmetic/comparison time. Initial infinite-edge SCCs form initial nodes, with their original edges as merger records. All edge records, including parallel and self-loops, retain identity.

The local calls therefore have aggregate O(M) vertices and arcs, after omitting isolated vertices. A near-linear integer-capacity solver with capacity exponent depending only on fixed eta and C gives near-linear aggregate time; for a parameterized M^{o(1)} bound the local solver must use the uniform global-size parameter, not assume log(local size) controls the input cap bound.

## 5. Expanding actual flows without expensive path-by-path work

The selected local circulations specify actual flow on original FINITE arcs and original HIGH inter-SCC arcs. Old SCCs were contracted and need internal transport. Consider one SCC formed at a merger: its child components are the preceding HIGH SCCs. Its quotient arcs are the original arcs already assigned to this merger, plus any necessary old HIGH crossing arcs (the same records charged in section 4). The quotient is strongly connected. Save an inward and outward spanning arborescence to a chosen quotient root. Initial SCCs of zero-cost infinite arcs are handled identically on singleton children.

Initialize an actual nonnegative arc vector f with all local flows on original arcs (no internal transports yet). At each original vertex maintain the signed demand needed to restore zero divergence. Arrange leaves of the merger hierarchy in DFS order. A Fenwick tree over the leaf array maintains current demands; query each child SCC's sum in O(log M), and update original arc endpoints on every added routing flow. All final SCCs have total demand zero because every local circulation is internal to a final SCC. Process merger nodes from roots to leaves. At one node, its total demand is zero by the parent invariant; sum the current demands over each child. Route these signed quotient demands to zero using the saved inward/outward trees (send all positive supply to the root, then distribute to deficits). This produces feasible nonnegative transport on quotient arcs. Cancel directed cycles in this transport to obtain an acyclic support, without changing its divergence. Store the resulting arc flows in f and update endpoint demands. Each child now has zero aggregate demand. Descend. At singleton leaves demand is exactly zero, hence f is a circulation.

The two arborescences cost linear routing per local quotient, and acyclic conversion costs O(s log s) for s arcs by standard dynamic-tree path-min cycle cancellation: link positive outgoing arcs into a directed rooted forest, whenever an arc closes a cycle subtract the cycle bottleneck by a path update and delete saturated arcs; roots with no positive outgoing edge can be removed from the cycle-search graph, recursively. Each selected/deleted edge is charged once; no need to cancel cycles in total f. The total additional time is O(M log M).

Quantitative transport bound: every local rounded minimum-total optimum decomposes into <=M strictly negative simple cycles. Each uses a FINITE arc, and the sum of cycle coefficients is <=sum FINITE U_j <=M^2 D_j (also valid over all new SCCs of that block). Hence direct original-edge flow mass (sum over selected quotient arcs) is <=M^3 D_j, and the total mass of port pairing requests generated by block j is at most this number. Each such request is rooted at an old HIGH SCC: all chosen quotient flows balance at that SCC, so pair its entering and leaving physical ports arbitrarily.

We do not explicitly store these request pairs. They are an analysis decomposition. When processing a hierarchy node, aggregate all current requests rooted there. Let their total amount be A, equal to total positive plus total negative endpoint demands divided by two (cancellation can only reduce A). For its children, before inter-child routing, first conceptualize matching temporally opposite demands within the same child. Total mass matched this way is A-B, where B is total positive net quotient imbalance. The acyclic quotient routing decomposes into paths of total amount B. Each path visits a child at most once. Therefore the subrequests generated for any PARTICULAR child have total amount <=B + internally matched mass of that child <=A. These subrequests pair actual physical ports, and the Fenwick implementation produces exactly the corresponding aggregate net demands (possibly with additional cancellations). Inducting down the hierarchy, any merger node handles total portable request amount bounded by the sum of initial request masses rooted at it or its ancestors. Those requests all arise from strictly later, lower-capacity blocks than the node's defining merge. This establishes the bound without multiplying by hierarchy depth or destructively enumerating a path per request.

An original finite arc e from block i can receive three kinds of flow: its own finite usage <=(1-theta)u(e), HIGH inter-SCC uses by later blocks, and internal routing in the hierarchy. Every latter use originates from a lower block j. Whether e first became internal in its own block or later, the above request argument shows a total load of at most 2 M^3 sum_{j strictly lower than i} D_j (factor two includes direct inter-SCC uses). A more conservative factor M is also harmless. Since each lower block has D_j<h_j/B<=u(e)/B, and at most M blocks exist, this quantity is <=2 M^4 u(e)/B<=theta u(e). Thus f respects the original residual cap. Infinite arcs need no check. For the cost of all these HIGH uses, |r(e)|u(e)<=H implies total absolute cost <=2 M^5 H/B<=theta T. Original infinite arcs have zero cost, so no error there.

The retained comparator's HIGH cost error is also <=theta T, by the same easier argument directly on its <=m original cycles: each cycle coefficient is <=D_j<=u(e)/B for every HIGH finite arc e on it, and a simple cycle touches e at most once. Absolute cost across all such uses <=M^2 H/B. This comparison uses projection onto the quotients; cycles may become walks or loops, which are feasible circulations before the solver chooses its own min-total optimum.

## 6. Quality and runtime

For the best shift, retained cycles have gain >=(1-2/L)D. Scaling by (1-theta) loses <=theta D. Ignoring comparator HIGH costs costs <=theta T. Rounding over at most M blocks costs <=theta T/M^3. Each local solve is at least as good as its rounded feasible comparator, and expanding selected HIGH flow to actual costs loses <=theta T. Hence actual gain >=(1-theta)(1-2/L)D-3 theta T, which is >=(1-eta)D-eta H for T=H, or >=(1-eta)D if T<=D. Always compare with the zero correction to ensure nonnegative improvement. Enumerating L=O(1/eta) shifts is deterministic.

Aggregate local graph size per shift O(M), capacity exponent O((C+1)/eta) if H/T<=M^C, arithmetic O(M log M). Local caps are polynomially bounded after normalization, with exact real costs. This only assumes the corresponding generic bounded-integer-capacity real-cost MCF solver; it does not invoke an incremental weighted or Boolean distance cover.

## 7. The unresolved global iteration

The additive theorem does NOT imply a relative improvement when H is a loose gap upper bound. Even a relative primal gap reduction would not by itself give strongly polynomial exact optimization over arbitrary real gap scales. Need a dual-gap contraction or an exact fixing/proximity transition.

One relevant bracket: for each finite residual arc define t(a)=1/u(a), and t(a)=0 on infinite arcs. Let R be max(0, max over directed cycles with positive total t of -c(C)/sum t(a)). There is no negative all-infinite cycle under finite optimum. For a cycle with bottleneck lambda, sum t is between 1/lambda and n/lambda, so

    R <= D <= m n R.

The first inequality uses one bottleneck augmentation; the second applies the bound -c(C)*lambda<=nR to the <=m negative-cycle decomposition of a minimum-total optimum. For any D0>=R, SSSP on costs c+D0*t gives a potential p feasible for those costs, hence c+p(tail)-p(head)>=-D0/u(a) on finite arcs and >=0 on infinite arcs. Its H<=m D0. Thus a strongly polynomial polynomial-factor approximation to this maximum ratio cycle (with inverse-capacity transit) would supply both the upper bound H and a lower bound T on D with H/T polynomial. Efficiently computing such a bracket for arbitrary real times and costs remains unresolved in general. Merely finding a negative cycle, or approximating costs to bounded integers without a valid scale, does not provide it.

This note proves the independent SCC-local primal mechanism, not a completed exact dual scaling algorithm.
