# Fully dynamic exact distance in general interval graphs in polylogarithmic time

**Independent research candidate, December 27, 2026.** Fixed-pair query endpoints are arbitrary online live vertices; updates insert/delete arbitrary closed intervals. No properness assumption. The following proof uses a new restricted-domain covering transducer and the cumulative-version sparse-map machinery introduced for dynamic interval scheduling.

## Theorem

Let \(N\) be the maximum live size over an operation sequence (no size bound need be known in advance). On the comparison/word RAM with constant-time comparisons of arbitrary real endpoints, there is a deterministic fully dynamic data structure for an interval graph, with:
- \(O(\log^9 N)\) amortized insertion/deletion,
- \(O(\log^4 N)\) worst-case exact distance query, returning infinity if disconnected,
- \(N\operatorname{polylog}N\) words of space and initialization time.

Logs here are at least one. The bound does not report the entire path (one may use the ordinary interval maximum query to report its edges in output-sensitive time). All arithmetic on auxiliary labels is on \(O(\log N)\)-bit integers. No numerical assumption on real endpoints.

Prior: Bai, Chen, He, Peng and Wu, *Faster Distance Oracles for Dynamic Interval Graphs*, ISAAC 2026, DOI https://doi.org/10.4230/LIPIcs.ISAAC.2026.8, pp. 8:1–8:15, gives \(O(n^{1/3}\log n)\) worst query / amortized update and linear words, and offline \(O(n\log n+t\log^2 t)\) total. Chen, He, Munro, Peng, Wu and Zhang, *Distance Queries over Dynamic Interval Graphs*, Computational Geometry 122 (2024) 102103, gives proper interval graphs logarithmic, general fully dynamic sqrt. We use the same ordinary unweighted graph model, extending to disconnected instances. The present main contribution is the covering transducer and its sparse exit-support product rule; temporal sampling and the coordinate-label renewal are attributed to the recent dynamic interval scheduling work, in particular Akiba, Hexagon 2612.05435v1 (Dec 21, 2026), and *Polylogarithmic updates for two-machine interval scheduling*, Hexagon 2612.06588v1, Sections 4.3, 5, 11, 13 (https://hexagonmath.org/pdf/2612.06588v1). We restate the simple sampling argument needed here.

## 1. Greedy covering and fixed ordered blocks

First work on an integer instance of distinct endpoint labels in \(\{1,\ldots,P-1\}\), \(P=N^{O(1)}\), with \(l_i<r_i\). Use a fixed implicit complete spatial binary tree of height \(h=\log_2 P=O(\log N)\) on possible left endpoint labels; each node \(X\) represents \([a_X,b_X)\) and contains the intervals whose left labels belong to that range. Empty nodes are implicit. Every leaf holds at most one occurrence. Each live interval has a distinct right endpoint label as well. These conditions are later obtained by ordered tickets even for equal real endpoints and point intervals.

For a state \((p,q,c)\), with \(p\le q\), \(p\) is committed covered reach, \(q\) the available pending reach, and \(c\) the number of commitments so far. The pending endpoint can be taken in one step; in the actual query it is the maximum right endpoint among already considered eligible intervals. Scan intervals in nondecreasing \(l\). When a left coordinate \(l>p\) is encountered, if \(q<l\) return disconnected, else set \(p=q\), increment \(c\), and then absorb interval right endpoint by \(q\leftarrow\max(q,r)\). If \(l\le p\), simply absorb \(r\). To finish a spatial block, force coverage up to its right boundary \(b_X\): if \(p<b_X\), either \(q\ge b_X\) and commit \(p=q,c++\), or fail. The output state is \(p',q'=\max(q,\max_{I\in X}r_I),c'\), with failure absorbing. The input \(q\) is interpreted as an artificial endpoint that is available at cost one regardless of \(p\); it may be equal to \(p\).

This scan is precisely the greedy longest reach algorithm, interleaved with a sweep: when committing, every interval with \(l\le p\) has been considered, and the chosen endpoint is the maximum possible. Repeated greedy advances dominate every same-length covering chain (induction on the number of advances, by monotonicity of the frontier). Therefore the result uses the minimum number of advances to cover the target boundary, and among chains using that number it reaches as far as possible. Its pending maximum can be returned separately without affecting that optimality. Forcing coverage at an intermediate split \(b\) is legitimate: if a new advance is needed, the next unscanned interval has \(l\ge b>p\), so no unscanned interval could improve that advance. If no advance is needed, the scan merely continues. Consequently transfers compose exactly over consecutive ordered blocks with their prescribed right boundaries, including empty blocks. If the input already has \(p\ge b_X\), the block returns \(p\), zero advances and the new pending maximum.

For an actual distance query \(u,v\), report 0 if identical and 1 if the intervals intersect. Otherwise orient them so \(x=r_u<y=l_v\). Initialize \(p=x,\ q=\max\{r_I:l_I\le x\}\), which is at least \(x\); scan the canonical spatial nodes for the address range \([x+1,y)\) up to their right boundaries, and if needed force coverage to \(y\) at the end. The total number \(c\) of greedy advances is the number of intermediary intervals, and the graph distance is \(c+1\). An interval starting at \(y\) cannot contribute to an advance from below \(y\). If any step fails, the vertices are not connected. This handles isolated vertices, empty canonical blocks, adjacency, and gaps.

## 2. The crucial restricted-domain local maps

At each right child \(B\), write \(A\) for its left sibling. In every version store only:

\[
 D_B=\{r_I:I\in A\},\qquad q_B=\max D_B.
\]

The local transducer \(f_B\) has **domain \(D_B\)**, not all endpoints or all real values. On \(p\in D_B\), it is the transfer through block \(B\) from \((p,q_B,0)\) to \(b_B\). Store its committed exit \(z\) and number \(c\) of advances, or failure. Pending output is the independently stored \(\max(q_B,R_B)\), with \(R_B=\max_{I\in B}r_I\). For empty \(D_B\) the transducer has no meaningful input. For empty \(B\) the transducer is elementary, and may also be handled by the same formalism.

The following is what makes such a small domain sufficient.

**Lemma 1 (arbitrary transfer from local maps).** Given any spatial node \(X\), arbitrary \(p\le q\), and an immutable view of all descendant local maps and interval sets at the same version, its exact transfer to \(b_X\) can be evaluated using two range-maximum queries (plus their search witnesses) and at most \(h\) descendant local-map queries. In particular, no query calls the requested local map at \(X\) itself.

Proof. If \(p\ge b_X\), finish immediately, returning the new pending maximum. Otherwise compute
\[
 u=\max(q,\max\{r_I:I\in X,\ l_I\le p\}).
\]
If \(u\le p\), fail. Otherwise make one greedy advance to \(p=u\). If this reaches \(b_X\), finish. If \(u\) is attained by an eligible interval in \(X\), choose such an occurrence \(e\) as the origin of the committed endpoint. If it is attained only by the incoming pending endpoint, make one further greedy advance by the same rule; unless finished/failed, this advance strictly exceeds the old incoming \(q\) and must be attained by an interval \(e\) of \(X\).

We now have \(p=r_e\ge q_{\rm initial}\), and every interval in \(X\) with left coordinate no larger than the previously committed reach has right endpoint at most \(p\). In particular all intervals up to and including \(e\) have right endpoint at most \(p\). The ordinary scan can be rewound to just after \(e\), with pending endpoint \(p\): intervals between \(e\) and the original commitment event had left and right endpoints at most \(p\), and therefore do not alter this state. Take the right siblings along the path from leaf \(e\) to \(X\), in increasing coordinate order. For each such sibling \(B\), its left sibling \(A\) contains \(e\) and all the preceding sibling blocks on this path lying within its parent. Earlier intervals outside \(A\) have right endpoints at most \(r_e\), so the pending endpoint on entry to \(B\) is precisely \(R_A\). The current committed endpoint is a live right endpoint of \(A\), either \(r_e\) itself or an endpoint selected in a previously scanned sibling lying in \(A\). Thus it belongs to \(D_B\) and the stored map applies. Propagate the returned endpoint, count and pending maximum. A failed transfer propagates failure. These sibling blocks cover the suffix after \(e\), with the correct right boundaries. Since \(r_e>l_e\), the leaf's own right boundary is already reached; if the suffix is empty there is no unprocessed target. This proves the claim.

To see the exact rewind claim even when some later interval has the same left coordinate as an earlier one, note that the ticket encoding uses strictly ordered left labels. An interval selected by the range maximum has \(l_e\le p_{\rm old}\); if a scan before the advancement absorbed other intervals with the same maximum, their values are all at most \(r_e\). Arbitrary tie-breaking of an attaining interval thus works.

## 3. Ordered lifts and their erasure property

Use a lifting period \(P\) larger than all endpoint labels, as above. For valid input \(p\in D_B\), encode the committed output and count by
\[
 f_B(p)=z-Pc .
\]
Represent failure by the fixed number \(-P(N_0+2)\) of residue zero, where \(N_0\) bounds live size in the current epoch. All finite answers are larger (at most \(N_0+1\) advancements). Residue zero is reserved for failure; no live endpoint has label zero.

**Lemma 2 (single-period monotonicity).** On the domain \(D_B\), \(f_B\) is nondecreasing and its range has width at most \(P\). Furthermore enlarging the visible interval set in \(A\cup B\) only increases \(f_B(p)\) at common valid inputs, and erasure decreases it.

Proof. Larger initial \(p\) can only improve the ordinary greedy reach with the same available pending endpoint. For fixed minimum count, its greatest exit is nondecreasing with \(p\); a smaller count improves the lift regardless of the exit. The initial maximum \(q_B\) is itself an allowed input. Every smaller input can spend one advance to reach \(q_B\) and reproduce the optimal greedy run from \(q_B\) (including all internal intervals), so the count differs from that at \(q_B\) by at most one. If the count is one more, the final greedy exit is at least the exit from \(q_B\) by domination of the reproduced chain. Hence \(f_B(q_B)-f_B(p)\le P\). Failure occurs for all domain inputs or for none: if \(q_B\) can reach the boundary then every input can spend at most one advance to reach \(q_B\); if \(q_B\) cannot, no smaller input can. Adding intervals increases available choices, including increasing \(q_B\), and therefore decreases minimum count or increases the maximum exit with the same count. This proves the last assertion too.

Extend the map periodically to all integers by \(f(x+P)=f(x)+P\) on the periodic extension of its domain and using the last domain point \(\le x\). This is a lift (nondecreasing map of degree one), by Lemma 2. For empty domain use the dominated lift \(f_\emptyset(x)=x-P(N_0+5)\). Nested visible sets give pointwise monotone extended maps: any common domain point improves on insertion, and the predecessor of a point in the larger periodic domain cannot decrease. The order reverses for erasure. The empty convention is smaller than every nonempty map. At valid inputs the artificial extension has no effect on the exact answers.

Call the residue in \([0,P)\) of a lifted output its label, and a set of old-output labels a motion cover if all input values that change had labels in that set.

**Lemma 3 (constant erasure cover).** Erasing one occurrence in \(A\cup B\) gives a constant-size global motion cover for the extended \(f_B\), obtainable with constantly many old-map queries or arbitrary transfers using smaller nodes (Lemma 1).

Proof. Erasing an interval of \(B\) can change a greedy answer only if its committed chain used that interval's right endpoint, since an unchanged valid chain witnesses the old minimum count and greatest exit. For every chain taking this endpoint \(r_e\), all subsequent choices are the ordinary greedy continuation with initial \(p=q=r_e\); intervals earlier than \(e\) had \(r\le r_e\), and earlier-than-commit later intervals can be reconsidered without changing the continuation. Thus all these old outputs have the same *exit label*, namely the residue produced by the old transfer through \(B\) from \(p=q=r_e\) (this continuation has no external pending endpoint exceeding \(r_e\)). It also includes the failure label if the continuation fails. If an old answer failed, erasing a constraint cannot make it feasible. All changes are therefore covered by a constant set.

For erasure from \(A\), the domain loses at most one endpoint. Its old value label covers changes caused by the periodic predecessor moving off that endpoint. The pending maximum can decrease only if the erased endpoint was the maximum. At all surviving domain inputs, an outcome can then change only if the old pending endpoint was committed; these old outcomes share the exit label of the old transfer from \(p=q=q_B\). If the domain becomes empty, its formerly unique endpoint gave a single old output label, covering the switch to the empty lift. Using the predecessor extension preserves this global cover. The required old continuation is evaluated by Lemma 1 with the same old version, not by scanning the old block. This proves the lemma.

For the monotone first-preimage lift \(g(y)=\min\{x:f(x)\ge y\}\), an erasure gives \(g'\ge g\). If \(g'(y)>g(y)=x\), the old \(f(x)\) was affected and \(x\) was the first integer of its old fiber. Consequently a constant erasure cover for \(g\) consists of the first preimages of the labels in the old \(f\) cover, modulo \(P\); a nonattained label is omitted. We can compute these by binary search. All lifts have translation-equivariant inverse threshold queries; \(g^*(x)=\max\{y:g(y)\le x\}=f(x)\).

## 4. Sparse temporal overlays (the one-map primitive)

We recall the sampling device explicitly to distinguish it from the spatial part of this construction. All the sets below are residue sets; take their periodic extensions when using ordered search. A monotone lift is a nondecreasing integer map satisfying \(f(x+P)=f(x)+P\).

**Sampling lemma.** For a lift \(g\) and a residue set \(S\), store its sampled image and, for each image label \(v\), either the least or greatest periodic domain point of \(S\) mapping to a representative of \(v\). Store normalized pairs (translation by the same multiple of \(P\) in both coordinates). With a motion cover \(E\) of old outputs for an update \(g\to g'\), and explicit changes of the domain \(S\to S'\), the sample and exact image gains can be repaired using
\[
 O(1+|E|+|S'\triangle S|+\Delta|g[S]|)
\]
ordered-set and point/inverse-lift operations, where the last term is the signed change in sampled *distinct residue* cardinality. In particular over a sequence, the image-size term telescopes. The same bound allows domains that shrink, not only grow.

Proof. This is the plateau scan of Section 5.1–5.2 of the two-machine scheduling preprint, with domain erasures made explicit. For each old label in \(E\), find the corresponding nonempty lifted old fiber [a,b] using inverse thresholds. Scan the distinct new values on \(S'\cap[a,b]\); after probing \(x\) and seeing \(y=g'(x)\), jump to the successor of the last new preimage of \(y\). Record its residue. Record \(E\), the new images of added input points, and the old images of deleted points. Outside this list the sampled fibers have exactly the same domain points. Recompute the required extremal preimages at the listed labels by taking the successor/predecessor of the endpoint of the new fiber in the new periodic domain and checking membership in that fiber.

Each scanned old fiber allows its two endpoint values and one termination test for free. For an interior scanned value its entire new fiber lies within the scanned old fiber. If its residue appeared in the old sampled image, choose an old sampled preimage, translated to that same lifted value. That point was either erased (charge a removed input label), moved (charge its old output in \(E\)), or unchanged (in which case the value is the old scanned fiber value). Otherwise it is a genuine image gain. Interior charges are unique across different scanned fibers modulo \(P\), since a whole new fiber cannot lie in two disjoint old fibers; inside one old fiber their residues are distinct except possibly the two endpoint values (a degree-one lift has width at most \(P\) along a window of width at most \(P\)). Finally old image labels lost belong to \(E\) or to images of removed input labels, so gains are at most the signed image-size change plus \(|E|\) plus the number of removed input labels. This proves the stated cost.

Consequently if a receiving set grows by taking the union of all values of \(g[S]\) as a source map and domain change, all gains it must receive over a lifetime are at most \(|S_{\rm initial}|+(\text{new domain admissions})+\sum(|E|+\text{domain erasures})\). This is obtained by telescoping, bounding terminal image size by domain size; the same quantity bounds work in sample repair. Store separately each source sample used by a union, rather than charging duplicated projections to the size of that union.

**Overlay.** Suppose lifts \(f_0\le f_1\) are ordered, and a residue set \(K\) contains every label of \(f_1(x)\) whenever \(f_1(x)>f_0(x)\). Put \(g_1(y)=\min\{x:f_1(x)\ge y\}\), and sample \(g_1\) on periodic \(K\), storing the **greatest** input \(y\) per distinct image residue. Then
\[
 f_1(x)=\max\Bigl(f_0(x),\max\{y:y\in K+P\mathbb Z,\ g_1(y)\le x\}\Bigr).
\]
The second maximum is omitted if the sample is empty. Each candidate is at most the actual value, and if strict improvement occurs then the actual value is sampled. Since the sample is ordered by the first-preimage values, its contribution is found by one periodic predecessor lookup (normalize the output keys modulo \(P\), translate the stored greatest witness simultaneously; allow one wrap). Crucially the baseline already known for the previous temporal slot is a scalar, so evaluating a row of \(s\) overlays is a single scalar pass over its \(s\) slots, not a recursive call to spatial children. A sample can use all K labels including labels not actually attained by the map: its threshold still certifies a lower bound, and strict improvement supplies an attained label.

In our application, each old-to-new erasure of \(f_i\) and of its first-preimage map \(g_i\) has a constant motion cover, by Lemma 3. The sampling lemma applies directly to \(g_i[K_i]\) even when the underlying local input domain of \(f_i\) shrinks; the periodic lift accounts for that motion. First-preimage inverse queries for \(g_i\) are simply point queries of \(f_i\). If it is desirable to compute \(\min\{x:f_i(x)\ge y\}\) with arbitrary real ranks, in the encoded integer model first normalize the threshold to the turn spanned by \(f_i(0)\) and \(f_i(P)=f_i(0)+P\), then binary search the \(P+1\) integer points. This needs \(O(\log P)\) exact point queries. It also works for a constant-on-one-turn failure lift and the empty identity shift.

## 5. Temporal slots, and the exit-support product rule

Use the standard binary counter of cumulative versions. A positive slot is the collection at the end of a batch of consecutive earlier assignments, with every address assigned again subsequently erased. Include the initial collection as a baseline positive slot, and a permanent empty predecessor. The nonbaseline batches partition assignment history into the set bits of its length, in decreasing bit rank. Visible collections increase along the slots, and the youngest is the current set. On assignment, erase the address in every surviving old slot, discard the swallowed trailing-one slots, and create the new current slot. A kept slot therefore sees only erasures throughout its lifetime. Keep the exact visible interval sets, right endpoint sets and maxima (via ordinary persistent ordered sets over the sparse fixed spatial tree); they are not the distance oracle and their updates touch only the assigned leaf path. They support queries of the relevant temporal slot or its implicit earlier identical copy.

At each node and every two consecutive slots \(S^-\subseteq S^+\), let a *new interval* mean an occurrence present in \(S^+\) but absent in \(S^-\). New intervals form a subset of the birth batch's assignments, and subsequent common erasures can only remove them. For the initial baseline all its intervals are new.

For each spatial node \(X\) store a growing residue set \(C_X\) for this temporal edge. The purpose of \(C_X\) is the following: if an interval \(e\) in \(X\) is new and is selected as a committed endpoint by a greedy run, and no previously scanned interval in \(X\) extends beyond \(r_e\), then the exit label of the continuation through \(X\) to its right boundary (after selecting \(e\)) belongs to \(C_X\). The failure label zero is used for a failed continuation. The set can contain arbitrary stale or impossible labels, so it need not track the exact set of feasible starting trajectories. This freedom is important.

At a leaf put its new interval's \(r_e\) into \(C_X\), if it exists; its own right boundary \(l_e+1\) is already reached by \(r_e\). No label is needed for an empty sequence of new intervals. At an internal node \(X=L\cup R\) ensure, with all quantities referring to the younger/current slot of this temporal edge,
\[
 C_X \supseteq C_R\ \cup\ \{\operatorname{res} f_R(p):p\in C_L\cap D_R\}\
 \cup\ (\{0\}\text{ if }0\in C_L).
\tag{1}
\]
At birth take just the indicated union; during its lifetime retain all earlier labels and add gains from these sources. Here \(D_R\) is the set of live right endpoints of \(L\); a stale \(C_L\) label no longer live in \(L\) need not be projected. Failure propagates. In particular the coefficient of each child support in (1) is one.

**Lemma 4 (exit-support correctness).** Equation (1) and the leaf rule give the stated continuation guarantee.

Proof. For \(e\in R\), any earlier intervals in \(L\) have right endpoints at most \(r_e\), so can contribute no extra reach after \(e\) is selected. The continuation's behavior in \(R\) is its behavior with the starting committed and pending endpoint both \(r_e\). Its label belongs to \(C_R\). For \(e\in L\), apply the same argument to \(L\). Failure to reach its boundary implies failure of the continuation through \(X\), since right-child intervals all start at or after that boundary. Otherwise its exit \(p\) is the endpoint of a live interval in \(L\) (possibly \(e\)); by the induction it belongs to \(C_L\cap D_R\). The pending endpoint at the boundary is exactly \(R_L=\max D_R\), because any incoming pending value at the time of selecting \(e\) was at most \(r_e\in D_R\). The remaining continuation is thus the right-child local map on \(p\), as in (1). This proof does not require a label projected from a stale/impossible trajectory to describe a real path; for a real trajectory the appropriate label is present and live.

For the local map at a right child \(B\) with sibling \(A\), let
\[
 H_B = D_B^+\setminus D_B^-
\]
be the endpoints newly present in its external domain. Endpoints are distinct tickets, so these correspond precisely to new intervals of \(A\). Maintain
\[
 K_B\supseteq C_B\cup \{\operatorname{res} f_B^+(p):p\in H_B\}
\tag{2}
\]
as a growing union, including any old surplus labels. All reads in (1),(2) use the exact respective slot. Use \(K_B\) as the strict improvement support for the overlay of \(f_B^+\) against \(f_B^-\).

**Lemma 5 (temporal strict support).** Equation (2) contains every higher output label at every strict temporal improvement of the extended map.

Proof on the common meaningful domain. Consider a successful newer optimal greedy chain. If it attains a strictly better lifted value than before, its chain must use an interval new to \(B\), or commit the newly available pending \(q_B^+\) (if larger than the old maximum). Otherwise that same chain is feasible in the older instance with the same count and exit, contrary to strict improvement. In the first case a selected new interval is a prefix-maximum endpoint at its commitment, so Lemma 4 puts its final exit label into \(C_B\). In the second case all trajectories committing this external endpoint coalesce to the continuation from \(p=q_B^+\) with this pending value; since \(q_B^+\in H_B\) when it grows, its label is in the second set of (2). An old failed run may be improved to a finite run only in these same cases. Two failed runs have equal code on their meaningful common domain. At a newly admitted domain point, its newer label is explicitly in \(f_B^+[H_B]\).

For an arbitrary argument \(x\), consider the last point \(d\le x\) in the periodic newer domain. If \(d\) is old as well, it is the same predecessor in both and the common-domain argument applies, with the same integer translation. Otherwise it is a new domain point and its label is in the second set of (2). If the older domain was empty and newer nonempty, all its points are new; if both empty, both are the same dominated lift. This proves the lift overlay guarantee globally, including the wrap between periods.

The first positive slot is covered exactly the same way against the empty predecessor: all domain points are in \(H_B\), so every attained value of its extension is sampled. No density in the integer universe is required.

## 6. How to update the structures without enumerating trajectories

For every live temporal edge at a spatial node store the outgoing source sets in (1),(2), the growing receiving sets \(C_X,K_B\), and the corresponding projection samples, as well as the adjoint sample for the map overlay. A slot with no local difference stores an implicit copy of its predecessor and empty difference sets, not a dense new map. Also maintain the visible endpoint sets per slot so that live membership, maxima and predecessor are direct ordered-tree operations; each spatial node's interval data uses the restriction of the global cumulative version.

An erasure at one address affects only the spatial path of that address and right-child maps whose left sibling lies on this path. For bookkeeping we can include both children of every path vertex. Adjacent temporal edges with no affected descendants and no relevant domain erasure are unchanged. At a binary carry visit the union of the touched vertices of the swallowed batches and the new assignment; equivalently visit vertices on the new edited path and siblings, together with vertices whose nontrivial stored temporal entries are swallowed. This union is ancestor-closed, so the traversal stops at untouched subtrees. This is the elementary sparse-row copy convention described in Section 4.3 of the two-machine preprint; the number of visits is charged below. Unchanged maps and endpoint sets are shared by reference across implicit slots.

In each visited vertex, immutable old rows remain available until the assignment finishes. Apply erasures in all kept slots, and build the new youngest slot, proceeding spatially bottom-up. Visible sets/maxima and new endpoint/domain membership can be prepared first from the persistent interval/address data. At each spatial node:
1. Update the source projections of (1) by the sampling lemma, using its children's already updated exact maps. The domain of the projection \(C_L\cap D_R\) admits labels when the growing \(C_L\) grows; it loses at most one label for each erasure in \(L\). Other than these admissions and erasures, the domain is unchanged. For an old slot, \(f_R\) has the constant motion cover from Lemma 3 if the assignment erased an interval in \(L\cup R\), and the empty cover otherwise. Thus one obtains the actual projected image gains without rescanning \(C_L\). Propagate new \(C_R\) labels and a failure sentinel if present. Retain the union.
2. For a right-child map \(B\), update the projection in (2) with domain \(H_B\). At birth this domain is enumerated from the newly visible endpoints of \(A\), at most the number of birth-batch updates in \(A\). During a kept slot it only shrinks, by at most one per erasure of an endpoint of \(A\). The map again has a constant old erasure cover. New point queries of the map, before its own overlay is updated, are answered using Lemma 1 and already repaired descendant maps; domain predecessor extension is a separate lookup. Old point queries can read the immutable old overlay row. For new inverse point queries use binary search, as in Section 4. Thus the sampling lemma applies without referring to any not-yet-computed map at this node. Admit the new projection gains and incoming \(C_B\) labels into \(K_B\).
3. Repair the overlay's sample of the first-preimage lift \(g_B\) on the growing domain \(K_B\) using the same sampling lemma and the constant old adjoint motion cover of Section 3. This finishes the exact overlay for \(f_B\). Each actual map or inverse value needed in this step before completion is available by the same descendant transfer and binary search. The stored overlay supports queries thereafter by a single temporal row pass.

A right-child map's external domain and maximum come from its left sibling's interval membership, not from any sibling distance map, so computing them beforehand does not introduce a cycle. The map of a child needed in (1) has finished before its parent is processed. The actual new map used by (2) and (3) is evaluated from descendants, **not by evaluating its own partially repaired overlay**. At a leaf the actual transfer is explicit. Empty blocks and empty domains may be handled by direct formulas rather than traversing the implicit tree.

Initialization is the same algorithm with no kept old slots and with the initial intervals all new. At the new slot's birth, source projections can be built from scratch by processing their input residue sets once and exact point queries; the count of these sizes is part of the bound below. New domain sets \(H_B\) may be found by taking the distinct addresses of the birth batch that remain visible, restricted to \(A\). For each touched subtree this can be derived by distributing the batch list or by merging its local lists; no scan over all unchanged old intervals is needed.

All temporal slot comparisons remain monotone by Lemma 2. All projection repairs are instances of the finite-domain lemma (or its version with domain erasures); all needed motion covers have constant cardinality and correctly apply to the full periodically extended maps. This establishes exactness of every row and the spatial transfer induction.

## 7. Total cost (integer addresses)

Write \(H=O(\log N)\) for a common upper bound on spatial height, coordinate bit length and number of active temporal slots. In one finite epoch there are \(m\) initial intervals and \(t=N^{O(1)}\) integer assignments. It is safe to retain all allocations of this epoch; a later epoch reinitializes and discards them. Use deterministic ordered search trees/trie dictionaries with \(O(H)\)-time point searches, order statistics and updates, allowing pointer copies. The cumulative visible spatial trees have ordinary persistent right-endpoint sets and maxima; a point edit of a slot updates a path of length \(O(H)\), with \(O(H)\)-time endpoint-set changes per node. The set of active temporal slots and their local copies can be aligned by scanning a row of length \(O(H)\).

A stored local map point query takes \(O(H^2)\): scan its at most \(H\) temporal overlay entries, with an ordered predecessor lookup at each. An arbitrary transfer using Lemma 1 takes \(O(H^3)\), counting at most \(H\) smaller map queries and ordinary range-maximum queries in the persistent slot graph. A new map point query during its repair has this same \(O(H^3)\) cost (one predecessor in its current domain, then the arbitrary transfer). A new first-preimage query uses binary search in an integer period, hence \(O(H^4)\); old point/inverse queries are no more expensive. All scalar operations and all ordered searches in a plateau repair cost at most \(O(H^4)\), by these bounds. No recursive nesting of arbitrary transfer costs occurs: the suffix siblings already have their explicit sparse overlay rows. The same bound applies to an old erasure cover evaluation, counting its constantly many old continuation transfers and inverse fiber endpoints.

Consider a single temporal slot edge lifetime. For a node \(X\), let \(w_X\) be the number of birth-batch assignments in \(X\) (for the baseline, the number of initial intervals there), and \(z_X\) the number of subsequent assignments occurring in \(X\) while that slot remains live. They bound the numbers of newly visible intervals and erasures relevant to \(C_X\). For a right-child map \(B\) the corresponding request/domain charges use \(w_A,z_A\) from the left sibling as well. These quantities are analysis only; the structure need not know them in advance.

For a projection in (1), the admitted set \(C_L\cap D_R\) has at most \(|C_L^{\rm end}|\) admissions across the lifetime, because \(C_L\) grows. Its removals cost at most \(z_L\), since a kept slot only erases original intervals. The first-image loss charges and erasure-motion covers cost \(O(z_X)\) by Lemma 3 and the sampling lemma. Thus the number of its projected image labels ever sent (initial labels plus gains), including repair work counted in sample items, is
\[
 O(|C_L^{\rm end}|+z_X).
\]
For the actual cardinality bound the coefficient on the first term is exactly one: the exact image size at the end is at most the total admitted domain size, and lost images arise only through a covered old output or an erased input. The failure sentinel is charged to its one source label rather than duplicated. Right child \(C_R\) sends each new label once. We obtain the unit-coefficient recurrence
\[
 |C_X^{\rm end}|\le |C_L^{\rm end}|+|C_R^{\rm end}|+O(z_X),
\]
with leaf birth bound \(w_X\). Summing the additive charges through the tree, where child \(z\)'s sum to their parent's, proves
\[
 |C_X^{\rm end}|=O(w_X+h z_X).
\tag{3}
\]
If \(w_X=z_X=0\) the edge is implicit and empty, with no constant overhead attributed to nonexistent descendants.

For (2), \(H_B\) has at most \(w_A\) initial labels, only erasures thereafter, and the map's erasure cover summed over its lifetime costs \(O(z_A+z_B)\). Its growing image-receiver and all projection-repair items cost \(O(w_A+z_A+z_B)\). Therefore
\[
 |K_B^{\rm end}|=O(w_B+h z_B+w_A+z_A).
\tag{4}
\]
Its entire inverse-sample lifecycle costs a number of items bounded by the right hand side of (4): the sampled image size is at most \(|K_B^{\rm end}|\), the domain grows, and the first-preimage cover costs \(O(z_A+z_B)\). Birth samples and source images are obtained by enumerating the corresponding birth domains; these are included in the same estimates. No item bound uses the total size of a preexisting spatial block or the total number of integer positions.

Now sum over slots and nodes. Any assignment contributes to at most \(O(\log(m+t))\) birth batches over the whole history (one per rank), and to the erasure count of at most \(O(\log(m+t))\) simultaneously kept slots. The baseline contributes its initial population. At each spatial depth an assignment belongs to one block and charges at most one relevant sibling. Hence
\[
 \sum_{X,\text{slots}}(w_X+z_X)
   =O((m+t)H^2).
\tag{5}
\]
The additional \(h\) in (3) gives \(O((m+t)H^3)\) sample items altogether, including separate projected sources before union, all images and inverse samples. The sum of touched-node visits at slot births is bounded by the sum of the birth batch masses over ancestors and siblings, since a positive birth admits only nodes touched in its batch. Any visit caused by a current erasure is on a path/sibling. The \(O(H^2)\)-per-visit overhead of aligning lists and updating persistent visible endpoint trees fits \(O((m+t)H^4)\), smaller than the subsequent item-time bound. To be explicit, persistent address-path updates to each kept slot cost \(O(H^2)\) per assignment per slot, total \(O(tH^3)\); enumerating birth difference addresses distributed along ancestors and siblings costs \(O((m+t)H^2)\) items. There is no global scan at a binary carry: traverse the union-of-touched sparse trees or lists, sharing all implicit copies outside it. The old rows used during an edit remain available by immutable pointers.

Multiplying sample items by their \(O(H^4)\) point/inverse-query cost gives \(O((m+t)H^7)\) total time for the integer epoch; allowing an extra logarithm for implementation details gives the still valid \(O((m+t)H^8)\) conservative bound. Allocation is charged at least one word per allocated cell, so retaining everything allocated during an epoch takes no more words than its total work. Queries allocate only temporary scratch released immediately, and never cause permanent allocation; they may be arbitrarily numerous and adaptive. From Section 1 the query uses \(O(H)\) arbitrary transfers of \(O(H^3)\) each, so \(O(H^4)\) worst-case time.

## 8. Ordered real endpoints, resizing, and ties

Use the comparison-based order-ticket construction of Section 13 of the two-machine scheduling preprint, with two endpoint types and the opposite tie convention for closed intervals. Here is the full needed elementary argument.

An epoch begins with \(m\) intervals, runs at most \(m+1\) outer updates, and has at most \(2m+1\) live intervals. Store one ordered ticket for every left and right endpoint; sort by (real coordinate, endpoint type, occurrence handle), placing **every left ticket before every right ticket at an equal coordinate**. This ensures \(l_i\le r_j\) in the real instance iff its left ticket rank is strictly smaller than the right ticket rank. In particular a zero-length real interval still has a strictly increasing pair of labels. Occurrences have separate stable handles (lookup via a deterministic dictionary). The encoded graph and every exact distance are preserved.

Let \(b=O(\log(m+2))\) be such that the root capacity below exceeds the maximum number of tickets in this epoch. A height-\(b\) ordered ticket tree has a contiguous label universe of length \(4\cdot2^b\); each level splits its range exactly in half, with leaf capacities
\[
 c_0=4,\quad c_1=6,\quad c_{d+2}=2c_d
\]
for a node of remaining height \(d\). A subtree rebuild splits its sorted list into nearly equal halves recursively, assigning labels consecutively at leaves. Every proper descendant of a rebuilt node is at most \(3/4\) full, since \(c_d\le (3/2)c_{d-1}\) and capacities are even. Keep timestamps/real coordinates as opaque ordered symbols. Insertion descends to the proper child by its first ticket until that child cannot fit the next ticket, at which point rebuild the current subtree with the new ticket; at a leaf also use a rebuild. Deletion descends and adjusts the leaf. Labels outside rebuilt subtrees remain unchanged.

For completeness, the potential \(\Phi=\sum_v \max(0,4a_v-3c_{d(v)})\), where \(a_v\) is occupancy, makes the number of relabeled tickets \(O(b)\) amortized per endpoint insertion/deletion. Initially \(\Phi=0\). A single ticket edit increases potentials along its search path by \(O(b)\). At an internal rebuild a full child loses at least its capacity in potential, which pays a constant fraction of the parent rebuild size; other proper descendants end with zero potential. A leaf costs constant. Listing and rebuilding the affected tickets costs their size times polylogarithmic overhead (or use balanced merge-tree construction). Thus across an epoch only \(O(m\log(m+2))\) tickets are relabeled or newly written.

Choose a power-of-two \(P>\!4\cdot2^b\), with a reserved zero, and feed encoded intervals to the fixed left-label spatial tree of Sections 1–7. For every outer ticket edit, retain the old and final encoding long enough to identify the affected live intervals (their handles are stored with tickets). Clear their old left addresses first, delete the actual removed interval if any, then install the final encodings of relabeled and inserted intervals. No two live left or right labels coincide, including in these intermediate cleared/write states, and each written interval has \(l<r\). Renumbering an endpoint of an interval is thus simply one clear and one assignment; a left-address move is also handled. Report only after the whole outer update. The amortized count of resulting integer assignments over the epoch is \(t=O((m+1)\log(m+2))\). Handles of unaffected intervals keep their encoding. This avoids any reliance on real coordinate bit length or actual infinitesimals.

All period turns, sampled values, counter indices and address labels fit \(O(\log(m+2))\) bits: there are \(O(m)\) live intervals, \(P=m^{O(1)}\), and \(t=m^{O(1)}\). Initialize fresh after every \(m+1\) outer updates, using the updated set of at most \(2m+1\) intervals; empty epochs restart on the first insertion. The following epoch's initialization cost is charged to the preceding completed epoch. This renewal ensures that arbitrarily long histories with bounded live population use bounded memory; at most two arenas coexist even if no per-epoch garbage collection is done. A large shrink also causes a new epoch within its initially chosen number of updates; the resource bounds above use the maximum live size \(N\), as stated (one can additionally restart after a constant-factor size shrink to express them in terms of current live size and charge its cost to the deletions).

By Section 7 the total per epoch is conservatively \(O((m+t)H^8)\); hence over outer updates the amortized bound is \(O(H^9)\), with preprocessing and peak space \(N\operatorname{polylog}N\). The direct read-only query of Section 1 uses current labels from the ticket dictionary, current youngest spatial views and \(O(H^4)\) worst time, independent of the number of historical operations. This proves the theorem.

## 9. Remarks and scope

The key improvement is not new top-tree operations. A dynamic skyline representation alone does not solve the join, because exposing dominated intervals can replace a large number of distance-tree parents. The restricted transducer instead needs only actual left-sibling right endpoints, handles an arbitrary pair by two explicit greedy commitments and one suffix decomposition, and produces a degree-one monotone lift on its restricted domain. These lifts have the erasure cover needed for the sparse overlay. The exit-support recurrence (1) is what avoids scanning every recently inserted interval at every later deletion or reintroducing large temporal buffers.

This is an exact unweighted distance oracle. It does not imply the same complexity for arbitrary vertex weights, weighted interval-graph shortest paths, APSP output, or maintaining an explicit distance tree. The word space is near-linear rather than the strict linear-word space of the ISAAC 2026 result. The present theorem is a mathematical candidate, with the comparison-model implementation specified via standard data structures and the cited sparse-map technique; no formal verification claim is made for the whole algorithm.
