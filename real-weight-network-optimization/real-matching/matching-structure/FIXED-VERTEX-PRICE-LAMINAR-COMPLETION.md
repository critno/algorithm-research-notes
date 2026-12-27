# Fixed vertex-price optimum laminar odd-cover via maximum spanning merges

## Setting and theorem

Let G be any connected loopless graph on odd n vertices, and y a given arbitrary real vertex-price vector. Write residual demand r_e=max(0,y_u+y_v-c_e). Consider nonnegative multipliers z_B on a laminar family of odd vertex sets (including V if needed), satisfying sum_{B containing both endpoints of e} z_B >= r_e for all e. The root is allowed here because n odd. Equivalently these multipliers make y_u+y_v-sum z_B <= c_e. We seek minimum penalty C(y)=sum_B ((|B|-1)/2) z_B.

Let o(t) for t>0 be the number of odd-cardinality connected components in the threshold graph G_t=(V,{e:r_e>=t}). Then

  C(y) = integral_0^infinity (n-o(t))/2 dt.

It equals the sum of values r_e on maximum-spanning-forest Kruskal merges where both merging components are odd. Thus exact evaluation and a realizing laminar family with O(n) nodes take O(m log m) comparisons plus O(m+n) or O((m+n)log n) tree processing. Equal ties are arbitrary in scalar merge evaluation (all exponent changes at one threshold); for realizing family, use batch components at one height. The theorem optimizes only laminar families at fixed y, not all possible odd-set combinations at fixed y.

## Lower bound

Insert root V and singleton leaves in any candidate laminar tree, with zero multipliers if omitted. For each node B let H(B)=sum_{A ancestor-or-self of B} z_A. It increases downward. For t>0, take maximal nodes with H(B)>=t and singletons to fill uncovered vertices. These form an odd-block partition Q_t. If r_e>=t, feasibility gives H(LCA(e))>=t, so endpoints of e are together in Q_t. Thus each raw connected component of G_t is contained in a single block of Q_t. Every odd block contains an odd number (at least one) of odd raw components. Hence |Q_t|<=o(t) and sum_{B in Q_t}(|B|-1)/2 >= (n-o(t))/2. Each internal B occurs at thresholds in an interval of length z_B (from parent H to its own H), so integrating yields the lower bound. Singleton weights are zero.

## Simultaneously optimal nested partitions

Build the raw threshold merge tree T: start singleton leaves, create internal node for each newly merged component at each positive threshold (batch ties); if the positive-edge graph is disconnected, add root V at threshold 0. If already connected at positive threshold root appears there. Each node has parity of size; raw nodes can be even or odd. Every odd nonleaf has an odd number of odd children and hence at least one, and root odd.

Choose a representative anchor a(O) for every odd node O by descending through odd children to a leaf. In particular choose one odd child and inherit its anchor. For each even node E assign external host leaf f(E) as follows using top-down traversal. Its parent P:
- If P has at least one odd child, choose one such odd child O and put f(E)=a(O). E is even, so O != E. All even children may use the same chosen O.
- Otherwise all children of P even, hence P even, and f(E)=f(P).
Root odd has no external host. This is well-defined and host outside E.

For any positive threshold t with raw component C even, the raw component containing f(C) is odd. To prove this, ascend from C through even ancestors with all-even children until the first parent P possessing an odd child O; f(C)=a(O), and C lies in a different child of P. The threshold where C exists is strictly above the merge creating P (ties were batched). Therefore the raw component containing a(O) lies on the leaf-to-O anchor chain, which consists entirely of odd nodes. This proves the claim even when many all-even levels are traversed.

Define Q'_t by attaching every even raw component to the odd raw component containing its external host. Every block contains exactly one odd raw component, all other attached components even; hence each block odd and number of blocks exactly o(t).

Claim: As t decreases, these partitions coarsen (no splitting). It suffices to check a single raw merge P, with all children being current components; multiple disjoint simultaneous merges can be tested in any order or in parallel. If P has odd children, all its even children are attached to one of those odd children by the anchor rule. All their old groups merge into the group containing P when P odd; when P even, they merge into the group of its external host. If P has no odd children, all children are even and inherit the same host f(P), so they were already in the same group and no split occurs. Remaining issues: old odd child groups might carry even outside raw components, and external host groups could themselves be changed at the same threshold. If an outside even raw component C persists, and its current host odd component is absorbed into P, then P must be odd: while C persists the host occupies the all-odd anchor chain below their first common raw merge P0 described above; P0 cannot merge while C persists outside it. Thus C follows its host into the resulting odd P group and is never detached. If C is itself a child of a simultaneous distinct merge, its host rule above applies; in each case it follows exactly the resulting group of its old host or merges with it. More explicitly, every old group consists of an old odd component O and the even components C hosted on O. If C participates in a merge P not containing O, its old host lies outside P, which for a direct even child occurs only for a P with all-even children; then P inherits the same host leaf. If O participates but C does not, host chain guarantees new odd host. If both participate in distinct P,Q, combine these observations (P hosted at same leaf now lying in new odd Q). If both participate in the same merge they stay together. This proves every old block contained in one new block, including simultaneous events.

Because Q'_t coarsens, all its distinct nontrivial groups form a laminar family of O(n) nodes; each group B has an interval of persistence (possibly no positive measure, ignore). Set z_B to interval length. At t>0 the endpoints of any edge r_e>=t lie together in raw component, hence in Q'_t; integrating over t<=r_e establishes coverage. The resulting penalty is exactly the stated integral.

Implementation: build merge tree by Kruskal, compute odd anchors bottom-up and even hosts top-down. To materialize the group tree without expanding per-threshold partitions, sweep raw threshold events descending. Maintain DSU of groups over original vertices and pointers to current group tree root. At each raw merge, union group anchors of all children (a leaf in each child suffices), and additionally f(P) if P even. For disjoint simultaneous raw merges collect all these pairs and execute in a batch; the new DSU roots define newly formed groups, create one new tree node for each consolidated group with previous group roots as children, not intermediate binary unions. Each raw tree edge contributes one union request, so O(n alpha(n)); record old group death/new birth thresholds to obtain persistence lengths. Above max r all singleton; at t=0 complete root may be artificial with zero multiplier. This realizes nested hosts in near-linear time.

## Computing the scalar cost

During descending maximum-spanning Kruskal, merging odd+odd changes odd block count by -2; even+even and odd+even leave it unchanged. Each odd+odd event at r contributes one to (n-o(t))/2 for all t<=r. Equal-threshold internal intermediate parities do not matter because all same r. Summing r over odd+odd events equals the integral.

## Critical matching dual consequence and obstruction

For critical G, maximum over y of

  F(y)=(n-1) sum_v y_v - n C(y)

equals sum_v U(v), where U(v)=min cost perfect matching of G-v. For any y the laminar solution above is feasible and yields all-root lower bound F. Conversely the optimum structured matching dual has root gauge chosen z(V)=0 and achieves every U(v) simultaneously; its laminar penalty is feasible in the fixed-y problem. This is a reduction to unconstrained optimization over n real coordinates with a near-linear evaluation oracle.

But C is not convex. Consider K5 with center 0, all four center-leaf costs 0 and leaf-leaf costs sufficiently large, say 10. Pick y_0=0 and leaves y=(2,1,0,0) or (2,0,1,0). Only positive residuals are those star edges. C=largest residual+third largest positive residual (zero padding), so both endpoints yield 2, while their midpoint (2,.5,.5,0) yields 2.5. Since sum_y unchanged, F not concave. It is not even safe to optimize coordinatewise. For K5 with center-leaf costs 0, leaf-leaf costs 1, y=0 gives C=0 and F=0. Any single-coordinate small positive increment delta creates at least one positive residual delta and C increases by at least delta, so F goes down by at least delta; a small negative increment decreases sum y and leaves C=0. Strict coordinate local maximum, but sum_v U(v)=6 (delete center:2; delete a leaf:1) >0.

This does not prove arbitrary-real general matching impossible, and does not equate fixed-y laminar optimum with full odd-set LP optimum at fixed y. The latter can be lower by overlapping multipliers. Example: a star center with three positive-residual leaf edges of value 1 plus an isolated fifth leaf (all other residuals zero). Laminar cost 2, while assigning weight 1/2 to each of the three triangles consisting of center+two leaf vertices yields penalty 3/2 and covers all star demands. This example can be realized on critical K5 by suitable costs. Thus nonlaminar fixed-y optimum cannot be replaced by this scalar evaluation in a convex LP without further work.
