# Candidate-tree certification for minimum-cost rooted arborescences

Private research note, 2026-12-26. The results in this note are mathematical claims and proposed algorithmic primitives, not public novelty claims. The main positive result is a linear-size purely combinatorial certificate, verifiable in linear time given the certificate; the note does not claim a linear-time algorithm to discover it.

## 1. Problem and notation

Let G=(V,E), |V|=n, |E|=m, be a directed graph with a designated root r, and let T be a supplied out-arborescence rooted at r. We want to determine whether T has minimum total cost among all such arborescences.

Discard loops and arcs entering r. For each nonroot head subtract its minimum incoming cost from all its incoming costs. This changes every arborescence cost by the same constant and makes all costs nonnegative. Write c(e) for normalized cost and a_v=c(e_v), where e_v is T's entering edge at v; a_r=0. The T-subtree of v includes v and all its descendants.

For a nonempty set S not containing r, write delta^-(S) for its entering arcs. The standard arborescence cut LP has dual variables y_S>=0, objective sum_S y_S, and constraints

    sum_{S:e enters S} y_S <= c(e), for every e.

Its primal is integral, and an optimal laminar dual exists by the usual cut uncrossing. For completeness, among optimal duals one can maximize the secondary objective sum_S |S|^2 y_S: an intersecting nonnested pair can be uncrossed to union/intersection, preserving the primary objective and feasibility and strictly increasing that secondary objective. Feasible arborescence bounds each cut variable. We use this classical fact, not a new LP integrality proof.

If T is optimal, complementary slackness forces every positive dual set S to have exactly one T edge entering it. Equivalently S is connected in the underlying tree T, has a unique top v (closest to r), and contains the T path from v to each member. Sets with top v are contained in T-subtree(v); their total dual mass is exactly a_v because these, and only these, enter e_v. A laminar family's sets of one top are nested.

## 2. Marginal form and canonical postorder certificate

For each nonroot top v define

    p_v(x) = sum of masses of top-v sets containing x.

Then p_v(v)=a_v; p_v is zero outside T-subtree(v); p_v is nonincreasing along downward T edges. For nested sets of top v, the charge on an arc e=(u,w) is exactly

    max(p_v(w)-p_v(u), 0).

Conversely, these monotone marginals define nested threshold cuts: for t in (0,a_v] use the connected set {x:p_v(x)>=t}, with mass equal to length of the corresponding interval of t. Only distinct positive marginal levels need be represented. For a nonnested same-top representation the positive difference is a lower bound on charge; arranging nested threshold cuts attains it simultaneously for all arcs. Thus T is optimal iff such marginals exist satisfying all edge charge sums.

### Theorem 1 (exact postorder certification)

Process nonroot vertices in any postorder of T. Let sigma(e) be the residual cost after all previously constructed cuts. Before processing v, all proper-descendant T edges are tight, while sigma(e_v)=a_v.

Reverse the graph inside T-subtree(v), giving reversed arc w->u weight sigma(u,w), and compute shortest distances d(x) from v. For each original arc (u,w) with w inside and u outside the subtree, its terminal distance is d(w)+sigma(u,w). If any terminal distance is less than a_v, reject T.

Otherwise choose

    p_v(x)=max(0,a_v-d(x)) inside the subtree; zero outside,

and subtract max(p_v(w)-p_v(u),0) from each arc's slack. For a_v=0 no search or cut is necessary. If no rejection occurs, the resulting dual certifies T optimal.

**Proof (sufficiency).** Initially all costs are nonnegative. For an arc with both endpoints inside, shortest-path triangle inequality implies p_v(w)-p_v(u)<=sigma(u,w). For a terminal arc, the terminal bound gives p_v(w)<=sigma(u,w). If w is outside, the positive difference is zero. Thus the new residual costs remain nonnegative. The reverse of each descendant T edge has zero cost, so d(parent(x))<=d(x), hence p_v(parent(x))>=p_v(x). Every threshold set is connected and topped v. Its charge on any T edge other than e_v is zero, while e_v receives total a_v. At completion the dual objective equals sum_v a_v=c(T), proving optimality.

**Proof (necessity and laminarity).** Assume T is optimal. Inductively maintain an optimal laminar dual agreeing with all already constructed greedy marginals. Also maintain that each already constructed positive threshold set is a tight strongly connected subgraph in the partial residual graph (proof below). The base follows from cut uncrossing.

At top v the unprocessed old dual has marginal p_v^*, represented by nested sets with maximal set S_v if a_v>0. Its remaining contributions are nonnegative, so feasibility implies

    p_v^*(u) >= p_v^*(w)-sigma(u,w)

for every original arc. Reverse paths from v imply p_v^*(x)>=a_v-d(x), hence p_v^*>=p_v pointwise. A terminal distance below a_v would force positive p_v^* outside the T-subtree, impossible. Thus no rejection.

Replace all old top-v sets by the greedy thresholds. The new support is a subset of S_v. Every unprocessed positive set with a different top is disjoint from S_v or contains it entirely, since its top cannot lie inside S_v (postorder). Therefore other unprocessed sets charge zero on arcs internal to S_v. Replacement might increase top-v charge only on internal arcs, where the greedy marginal is feasible against sigma by the triangle inequality. On arcs entering S_v it decreases charge because p_v<=p_v^*; on arcs leaving or disjoint from S_v it gives zero both before and after. The new full dual remains feasible, with unchanged objective and T tightness. New sets remain laminar with future sets.

For already processed sets inside this subtree, the tight-SCC induction implies d is constant within each such set. Hence p_v is constant there and every new threshold either contains the whole old set or is disjoint. Previously processed sets elsewhere are disjoint. Thus replacement remains laminar with all past and future sets.

The tight-SCC invariant is noncircular. When a threshold set B={x:d(x)<=h} with h<a_v is created, take a reverse shortest path from v to any x in B. Nonnegative slack keeps every path vertex inside B. Each reversed edge w->u on that path has sigma(u,w)=d(u)-d(w)=p_v(w)-p_v(u), so the physical directed path x->v becomes tight. The original T path v->x lies in B because reverse parent edges cost zero. Its proper-descendant T edges were already tight and the new charge on them is zero. Thus B has tight directed paths both ways via v. At later steps constancy of distances on such SCCs ensures new ancestor thresholds contain B entirely or are disjoint, preserving its internal tight edges. This closes the induction.

The old marginal p_v^* in this proof was the marginal of any chosen optimal laminar dual; replacing earlier tops never changes it before v is processed. Hence the greedy marginals are coordinatewise minimum among all optimal laminar duals for the given T. In particular, adding original edges while preserving optimality of the same T (and keeping the same normalization) can only increase these canonical marginals and expand each support. This is not a bound on the number of incremental changes: nested supports and values may change many times.

## 3. Greedy ball hierarchy and arbitrary-root expansion

For each top v, the positive support B_v={x:d(x)<a_v} is connected, and all its previously processed positive sets are contained or disjoint. Contract maximal supports as they arise. At step v the quotient child containing v is the singleton v, since previously processed sets cannot contain v. Each nontrivial ball B may contain several existing children, and the quotient T restricted to B is a tree rooted at v. Distances are constant on each contracted child.

For each nonroot child choose one incoming reverse shortest-path predecessor arc, breaking distance ties by least hop count to obtain a predecessor tree rooted at v. In physical orientation each such chosen arc goes from the child toward its predecessor. All these arcs become tight after the v update.

The ball has a tight internal arborescence rooted at any prescribed physical vertex z in it. On the quotient children, follow the predecessor path from the child containing z toward the root child v, and keep the old T entering arcs for all off-path children. This is a rooted tree: the new path reaches v, and the old off-path parent chains meet it. Along the new path distances are nonincreasing, and along old T edges they are nondecreasing. Therefore for each nested top-v threshold cut, the path enters it exactly once if its new root is outside, and zero times if inside; old off-path T edges cannot enter a lower-distance threshold from outside. Recursively expand each child at its prescribed physical entering head (or at z for the root child).

In this way every positive cut in the hierarchy is entered once if the new physical root is outside and zero times if inside. This property is stronger than mere tight strong connectivity and is used below.

Each nontrivial contraction reduces the number of components, so there are at most n-1 and the total number of children over them is O(n). Top v with no nontrivial ball may have a singleton cut of mass a_v.

## 4. Deferred activation; no repeated terminal queries

The terminal condition in Theorem 1 can be deferred. For each original arc e=(u,w), activate it only when processing a=LCA_T(u,w), where this LCA is in the supplied, static original T. Before then the endpoints cannot have belonged to one previously processed cut, since such cuts lie in proper descendant subtrees. At activation its exact slack is c(e)-P(w), where P(w) is the total already constructed mass containing its head; tail is outside every one of these earlier cuts. Reject if negative. Arcs whose LCA is r are activated/checked at the end (no root dual growth).

When processing v, compute internal distances with all active edges inside its original subtree and ignore dormant outside-terminal edges. Construct the same greedy p_v. Every charge is nonnegative, so any dormant arc that became negative can never recover before its activation. For optimal T, the proof of Theorem 1 guarantees no negative terminal; hence deferral makes no change to the successful greedy marginals. Conversely, if all activations succeed, every previously active edge remains feasible by the internal distance triangle inequality, and every dormant edge is eventually checked. A feasible complete dual again certifies T.

In a quotient implementation, an active external record from owner w with d(w)+nominal(e)<a_v is internal to the new ball (or would be an outside terminal, which is dormant). Such records can be deleted permanently. Surviving nominal keys shift by -(a_v-d(w)) and stay nonnegative. Strict cutoff avoids repeated visits of records exactly at a_v. Total returned nontrivial ball members plus deleted records is O(m+n), if the shortest-path oracle is output-sensitive. No repeated terminal minimum lookup is needed.

## 5. First negative activation is an explicit improving-tree witness

Suppose the deferred procedure first fails on activated arc e=(u,w) at unprocessed a=LCA_T(u,w), with sigma(e)<0. Let C be the maximal earlier positive ball containing w (it exists because normalized costs are nonnegative and P(w)>c(e)). The tail u lies outside C and outside the original subtree of top(C), because C lies in one proper descendant branch of a. Thus replacing T's unique entering arc e_top of C by e does not create a cycle.

Expand C internally into the tight rooted arborescence at physical w from Section 3, preserving all other T arcs outside C. All processed positive dual cuts are still entered exactly once in the resulting global tree, and the old removed/modified edges entering or inside C were tight; the new internal expansion is also tight. The only residual-cost difference is sigma(e)<0, since e_top was tight. Therefore the new tree is strictly cheaper by -sigma(e). This establishes an explicit primal improvement, not just a certificate of infeasibility of a proposed dual.

For a single such acyclic replacement, reducing the dual mass on the cuts crossed by the new e by -sigma(e) makes e tight and preserves tightness of every other selected edge, because each such cut's sole entering selected edge is now e. This relaxes all previously feasible inequalities. Continuing this as a dynamic optimization algorithm remains difficult: subsequent replacements may create cycles; lowering cut masses can destroy the old cluster's tight SCC and arbitrary-root expansion. Splits or rebuilding are needed. No amortized solver bound is claimed.

## 6. Linear combinatorial certificate, without supplying numeric dual values

The following certificate theorem is the strongest complete algorithmic statement here.

**Theorem 2.** There exists an O(n)-size combinatorial certificate (cluster hierarchy and selected physical predecessor edge IDs) for every optimal arborescence T, from which a feasible dual of objective c(T) can be reconstructed and verified in O(m+n) time in the comparison/addition model with standard word indexing. No dual masses or other real values need be supplied in the certificate. A certificate of an incorrect T cannot pass.

The certificate supplies the hierarchy of nontrivial greedy balls described in Section 3. Each ball B has unique original top v, root child the singleton v at its processing step, and a predecessor edge e=(u,w) for each nonroot child C, tail u inside C, head w inside the predecessor child Q. These chosen physical edges form the quotient predecessor tree toward v. Top v that participates in no nontrivial ball of its own has singleton mass a_v. Each child has an anchor t, the top original vertex of the child. Before its parent ball B it has precisely a_t total containing dual mass (t's own processed mass and no intervening ancestor shift, because it remains the anchor).

### 6.1. Reconstruct all numeric shifts by one dependency forest

Let F(x) denote final total dual mass of cuts containing original vertex x. Let K_B be mass from cuts created strictly after B containing all B members. For predecessor e=(u,w) of nonroot child C at B, tail u is outside its predecessor child Q, so its pre-B residual slack equals c(e)-P_before(w), where P_before(w) is previous mass containing w. Shortest predecessor tightness after B gives

    p_B(C) = p_B(Q) - c(e) + P_before(w).

Adding the common future mass K_B and the child anchor's own processed mass a_t yields the identity

    F(t) = a_t + F(w) - c(e).

Construct a dependency arc t->w for each absorbed child anchor t. The dependency structure is a forest: a child's internal dependencies lead to its own anchor; an arc from that anchor goes to a physical member of the predecessor child, whose internal dependencies lead onward along the quotient predecessor tree, ultimately to B's top. A top remains an anchor until absorbed, so it gets at most one outgoing dependency arc. Final cluster anchors t have F(t)=a_t (r has zero). Thus all F(x) are determined by these linear recurrences in one forest traversal, without querying dynamic path sums or solving any shortest path problem.

The future mass of B top v is K_B=F(v)-a_v. Reconstruct

    p_B(C) = F(t)-a_t-F(v)+a_v     (nonroot child anchor t),
    p_B(root child)=a_v.

All quantities use only addition/subtraction and comparisons of original edge costs. If subtraction is not primitive, represent each real as a formal difference (P,N), compare via P1+N2 vs P2+N1, add componentwise, and negate by swapping components.

### 6.2. Linear structure and connected-threshold checks

Check input T is a rooted spanning tree. Check the supplied hierarchy is a forest with original vertices as leaves and O(n) total nodes, and with distinct nontrivial ball tops, valid singleton root child, and valid selected edge IDs.

Confirm every hierarchy cluster is connected in T. Each of the n-1 T edges is assigned to the hierarchy LCA of its two endpoint leaves (use a virtual common root if needed). Sum assigned counts bottom-up; a cluster of s leaves is connected iff its internal T-edge count is s-1. Determine its top by minimum T depth among leaves. Standard static LCA and level-ancestor queries after linear preprocessing identify each crossing edge's children and confirm each predecessor edge joins the specified children. Check every quotient predecessor graph is a rooted tree toward v; total child count O(n).

For every ball B check all reconstructed p_B(C)>=0 and root value a_v. Each T edge crossing two different children of B is checked just once, at its hierarchy LCA B: require p_B(parent child)>=p_B(child). Thus each threshold of p is connected and topped v. The root child has the maximum value a_v; these implicit nested threshold sets have total dual mass a_v without sorting the distinct values. For singleton tops use mass a_v.

### 6.3. Linear reduced-cost check for every original edge

Label hierarchy edge child C -> parent B by p_B(C). Let A(z) be the sum of labels along the path from the virtual common hierarchy root to node z (future mass above z). For a leaf x, add singleton baseline a_x if top x had no nontrivial ball. Verify that this reconstructed total equals F(x). This involves one tree traversal.

For original edge e=(u,w), let B be the hierarchy LCA of leaves u,w and C_u,C_w the respective children below B. Every lower cut containing w but below B excludes u, so its full charge is F(w)-A(C_w). Contribution of the implicit nested top-B threshold cuts is max(p_B(C_w)-p_B(C_u),0). All higher cuts contain both endpoints and contribute zero. Thus total dual charge on e is

    F(w)-A(C_w) + max(p_B(C_w)-p_B(C_u),0).

If endpoints belong to distinct final clusters, use virtual superroot B with p_B=0, which correctly charges all F(w). Check this quantity <=c(e) for each e, in O(1) with the preprocessed hierarchy queries. Loops were discarded (zero charge).

Every reconstructed threshold set is valid and misses r. Their total mass is exactly sum_v a_v=c(T). If all edge constraints pass, weak duality proves T globally optimal. Conversely an optimal T has the greedy hierarchy and shortest predecessor witnesses from Theorem 1, and the equations reconstruct those actual shifts, so its certificate passes. All structural checks, arithmetic, and preprocessing use O(m+n) time and space. No sort of threshold levels is necessary.

## 7. Related structural observations and limitations

### Exchange graph and laminar potential

Weighted matroid intersection gives another verification characterization. Use one exchange vertex per nonroot T edge, identified by its head v. A non-T edge e=(u,v) induces arcs v->x of cost c(e)-a_v for every T edge e_x along the undirected T path u--v. A negative cycle witnesses nonoptimality; absence is equivalent to optimality. If u is outside T-subtree(v), the path includes e_v, so a negative such cost gives an immediate self-loop. Other negative exchange arcs point downward in T. Nonetheless a negative cycle may require multiple downward negative segments.

For example T has r->a=4, a->b=6, a->c=4, b->d=0; add c->a=0, b->c=6, d->b=4, r->d=3. (These can be viewed as pre-normalization costs.) Exchange cycle a->c(-4), c->b(2), b->d(-2), d->a(3) decreases 14 to 13, yet no single downward negative segment plus nonnegative return suffices.

A laminar dual defines potential q_v=-phi(LCA_laminar(par_T(v),v)), where phi is cumulative cut mass of a laminar node. For e=(u,v), minimum reduced exchange-arc cost over x on its tree path equals exactly its dual slack. Indeed all those T edges lie inside common laminar LCA L of u,v, and at least one crosses distinct children of L; hence min_x phi(LCA_laminar endpoints of e_x)=phi(L). This permits shortest-return-path repair proposals on an exchange graph, but changes of T and clusters remain hard.

### No linear construction theorem yet

Theorem 2 assumes the O(n) combinatorial certificate is supplied. Theorem 1 finds it via exact threshold shortest-path searches on a dynamically contracted tree, not via the linear checker itself.

Deferred activation makes each original edge dormant until its static T LCA, and total deleted records/contracted children O(m+n). Static-tree union and weighted offsets are natural tools. The remaining work is an efficient dynamic incoming-record directory that avoids scanning large untouched containers along a deep postorder chain. Unlike the round-based arborescence construction, an arbitrary candidate T can have n sequential ancestor stages, so per-round full-run scans do not directly bound the time here.

Even decision verification includes the exact single-pair shortest-path threshold problem: given nonnegative graph costs, s,t and threshold B>=0, add s->t of cost B and free arcs t->every other nonroot vertex. The candidate consisting of those edges is optimal iff original d(s,t)>=B. This is not a superlinear lower bound, but cautions against claiming that supplied-tree verification alone is trivial.

A related safe sampling rule: if a sampled optimal laminar dual has tight arbitrary-root cluster C, and no negative-slack full-graph arc has head in C, then C can be contracted safely even if other constraints are violated. In any full arbo choose its earliest entering arc into C, replace all remaining entries and internal edges by the tight expansion. All removed head-in-C edges have nonnegative slack, internal cut crossing counts decrease to their minimum, ancestor cut crossing counts cannot increase, and disjoint cuts are unchanged. This does not by itself yield a useful general shrinkage guarantee.

## 8. Sanity checks and status

A small separately generated check used 20,000 candidate trees with feasible nonnegative dual marginals imposed in the generator, choosing each T edge cost equal to its cut charge and adding non-tree arcs of charge plus nonnegative slack. No canonical greedy certification failure was observed. This is only a sanity check; the proof above is the basis for the claims. No claim of an implementation attaining linear discovery of the hierarchy is made.

