# Exact real maxflow values across a connected union of designated face boundaries

## Main theorem

Consider the fixed directed plane-host model of 35-CROSS-FACE-THRESHOLD-FLOW.md, with \(g\) designated faces (possibly shared boundary vertices/edges, repeated occurrences). Permit arbitrary-degree activation/deactivation of any vertex incident to some designated face, and arbitrary real nonnegative capacity changes of arcs incident to at least one designated face, with all other capacities fixed. Infinite capacities may be handled by omitting the infinite intercept roles described below.

Define the incidence graph between designated face nodes and their incident primal vertices. Suppose query endpoints \(s,t\) are incident to some faces in the **same connected component** of this incidence graph. They need not share a face. Equivalently, their designated faces can be connected by a chain of specified faces with consecutive members sharing a primal boundary vertex.

Using the separately completed online two-sided Monge rectangle-minimum structure, the exact maximum \(s\)-\(t\) flow **value** has a deterministic data structure with \(\widetilde O(g^4N)\) preprocessing/space, worst-case update \(\widetilde O(g^3+1)\), and worst-case arbitrary allowed query \(\widetilde O(g^5+1)\) real-operation time. The method is strongly polynomial in the real arithmetic sense. For fixed \(g\) this is polylogarithmic online time per event, with near-linear preprocessing. No fixed threshold is specified or guessed before queries.

An earlier simpler version of the parameter bound used \(g\)-dependent slope counts. The proof below uses simple paths in the face/vertex incidence graph; all affine slopes are then bounded by an absolute constant, yielding the stated \(g\)-dependence.

If the original designated faces do not form such a connected union but can be connected by adding at most \(h-g\) auxiliary designated faces, the theorem applies with parameter \(h\), without requiring any new actual updates: the added faces merely enlarge the permissible boundary interface. More generally an ordered query-face pair can use its own connecting face chain. When two faces are far apart through the incidence graph, this extension may increase \(h\) substantially; the theorem does not solve the unrestricted exact-value problem between arbitrarily distant disconnected designated boundary groups.

The key difference from the fixed-threshold result of 35 is that the reference tentative flow walk is chosen entirely along designated-face boundaries. Its residual contributions therefore leave the immutable inner-dual metric independent of the eventual unknown maxflow value. A few physical transition vertices require small sector-token gadgets. The virtual graph arcs become affine functions of the unknown value with constant integer slopes, and an exact minimum cycle-ratio calculation on a graph of \(O(g)\) vertices recovers the maximum feasible flow value.

## 1. Face-chain reference walk

As in 35, add one artificial primal leaf \(r_h\) in each designated face \(F_h\), linked by a dummy edge to some ordinary boundary vertex. These leaves are for constructing the reference signed walks, not real capacity arcs.

For each ordered query-face pair \((i,j)\) connected in the incidence graph, select a **simple path in the bipartite incidence graph**
\[
 F_i,\ v_1,\ F_{h_1},\ v_2,\ldots,\ v_k,\ F_j .
\]
No face and no transfer vertex repeats. Here \(k\le g-1\). Construct \(\pi_0\), an oriented unit reference walk from \(r_i\) to \(r_j\), by concatenating face-left boundary segments of consecutive faces: start from \(r_i\), walk around \(F_i\) to a chosen corner of transfer vertex \(v_1\); continue around \(F_{h_1}\) from its chosen occurrence of \(v_1\) to its chosen occurrence of \(v_2\), and so on, ending at \(r_j\). Each segment follows one cyclic boundary arc between its designated corner endpoints and traverses each occurrence at most once. If a face shares multiple corners of a transfer vertex, pick one; zero-length segments are allowed. Reference auxiliary-leaf excursions inside an intermediate face, if present, traverse their dummy edge twice in opposite directions and cancel.

The walk uses only primal arcs incident to designated faces and the artificial leaf edges. Its coefficient on each original geometric primal arc has absolute value at most two, since it follows each designated face at most once and each geometric arc has two side incidences. It is conserved at every original vertex, since only the artificial leaves are its endpoints.

For query \(s\in F_i,t\in F_j\), prepend the face-left boundary walk from the chosen \(s\) corner to \(r_i\), and append the face-left boundary walk from \(r_j\) to the chosen \(t\) corner. These cancel the two reference dummy-leaf edges. The resulting signed unit walk \(\pi\) is on the original graph and has net divergence from \(s\) to \(t\).

For an unknown tentative flow value \(\lambda\ge0\), take \(f=\lambda\pi\). The classical residual dual criterion from 35 is
\[
 \lambda\text{ feasible}\quad\Longleftrightarrow\quad
 \text{no negative directed cycle in the dual with dart weights }\
 f(e),\ c(e)-f(e)
 \tag{1}
\]
for left-to-right and right-to-left dual directions of primal arc \(e\).

The two query-boundary walks contribute \(+\lambda\) to outgoing designated-face dart occurrences along their selected cyclic intervals, and \(-\lambda\) to incoming ones, exactly as in 35. All other price coefficients are fixed by \(\pi_0\).

Since both the reference and the query adjustment walks use only designated-face boundary primal arcs, **every dual dart between two non-designated faces has fixed nonnegative length zero or its immutable capacity**, independent of \(\lambda\). This will let us vary \(\lambda\) algebraically after all graph metric preprocessing.

For queries sharing one designated face, the earlier direct mincut oracle applies; the reference model can also use an empty same-face chain. We use the construction mainly for distinct selected faces.

## 2. Ordinary and special primal vertices; constant number of sectors per special vertex

For each original primal vertex \(v\), the reference zero-capacity residual ring around its corresponding dual face carries signed unit coefficients \(\pi_0(e)\) and their negatives. By conservation at \(v\), the total around the cyclic ring is zero. Assign a reference local potential coefficient \(p_v(z)\) on its incident face **corner occurrences**, so each oriented ring arc's unit-reference signed length is \(p_v(y)-p_v(x)\). This is as in 35, but the actual potential at tentative value \(\lambda\) is this coefficient multiplied by \(\lambda\).

Call a primal vertex **special for this reference pair** if it is one of the transfer vertices \(v_h\) on the selected simple face-incidence path. There are at most \(g-1\) special vertices, and each is the endpoint of at most two chosen face-boundary segments. The artificial leaf endpoints are not original vertices; their attachment vertices are ordinary unless independently selected as a transfer.

For an ordinary vertex, every reference boundary segment that visits it passes whole face corners (both bounding primal arc incidences consecutively). Define \(\delta_v(z)\in\{0,1\}\) on a designated-face corner, equal to one when that reference boundary segment traverses the corner; it is zero for every non-designated inner corner. An edge-incidence contribution along the face-left walk is equivalent to potential \(-\delta_v\) on that corner in the zero-capacity dual ring. Since no chosen reference segment starts or ends at this ordinary vertex, these local assignments are consistent at both of each corner's bounding incidences. Thus one may choose
\[
 p_v(z)=-\delta_v(z)
\]
for an ordinary vertex. In particular **all its inner-face corner coefficients are zero**. This remains true if a face walk visits \(v\) many times, because each entire traversed corner changes the two adjacent ring-edge coefficients with opposite net effect.

For a special vertex, apply the same \(\delta_v\) assignment at every whole traversed corner and set it using either adjacent incidence at partial corners. The only discrepancies in the ring-difference equations occur at the endpoints of the chosen face-boundary segments, every one associated with a partial corner. There are at most two such segment endpoints at a special vertex, because the face-incidence path visits that vertex only once. Each discrepancy has magnitude one (or cancels if both endpoints occur at the same corner). Writing
\[
 p_v(z)=-\delta_v(z)+k_v(z),
\]
the correction \(k_v\) is constant along the ring except at those at most two discrepancy steps. Their total increment around the ring is zero by reference conservation. Normalize \(k_v\) to zero at one position. It follows that \(k_v\) takes only a constant number of integer values of constant absolute magnitude, and is piecewise constant in at most three cyclic runs. At inner corners \(\delta_v=0\), so the same bound applies to \(p_v\). In particular, the inner-face incidences of one special vertex can be grouped into a constant number of consecutive ring sectors, discarding empty runs, each with one constant coefficient \(z\). All slopes used below are therefore bounded by an absolute constant, including differences and query adjustments.

This is the main reason to require a simple path in the **face–vertex incidence graph**, rather than just a simple sequence of designated faces with potentially repeatedly chosen transfer vertices.

## 3. Query correction and repeated occurrences

Let \(\eta(z)\in\{0,1\}\) indicate whether the query's added face-boundary segment traverses that designated-face corner occurrence at \(v\), zero on all other faces. At any inactive primal vertex \(v\) that is not an endpoint, both delimiting incidences of a selected corner are traversed together; query segments end only at the actual endpoints and artificial leaves. Therefore the actual zero-capacity ring potential at tentative value \(\lambda\) becomes
\[
 \lambda p'_v(z),\qquad p'_v(z)=p_v(z)-\eta(z).
 \tag{2}
\]
In particular inner-face corner coefficients do not change with the choice of query endpoints; only the designated-face corner shifts change.

Use the block-cut gate of 31/35: if an inactive physical vertex separates \(s,t\) in the underlying undirected host, the maximum flow is zero. If the gate passes, every inactive v has equal actual coefficients \(p'_v\) on repeated occurrences of the same physical incident face. The proof is exactly 35 Section 3: compare the query unit walk to any underlying s-to-t path avoiding v; their difference is a circulation and has zero total around any closed dual walk. Any portion of v's dual face-boundary ring joining two occurrences of the same dual face vertex is such a walk using only arcs incident to v. The path avoiding v gives zero on all of them, so its ring integral, hence the query's, is zero. Auxiliary leaf flows cancel. Thus choosing a representative designated-face incidence is exact whenever v inactive and the gate passes. The same reasoning applies to inner-face repeated incidences, including if they appear in multiple sectors: their weighted route costs agree in any passing query.

For a primal bridge on the block-cut path, the maximum flow is at most its capacity if directed along the s-to-t traversal, zero otherwise. Keep the appropriate minimum bridge capacity bound separately, as in 31. The reference/query net tentative coefficient across a nonseparating bridge is zero, and its residual dual loops are nonnegative. A separating bridge's loop enforces exactly this capacity inequality. All bridges may be ignored in the remaining metric structures. Inactive endpoints are handled by returning zero.

## 4. Static token geometry with special-sector groups

Use the \(g\) original designated dual-face nodes \(q_h\) as virtual vertices. Ordinary cofacial vertices have a single home designated face and one deletion token, with zero-cost bidirectional static incidence links to all their inner faces (ordinary-reference \(p_v\) is zero there). Every boundary primal arc with exactly one designated incident face has its one arc token with zero-cost bidirectional link to its other inner face. All inner dual darts retain fixed nonnegative costs zero and the immutable capacity, with infinite-capacity darts omitted. Original dual darts between two designated face nodes are represented as direct virtual arcs, not inner edges.

A special primal vertex \(v\) receives a new **virtual anchor node** \(z_v\) (one per special vertex), and one token per nonempty inner-incidence sector from Section 2, of constant number. A sector token with coefficient \(k\) joins by zero-cost bidirectional static spokes to the inner faces occurring in that consecutive sector. If the same face appears several times with one or multiple sectors, these links may all be kept; the gate suffices for correctness whenever the vertex is inactive. No fixed price on the spokes depends on \(\lambda\).

Give the sector tokens of a special v their own private home face group corresponding to \(z_v\). Geometrically they can all be drawn in the original dual face corresponding to primal v: place each sector token near its consecutive arc of boundary corner incidences and draw its static fan into that arc. Distinct fan sectors can be disjoint (draw within disjoint collar sectors of the face). The remaining central face region admits a simple auxiliary cycle through the sector tokens in their order. For this special vertex do not draw the old auxiliary links from its deletion token to designated q nodes; its future virtual anchor connections are abstract edges, not part of the static metric embedding. This leaves the center of v's dual face available for its private sector cycle. Ordinary deletion token groups and singly incident boundary-arc token groups still have the disjoint selected-star-neighborhood cycles of 34. These cycles are selected near designated q nodes, and the special sector cycles lie in interiors away from those selected spoke neighborhoods; all actual static edges other than their token contacts are on the occupied side. Thus the number of token boundary groups is
\[
 h\le g+\#\{\text{special vertices}\}=O(g),
\]
with pairwise disjoint private simple cycles. Add the private boundary-copy cycles of 34 when constructing cross-hole Monge matrices, so shortest tree paths used for cut-open preprocessing touch the two relevant copy boundaries only at their endpoints.

The static metric graph has \(O(N)\) size per reference face pair (linear total inner incidence count). All its underlying true inner lengths are nonnegative and independent of \(\lambda\). Token avoidance is enforced by a fixed lexicographic departure penalty as in 31: with all finite immutable capacities summed into \(W\), scalar pad each departure by \(Z>4W\), choose high-cost dummy cycles/arcs as multiples of \(Z\), and decode distances into validity coordinate plus true finite static cost. If any immutable arc has infinite capacity its capacity-bearing dual dart is simply omitted. High-cost dummy paths remain invalid, not substitutes for unbounded actual cutting costs. The factor in \(Z\) is chosen with duplication in cut-open graphs in mind.

Same-face matrices are obtained by the usual dyadic decomposition, and different-face matrices by the two Monge cut-open matrices of Mozes–Wulff-Nilsen (2010), with private-boundary and finite-padding details from 34. Their row/column occurrence total is \(O((g+\log(N+2))N)\), and static entry oracles cost polylogarithmic time with \(\widetilde O(g^2N)\) preparation per reference pair. The static Monge distances' validity and cost pair does not vary with \(\lambda\).

## 5. Dynamic affine arcs and prices in the virtual residual graph

Fix a query pair and its corner shifts \(\eta\). Work with tentative-flow value \(\lambda\) symbolically. Each dynamic arc described below has cost
\[
 \alpha+\beta\lambda,\qquad
 \alpha\in\mathbb R_{\ge0},\quad \beta\in\mathbb Z,\ |\beta|=O(1).
 \tag{3}
\]
An infinite intercept means that the arc or role is absent for any finite tentative value. Ordinary inactive roles are absent as usual.

- **Ordinary deletion vertex v.** If inactive, from home \(q_h\) to its token give departure slope \(-p'_v(h)\), and reverse arrival slope \(+p'_v(h)\), both intercept zero. Static inner-face token links have length zero. For every other designated face j incident to v, add a direct virtual link \(q_h\to q_j\) of slope \(p'_v(j)-p'_v(h)\) and opposite slope on its reverse, intercept zero. These are all disabled when v active. They implement the local deleted ring of potential (2).
- **Special deletion vertex v.** If inactive, connect each designated incident virtual face \(q_h\) to \(z_v\) with slope \(-p'_v(h)\), and \(z_v\to q_h\) with slope \(+p'_v(h)\), both intercept zero. A sector token having constant inner coefficient \(k\) has departure price \(k\lambda\) from \(z_v\), arrival price \(-k\lambda\) to \(z_v\); its static inner links are zero. These links between designated faces, sector anchor and inner faces represent the entire inactive ring by exact potential differences. Disable all of them if v active.
- **Singly designated boundary arc e.** Its token static links are zero, and its departure/arrival intercepts are zero and current capacity in the appropriate order. Its base slopes come from the unit reference coefficient \(\pi_0(e)\) in (1), with the query's outgoing \(+\eta\), incoming \(-\eta\) incidence shifts. A zero/deleted capacity makes both intercepts zero.
- **Arc with two distinct designated incident faces.** The two direct virtual darts have opposite reference slopes \(\pm\pi_0(e)\) plus their tail-minus-head query shifts. Their intercepts are zero and current capacity. Boundary/bridge roles already handled outside these metric arcs.
- **Original inner arc e.** Its static length is zero/c and contains no \(\lambda\) term because the reference/query walks never traverse an arc having no designated incident face.

If a primal arc is disabled implicitly by its endpoint activity but independently retains its old capacity, its old static/dynamic representation has no-smaller length than the true residual dart (same slope, higher capacity intercept). The exact inactive-vertex ring star supplies the true opposite signed residual costs of that deleted arc. Hence retaining old versions does not invalidate negative-cycle equivalence.

The inactive-ring replacement is exact by potential differences and the repeated-occurrence gate of Section 3. In particular a path through an enabled token internally can be replaced by a walk passing through its virtual node (home face or \(z_v\)), with the two additional opposite token role prices canceling. This permits decomposition into terminal-avoiding inner segments between virtual nodes.

For each ordered pair of virtual token groups A,B, add conceptual edges defined by every present source token \(p\in A\), present target token \(q\in B\), and their static token-avoiding distance \(D_{pq}\). Their cost is the departure price of p, plus \(D_{pq}\), plus arrival price of q, of form (3) with nonnegative intercept and constant integer slope. A valid static path has first-coordinate penalty one. Distinct token endpoints suffice here: a path from a token back to itself through inner vertices has nonnegative static length, and that token's two role slopes are opposites for deletion tokens and sum zero for boundary-arc tokens; its intercept total is nonnegative. This is unlike the signed-static-inner threshold construction of 35, where the separately computed same-token return could be negative. No such extra computation is needed in this nonnegative static metric.

The virtual graph includes all direct affine links and these metric affine links. Retain genuine loops over *distinct* tokens in the same virtual group, since those may have negative slope. Negative-cycle existence for any finite \(\lambda\ge0\) is exactly the residual-dual negative-cycle condition (1): inner static cycles themselves are nonnegative; every star/direct walk expands to an actual residual walk of no greater cost, and every actual negative closed walk can be decomposed through virtual nodes, with its terminal-avoiding segments represented by metric candidates. A negative closed walk contains a negative simple cycle. This is the same compression argument as 35 with the extra sector nodes.

## 6. Dynamic matrix minima by slope class

All source role slopes and target role slopes have constant absolute bounds by Section 2, and query incidence corrections change them by at most one (or two for a direct arc between the two query faces). For each cross Monge matrix, partition rows by their reference source slope and columns by their reference target slope. There are constantly many such static classes. Restricting a Monge matrix to any ordered subset of rows or columns preserves Monge, even if the original selected indices are not consecutive. Keep the selected-index lists so a query interval in the original cyclic group order restricts to a contiguous interval in each class (or a constant number of ordinary intervals in a cut-open list).

Apply the online two-sided Monge rectangle-minimum data structure to each class-pair matrix, with its values equal to the static validity/cost pair and its separable **intercept** offsets \(0\) or current capacity. A token activity flag enables/disables its role; an infinite capacity-priced role is absent. Boundary capacity changes alter only these intercepts. Reference slope-class membership is fixed. For the query, classify row and column positions inside or outside the corresponding \(\eta\)-shift boundary walk intervals and split accordingly into constantly many rectangles. Evaluate each such minimum and discard invalid minima (static first coordinate not one). Every surviving answer yields a candidate of known total slope (sum of its two reference classes and query adjustments); keep only the smallest intercept for each ordered virtual pair and total slope. This exactly minimizes the affine cost for any \(\lambda\) within that slope class, and leaves only constantly many edges per ordered pair.

For cross-group matrices use the two cut-open Monge representations and take the union/minimum of candidates. For same-group loops, pre-maintain at each token dyadic node the full-subtree minimum intercept of each total reference slope over all ordered distinct token pairs inside its subtree, obtained from its two child aggregates and its two full oriented cross-matrix minima. Token updates touch only their ancestor chain. When queries shift a home face's two prices by their respective signed query factors on some cyclic interval, distinct nonoverlapping coordinate pieces use the usual cut-boundary LCA rectangles. Pairs inside one ordinary contiguous piece use its canonical contained subtree aggregates plus the boundary-LCA restricted matrices, exactly as detailed in 35 Section 7. Thus every relevant adjustment/slope pair is computed correctly even for self loops; an unshifted global group minimum is not incorrectly used for a pair with different query shift roles.

Direct affine links between designated faces (true arcs or ordinary deletion merges) are stored in constant-number slope classes with actual intercept prices, and dynamic 2D range minima over the two representative occurrence positions, as in 35. Special vertex direct links to its anchor can be evaluated individually per query: there are \(O(g^2)\) such records because only \(O(g)\) special vertices and \(g\) designated incidences per. Their role is present iff that special vertex is inactive.

After these minima have been obtained, the virtual graph has \(h=O(g)\) vertices and \(O(g^2)\) finite affine edges, with all nonnegative real intercepts, and all slopes in one fixed constant integer range.

## 7. Recovering exact maximum flow from the affine graph

For a fixed query, let \(\Gamma\) denote the above affine-edge virtual graph. The residual dual feasibility criterion shows
\[
 \lambda \text{ is feasible}
 \quad\Longleftrightarrow\quad
 \text{every directed cycle of }\Gamma
 \text{ has }A(C)+B(C)\lambda\ge0
\]
together with the separately checked inactive-vertex and primal bridge constraints. Here \(A(C)\) is the sum of its intercepts, \(B(C)\) the integer sum of its slopes. Every intercept is nonnegative, so \(\lambda=0\) is feasible by construction. A cycle with \(B(C)\ge0\) never restricts a nonnegative tentative value. A cycle with \(B(C)<0\) imposes the upper bound \(A(C)/(-B(C))\).

Consequently the exact optimum value is
\[
 \min\left\{C_{\mathrm{bridge}},
    \ \min_{C:B(C)<0} \frac{A(C)}{-B(C)}\right\},
 \tag{4}
\]
or zero if an inactive-separator gate failed. If no negative-slope cycle or finite bridge restricts the value, it is infinite (as can occur with unbounded capacities). Equality at the computed finite bound is allowed: the residual criterion forbids negative, not zero, cycle length.

We can compute the cycle-ratio minimum by an elementary fixed-parameter dynamic program with no numerical binary search.

Let every affine slope have magnitude at most a constant \(b_0\), and \(h=|V(\Gamma)|\). For each start vertex \(s_0\), for walk length \(k=0,\dots,h\) and accumulated slope integer \(b\in[-b_0h,b_0h]\), maintain the minimum intercept sum of a walk from \(s_0\) to each vertex \(u\) of exactly that length/slope. Start with the value zero at \(k=0,b=0,u=s_0\) and infinity elsewhere. On every transition through edge \(u\to v\) of intercept \(\alpha\), slope \(\beta\), add \(\alpha\) to the intercept and \(\beta\) to the slope, minimizing the new state. For each finite state returning to \(s_0\) with \(1\le k\le h\) and \(b<0\), evaluate its intercept divided by \(-b\) and retain the smallest quotient over all starts.

Every simple directed cycle has length at most \(h\), so it is represented. Any negative-slope closed walk decomposes into simple cycles; because all intercepts are nonnegative, its ratio is at least that of one negative-slope constituent. Indeed if \(r\) is the least ratio among its negative-slope constituents, then
\[
 \sum A(C_i)\ge r\sum_{B(C_i)<0}(-B(C_i))\ge r\left(-\sum B(C_i)\right).
\]
Thus minimizing over these walks cannot create a spuriously smaller bound, and the DP equals the exact cycle constraint in (4). Complexity is \(O(h\cdot h\cdot(b_0h)\cdot |E(\Gamma)|)=O(g^5)\) real operations, since there are only constantly many slope candidates per ordered virtual pair. Compare quotients by cross multiplication of bounded integer denominators, and output the ratio exactly; no capacity-dependent iterations occur.

## 8. Global resource bounds

For each ordered connected query-face pair, there are \(O(N)\) static inner vertices/arcs and token incidences, and \(O(g)\) token groups (at most one extra private group per distinct special transfer vertex). Cross-hole metric oracle preprocessing is \(\widetilde O(g^2N)\) per reference pair. The static Monge matrix row/column occurrence count is \(O((g+\log N)N)\) before partitioning by base slopes, and the constant number of slope classes changes this by only a constant factor. Direct arc/merge ordered incidence records are also \(O(N)\) per reference pair. The online Monge structures require near-linear preprocessing in their row/column occurrences and shared static entry cost. All ordered reference pairs thus cost \(\widetilde O(g^4N)\) preprocessing/space.

A variable vertex is either ordinary or special for a given reference pair. In either case it affects only a constant number of token role pairs (at most a constant number of inner sectors), since the incidence path uses that transfer vertex at most once. It may also affect \(O(g)\) direct links to/from designated faces. Each token coordinate appears in \(O(g+\log N)\) relevant cross/same-face matrix instances (with a constant number of slope classes/cut copies); each individual online Monge update is polylogarithmic in \(N\). Aggregated same-group loop minima are updated on its logarithmic ancestor chain. A boundary capacity update modifies a constant number of tokens or direct arc records per pair. Thus total worst-case update is \(\widetilde O(g)\) per reference pair and \(\widetilde O(g^3+1)\) over all pairs, independent of the degree of a toggled vertex.

A query chooses any connected reference face pair, does the block-cut activity/bridge checks, identifies its cyclic corner adjustments, evaluates all direct and token affine minima in \(\widetilde O(g^2+1)\) time, and runs the \(O(g^5)\) DP. Therefore worst-case query time is \(\widetilde O(g^5+1)\), giving the theorem.

The crucial hypothesis is the connected designated-boundary incidence path. It lets the reference flow use only edges with a designated face incidence, so the immutable inner-dual metric is independent of the unknown \(\lambda\); furthermore local inner potentials differ only at constantly many sectors of each transfer vertex. For faces in disconnected designated-boundary components, a general fixed reference path through the interior would introduce \(\lambda\)-dependent inner-dual lengths, losing this static Monge-affine compression. The general fixed-threshold decision theorem of 35 remains available, including reachability across any pair of specified faces. Adding a face-connector chain of modest length to the specified family restores the connected-boundary hypothesis at the cost of increasing the parameter.

## Offline corollary independent of the unrestricted online Monge theorem

For a given sequence of \(T\) updates and queries in this same connected-face setting, use the generic offline Monge structure (33) for every slope-class matrix and every requested restricted rectangle. The query positions and query-dependent slope adjustments are known in advance, regardless of the unknown optimum value, since the matrix minima concern only intercepts within fixed slope classes. None is selected adaptively by the subsequent exact cycle-ratio DP.

The full-subtree group aggregates do not obstruct offline processing. For each dyadic oriented cross matrix and its slope class, request its full-matrix minimum initially and after each point update affecting that instance. This adds one query per such matrix-update occurrence. In a chronological replay these precomputed full minima give all aggregate updates, and the original restricted-rectangle answers give the remaining interval-boundary contributions. Then run the exact small cycle-ratio DP for each physical query.

The total point/list/rectangle occurrences across reference pairs are \(\widetilde O(g^3(N+T))\); static metric preparation remains \(\widetilde O(g^4N)\), and the ratio queries together take \(\widetilde O(g^5T)\). Consequently an independent deterministic offline total bound is \(\widetilde O(g^5(N+T))\) and working space of at most that order. This version uses only the proved offline Monge decomposition and standard static planar distance machinery; it is available independently of the stronger online rectangle theorem. For constant \(g\) it remains near-linear total time.
