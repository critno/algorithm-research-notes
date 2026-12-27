# Near-linear total offline exact planar maxflow values with cofacial updates and arbitrary cofacial query pairs

## Main theorem

Let \(G\) be a fixed directed plane host of size \(N\), with finite arbitrary nonnegative real capacities and one specified face \(F\). Given a sequence of \(T\) events offline, allow:

- enabling or disabling a vertex incident to \(F\), with all of its incident arcs (arbitrary degree);
- arbitrary exact capacity change of a primal arc incident to \(F\) (zero is deletion; restoring a finite nonnegative capacity is insertion);
- a value query for the maximum flow between any given two distinct vertices incident to \(F\).

All capacities of arcs not incident to \(F\) are immutable. Individual capacity changes of interior chords are not included, even when both endpoints are on \(F\); such arcs may disappear/restored through a cofacial vertex toggle. Repeated boundary corners, articulation vertices and bridges are allowed. Query value is zero if either distinct endpoint is disabled.

There is a deterministic algorithm answering the whole offline sequence in
\[
 \widetilde O(N+T)
\]
total time and working space, counting exact real additions/comparisons (no dependence on capacity magnitudes or integrality). It returns scalar optimum flow values, not entire flows.

This strengthens the arbitrary-cofacial-query online tradeoff of 31-COFACIAL-DYNAMIC-MAXFLOW.md in the offline model. The fixed-pair polylog online theorem there remains independent. The new ingredient is an asymmetric static Monge submatrix-minimum structure whose construction is proportional to one side only, when a static range-nearest oracle on the other side is shared. Coupled with nesting of canonical time intervals, it completely avoids the unproved fully dynamic two-sided weighted rectangle minimum interface that blocked the stronger online result.

## 1. Previous ingredients and remaining matrix task

Use the static token graph, dual contraction proof and block-cut gates of 29-COFACIAL-ONLINE-REACHABILITY.md and weighted version in 31-COFACIAL-DYNAMIC-MAXFLOW.md. In brief:

- Every cofacial boundary vertex or nonbridge boundary arc becomes one token in the selected cyclic face order, irrespective of degree. There are \(K=O(N)\) tokens. The immutable inner dual determines static token-avoiding distances. An enabled deletion token has price zero and a disabled deletion token is absent; each boundary arc token has its corresponding source and target additive prices, namely 0 and its current capacity in the appropriate order.
- The block-cut tree first handles inactive separating articulation vertices and endpoint activity, and obtains the minimum capacity bound of any separating primal bridge (zero in a direction that cannot carry the requested flow). These dynamic path flags/minima are computed in \(O(\log^2(N+2))\) time per event with standard heavy-light decomposition. Repeated boundary occurrences of any inactive vertex straddling a query's two split faces imply that it is one such separating articulation, so the fixed selected occurrence of its single token is sufficient if the gate passes.
- For a query \(s,t\), the token order is split into a cyclic interval \(I\) and complement \(\overline I\) by adding the artificial primal arc \(t\to s\). The weighted planar cut duality and contraction equivalence prove that the exact mincut value, hence max-flow value, is the lesser of the bridge bound and
\[
 \min_{p\in\overline I,\,q\in I}\bigl(a_p+d(p,q)+b_q\bigr),
 \tag{1}
\]
where \(a_p,b_q\) are current finite prices when the corresponding points are present. Here \(d(p,q)\) is the static inner-dual token-avoiding distance (possibly infinite).
- A static segment tree over the token order has, at each internal node, two oriented cross matrices between its disjoint children. In these matrices, reversing one coordinate order gives a standard Monge matrix of finite augmented distances. The token-avoid penalty is encoded as a first lexicographic coordinate, and the immutable real inner-dual distance as the second coordinate. If a pair's first coordinate equals one it is a valid token-avoiding path, and otherwise it is invalid. Later arbitrary real prices add only in the second coordinate; therefore neither an arbitrarily large price nor a real scale ratio can change the validity precedence. Matrix inequalities hold in the lexicographic ordered group by choosing the static scalar penalty \(Z>2W\), where \(W\) is the sum of the immutably positive inner-dual lengths, and then decoding the integer penalty count using logarithmic binary search. See Section 2 of 31.
- One static deterministic planar MSSP supplies entries of every oriented cross matrix in \(O(\log(N+2))\) exact-real time. Their combined row/column occurrence count is \(O(K\log(K+2))\). Each token's source prices occur as row weights in one oriented matrix per ancestor, and its target prices as column weights in the other.
- Every directed cut pair in (1) is in its LCA-oriented matrix. The LCA of two leaves on different cyclic sides lies on one of at most two depth-logarithmic paths associated with cut positions. For each of these \(O(\log N)\) matrices, the query is the minimum over at most four rectangles of original row/column index ranges (intersections with \(I,\overline I\)). Reversal of an ordered coordinate maps a contiguous interval to a contiguous interval. A one-token update changes a price in only \(O(\log N)\) such matrices.

Thus it suffices to support the following temporal weighted Monge matrix problem: a fixed finite-entry Monge matrix over a lexicographic ordered-pair group is given through a static entry oracle. At any time each row/column coordinate may be absent, or present with one finite real offset in the second coordinate. Its offset may change arbitrarily over time. Answer rectangular minima in the submatrix of present weighted coordinates. All operations are given offline.

We do not need to solve the fully dynamic online version of this weighted matrix problem.

## 2. Static subset range-nearest structure

Take a standard Monge matrix \(M\) with arbitrary finite lexicographic entries and original ordered row/column coordinate domains. Let \(P\) be a fixed subset of \(r\) actual row indices, with immutable real offsets \(a_i\). We need a data structure to answer, for any fixed column coordinate \(j\) and any contiguous original-row interval \(U\),
\[
 \operatorname{RowNN}_{P}(j,U)
 =\min_{i\in P\cap U}(M_{ij}+(0,a_i)).
 \tag{2}
\]
An empty intersection gives infinity.

Build a balanced binary tree over the sorted actual row indices in \(P\). Each internal node stores the single column-position breakpoint between its two child lower envelopes, as in Section 3 of 31. The value of the child envelope at a given column is obtained by descending the stored breakpoint tree until a leaf (a specific actual row) and evaluating one entry. Monge implies that the difference between the left and right envelopes is monotone as a function of the full column coordinate. To see this, for \(i<i'\) and \(j<j'\), row-wise differences satisfy
\[
 M_{ij}-M_{i'j}\le M_{ij'}-M_{i'j'} .
\]
Adding fixed row prices preserves the inequality; choosing a minimizing left row at \(j'\) and a minimizing right row at \(j\) proves the same monotonicity for differences of the child minima. A breakpoint can be found by binary search with two child evaluations per step. Thus construction is \(\widetilde O(r+1)\), space \(O(r+1)\), and any envelope evaluation costs polylogarithmic time. Decompose the restricted interval \(P\cap U\) into logarithmically many canonical tree subtrees and take the minimum of their envelope evaluations. This proves (2) in polylogarithmic time, including lookup in sparse original coordinates.

There is a symmetric fixed-column subset structure \(\operatorname{ColNN}_{Q}(i,W)\). All these structures reuse the same immutable entry oracle and do not allocate the full coordinate universe. They apply unchanged to an ordered-pair lexicographic matrix: row/column differences and comparisons take place in that ordered group. Fixed real offsets affect only the real-coordinate component.

## 3. Asymmetric static Monge rectangle oracle

**Lemma.** Fix weighted row subset \(P\) and weighted column subset \(Q\), with their offsets constant. Given the already preprocessed range-nearest structure (2) for \(P\), we can build a new static rectangle-minimum oracle for the weighted matrix on \(P\times Q\) in additional \(\widetilde O(|Q|+1)\) time and space, independently of \(|P|\) except for its existing oracle and logarithmic factors. The oracle answers any original row-coordinate interval \(U\) and column-coordinate interval \(W\) in polylogarithmic time. A symmetric result holds with the two sides exchanged.

Proof. Build a balanced segment tree over the actual sorted column coordinates of \(Q\). Each node stores auxiliary information for its column subset \(Q'\).

Consider the lower envelope over the **full original row-coordinate universe** of the functions
\[
 g_j(i)=M_{ij}+(0,b_j),\qquad j\in Q'.
\]
No row offsets enter this lower envelope: they add the same second-coordinate amount to every column candidate for a given row. In a standard Monge matrix, for \(j<j'\), the difference \(g_j(i)-g_{j'}(i)\) is nondecreasing in row index \(i\), so each pair of column functions changes winner at most once. Choose earlier column on exact ties. Along rows in increasing order, the column index of a minimizing function is therefore nondecreasing, and each winning column occupies a contiguous row interval. The entire envelope has at most \(|Q'|\) nonempty winning intervals.

It can be computed in \(O(|Q'|\log(r_{\rm universe}+2))\) matrix-entry comparisons via a simple stack: process columns in increasing key order. For a new later column, binary search the first row where it strictly beats the last surviving column. If that row precedes or equals the last survivor's current interval start, pop that survivor and repeat with its predecessor. Otherwise the new winner starts there; append it if that start exists, and discard it if it never wins. Each column is pushed and popped at most once. This is the ordinary single-crossing lower-envelope construction on a discrete ordered domain. It produces a list of intervals \([l_h,r_h]\) covering the full original row domain, each with winner \(j_h\).

For each winning interval, store
\[
 z_h=(0,b_{j_h})+\operatorname{RowNN}_P(j_h,[l_h,r_h]).
\]
Build a static range-minimum structure over the sequence of values \(z_h\). To query this single column-tree node for a desired row interval \(U\), binary search the at most two winner intervals that it intersects partially. For the fully enclosed winner intervals, use the RMQ over their stored minima. For either partially enclosed interval, use one call to (2) on the clipped row interval and its winner column, then add the constant column price. Taking the minimum gives exactly
\[
 \min_{i\in P\cap U,\ j\in Q'}(M_{ij}+(0,a_i+b_j))
\]
in polylogarithmic time. An interval with no actual row in \(P\) has stored infinity; the method still works for sparse coordinate sets.

To restrict columns as well, decompose \(Q\cap W\) into logarithmically many canonical column-tree nodes and query each node as just described. Thus the rectangle query is polylogarithmic.

At each column-tree level, the total sizes of the \(Q'\) subsets are \(|Q|\), and the winner-interval counts do not exceed these sizes. Their stack construction, row-nearest calls, and RMQ preparation each cost polylogarithmic time per column occurrence, using only the pre-existing static row-nearest structure and entry oracle. The additional total is therefore \(\widetilde O(|Q|+1)\) time and space. The transpose proof gives the other orientation. \(\square\)

This lemma differs from naively building a general static Monge submatrix structure separately for each pair of subsets: such a naive construction could pay the full large ancestor-side row count every time. Here the larger (ancestor) side is accessed by its sparse range-nearest oracle and does not need to be scanned at all. The lower-envelope intervals in fact depend only on the descendant side's coordinates and prices and could be reused among its several ancestor partners, although reuse is not necessary for the bound.

## 4. Temporal decomposition and construction

Consider one fixed oriented cross matrix \(H\). Let global discrete times be \(1,\dots,T\), and interpret a query as seeing the state after all preceding update events. This determines for each potential weighted row or column point a collection of disjoint maximal time intervals on which it is present with constant finite price. An absent coordinate has no interval. Build one binary segment-tree time universe over \([1,T]\).

Assign each such weighted time interval to its standard \(O(\log(T+2))\) canonical time nodes. For each time node \(v\), define \(P_v\) to be the resulting static weighted row set for \(H\), and \(Q_v\) the analogous static weighted column set. Store only nonempty lists, keyed by the global time-node ID; no per-matrix array of all \(T\) nodes is created. Each coordinate appears at most once in any fixed list, because its disjoint activity intervals cannot both contain the same time node. Every point's offset is immutable inside each assigned list.

For every nonempty \(P_v\) and \(Q_v\), construct its corresponding static subset range-nearest structure from Section 2. Then process the following nested-node pairs:

- For every time node \(w\) with nonempty \(Q_w\), for every ancestor \(v\) of \(w\) including \(v=w\) with nonempty \(P_v\), construct the asymmetric rectangle oracle for \(P_v,Q_w\) using the already built \(\operatorname{RowNN}_{P_v}\). By Section 3, its cost is \(\widetilde O(|Q_w|+1)\), charged to the **descendant** column list.
- For every time node \(w\) with nonempty \(P_w\), for every *strict* ancestor \(v\) of \(w\) with nonempty \(Q_v\), construct the transposed oracle for \(P_w,Q_v\) using the already built \(\operatorname{ColNN}_{Q_v}\). Its cost is \(\widetilde O(|P_w|+1)\), charged to the **descendant** row list.

The strictness in the second bullet only prevents building the same pair twice at equal nodes. Ancestor lists may be very large but are never rebuilt/iterated per descendant pair.

Let \(S_H\) be the total count of weighted point copies in \(H\) after their canonical time-interval decompositions. Each nonempty list has at least one point. The subset range-nearest preprocessing totals \(\widetilde O(S_H)\). Each list is charged in at most \(O(\log(T+2))\) ancestor pairs, so all asymmetric pair oracles, their lookup identifiers, and their preprocessing also total \(\widetilde O(S_H)\). The additional storage is of the same order.

At a query time \(\tau\), let \(\mathcal A(\tau)\) be the \(O(\log(T+2))\) ancestor nodes of the corresponding time leaf, including the leaf and root. The set of all currently present row points of \(H\) is a disjoint union of \(P_v\), \(v\in\mathcal A(\tau)\); analogously for columns. Every pair of time nodes on this one path is nested. For a requested original index rectangle \(U\times W\), evaluate the prebuilt pair oracle on that rectangle for every \(v,w\in\mathcal A(\tau)\) with nonempty \(P_v,Q_w\), and take the minimum. This is exactly the current weighted rectangular minimum and costs polylogarithmic time because there are at most \(O(\log^2(T+2))\) nested pairs. Empty cases return infinity. The lists and oracles are immutable throughout query evaluation, so no update/deletion cost is required at query time.

## 5. Global charging across all oriented token matrices

Return to the fixed host. The dyadic tree of token order has total row/column occurrence count \(O(K\log(K+2))\). All initially finite token prices give at most this number of initial matrix point intervals, and each dynamic graph event modifies the prices of at most a constant number of tokens, irrespective of their degree. Each token appears in at most one row and one column role per dyadic ancestor. Thus the total count of maximal constant-price intervals **over every matrix point occurrence** is
\[
 O((K+T)\log(K+2)).
\]
Assigning each interval to canonical time nodes multiplies by at most \(O(\log(T+2))\). In particular
\[
 \sum_H S_H=\widetilde O(K+T).
\]

The immutable host, token embedding, static inner dual, distance penalty and one static MSSP are constructed in \(\widetilde O(N)\) time and space. Their entry oracle is shared by all matrices and all ancestor subset structures. All temporal rectangular oracles over all matrices require total \(\widetilde O(K+T)\) preprocessing and space by Section 4, counting only actually stored nonempty lists and their nested-node pairs.

Every physical query:
1. obtains the current inactive-vertex and bridge bounds by ordinary block-cut tree processing (these can be evaluated separately in one chronological pass);
2. identifies the two token sides from its endpoint corner positions;
3. enumerates the \(O(\log(N+2))\) possible LCA cross matrices straddling its cut positions, and at most a constant number of rectangles within each;
4. evaluates each applicable temporal rectangle by Section 4, and takes the lexicographically minimum valid token-route candidate (first penalty coordinate one);
5. takes the lesser of that value and the bridge bound, or returns zero if its vertex gate failed.

This is polylogarithmic time per query. Graph update events are used to construct constant-price intervals and the tree-gate state in total polylogarithmic time each. Overall
\[
 \text{total time and space}\ =\widetilde O(N+T),
\]
as claimed. The tilde hides polylogarithmic factors in \(N+T+2\), not numerical capacity magnitudes. A simple implementation builds all temporal oracles offline; streaming/memory optimizations beyond input-linear space are unnecessary for the theorem.

## 6. Why this avoids the previous online bottleneck

The online fixed-pair theorem uses one global dynamic Monge closest-pair structure; the online arbitrary-pair theorem must query arbitrary cross-matrix rectangles, and the generic closest-pair reduction does not supply rectangle queries. One would otherwise be tempted to build a closest-pair structure for every row-subtree by column-subtree combination, with quadratic state.

Here rectangle queries are evaluated on *pairs of static weighted time lists*. Their time nodes are ancestor-related because both are active at a single query time. The asymmetric static rectangle construction is charged only to the descendant side. Each weighted point is duplicated logarithmically by the time decomposition, and each such duplicate is charged logarithmically many times for its ancestors. The potentially very large stable ancestor-side rows or columns are represented by one reusable nearest oracle instead of being repeatedly enumerated. This nesting/asymmetry is the crucial ingredient.

No dynamic two-sided Monge rectangle minimum data structure is used, and no random approximation or integral scaling of capacities is required. The theorem is offline; the online arbitrary-pair weighted version remains outside this result.

## 7. Optional extension: unbounded capacities

The stated theorem used finite nonnegative reals. The same real-operation bound also supports the usual extended input convention allowing \(+\infty\) capacities, reporting \(+\infty\) when the maximum flow is unbounded.

Keep absent token roles separate from unbounded-capacity arcs: an inactive role is omitted from the point set; an actual reverse dual dart of unbounded primal capacity is a legitimate but infinite-cost option. To distinguish all cases, use the lexicographic ordered triple \((h,u,c)\), where \(h\) is the terminal-avoidance/dummy penalty, \(u\) counts traversed unbounded-capacity dual darts, and \(c\) sums finite costs. All matrix and envelope comparisons use this order. A dynamic finite price adds \((0,0,x)\), an unbounded price adds \((0,1,0)\), and a vertex deletion price adds zero. For a *valid* token pair the first coordinate is one; its optimum cost is finite precisely when \(u=0\). A pair with \(u>0\) represents infinite cut capacity, whereas a pair with \(h>1\) is not a valid terminal-avoiding path at all.

A concrete static MSSP encoding uses only exact scalar nonnegative real arithmetic. Let \(W\) be the sum of all fixed finite positive inner-dual lengths, and let \(U_0=2W+1\). Give the immutable unbounded-capacity reverse dual darts length \(U_0\), finite darts their original lengths, and use a larger token-departure penalty \(H_0=(2m_0+2)U_0+2W+1\), where \(m_0=O(N)\) is the arc count of the augmented static token graph. Dummy darts have length \(3H_0\) and no other contribution. A simple shortest path has at most \(m_0\) unbounded-capacity darts and total finite contribution at most \(W\), so its scalar length uniquely determines its triple by two integer binary searches over bounds of size \(O(N)\) (first \(h\), then \(u\)). The sign of every four-entry Monge comparison agrees with lexicographic sign, because each side adds at most \(2W\) finite contribution and at most \(2m_0\) unbounded-dart counts. Thus the decoded static matrix is Monge in the ordered triple group; later arbitrary dynamic offsets in its last two coordinates cancel in every Monge inequality. The sparse NN, envelope, asymmetric rectangle and time-interval algorithms require no change.

In the final minimum, first discard all invalid \(h>1\) candidates. If the optimum valid candidate has \(u=0\), use its finite component; otherwise its capacity is infinite. A separating primal bridge may have finite or infinite capacity and is compared in the usual extended order. If endpoints are disconnected or inactive, the value is zero; if all true separating cuts have infinite capacity, the supremum flow value is infinite. The latter also follows directly from the existence of an \(s\)-\(t\) path of infinite-capacity arcs: if no such path exists, its reachable set supplies a finite directed cut.

This extends both the offline theorem here and the fixed-pair/tradeoff structures in 31. It does not require infinity arithmetic or magnitude-dependent perturbations in the MSSP; the two static hierarchy constants depend only on fixed finite costs and graph size, and changing boundary capacities never changes those constants.

As an independent numerical sanity check of the weighted dual-token equality, 5,000 randomly oriented small planar grid instances of sizes \(2\times2\), \(3\times3\), and \(3\times4\), with independent random integer arc capacities and random cofacial vertex activity, were compared against exhaustive enumeration of all primal \(s\)-\(t\) cuts. Every value agreed. These tests are not part of the exact-real proofs.

## 8. Persistent improvement: two rectangle oracles per time node

The separate note "Offline Monge range minima with two dynamic offset vectors" gives a simpler temporal construction with fewer copies and fewer pair-oracle queries. It applies directly here. For clarity this is an optional strengthening of Sections 4–5, not a different flow reduction.

Make the sparse row/column range-nearest breakpoint trees persistent: an insertion into a version copies only the leaf path in a fixed-coordinate segment tree, recomputing its internal child-envelope breakpoints. Empty children use null pointers. Each version costs only polylogarithmic work and logarithmically many fresh nodes per insertion; existing versions are untouched.

Traverse the time segment tree. At node \(w\), inherit the parent versions and insert the disjoint local lists \(P_w,Q_w\), giving \(P_{\le w},Q_{\le w}\) (all weighted points at ancestors including the local node). The old inherited versions were \(P_{<w},Q_{<w}\). Build just two asymmetric rectangle oracles:
\[
 \mathcal A_w=P_{\le w}\times Q_w,\qquad
 \mathcal B_w=P_w\times Q_{<w}.
\]
By Section 3, their respective new construction costs are \(\widetilde O(|Q_w|)\) and \(\widetilde O(|P_w|)\), using the already built persistent range-nearest version of the possibly large opposite side. Skip empty cases. Query only these two types at each time ancestor.

Indeed each eligible active row/column pair is assigned to two time nodes on the same ancestor chain. If the column node is deeper or equal, the pair belongs to its \(\mathcal A\) oracle; if the row node is strictly deeper, it belongs to its \(\mathcal B\) oracle. Conversely every such oracle uses only points valid throughout that query's branch. Thus only \(O(\log(T+2))\) static rectangle-oracle calls are needed per original matrix rectangle, instead of explicitly considering \(O(\log^2(T+2))\) nested-node pairs. Each local list is charged once for its asymmetric oracle, while persistent point-insertion work is polylogarithmic per assigned point. The overall deterministic \(\widetilde O(N+T)\) bound is unchanged but the algorithm is simpler and reduces a logarithmic factor in the temporal combination.
