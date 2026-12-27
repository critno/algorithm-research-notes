# Offline Monge range minima with two dynamic offset vectors

## Theorem

An \(r\times c\) finite-entry Monge matrix \(M\) is given through a random-access entry oracle. Monge means
\[
 M_{ij}+M_{i'j'}\le M_{ij'}+M_{i'j}\quad(i<i',\ j<j').
\]
Each row \(i\) and column \(j\) has a mutable real price \(a_i,b_j\), respectively; coordinates may also be absent. There are \(T\) operations, given offline:

- set one row price or one column price to an arbitrary real number, or enable/disable that coordinate;
- query the minimum
\[
 \min_{\substack{i\in[l,r'],\,j\in[p,q]\\i,j\text{ both present}}}
       \bigl(M_{ij}+a_i+b_j\bigr)
\]
for any contiguous row interval and any contiguous column interval. If there is no eligible pair, the answer is \(+\infty\).

All answers can be computed deterministically in
\[
 \widetilde O(r+c+T)
\]
time and working space, with at most this many matrix-entry evaluations and exact real additions/comparisons. The tilde hides factors polylogarithmic in \(r+c+T+2\). If the entry oracle takes time \(\tau\), the total time is multiplied by at most \(O(\tau+1)\). The initial matrix is not materialized. If its entries are explicitly stored in an input table, reading/storage of that table is separate; an implicit oracle is the intended model. No bound on the real prices or original Monge entries is required.

The same proof works for entries in an ordered abelian group, e.g. a constant-size lexicographic tuple, with offsets in any compatible coordinate. Absent points are stored as absent, not infinite matrix entries.

There is an elegant persistent form of the algorithm. Unlike constructing an oracle for every ancestor–descendant time-node pair, each time node needs at most **two** static rectangle oracles against shared persistent ancestor-set versions. A query consults only logarithmically many such oracles.

Related building blocks: static Monge submatrix queries use the breakpoint/lower-envelope argument, e.g. Kaplan–Mozes–Nussbaum–Sharir, SODA 2012, and Gawrychowski–Mozes–Weimann, arXiv:1502.07663 (optimal static predecessor-based result). Dynamic subrow/column range-nearest structures with activation/deactivation appear in the dense-distance-graph literature, e.g. Mozes–Nussbaum–Weimann FR structure (https://cs.idc.ac.il/~smozes/FR.pdf). We use the basic monotone-breakpoint method, not a new static RMQ or dynamic nearest-neighbor theorem. The additional combination is the asymmetric static rectangle construction charged only to a local point list and the nesting of temporal point intervals with persistent ancestor versions. No exhaustive prior-art claim is made for the full offline model.

## 1. Persistent range nearest neighbor on one side

First maintain an arbitrary sparse version \(P\) of weighted rows (at most one present price for each row coordinate), supporting insertion into a version and a range-nearest query to a fixed column:
\[
 F_P(j,[u,v])=\min_{i\in P\cap[u,v]}(M_{ij}+a_i).
\]
There is a symmetric version for weighted columns.

Use a persistent binary segment tree over the whole row coordinate universe \([1,r]\), keeping null subtrees for absent coordinates. A nonempty leaf stores its current price. Every internal node whose two children are nonempty stores one breakpoint over the **full column-coordinate universe** specifying which child gives the smaller minimum at column \(j\). If one child is empty, choose the other everywhere. Empty whole nodes evaluate to infinity.

For a node's left and right children, define
\[
 f_L(j)=\min_{i\in L\text{ present}}(M_{ij}+a_i),\qquad
 f_R(j)=\min_{i\in R\text{ present}}(M_{ij}+a_i).
\]
All left-row indices precede all right-row indices. Monge implies that for \(i<i'\), the quantity \(M_{ij}-M_{i'j}\) is nondecreasing in \(j\). Adding row prices preserves this. The difference \(f_L(j)-f_R(j)\) is also nondecreasing: for \(j<j'\), choose a minimizing left row for \(j'\) and a minimizing right row for \(j\), use the Monge difference inequality for those two rows, and bound by the other two child minima. Therefore the winning child switches at most once as \(j\) increases, with a consistent earlier-row tie rule. The single stored breakpoint is sufficient to evaluate the node's full minimum at \(j\) by descending one winning child at every level until a leaf, then evaluating its one matrix entry plus price.

An internal-node breakpoint can be rebuilt by binary searching the column index domain and evaluating each child envelope at the trial coordinate. This needs \(O((\log(c+2))(\tau+\log(r+2)))\) time for an entry oracle of cost \(\tau\). Only one leaf path changes when inserting a previously absent coordinate; path-copy that path and rebuild its breakpoints bottom-up. The insertion takes polylogarithmic time and allocates \(O(\log(r+2))\) new nodes. All old roots are still valid, with no full copies and no destructive changes.

A query row interval \([u,v]\) is decomposed into \(O(\log(r+2))\) canonical nonnull subtrees of the queried version. Evaluate each whole envelope at column \(j\), take their minimum, and return infinity if all are empty. This gives range-nearest queries in polylogarithmic time. The column-side construction is its transpose.

It is important that roots can refer to very large ancestor sets while a new version and each insertion cost only polylogarithmic work. We never allocate an entire dense matrix or entire coordinate universe per version.

## 2. The asymmetric static rectangle oracle

**Lemma.** Let \(P\) be any immutable version of weighted rows with the range-nearest oracle above. Let \(Q\) be an arbitrary *static list* of \(m\) weighted columns (no duplicate coordinate). Construct, in \(\widetilde O(m+1)\) new time and space, an oracle answering any weighted rectangular minimum on \(P\times Q\), regardless of how large \(P\) is. All queries take polylogarithmic time. Transpose symmetrically.

Proof. Sort \(Q\) by column coordinate and build a binary segment tree over its list indices. For a column subtree containing a set \(J\subseteq Q\), build the lower envelope over the entire original row domain of its weighted column functions
\[
 g_j(i)=M_{ij}+b_j,\quad j\in J.
\]
Row prices are absent from this expression: they cancel when comparing candidate columns at a fixed row.

If columns \(j<j'\) are considered in order, Monge says \(g_j(i)-g_{j'}(i)\) is nondecreasing in \(i\). Consequently the smallest minimizing column index is a nondecreasing function of row index. Every winning column occupies one interval of rows, and there are at most \(|J|\) winning intervals. Compute the explicit list by the standard monotone stack of winning functions:

- Process columns in increasing order.
- Compare the new column to the current stack top. Find by binary search the first row index where the new column strictly beats the old one (tie favors the earlier column).
- If that position is at or before the top column's current start, the top is never a winner after inserting the new column; pop it and repeat.
- Otherwise append the new column from that first row if the row exists. If it never wins, discard it.

Each column is pushed and popped at most once; each comparison threshold costs \(O(\log(r+2))\) value-oracle calls. The output is the ordered list of winning intervals \([l_h,r_h]\) with winner \(j_h\). The full row domain is used, so this list depends on \(J\) and its column prices only, not on the set/version \(P\).

For each segment, compute its complete minimum through *one* call to the already-preprocessed row range nearest oracle:
\[
 z_h=b_{j_h}+F_P(j_h,[l_h,r_h]).
\]
Build a static RMQ over these \(z_h\) values. To answer a row interval \([u,v]\) for fixed column-tree node \(J\), locate the first and last envelope segments that meet it. All segments wholly contained in \([u,v]\) are handled by a single static range-min query over the \(z_h\) array. At most two segments are cut by the endpoints. For each partial segment, evaluate (precisely once) the row-range nearest oracle at its winner column with the clipped row range, and add its column price. This gives the minimum over all present rows in \([u,v]\) and all columns in \(J\). It also handles sparse \(P\): an interval containing no present rows simply has minimum infinity.

To restrict columns to any original column range \([p,q]\), decompose the corresponding actual column-list subinterval into \(O(\log(m+2))\) canonical column-tree nodes, evaluate the preceding query for each, and take the minimum.

Total sizes of all column subsets at one level sum to \(m\), and their winner-interval counts are at most those sizes. Each such occurrence costs only a polylogarithmic envelope computation or one call to the persistent ancestor range-nearest oracle. Over all levels the extra time and space is \(\widetilde O(m+1)\), with no iteration over the large \(P\). \(\square\)

This construction is asymmetric by design. It would be insufficient to rebuild a standard static weighted Monge submatrix structure on the union of both full subsets, because the large ancestor set in our next step may recur at many descendant time nodes.

## 3. Time-interval nesting and the persistent construction

Convert the operations into maximal half-open intervals of discrete query/event time on which a coordinate is present with one constant price. A change ends its old interval and starts its new one, if present. Initially present coordinates give initial intervals, and disabling simply ends an interval. There are \(O(r+c+T)\) weighted intervals overall.

Build a balanced segment tree over the event indices \(1,\dots,T\). Assign each weighted presence interval to its \(O(\log(T+2))\) canonical covering nodes. Let \(P_w\) and \(Q_w\) be the static lists of weighted rows and columns assigned at time node \(w\), respectively. Store only nonempty lists. Because weighted presence intervals of the same coordinate are disjoint, no coordinate occurs twice in any one list or on one root-to-leaf chain. At a given query time \(\tau\), the currently present rows consist exactly of the union of \(P_w\) over ancestors \(w\) of leaf \(\tau\), and similarly for columns. The total number of assigned weighted point copies is
\[
 S=O((r+c+T)\log(T+2)).
\]

Traverse the time tree. At node \(w\), inherit the persistent weighted-row version from the parent and insert all its local rows \(P_w\), obtaining \(P_{\le w}\), the ancestor-and-local version. Similarly obtain \(Q_{\le w}\). Before inserting local points, the inherited versions were \(P_{<w}, Q_{<w}\). Since there are no duplicate coordinates along a time-tree path, these steps are pure persistent insertions, with no deletion between versions needed: after leaving a branch, use the old inherited root at its parent for the next sibling. The total construction work and number of allocated tree nodes are \(\widetilde O(S)\).

Build at most two asymmetric static rectangle oracles for node \(w\):

- \(\mathcal A_w\) for \(P_{\le w}\times Q_w\): charge the new oracle only to the static local column list \(Q_w\), using the already constructed persistent row range-nearest version.
- \(\mathcal B_w\) for \(P_w\times Q_{<w}\): charge only to the static local row list \(P_w\), using the inherited persistent column range-nearest version (the transpose of the lemma).

If either relevant side is empty, skip the oracle. In particular do not allocate a new structure if the local list is empty.

Both new oracle costs are \(\widetilde O(|P_w|+|Q_w|)\) whenever any local point exists. Each local list is charged once. The total across all nodes is \(\widetilde O(S)\). The potentially large ancestor versions are shared by pointer; they are not scanned or copied.

Now take any currently present row point \(i\), assigned on the query chain to time node \(u\), and column point \(j\), assigned to time node \(w\). These nodes lie on the same root-to-leaf path, so they are comparable by ancestry. If \(w\) is below or equal to \(u\), their pair is present in \(\mathcal A_w\); if \(u\) is strictly below \(w\), their pair is present in \(\mathcal B_u\). Conversely every pair represented by either oracle for a node on the current query chain is present at that time, because its row and column lists are both local or ancestors on the same chain. This is an exact decomposition of all currently feasible pairs, choosing the deeper time node and resolving equal-depth pairs in the first direction.

Therefore for any query rectangle, evaluate it on both oracles at all \(O(\log(T+2))\) ancestor time nodes of the query leaf and take the minimum. This costs polylogarithmic time. No \(O(\log^2T)\) Cartesian pair list is necessary; the persistent ancestor version has already united all higher lists on the other side.

Combined with the point-copy and preprocessing accounting, total update conversion, preprocessing and all query work are \(\widetilde O(r+c+T)\) in exact ordered-group operations and entry calls. Working space is of the same order.

## 4. Natural programming-contest model

One compact implicit-matrix example is two sorted coordinate sequences on a line,
\[
 x_1\le\cdots\le x_r,\qquad y_1\le\cdots\le y_c.
\]
Each coordinate has a separately changeable price. A query supplies an index interval in the \(x\)-sequence and another in the \(y\)-sequence, asking for the cheapest pair of one red and one blue point with connection cost
\[
 a_i+b_j+(x_i-y_j)^2.
\]
Price updates are arbitrary, and all operations are given upfront. The matrix is implicit and can be read in constant time. It is Monge because
\[
 (x_i-y_j)^2+(x_{i'}-y_{j'})^2
 -(x_i-y_{j'})^2-(x_{i'}-y_j)^2
 =-2(x_{i'}-x_i)(y_{j'}-y_j)\le0 .
\]
Equivalently each weighted blue point supplies a line \(-2y_j x+y_j^2+b_j\) after removing the common \(x^2\) term, and candidate lines have ordered slopes. This offers an intuitive discrete geometry interpretation of the envelope lemma. Unlike the simpler absolute distance \(|x_i-y_j|\), the squared kernel does not immediately separate into a fixed number of independent endpoint terms on either side of an index comparison.

The surprising combination is not just a convex hull trick: the **asymmetric** min over two arbitrary index intervals, and the time-tree fact that every pair's two active price versions are nested, together remove the need to enumerate pairs or build any fully dynamic two-sided matrix.

A production OI problem would need practical profiling and a check for a simpler squared-distance-specialized solution; the current proof is a mathematically closed abstract algorithm, not a claim of ready-to-use contest constraints. For the squared kernel specifically, the lower-envelope stack can find intersections analytically in constant exact widened-integer arithmetic per line rather than binary-search arbitrary Monge entries, and static range-nearest queries can use persistent prefix/suffix convex hulls for further constant/log savings. Suggested subtask models include fixed prices on one side, no interval restrictions, or monotone price activations. The independent full Monge-entry-oracle theorem is broader than this illustrative kernel.

## 5. What has and has not been solved

The result is offline: the interval of validity of each price is known from the whole event sequence. A persistent version is formed precisely from lists assigned to ancestors, and its paired local list is immutable. This does not directly give an online arbitrary weighted rectangle-minimum data structure under unrestricted row and column offset modifications: a deleted/changed point in a large online ancestor set can invalidate cached interval minima for many local envelopes. No claim of defeating that online problem is made.

It generalizes the cofacial exact-real planar maxflow offline application in 32. There, one static planar token-distance oracle provides all Monge entries, and the real-operation count is independent of capacity magnitude. The generic theorem needs no graph or planarity assumptions once the implicit finite matrix is Monge.
