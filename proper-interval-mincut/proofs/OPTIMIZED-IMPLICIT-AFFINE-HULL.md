# Optimized affine hull: O(log^2 N) updates and linear space

Private stronger replacement for the O(log^3 N), O(N log N) persistent-rope construction in IMPLICIT-DYNAMIC-EDGE-CONNECTIVITY.md. The structural minimum-cut formula and rank-ramp update formulas are unchanged. Together with ALL-PAIRS-EDGE-CONNECTIVITY.md this yields deterministic worst-case O(log^2(N+2)) insertion/deletion, O(log^2(N+2)) arbitrary-pair cut value/descriptor queries, O(1) cached global mincut query, and O(N) space.

The geometric ingredient is simultaneous lower common tangent search in the spirit of Overmars–van Leeuwen, "Maintenance of configurations in the plane" (JCSS 1981, DOI 10.1016/0022-0000(81)90012-X). See also Demaine–Patrascu, "Tight Bounds for Dynamic Convex Hull Queries (Again)", SoCG 2007, §4, https://people.csail.mit.edu/mip/papers/dynhull/paper.pdf, for the classic O(log N) bridge and concatenable-tree perspective. We give the explicit search and implicit-hull adaptation below; no separate persistent ropes, no reliance on their dynamic update algorithms.

## 1. Implicit lower hull hierarchy

Maintain the gap points in a mutable height-balanced sequence tree. Points reside at leaves, strictly increasing x. An internal node z represents the lower convex chain H_z of all points in its subtree. Store only:
- its first and last point (extreme x leaves);
- bridge contact points p_z,q_z between the lower hulls of its left and right children;
- size, balance metadata and any pending affine transform.

The implicit chain consists of the left child's convex-chain prefix ending at p_z and the right child's suffix beginning at q_z. Store the chain with all redundant collinear intermediate points removed, by choosing leftmost left contact and rightmost right contact. This means p_z,q_z are consecutive points on H_z. They are not generally the first/last leaves of the children. The first and last points of H_z are always its subtree's x extremes.

A subtree-wide transform x'=x+d, y'=y+a*x+b preserves the order and lower hull, hence merely transforms p_z,q_z and first/last metadata and composes one pending tag. Children acquire that transform when pushed; in read-only searches one can instead pass a composed ancestor tag down the tree. Metadata at a node already incorporates its own pending tag; when viewing the node in a search apply only the carried ancestor tag, and when descending to a child also compose the node's own pending tag. All are O(1) operations. The outer AVL-style structural updates push before editing.

There are O(N) nodes, each O(1) words, and no stored explicit chain or old versions.

### Cursor over a retained convex-chain segment

For searches on H_z maintain a cursor (current outer node u, retained x interval [lo,hi], carried transform). Initially u=z, lo and hi are extreme x of H_z. Retained endpoints are actual points on H_u and on the ORIGINAL H_z, not arbitrary coordinate queries. The cursor represents a contiguous nonempty subchain of the original convex chain. Its points may not comprise all of H_u.

If u is internal, inspect its transformed bridge p,q. Because its chain has no vertices strictly between p.x and q.x:
- if hi<=p.x, all retained points lie in left-child prefix, descend left with same range;
- if lo>=q.x, descend right with same range;
- otherwise lo<=p.x and hi>=q.x, so the retained range contains both p,q, and they are consecutive on both the current retained chain and the original H_z.

In that last case the search can choose either child: descend left clipping hi to p.x, or right clipping lo to q.x. The chosen subchain stays nonempty. At a leaf the retained chain is its one point. Every descent costs O(1) except the external decision and reduces depth by one. The artificial left/right extreme boundary for a retained subchain is not used as a bridge; only a pair actually present and consecutive is ever tested.

This clipping is critical. It ensures every boundary edge used in the tangent search below is an edge of the ORIGINAL full hull being merged, even if current cursor represents a small part of an internal child hull. Consequently the edge's line is supporting for that entire original hull.

## 2. Linear-in-height simultaneous tangent

Given original lower chains L and R with all L.x<R.x, define support intercepts

    B_L(s) = min_{v in L} (y_v - s x_v),
    B_R(s) = min_{v in R} (y_v - s x_v).

They are continuous piecewise-linear. D(s)=B_L(s)-B_R(s) strictly increases: for s2>s1, B_L(s2)-B_L(s1)>=-max_x(L)(s2-s1), whereas B_R(s2)-B_R(s1)<=-min_x(R)(s2-s1). Thus D grows by at least their positive x gap times (s2-s1). Its limits have opposite signs, so it has a unique zero s*. This is the lower common supporting line slope. The canonical bridge contacts are the leftmost minimizer of B_L(s*) and rightmost minimizer of B_R(s*).

Maintain two cursors containing these respective contacts. If a cursor lies wholly in one child, descend it for free as described above. Otherwise both cursors span their internal bridge, giving two consecutive boundary edges a->b in original L, c->d in original R. Write m_L=slope(a,b), m_R=slope(c,d). Their supporting line intercepts are B_L(m_L)=y_a-m_L*x_a and B_R(m_R)=y_c-m_R*x_c. We do not compute support at any other point, only evaluate explicit lines.

**Case 1:**

    y_a - m_L*x_a >= y_c - m_L*x_c.

Since B_R(m_L)<=the right side, D(m_L)>=0, hence s*<=m_L. The canonical L contact lies at or left of a (strictly increasing edge slopes). Descend L-left, clipping to a. Equality s*=m_L means both a,b minimize support, and canonical leftmost a lies in retained left child.

**Case 2** (if desired check only if case 1 fails):

    y_a - m_R*x_a <= y_c - m_R*x_c.

Then B_L(m_R)<=the left side, D(m_R)<=0, hence s*>=m_R. The canonical R contact lies at or right of d. Descend R-right. Equality chooses rightmost d.

**Case 3: neither inequality holds.**

The affine expression (y_a-y_c)-s(x_a-x_c) is strictly increasing since x_a<x_c. It is negative at m_L and positive at m_R, so necessarily m_L<m_R. The two extended supporting edge lines therefore meet at a unique finite coordinate x0. Fix any separator X strictly between max_x(L) and min_x(R), for example their midpoint. The physical lines are

    l(x) = y_a + m_L (x-x_a)
    r(x) = y_c + m_R (x-x_c).

If x0<=X (equivalently l(X)<=r(X)), then l(x)<r(x) for every R vertex because its x>X and m_L<m_R. The line r is supporting for the ORIGINAL R chain; consequently the line l lies strictly below every R vertex. This implies B_L(m_L)<B_R(m_L), so D(m_L)<0 and s*>m_L. Descend L-right, clipping away a and all prior points. No tie here.

If x0>X (equivalently l(X)>r(X)), then r(x)<l(x) for all L vertices (their x<X); line l supports original L. Therefore B_R(m_R)<B_L(m_R), D(m_R)>0 and s*<m_R. Descend R-left, clipping away d and all later points. Again strict, no tie.

These cases always decrease one cursor's height and preserve its canonical target contact. In the parallel-line or equal-slope degeneracy m_L=m_R, case 3 is impossible; cases 1 or 2 cover equality. If the lines coincide, both may apply and either valid descent preserves contact. We never divide by a zero x difference. Case 3 can compare line values at X directly, avoiding explicit intersection arithmetic.

### One cursor is a leaf

If L contact p is now known, the R contact is the rightmost minimizer over its retained subchain of slope(p,q). At a retained boundary edge c->d, compare slope(p,c) to slope(c,d):
- if slope(p,c)>=slope(c,d), descend R-right;
- otherwise descend R-left.
This uses that slope(p,d) is a positive weighted average of the two compared slopes. The slopes from p to R points decrease, possibly tie at one edge, then increase, by strictly increasing consecutive hull slopes. The rightmost tie rule above is correct. Cursor descents that do not span a bridge simply continue in the only possible child. The resulting minimizer is the original canonical contact because the invariant kept it inside the retained range. If instead R contact q is known, mirror x to -x and exchange left/right; the same rightmost rule in reflected coordinates returns the leftmost L maximizer of slope(p,q), i.e. the required supporting contact. If both leaves, return their points.

Total descents over both cursors O(log N); every decision uses O(1) arithmetic and transformed coordinates from node metadata. The resulting p,q define the exact lower hull bridge, with redundant collinear intermediates discarded by the canonical extremal tie rules. The bridge search does not copy any subtree or modify any hull.

## 3. Min-y query, range operations and complexity

On a lower convex chain y-values decrease then increase (successive edge slopes strictly increasing). To find a minimum, use one cursor starting at the full chain. If it spans a bridge p,q and y_p<=y_q, descend left; otherwise descend right. If equal, p is an allowed leftmost minimizer. This is correct because p,q are consecutive in the original convex chain and later slopes cannot be smaller, earlier slopes cannot be larger. The no-spanning case automatically descends to the only child. O(log N) time.

When rebalancing the outer tree or joining/splitting, recompute an internal node's bridge using the simultaneous search on its two valid child hulls, plus first/last point and size. O(log N) work at each changed outer node. A standard height-balanced sequence split/join modifies O(log N) nodes; a range affine update is two splits, a whole-subtree lazy transform, then joins. Thus O(log^2 N) per logical operation, including the constant number of rank shifts, ramps, gap duplications/deletions. All tree edits are mutable in-place (no saved versions): temporary detached fragments are disjoint leaf sets, and each merge/split can reuse or free O(log N) structural nodes. Since a node's metadata is O(1), no large reclamation is required. Peak space O(N) including the O(log N) search stacks.

For a query over any gap-rank interval, use O(log N) canonical outer subtrees, carrying ancestor tags through the decomposition so each min-hull query sees correct coordinates; each takes O(log N). This gives O(log^2 N) range minimum. Degree tree point/min operations remain O(log N). Global mincut can be recalculated and cached after each update within O(log^2 N); arbitrary-pair query uses the pair formula in the companion note.

All originally claimed arithmetic operations are exact on the rank/cut-count integer points; slope comparison and case-3 line evaluation can use cross multiplication (a constant number of divisions avoided). Ranks/cut counts and coordinate differences have O(log N) bit length. For worst-case bound over unbounded update history, normalize a pending tag of a subtree with one point to pure changes of that point; for larger subtrees the net shear and translation are bounded by polynomial in N because the two distinct rank coordinates and the original/current cut-count differences bound the net coefficient. Temporary rank shifts/ramp changes also stay within a polynomial range. Thus a constant multiple of word-size suffices.

This stronger proof supersedes the logarithmic factors and space bounds of the persistent-hull variant, which remains an independent simpler reference. In particular no garbage collection subtlety is involved in this version.
