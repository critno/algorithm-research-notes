
# Fully dynamic all-pairs edge mincut under arbitrary permutation transpositions

This is a separate extension of the all-pairs score theorem in ALL-PAIRS-SCORE-MINCUT-ORACLE.md. It supports large edits to graph adjacency (a swap can change Theta(n) edges), not only individual compatibility-preserving relation updates.

## Theorem
Represent a permutation graph by n points with distinct x and y ranks in [1,n]; two vertices are adjacent iff their coordinates are oppositely ordered. Maintain this representation under transpositions of the y coordinates of any pair of vertices (equivalently, transpositions in either permutation order; x-order labels can be maintained symmetrically). For any pair of labeled vertices, return the exact unit-capacity local edge connectivity and a compact optimum-cut descriptor in deterministic worst-case O(log^2(n+2)) time per update/query. Preprocessing O(n log^2(n+2)), space O(n log(n+2)). Reporting all vertices in the chosen shore costs O(n). Fixed vertex set and rank universe. No faster arbitrary insertion/deletion-of-vertex, global minimum-degree maintenance, or explicit graph edge-update claim.

## Score simplification
For point v=(i,j), put p_v=#{u: x_u<i,y_u<j}, q_v=#{u: x_u>i,y_u>j}. Inclusion-exclusion and rank distinctness give
 q_v = n-i-j+p_v+1.
Thus the score used by the static oracle equals
 x_v = n+p_v-q_v = i+j-1,
and the graph degree is
 d_v = n-1-p_v-q_v = i+j-2-2p_v.
The score is independent of the detailed predecessor count! Transposing two y ranks modifies only the two exchanged vertices' scores. All other scores are unchanged, even though their degrees may change. Maintain points in a segment tree of x ranks with an ordinary balanced order-statistic tree of y ranks at each node; two point deletions/insertions and a rectangle-count query each cost O(log^2 n). This provides d_s,d_t on demand without maintaining every degree explicitly, as well as maintaining the two coordinate bijections.

## Dynamic h
The score theorem computes
 h(z)=z^2+sum_v min(0,x_v-2z),  z=0,...,n,
 and g(q)=min_z [h(z)+|2z-q|].
For scores a=min(x_s,x_t), b=max(x_s,x_t), exact local cut is
 lambda=min(d_s,d_t, min_z[h(z)+distance(2z,[a,b])]).
The last expression uses three coordinate intervals and three linear objectives:
 a + min_{2z<a}(h(z)-2z),
 min_{a<=2z<=b} h(z),
 -b + min_{2z>b}(h(z)+2z).
Empty intervals ignored. If singleton degree wins, return that shore (or complement); otherwise return the threshold shore x_v<2z with lower-score terminal forced in and higher forced out (tie rules as static proof, reverse/complement as appropriate). The weight formula remains valid even disconnected; no component preprocessing needed merely for pair value/descriptor.

Replacing one score x by a larger y changes h at integer z by
 0             for 2z<=x,
 2z-x          for x<2z<y,
 y-x           for y<=2z.
Replacing by a smaller score subtracts the same ramp. Thus an arbitrary score change is two interval-affine ordinate updates to the fixed set of points (z,h(z)); two scores per transposition means four such updates. All endpoint ties are covered because adjacent formulas agree at equality.

## Range affine lower hull
Use the linear-space implicit lower convex hull hierarchy of OPTIMIZED-IMPLICIT-AFFINE-HULL.md (in sibling Proper-Interval-Mincut-Research-20261226 directory). It stores, per node of the balanced x-ordered tree, first/last points, lower common-tangent contact points of the two child hulls, and a lazy affine transform. A subtree-wide update (z,h)->(z,h+A z+B) preserves the lower convex hull and its contact points, transforming them by O(1) arithmetic. Split the rank tree at the interval's endpoints, transform the isolated subtree and rejoin. The simultaneous common-tangent search takes O(log n) work per recomputed node (full derivation and all degeneracies in cited internal proof); O(log n) nodes change per split/join, for O(log^2 n) per interval update and O(n) hull space. One may also use the original simpler O(log^3 n) persistent-hull variant if avoiding the optimized bridge proof.

Minimizing h(z)+Cz over a range for each C∈{-2,0,2} uses O(log n) canonical tree nodes and an O(log n) minimizer search on each implicit hull. The minimizer of a linear objective is a point of the lower hull; compare its values at the consecutive bridge endpoints to choose the left or right retained cursor exactly as in the min-y search, with C included. Keep the argmin z for the cut descriptor. This gives O(log^2 n) query. Initial h computation by histogram bucket/prefix sum is linear; building hull hierarchy bottom-up via bridge searches costs O(n log n) or better. Dynamic predecessor-count tree gives total preprocessing and space as stated.

Each intermediate value has polynomial magnitude in n because it is a sum of at most n rank-linear terms plus z^2; pending affine shears may be normalized against represented endpoint values. All comparisons can be exact with a constant number of O(log n)-bit words (cross products for slopes use constant-factor wider words).

## Remarks
* The score formula explains why a seemingly global adjacency update is local for the mincut's hard part. For the degree term only the two query endpoints need dynamic dominance counts.
* A swap of coordinates of rows a<b, y_a<y_b, increases degree of every other vertex strictly inside the open axis-aligned rectangle (a,b)x(y_a,y_b) by 2, and changes no other nonendpoint degree. Reverse swap decreases by 2. The swapped vertices' degrees are recomputed individually. This is a potential route to a dynamic global minimum-cut value oracle, but managing the minimum degree under rectangle adds and moving points is a separate data-structure problem. No polylog bound for that global minimum is inferred here.
* Dynamic score-based strict-degree one-edit sensitivity from the earlier note also transfers by replacing the h±2z range-minimum backend by this affine hull; only O(1) such restricted minima are needed, now O(log^2 n).
* No novelty assertion until literature review specifically addresses implicit permutation graphs with transpositions.

