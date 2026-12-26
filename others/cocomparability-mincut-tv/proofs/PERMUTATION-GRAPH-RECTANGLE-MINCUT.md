# Implicit global minimum cut in permutation graphs

## Theorem
Given the permutation representation of an undirected unit-capacity permutation graph on n>=2 vertices (one coordinate is its order on either line), its global edge connectivity can be computed deterministically in O(n log^2 n) time and O(n) space without listing potentially quadratic many edges. A minimizing partition is recoverable. All bounds count comparison and arithmetic operations.

Represent vertices as points (x_v,y_v), with x and y distinct rank coordinates. Two vertices are adjacent precisely when their coordinate orders disagree. Write δ for minimum degree. Define the southwest rectangle R(a,b)={v:x_v<=a and y_v<=b}. Then

  λ(G)=min{δ, min_{empty≠R(a,b)≠V} |E(R(a,b),V-R(a,b))|}.

It suffices to sweep a and b through ranks. This is not equivalent to choosing a prefix of either line separately.

## Structure
If G is disconnected, one connected component lies southwest of another: along any path in a component, an outside vertex comparable with all its vertices must be uniformly below all or above all, since a pair of adjacent incomparable points cannot lie on opposite sides of that vertex in the product order. Hence any union of the first components is a southwest rectangle. Alternatively, the same argument below applies to a minimum zero cut with both sides connected only after choosing a component and ordering components. We may test connectivity via prefix common rank sets in O(n) first and return zero.

Now G is connected. Take a global mincut (S,T) of size L<δ; both induced sides connected, since otherwise the disjoint nonempty crossing cuts from components would add to L and one would be smaller. For t=|S|<=δ, counting degrees implies L>=t(δ-t+1)>=δ, contradiction. Both sides thus have >=δ+1 vertices. At most L vertices in either side meet cross edges. Choose s0 in S and t0 in T with no cross edge.

For any vertex w nonadjacent to every point in a connected set A, it is either southwest of all A or northeast of all A: adjacent a,b in A cannot satisfy a<w<b, which would imply comparability by transitivity. Along paths in A the direction of comparability cannot switch. After interchanging S and T if necessary, s0 is southwest of every T vertex and t0 northeast of every S vertex; the direction agrees because s0,t0 are comparable to one another. In particular both minima of S are smaller than those of T, and both maxima of S smaller than those of T.

Suppose w in T lies in the bounding box of S. Each T neighbor z of w has an S neighbor. Indeed if z had none, it would be uniformly southwest or northeast of S and thus southwest or northeast of w; it could not be adjacent to w. Charge one crossing edge incident to z for each such neighbor z. The charged edges are distinct because their T endpoints differ. All crossing edges incident to w itself are distinct from them. Consequently L>=deg(w)>=δ, contradiction. Thus no T point lies inside the bounding box of S. Since all T points lie above both minimum coordinates of S (from s0), none can have both coordinates <=S maxima. Therefore S=R(max_{S}x,max_{S}y), proving the formula. The other direction is immediate as each rectangle partition and singleton degree is a cut.

## Evaluation in O(n log^2 n)
First compute all degrees d_v by inversion counting in the two directions using Fenwick trees, O(n log n). Maintain active set A={v:x_v<=a}, in increasing y order, and a sequence of gaps indexed by ranks r=0..|A|. Its value f(r) is the cut capacity of the prefix of A of length r (against **all original vertices**, not merely A). Initialize A empty and f(0)=0.

When adding v (next x) at new y rank k, old ranks <k continue as before. New r=k is a duplicate of old f(k-1); every old rank r>=k shifts to r+1. For every new rank r>=k, selected prefix adds v, changing cut by d_v minus twice the edges from v to the old selected prefix. Since x_v larger than all earlier x, these edges are exactly earlier y ranks k+1..r, giving

  f_new(r)=f_old(r-1)+d_v-2(r-k),   r>=k,
  f_new(r)=f_old(r),                 r<k.

(The shifted copy of f_old(k-1) is an actual newly inserted gap; all later old gaps shift.) Consequently each iteration is one split/insert, one uniform suffix coordinate shift, and one affine suffix value addition. The implicit O(n)-space lower-bridge affine-hull sequence structure in OPTIMIZED-IMPLICIT-AFFINE-HULL.md, Proper-Interval-Mincut-Research-20261226, supports each in O(log^2 n). Query min f(r) excluding rank 0 and excluding rank n in the final step. Every nonempty proper rectangle appears among these prefixes. The min witness rank and iteration determine its coordinates; materialize the vertex partition in O(n).

## Poset extension
The reasoning is more general than permutation graphs. For an incomparability graph of any poset, every cut L<δ with minimal positive cut value has both connected sides and zero-cross vertices s0,t0, with s0 below all T and t0 above all S. If some w in T precedes some v in S, then any T-neighbor z of w which is comparable to all S would have to be below all S (hence z<=s0<=w) or above all S (hence z>=v>=w), impossible. Charge as above. So S is a downset. In a d-dimensional coordinate representation (incomparability of product order), the bounding-box argument works identically and S is a lower orthant; the planar sweep implementation above is specifically for d=2.

## Counterexample to separate prefixes
With zero-based x order 0..9 and y permutation [5,3,1,0,9,2,8,6,7,4], take S={0,1,2,3,5}. Crossing edges are (0,9),(4,5). The minimum degree and the minimum nontrivial prefix cut in either coordinate order are 3, so λ=2 and neither line's prefixes suffice. S is precisely the southwest rectangle x<=5,y<=5. This demonstrates that the geometric extension is essential.

## Literature screen
Searches for global minimum cut / edge-connectivity algorithms on permutation graphs found work on restricted edge connectivity (e.g. DOI 10.1002/net.20056 and Discrete Applied Mathematics article S0166218X08001893), not this implicit rectangle formula. No full novelty assertion is made based only on this search.
