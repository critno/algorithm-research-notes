# An APSP tradeoff for dynamic exact weighted interval LIS

## Theorem

Let N fixed positions have arbitrary comparable keys and nonnegative real weights; permit point weight assignments, and queries of the exact maximum weight of a strictly increasing subsequence in an arbitrary index interval. Even when keys never change and all initial weights are zero, assuming the APSP conjecture, polynomial-preprocessing data structures with amortized update O(N^a) and query O(N^b), for constants a,b>=0, require

    a+b >= 1.

Allowing n^{o(1)} factors makes no difference to the strict exponent gap. Randomized version with expected times and constant correctness per operation follows under randomized APSP conjecture by independent repetition and union bound on fixed operation lists. The capacity N counts points, not weight magnitudes. Reduction uses only polynomially bounded nonnegative integer weights and integer keys.

Prior: Gawrychowski and Janczewski, Conditional Lower Bounds for Variants of Dynamic LIS, arXiv:2102.11797v1, Theorem 8 proves the balanced lower bound a=b>=1/2 even weight-only updates. They use a square planar grid gadget from Abboud–Dahlgaard-style reductions. We generalize it to arbitrary rectangular shape, and simplify the weighted invariant using larger baseline steps; varying the aspect ratio gives the full a+b>=1 tradeoff. Their introduction already considers interval queries, so this is an extension of that reduction, not an independent first APSP lower bound. We did not find this exact weighted exponent tradeoff stated in their Theorem 8. Andersson Hexagon 2612.07732v1 proves different unweighted OMv inequalities 2a+b>=1, a+2b>=1.

## 1. Rectangular matrix-vector gadget

Given a nonnegative R x C integer matrix A and a column vector v of length C, entries ≤M, build 3RC+2R+C weighted points with fixed x/y coordinates. A strict chain corresponds to a strictly increasing subsequence when sorting by x. Only C center-point weights depend on v. Each query row j has an interval of positions yielding

    exact MWLIS = K[(R-j)(C-1)+(R-j)(R-j+1)]+2+max_i(A[j,i]+v[i]),

where rows j=0..R-1, inner indices i=0..C-1, K=(R+C+1)(M+1).

Geometry. Set H=3R+1 and X0=R(2C+1)+C+1. For each i,j put left base and turn points

    L_ij=(j(2C+1)+i+2, iH+2R+j+1), weight K(R-j);
    T_ij=((j+1)(2C+1)-i, iH+2R-j), weight K(R-j)+A[j,i].

Left anchor a_j=(j(2C+1)+1,R-j), weight 1. Center b_i=(X0-i,(i+1)H), weight v[i]. Right base and anchor, using column c=0..R-1,

    R_ic=(X0+c(C+1)+i+1, (i+1)H+c+1), weight K(c+1);
    d_c=(X0+(c+1)(C+1), CH+2R-c), weight 1.

All x coordinates distinct (and all y coordinates distinct); direct verification: x columns of left have bases, turns, and anchor in disjoint positions; center between left/right; right columns have C bases followed by the anchor. On left, y ranges within row are [iH+R+1,iH+2R] for turns and [iH+2R+1,iH+3R] for bases. Right row i is within [(i+1)H+1,(i+1)H+R], center y is exactly (i+1)H, and anchors outside grid y ranges. These formulas work also when either dimension is 1.

Query interval starts at x(a_j) and ends at x(d_{R-1-j}), inclusive. Thus allowed left columns j..R-1, right columns 0..R-1-j, and all centers. Query can force its two designated anchors: left anchors form an antichain and lie below every grid/center point; replacing any occurring left anchor by a_j or inserting a_j preserves the chain. Right anchors likewise form antichain and lie above every grid/center point, so analogous replacement/insert d_{R-1-j}. They each weigh one. The center set is an antichain. There is a maximizing chain with exactly one center. If chain has no center, let last left grid point be in row p, and first right grid point in row q. Their strict comparability implies p<=q: if p>=q+1 then left y≥(q+1)H+R+1 but right y≤(q+1)H+R. Inserting b_p works, or choose a row from the nonempty side if one side absent, or any center if both absent. Its weight is nonnegative. Thus optimize using some b_i.

## 2. Exact optimum through a fixed center

Left part now ranges over columns j..R-1 and rows 0..i (by y coordinate). Any chain visits cells with nondecreasing row and column indices, at most one point per cell: the base lies above and left of the turn in its cell. Separate the baseline K(R-col) from the optional turn bonus A. The first used point in each visited column contributes at most the sum of baseline weights over all allowed columns; any additional point within a column increases row index, so at most i additional points over the whole chain, weighted at most K(R-j) each.

Therefore total baseline ≤

    K(R-j)i + K (R-j)(R-j+1)/2.

The number of cell visits is at most i+R-j ≤C+R-1 (one row or column must strictly increase between visits). Total bonuses ≤(C+R)M<K. Since baseline is a multiple of K, any strict deficit of at least K cannot be compensated by bonuses. An optimum achieves full baseline because it is attainable by using rows 0..i in column j, then proceeding through row i to the final column, all as base points.

At full baseline every allowed column is visited, all i additional visits are in column j (unique strictly maximal column baseline), and no net row increase is left for later columns. Thus the chosen cells are exactly the canonical route described above. Turn points cannot appear in column j before its last row: their x coordinates lie to the right of all bases of that column, and decrease with row among turns. After the last column-j point, no turn in any later column can be selected within row i: its y is lower than the prior turn and lower than any base of row i. The last point in column j can be T_ij instead of L_ij; it is compatible with all earlier bases in column j and later bases in row i. Since A>=0, the optimal left-part bonus is precisely A[j,i].

Right part uses rows i..C-1 and columns 0..R-1-j. The same baseline counting, now increasing by K in column order, gives

    K(R-j)(C-1-i) + K(R-j)(R-j+1)/2.

Achieved by using the first permitted row from the leftmost column to the last, then increasing rows only in the last column. Right part has no bonuses. Together with center v[i] and the two anchors, sum cancels the i-dependent baseline, giving claimed query formula. Query returns max over i.

Thus one matrix-vector product (max,+) with fixed R×C matrix takes C weight assignments and R range-score queries. Coordinates and weights use polynomial magnitude, all weights nonnegative. Initial fixed array with zero weights can be populated in O(RC+R+C) assignments (or directly initialized with its fixed weights). The gadget is merely a simpler large-step rectangular proof of the square construction, ensuring no reliance on square-specific dimensions.

## 3. Tradeoff from square APSP

Suppose fixed-size structure on N points has polynomial preprocessing O(N^p), p>=1 constant, amortized update O(N^a) and query O(N^b), with a+b<1. Work in same RAM model as APSP conjecture, whose equivalent square max-plus product on polynomially bounded integers has no truly subcubic algorithm. Shift weights to be nonnegative (known additive shifts). To multiply two n×n matrices, partition the rows of the first into blocks of size R=ceil(n^r) and inner-product index dimension into blocks of size C=ceil(n^c), where r,c>0 fixed.

For each pair of row and inner blocks, create one rectangular gadget, feed the restricted columns of the second matrix as n successive vectors, and recover each restricted product value. Take maximum across inner blocks. Counts:

- O(n²/(RC)) gadget instances of Θ(RC) points (padding final blocks, R,C<=n).
- O(n²) total initial weight assignments, N per instance.
- O(n³/R) further weight assignments, nC per instance.
- O(n³/C) queries, nR per instance.
- O(n²/(RC)·(RC)^p)=O(n^{2+(r+c)(p-1)}) total preprocessing.
- Update time O(n^{3-r+(r+c)a}), query time O(n^{3-c+(r+c)b}). Initial zero-fill assignments subsumed since R<=n. Likewise any cost allowance O(N(U+Q)) per instance absorbed by its nC updates and nR queries. Extracting and accumulating maxima requires at most the query count additional arithmetic operations, O(n³/C).

Choose theta such that a<theta<1-b. Let r=theta*s, c=(1-theta)*s for sufficiently small fixed s>0, e.g. s<=1/(2 max(1,p-1)). Both update and query exponents are strictly below 3 by constant gaps s(theta-a), s(1-theta-b). Preprocessing exponent ≤2.5, count and all input costs also truly subcubic because c>0. Thus APSP contradicted. This small-aspect scaling is why **arbitrary fixed polynomial preprocessing** is allowed, not just nearlinear setup. Weights polynomially bounded in n are polynomial in N=n^s with a fixed exponent depending on selected s; Θ(log N)-bit words with appropriate fixed constant suffice. Under a real arithmetic model, conclusion conditional on its corresponding APSP conjecture.

No assumption of online input is needed in the reduction; it also implies this tradeoff for offline-assignment algorithmic bounds of the same uniform form even when operation locations known. The 2D static nearlinear and offline balanced n^{2/3+o(1)} theorem is compatible. At a=b, recover prior sqrt barrier; polylog updates force n^{1-o(1)} queries and vice versa. This is a weighted lower bound only, not ordinary unweighted LIS.

## Verification

verify_rectangular_lower.py constructs literal rank coordinates, computes each range by quadratic exact chain DP, compares formula. Random test 8000 rectangular instances, independent R,C∈[1,8], weights zero allowed, multiple query rows. All 36,014 queries passed.
