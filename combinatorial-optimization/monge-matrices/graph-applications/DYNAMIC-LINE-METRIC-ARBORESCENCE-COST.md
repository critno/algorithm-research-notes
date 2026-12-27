# Fully dynamic exact full arborescence cost on a line metric

## Statement and reduction

Let fixed n selected candidates in line order x_1<=...<=x_n, and every distinct directed arc cost a_u+b_v+|x_u-x_v| with arbitrary real endpoint fees. Root r arbitrary fixed (or changed on query), all vertices always required, no individual degree caps. Maintain exact minimum rooted arborescence cost under a_v/b_v point changes and nonnegative gap length changes x_(i+1)-x_i. Deterministic O(log²(n+2)) worst-case update, O(1) cost query (including arbitrary root query), O(n) live memory with persistent segments and reclamation, and O(n) physical optimal tree on demand. Arbitrary real coordinates/fees; zero gaps allowed. This is the dynamic fixed-selected special case, NOT optional directed Steiner.

For n>=2, fixed S and arbitrary root exact unrooted active-demand formula from NEARLINEAR-TREE-METRIC-DIRECTED-STEINER-UFL.md:
  opt_r = (x_n-x_1) + sum_i b_i + a_r-b_r + sum_i D'_i lambda_i,
  lambda_i = min_j(a_j+|x_i-x_j|),
where D'_i=1 for 1<i<n, 0 at endpoints (selected vertex at host line degree2/1, demand degree+1-2). This follows simultaneous host cut saturation and transport: active hull full line, total |S|-2 nearest-assigned demand tokens, one compulsory root-served token adds a_r, b_r excluded. Root does not influence minimizing unrooted tree; orient at queried root and compute its assigned degrees by one forced token if actual physical tree requested. This formula remains valid with signed fees. If n=1 cost0 (or unary selection fee if separately specified). For additional noncandidate host points along line, suppress degree-two nodes by summing subgap lengths; candidate-set fixed, all original edges still specified. Asymmetric directional line traversal values with nonnegative halfsums decompose into symmetric line lengths plus potential absorbed into a,b; if those traversal updates change potentials of a whole suffix, the extra bulk-fee handling is NOT claimed here (fixed asymmetric kernel and symmetric gap updates covered).

Thus maintain weighted sum of all additively weighted nearest-facility values lambda, with fixed nonnegative demands D_i (algorithm works arbitrary fixed nonnegative demands). b sum maintained directly. No Steiner selection optimization.

## 2. Interval profiles and merge identity

A balanced binary segment tree over fixed rank order. Each node I=[l,r] stores local coordinate X_i=x_i-x_l (relative to first vertex of interval), total span L_I, constants
 P_I=min_(i in I)(a_i+X_i),
 M_I=min_(i in I)(a_i-X_i),
and vector Lambda_I(i)=min_(j in I)(a_j+|X_i-X_j|) for each i in I, with weighted sum. Leaf X=0, span0, P=M=a_i, Lambda=a_i.

For node I joining adjacent A,B, their separating gap g belongs uniquely to this segment-tree split. Right-child coordinates shift by offset t=L_A+g, keeping their inside-nearest Lambda values unchanged. Parent P=min(P_A,P_B+t), M=min(M_A,M_B-t), span=L_A+g+L_B. In parent-relative coordinates, Lambda contribution from right sites to left vertices equals
  P_B+t-X_i
(all right X>=left X, zero-gap equality okay); from left sites to right vertices equals
  M_A+X_i.
Thus parent sequence is children inside sequences with two exact caps:
 left Lambda_new(i)=min(Lambda_A(i), P_B+t-X_i),
 right Lambda_new(i)=min(Lambda_B(i), M_A+X_i) using shifted X.
Inside nearest Lambda is 1-Lipschitz on line: each a_j+abs(X-X_j) is 1-Lipschitz, pointwise min preserves Lipschitz, so for sorted X:
 Lambda_i+X_i nondecreasing,
 Lambda_i-X_i nonincreasing.
Consequently first cap acts exactly on a suffix of A (where Lambda_A+X > P_B+t), and second on a prefix of B (where Lambda_B-X > M_A). Equal values can cap or leave. No arbitrary range chmin or dynamic Voronoi point changes: locate one monotone boundary and replace whole suffix/prefix by specified affine cone. Empty/whole changes allowed. New merged vector is actual nearest in I, hence maintains Lipschitz and both monotonicities for next merge. We never apply the same cap to original child state destructively.

## 3. Persistent sequence implementation

For each segment interval store a root of a persistent balanced rank tree of its ordered positions, representing pair (X_i,Lambda_i) and fixed weights D_i. The tree shape can be the identical fixed split shape as segment interval itself; node aggregate holds count, sum D, sum D_i X_i, sum D_i Lambda_i, first/last actual coordinate and nearest values. Support:
 - whole subtree coordinate shift X_i += t, leaving Lambda unchanged, update sum D X +t sum D, endpoint coordinates;
 - overwrite all Lambda_i on subtree by C+sigma X_i for sigma∈{-1,+1}, update sum D Lambda = C sum D+sigma sum D X, endpoint nearest values;
 - search first/last crossing of monotone Lambda±X threshold by descending with accumulated lazy tags and endpoint aggregates (one ordinary O(log n) descent, not outer binary search of point queries);
 - persistent prefix/suffix overwrite in O(log n) path copies and recomputations (usual range assignment on fixed balanced rank tree);
 - concatenate the two child roots at parent by one new root (their sizes exactly match fixed left/right segment shape).
Lazy assignment and coordinate shifts compose exactly: shift X by t keeps stored Lambda fixed, so any pending Lambda=C+sigma X expression becomes intercept C-sigma t in shifted coordinates. When pushing tags, translate coordinates then apply adjusted assignment or equivalent ordered composition. Weighted aggregates independent of signs of Lambda. Each range operation O(log interval size) copied nodes; untouched subtrees shared with child or old variants. Use reference counts/reclaim roots after updates. Node local coordinate invariants: shifting B by t in parent profile makes parent X relative x_l; original B profile retained in its own coordinate frame.

At each segment merge compute P,M,span, gap coordinate shifts and two caps as Section2. Total O(log(interval size)) work and new records. Persistent modifications to A/B return temporary capped versions, parent root references them; original segment child profiles kept for future updates. No dynamic balancing rotations needed because every profile uses fixed shape of its corresponding interval. Point queries for Lambda if desired O(log n), root weighted sum O(1).

## 4. Complexity and updates

Preprocess balanced segment tree leaves then merges. Sum of heights over all segment nodes is O(n): nodes of height h have O(n/2^h) count, sum n*h/2^h finite (balanced binary tree with possibly unequal halves). Thus O(n) initial merge work and O(n) live profile nodes, after coordinate input preprocessing. Conservative O(n log n) preprocessing also immediate if implementation balances differently. After changing a_i update leaf, recompute all O(log n) ancestors each in O(log interval size), sum O(log² n). b_i only update total sum and root term lookup, O(1) (if root query arbitrary store b array). Gap g_i belongs to LCA of consecutive leaves i,i+1 in fixed segment tree: it is exactly the split boundary of that node, unique. Updating g_i changes only that node and its ancestors; child relative coordinates/spans remain unchanged. Recompute them with new shift. Maintain total span root directly, O(log² n) update. Every update leaves all segment-node profiles consistent with current children; their live unique nodes count bounded by sum over merges of O(height) created records plus leaves, O(n). To release old versions use reference counting and defer release until ancestors rebuilt. Number of abandoned old records per single update O(log² n) (only records originally created by affected merges can become unreachable; unaffected child roots retained), so worst-case release work within update bound. Temporary O(log² n) records also within O(n) for n reasonable. No accumulation of historical profile versions.

Return exact optimum from displayed formula and root weighted sum O(1), with root parameter a_r,b_r direct query. Physical witness on demand: obtain current x by prefix gaps O(n), compute nearest Lambda and argmin IDs with one prefix min of a-x and one suffix min of a+x pass. Active unrooted demand D'_i=1 interior,0 ends; assign these to nearest, and append extra token forced to root. Then directed outdegree k_v equals assigned token count (sum n-1, root≥1). Apply simultaneous host cut-saturation reconstruction on line rooted at requested source, from TREE-METRIC-DIRECTED-STEINER-CUT-BALANCE.md Section2 (linear stub list operations). Exact optimal tree O(n). No need maintain parent changes under weight updates, which can be many.

## 5. Scope

General host tree outside-facility cone can affect a branching connected subset with many frontiers, not just prefix/suffix; two-boundary nearest profiles do not follow this simple sequence merge. No claimed general-tree dynamic aggregate nearest distances. Optional vertex selection handled by separate static O(nlogn) shifted UFL DP, not here. The fixed-selected reduction is exact and permits arbitrary signed a,b and nonnegative line gaps. Degree restrictions/nonlinear fees require cut-balance DP instead, not nearest sum. The persistent rank tree and Lipschitz cone cap are elementary data-structure primitives; novelty claim for dynamic line-metric full arborescence needs separate literature screen. This result is distinct from dynamic shortest paths on tree-path kernels (different objective).
