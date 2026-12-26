# Optimal demand-spread-sensitive complexity of weighted tree 2-median

## Result

Let a weighted undirected tree have N vertices, nonnegative real demands w_v (not all zero), positive arbitrary real edge lengths, and define

mu = min{w_v : w_v>0}, D = (sum_v w_v)/(N mu).

In arithmetic/comparison time, exact weighted tree 2-median (both continuous and discrete facilities) can be solved deterministically in

O(N log(2 + min{N,D}))

time and O(N) space. In particular D=O(1) gives linear time, even if a few vertex weights are very large, and no integer assumptions, floor, or integer sorting are used.

This is asymptotically worst-case optimal as a function of N and an upper bound on D, up to constant factors. For all integral m with 2≤m≤n there are hard families on Θ(n) vertices with D=Θ(m), fixed positive integer edge lengths, maximum degree three and strictly positive real demands, requiring Ω(n log m) deterministic algebraic computation-tree depth. The standard Ω(N) input reading bound covers bounded D. For D≥N the usual Ω(N log N) worst-case lower persists. This parameter is normalized *average-to-smallest-positive demand*, not merely largest-to-smallest ratio.

## Upper bound

Normalize demands by mu so every positive mass≥1. Root T at a weighted 1-median r (find by the usual linear subtree-mass traversal). Let W=sum demand and W_u be the demand of rooted subtree A_u. Then all nonroot subtrees have W_u≤W/2. Write ℓ(v) for distance from root, C(v) for full one-center objective at v, and S_u=sum_{z in A_u}w_z dist(u,z). Compute W_u,S_u,root distances by one DFS and C(v) by reroot recurrence in O(N).

The optimum 2-median equals the minimum of two one-median objectives over all edge cuts (each optimal Voronoi region can be made connected, and one-center objective affine on edge interiors). Thus it suffices to find a median of every down component A_u and up component V\A_u, u≠r. Zero-mass down component has arbitrary median; total remaining up mass at least W/2>0.

Choose the heaviest child at each vertex, by subtree demand (ties arbitrary), as heavy child; paths following heavy children partition the vertices. A light child has mass ≤half its parent's mass. Use the standard deterministic rootward-most/deepest-with-strict-majority rule for weighted median: starting at a component root, follow a child if its component subtree has strictly more than half the component mass; stop otherwise.

### Down medians: linear

For A_u, every strict-majority child must be the global heavy child, and the median is the deepest vertex p on u's heavy path with W_p>W_u/2 (if W_u=0 choose arbitrary). On one heavy path query u from its head down. Threshold W_u/2 only decreases, and first admissible index u only increases, so the deepest qualifying pointer never moves upwards. Sweep one pointer per path. This takes total O(N).

### Up medians reduce to two fixed target paths

For complement V\A_u let T_u=W−W_u and threshold T_u/2. In the root branch containing u, remaining total demand is at most W/2−W_u≤T_u/2. Therefore no strict-majority descent from r goes into that branch. For every other root branch the demands are unchanged. If none has mass>T_u/2, choose r. Otherwise the unique heavy-enough root branch is the maximum mass branch other than u's branch. This branch is either globally largest root child, or second-largest root child. All subsequent strict-majority descent follows its global heavy path, since all subtree masses there unchanged. Thus for every u its up median is the deepest node p of one of two fixed root-heavy arms satisfying

W_p > (W−W_u)/2,

or r if no arm node qualifies. If root has no other branch, return r. Identify u's root branch and the target arm by a single traversal. Both target arm lists are rooted at sentinel r, then their specified first child and global heavy children. Compress consecutive equal subtree masses along each list to one representative, the deepest original vertex in each equal run. Keep r as sentinel even if not technically needed. Distinct consecutive masses decrease by at least 1: their difference is a sum of demands on vertices removed from the subtree, and any nonzero such sum is at least 1. Root-to-first is also positive if W>0. This handles zero demands without a minimum positive spacing assumption on uncompressed lists.

Process queries along each heavy path of original tree (skip root itself). All nodes of that query path have the same first root branch, hence one fixed target arm. Their thresholds are nondecreasing, so target indices are nonincreasing. For the first query u of a path, use exponential/galloping search from r along target index array (powers of two, then ordinary binary search in bracket). Nonroot target masses all ≤W/2 and distinct consecutive masses separated by≥1. The number of qualifying entries is thus at most 1+W_u/2, and the cost is O(log(2+W_u)). For each subsequent query h, the heavy child of previous u, gallop backwards from the previous answer index until the new strict-majority condition holds. If threshold has increased by Delta/2=(W_u−W_h)/2, then at most 1+Delta/2 distinct masses cease to qualify, so this costs O(log(2+Delta)). If previous answer remains valid, it is still deepest and the cost is O(1). This uses only index arithmetic and comparisons of real masses. If each arm has length N, costs also bounded O(log N) each.

### Amortization

Let H be the heads of heavy paths (including r); any nonroot head is a light child. For every dyadic interval [B,2B) with B≥1, heads whose subtree masses lie in this interval are pairwise incomparable: if h' is a descendant of h and both are heads, the final path to h' crosses a light edge and W_{h'}≤W_h/2<B. Hence at most W/B such heads exist. Zero-mass heads can be charged O(1).

Set D'=max(1,D)=max(1,W/N). Heads of mass ≤D' contribute O(N log(2+D)). Above D', partition into intervals [2^j D',2^{j+1}D'); their counts are at most N/2^j, and logs O(log(2+D)+j). The sum is therefore O(N log(2+D)). Initial gallops are charged to heavy-path heads; the root-heavy path starts at its first nonroot vertex, whose mass≤W_r, so charge root as usual.

For a heavy step u→h,

Delta = W_u−W_h = w_u + sum_{z light child of u} W_z.

The elementary inequality log(2+Delta) ≤ log(2+w_u)+sum_{z light child}log(1+W_z) follows by multiplying (2+w_u) and (1+W_z) factors. Each light head z is charged at most once, and these logarithms have the preceding bound. Jensen's inequality (concavity of log, or AM–GM) gives sum_v log(2+w_v) ≤ N log(2+W/N). Thus all galloping searches total O(N log(2+D)); also O(N log N) by per-query length bound. Combined bound O(N log(2+min{N,D})). All preprocessing, pointers, arrays O(N) time/space apart from these searches.

### Recover cut costs in constant time

For down median m in A_u, any path from m to outside passes u, so its own component objective is

C(m)−[C(u)−S_u+(W−W_u)(ell(m)−ell(u))].

For up median p outside A_u, p is r or lies in different root branch; dist(u,p)=ell(u)+ell(p). Its up-component objective is

C(p)−[S_u+W_u(ell(u)+ell(p))].

For zero-weight down component use m arbitrary; formulas valid. Minimize the sum over all u≠r. Return these two medians. This also gives all side-median costs at no further asymptotic expense.

## Matching parameterized lower bound

Generalize the earlier fixed-integer-length binary-hub grid-membership construction by taking n input reals z_i∈(0,m+1), with 2≤m≤n, and m grid points, rather than m=n. Membership of any z_i in {1,...,m} has no-instance region with (m+1)^n connected components; Ben-Or gives Ω(n log m).

In full detail, A=10(m+1), W_i=A+z_i, y_j=A+j (j≥1), y_0=0. L_0=1000 n(n+A), L=L_0/2, K=(6/5)A L_0. A full binary hub has root o, n leaves replaced by anchor a_i and terminal b_i. Nonroot internal hub vertices mass 1; internal edges fixed length 1. Anchor stem from parent at depth h_i has fixed length L_0−h_i, terminal edge length L. Split W_i as

v_i=K/L_0−W_i/2−W_i²/L_0 at b_i, u_i=W_i−v_i at a_i.

We have .64A<v_i<.7A and .3A<u_i<.46A, so v_i>u_i. Let W_H be nonroot hub mass, root mass w_o=W_H+1, L_h=2W_H+1. Trunk of m vertices attaches at o with fixed distances D_j=2y_j. Set s_j=(y_j+y_{j+1})/2, trunk total T=L_h−s_0, individual t_j=(s_j−s_{j−1})/2 (j<m) and t_m=T−sum_{j<m}t_j. All positive. Derivative of full objective C on trunk edge j→j+1 is s_j, so C(D_j)=C(0)+y_j². Root outweighs all other hub vertices.

Let C_query=sum_i(W_iL_0+v_iL), C_other=C(0)−C_query, H=sum W_i h_i, base B=C_query−H. From W_H≤1.1 nA+n, D_m≤2.2A, h_i≤n, C_other+H≤5.28nA²+1.1n²A+n²<.01 A L_0. Any median of root-containing component lies on root/trunk.

For cutting stem i, separated median b_i costs u_i L. Subtracting removed demands from C(D_j) and adding u_iL yields C(0)+y_j²−2W_i y_j−[W_iL_0+(v_i−u_i)L]. Bracket equals K−W_i², hence stem-cut optimum C(0)−K+min_{1≤j≤m}(z_i−j)² (root j=0 never closest). The best stem cut costs ≤C(0)−K+1.

A terminal-edge-only cut removes b_i, and complement cost ≥C(0)−v_i(L_0+L)−v_i²>C(0)−1.06 A L_0>C(0)−K+1. A trunk cut's root-side cost at least B. An internal hub cut separates at least two complete gadgets. If its median is an internal hub vertex all base contributions B paid; if median at a gadget i anchor or terminal, every other gadget in that component has combined demand W_rest>A and additionally traverses i's stem (and terminal edge if terminal median). Maximum saving from B is ≤(W_i−W_rest)(L_0−h_i)+max(0,v_i−u_i−W_rest)L≤.1A L_0. Thus all nonstem cuts exceed best stem (since C_other+H<.01 A L_0). Exact OPT=C(0)−K+min_{i,j}(z_i−j)², so membership iff equality OPT=C(0)−K.

Vertices N=3n+m−1 between 3n and4n. Maximum degree three; all edge lengths fixed positive integers O(n²). Total demand Θ(nA)=Θ(nm). All positive demands≥1/2, and for n≥3 at least one unit-mass internal hub vertex, so min positive ≤1. Therefore D=Θ(m), with absolute constants. Construction O(n+m) arithmetic and Ben-Or lower Ω(nlog m). For a promised upper bound on D beyond an absolute constant choose m proportional to min(n,D_bound) with small enough factor; for D_bound≥c n choose m=n. Combined with ordinary linear input cost at bounded spread, this matches upper bound up to constants.

## Prior work

Gavish and Sridhar, Computing the 2-median on tree networks in O(n lg n) time, Networks, DOI 10.1002/net.3230260413. Oudjit and Stallmann, Efficient algorithms for finding 2-medians of a tree, Networks (2020), DOI 10.1002/net.21978, provides conditional sub-sort bounds for integer-demand sorting or short/bounded-length trunks. The present spread-sensitive argument uses only real arithmetic/comparisons, arbitrary positive lengths, no sorting/floor. It relies on their classical median localization and monotone movement ideas but uses a new galloping charge through light subtrees and a matching grid-membership lower bound. Specific priority needs a final targeted check.

