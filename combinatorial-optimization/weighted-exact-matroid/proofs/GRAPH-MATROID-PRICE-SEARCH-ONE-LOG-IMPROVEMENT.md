# One logarithm removed from the graphical exact weighted algorithm

This is an implementation/complexity addendum to NEARLINEAR-EXACT-BOUNDED-STAT-GRAPHIC-MATROID.md, using the improved singly-exponential proximity radius from SINGLE-EXPONENTIAL-WEIGHTED-MATROID-PROXIMITY.md. The parameter factor still includes enumeration of type-count vectors and may be double exponential in d; this is not a polynomial(B) algorithm for general representation/oracle models.

## 1. Pre-sort label classes once

There are T <= (2B+1)^d distinct label types. With adjusted edge weight w_e + theta·v_type, the order of edges WITHIN a type is independent of theta. This remains true for exact symbolic lexicographic isolation, with weights represented by pairs and shifted by the same affine pair in a type.

Sort each class once, total O(m log(m+2)) comparisons. At any numeric price query, merge the T sorted lists (heap of current heads, O(m log(T+1)), or a T-way scan with O(Tm) comparisons), comparing adjusted weights across heads. Then Kruskal obtains an adjusted max basis and its resource vector in O(m alpha_UF(n)+n). The sorted lists are shared across all recursive price subspaces, and across all type-count transfers. Parameter T absorbs the log T or T factor. No re-sort by arbitrary real price is necessary.

## 2. Monotone matrix threshold scans

The active-cut price method of the earlier note represents each family of hyperplane offsets as a sorted sum/difference matrix. For type lists a_1<=...<=a_r and b_1>=...>=b_s, the offsets a_i-b_j are nondecreasing both in i and j. A projected price subspace changes all constants by a common shift within each family, not their order. Symbolic lexicographic costs also preserve this monotonicity.

For an active row interval [l_i,h_i], take its midpoint element and weight it by interval length; find an exact weighted median of these O(m) items in deterministic linear comparison time. As in the previous proof, each strict side plus the pivot equalities contains at least a quarter of all active entries, ensuring geometrically many (O(log m)) pivots. Standard weighted selection via median-of-medians suffices.

After choosing the kept halfspace, the previous implementation binary-searched the pivot in EVERY row separately, O(m log m). Instead find all full-row cut indices for the threshold by one staircase scan, O(r+s): because a_i increases, the largest j with a_i-b_j<threshold (or <=, separately as needed for ties) is nonincreasing. Move a pointer monotonically while scanning i. This handles EMPTY/FULL rows, equality groups, and implicit matrix duplicates. Intersect each scanned cut with its old active interval, O(r). No requirement that the old intervals themselves remain monotone is needed. If equality offsets are discarded with the old closed-cut semantics, simply compute both strict and nonstrict boundaries.

Thus each pivot outside its recursive call takes O(f(d,T)(m+n alpha_UF(n)+n)) rather than O(f(d,T)(m+n) log m). The number of candidate families is parameter-only, and each incurs O(log(m+2)) pivots. The prior recursion, with its exact certificates, now gives

    O(f(d,T) (m+n) (1+alpha_UF(n)) log^d(m+n+2))

after the initial sorting, for a d-dimensional price problem. The base d=0 one numeric MST evaluation has no log n sorting. Linear algebra and parameter-size LP work are absorbed in f. Rank-deficient original resource rows may be eliminated using parameter-size Gaussian elimination as before.

## 3. Constant-time per-path min lookup for the type transfer graph

During a count-to-basis lift (section 9 of previous note), the current basis is a spanning tree or forest, and adjusted prices make it optimal. For every ordered pair of types i,j we need a minimum loss elementary swap deleting type i and inserting type j, and a witness. For a non-tree edge e of type j, its fundamental circuit consists of e plus the unique tree path between its endpoints. In a maximum-reward basis the loss of deleting a path edge b is adjusted_reward(b)-adjusted_reward(e). Hence we only need MINIMUM adjusted reward of type-i tree edges on this path, together with its edge identity (or no edge).

For each source type i:
1. Give all non-i tree edges formal +infinity reward. Contract them via DSU (linear number of unions), creating components. If no type-i edge exists within a path, its endpoints will lie in the same such component.
2. Process remaining type-i tree edges in DESCENDING adjusted reward, which can be obtained without sorting from the original pre-sorted type-i edge list filtered by current-tree membership. The within-type price shift is common, so the original order is valid. The graph of contracted components is a forest.
3. For each DSU union of two components, form a binary reconstruction node with the two component roots as children, labelled by the joining tree edge identity and reward. Keep the DSU representative's reconstruction root. Ties can use any fixed order.
4. Preprocess the resulting reconstruction forest for LCA in O(n) time/space with an ordinary Euler-tour plus +/-1 RMQ linear-preprocessing constant-query algorithm. Original vertices map to the contracted component's leaf. In a disconnected input, query endpoints of real edges are always in the same spanning-tree component; a formal super-root may be used for the LCA implementation.

If endpoints map to the same leaf, no type-i edge exists on the path. Otherwise their LCA is exactly the first union event at which they become connected. Descending processing ensures this event's edge reward is the minimum over type-i edges on their original tree path, and its stored identity is a valid witness (ties harmless). Query in O(1).

Scan all non-tree edges once; use these path queries and keep a minimum loss witness for each type j. For type i this takes O(m+n alpha_UF(n)+n) arithmetic/DSU work. Repeat for all T types sequentially; reuse reconstruction memory. Hence complete type graph and witnesses cost

    O(T(m+n alpha_UF(n)+n))

per count transfer, independent of log n. Exceptional self-loops and absent paths are ignored. The shortest adjusted-loss type path, price update, and exchange-sequence proof remain unchanged.

## 4. Bound assembly

The main exact optimization runs:
- initial pre-sort cost O(m log(m+2));
- one d-dimensional lex-isolated price solve as above to obtain an optimal LP vertex and rounded greedy basis B0;
- enumerate the type-count vectors in the new singly-exponential radius R=(1+dB)^{O(d)} (enumeration itself still f(d,B), typically (2R+1)^T);
- for each feasible candidate use at most R count transfers, now with O(T(m+n alpha_UF(n)+n)) each, plus parameter work and type-rank feasibility checks.

For fixed d,B this gives the deterministic arithmetic/comparison bound

    O(m log(m+2)
      + f(d,B) (m+n) (1+alpha_UF(n)) log^d(m+n+2)).

It removes one graph-log factor from the previous price recursion and the binary-lifting graph count-transfer oracle. Word space stays parameter-linear with reusable DSU/LCA and recursive buffers. Graph output witness remains exact. The symbolic isolation integers and arithmetic model/bit-complexity caveats are exactly those of the previous price proof; no nearlinear bit-time claim. The labels may be bounded signed integers and all primary costs arbitrary real.

An optional randomized isolation variant from the original note has smaller secondary integer bit sizes. Static graph treewidth assumptions are not needed for this addendum.
