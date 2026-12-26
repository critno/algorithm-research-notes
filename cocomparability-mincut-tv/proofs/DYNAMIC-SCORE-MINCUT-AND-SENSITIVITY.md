# Dynamic score-order mincut and arbitrary one-edge sensitivity

This supplement uses the score formula in COCOMPARABILITY-SCORE-ORDER-MINCUT.md.

## Fully dynamic cocomparability graph, fixed vertex universe
Let n fixed. Maintain any poset P under insertion/deletion of one **ordered strict relation** at a time. Each update is promised to preserve transitivity (closure), antisymmetry and thus the poset. Equivalently, insert/delete an edge of the incomparability graph with an explicitly specified oriented nonedge when created, under the promise that the existing orientation of all unchanged nonedges remains a transitive orientation. This scope is important: the theorem does not give a dynamic transitive closure/orientation algorithm, nor an efficient vertex-update algorithm on implicit geometric instances with many simultaneous relation changes.

At all times maintain each vertex's degree d_v=n-1-p_v-q_v and score w_v=n-1+p_v-q_v. The score lies in [0,2n-2]. Maintain the score frequency histogram by a Fenwick tree; a segment tree over r=1,...,n-1 has leaf F(r)=sum of r smallest current scores minus r(r-1). A second min segment tree over vertices stores degrees. The exact minimum cut value is min of the two root minima by the score theorem.

When inserting relation u<v, q_u and p_v increase by 1; thus d_u,d_v decrease by 1, w_u decreases by 1, w_v increases by 1. Deleting relation reverses these changes. Process two score changes consecutively on the data structure; intermediate score multiset need not be realizable as a poset, since its F values are algebraically defined and maintained exactly regardless.

* To change one score a to a+1, let r be the last rank of a in the old multiset (number of scores <=a). With arbitrary tie ordering, the old and new sorted lists differ **only at rank r**, where a becomes a+1. Therefore add +1 to all F(j) for j>=r (truncated at n-1). Update frequency a--, a+1++.
* To change a to a-1, let r=1+number of scores <a, the old first rank of a. The sorted lists differ only at r, hence add -1 to the suffix F(j), j>=r. Update frequencies.

Every update uses two Fenwick prefix counts and two suffix additions, plus point updates on the degree tree. Time O(log n) worst-case, exact mincut query O(1); storage O(n), beyond any supplied external representation. Initialization O(n+input length) from predecessor/successor counts. One minimizing cardinality or singleton is available at the tree roots; a score-prefix witness can be listed in O(n) by comparing the threshold score and breaking ties consistently. The cut edge list, if desired, cannot necessarily be output in sublinear time.

This theorem applies to single adjacent swaps in either line of a permutation representation (one comparability flips) and to explicit compatible edge updates in arbitrary cocomparability graphs. In a fixed rank geometric representation arbitrary vertex relocation generally changes many relations, so the per-relation bound does not directly imply polylog vertex updates.

## Every global mincut below minimum degree is a score prefix
Suppose G connected and λ<δ. Orient each minimum cut as a downset S by the structural theorem. Its size r>=δ+1, n-r>=δ+1. The r-smallest-score prefix realizes a cut <=cut(S)=λ, hence equality, and S must have the same minimum score sum. It contains all scores below its boundary score, none above, and may appear to select only some vertices tied at boundary.

But if w_r=w_{r+1}=w, then F(r)-F(r-1)=w-2(r-1), while F(r+1)-F(r)=w-2r, exactly 2 smaller. Since r-1 and r+1 are both valid cut cardinalities, global minimality of F(r) requires first difference <=0 and second >=0, impossible. Thus no minimum cut splits any score tie. Each minimum cut is precisely a prefix of *one and the same* score ordering, unique for its size. Conversely each score prefix of capacity λ is a minimum cut. All such oriented mincut sides form a nested chain; its minimal mincut cactus can be represented as a path (partition the score order into blocks between consecutive minimum boundaries).

## One-shot arbitrary edge sensitivity
For the original connected unit graph with λ<δ, preprocess its sorted scores and F(1..n-1); store the set B={r:F(r)=λ}, its minimum/maximum, and prefix counts of B. Map each vertex to its rank in any score-tied order. For a pair u,v with ranks i<j, a score prefix separates them iff i<=r<j.

* Delete one existing unit edge uv, without imposing any cocomparability promise on the resulting graph. The global mincut can only drop by one. It drops iff at least one original minimum cut contained the deleted edge, equivalently B∩[i,j-1] nonempty. Prefix counts or RMQ answer O(1).
* Add one absent unit edge uv (or a parallel edge of one unit in a capacity interpretation). The global mincut can only rise by one. It rises iff every original minimum cut is crossed by the edge, equivalently B⊆[i,j-1]. Checking minimum and maximum of B answers O(1). If no old minimum survives, every cut has integer capacity >=λ+1, and an old mincut rises exactly one, proving equality.

Each query uses the original graph independently, not a sequence of arbitrary edits. The λ=δ case is not included because additional non-prefix minimum cuts may exist. These exact sensitivity decisions need only O(n) extra preprocessing beyond score initialization and O(n) storage.
