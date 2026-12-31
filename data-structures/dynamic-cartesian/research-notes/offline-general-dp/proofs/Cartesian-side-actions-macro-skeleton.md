# Cartesian side actions: copy-free live evaluation and immutable-atom macro skeleton

2026-12-31. Two exact structural results toward the online single-log problem. No claim of a complete new dynamic time bound.

## A. A copy-free evaluation expression for the current positional-tournament method

Fix a binary positional tree of height K=O(log n), distinct max-Cartesian keys, and the constant-size one-hole action interface from the current repository proof. (Empty padding leaves cause no loser action.) At each nonempty positional seam U with both children nonempty, define C_U to be the sorted merge of seam-facing record maxima, truncated inclusively at the smaller child maximum x. Each C_U ends at x, the real tournament loser of U. Every point other than the global maximum loses at exactly one such seam.

When x is in the right half and loses to a larger winner in the left half, define its action A_x as u→F_x(D_x,u), fixed left subtree D_x and hole right. Mirror when it loses on the left. Here D_x is the actual Cartesian child subtree between x and the nearest greater point in that fixed-side direction (open interval excluding the two endpoints). The nearest greater point is in U's winning sibling: the loser was maximum in its own child, so no earlier greater existed there, and all external points on that side are farther. The product of C_U minus its terminal x applied to the empty state e gives D_x exactly, by the ordinary seam-product proof. For every nonterminal red point in C_U, the fixed larger point lies in its own half to its left, and it was a suffix record of that half, so its earlier tournament first loss was to the left. Its established action has the correct hole orientation. Blue is the mirror.

### Unique consumption

Suppose A_x has fixed left subtree/hole right. At its loser seam U, x is right half maximum, hence a suffix record of U despite losing to a larger point on its left. Along positional ancestors of U, it remains a suffix record until the first larger point is included on its right. If that first blocking seam is V, x belongs to the left half, is an interior red term of C_V, and is strictly less than both half maxima (the larger left blocker is still present). Before V it cannot occur as an interior red term with a greater opposite point; after V it is no longer a suffix record of the containing half. It cannot be an interior blue term in any C, because that would require its first loss to have been to the right. If there is no V, it is a global suffix record and used in the virtual right-spine word to evaluate the right subtree of the global maximum. Mirror for hole left.

Therefore every A_x is consumed at exactly one leaf of a live full-seam product word (C_V without terminal loser), or one of the two final global spine words (without global max). There are no copied live action values in this core. The source word of A_x is C_U without x, followed by evaluation on e and action generation; each real source word is used by just its unique tournament loser. The virtual words are consumed by the final root F. All dependencies strictly ascend in positional level. This gives one actual *tree* of mixed product nodes, action generators and root evaluation, with O(n) nodes; not a general DAG with repeated live action leaves. The geometric auxiliary structures of the existing algorithm may still duplicate or share representations; this claim concerns the evaluation expression of full-range seams only, not their stage caches or every one-color auxiliary query root.

### Bias and logarithmic depth

Assign each action leaf mass w_x=1+|D_x|, the number of actual vertices in x plus its fixed-side subtree. For every source word of A_x its ordered action chunks partition D_x (ordinary one-hole path decomposition), so the word's total mass is w_x−1. The virtual words similarly cover the disjoint left/right children of the global maximum. Use an alphabetic binary word tree biased by these positive masses: each entry of mass w in word mass W has depth O(1+log(W/w)). Such a shape exists; e.g. place entries at disjoint mass interval midpoints normalized by W and use compressed dyadic trie, whose leaf isolates by depth ceil(log₂(2W/w))+1. This does not assume any dynamic maintenance cost for that shape.

A root-to-leaf path in the resulting whole evaluation expression passes through at most K+O(1) words, since each action's source lies strictly below its consumer in the positional tree. Its depths in consecutive words telescope: next word mass is ≤current chosen entry mass. Thus

    total depth = O(K + sum log(W_i/w_i)) = O(K+log n) = O(log n).

The source/action generation overhead is also O(K). Consequently with fixed keys and geometry, a point payload change updates every affected live mixed side-action value and all these full-seam product caches in O(log n) by following its one parent chain. No multiplicative log for publishing the O(K) possible changed tournament losers. This does not by itself maintain the separately required one-color helper structures or the full arbitrary-key update.

### Conditional exact lifting of a geometry-only edit transcript

Suppose a key/payload update at p has an actual geometry-only implementation that constructs the new active full-word trees with the above bias property. Let g be its charged number of new/modified product nodes and actual local rewiring operations. Shared untouched product nodes retain the same oriented action descendants as in the *immediately previous live* active expression. Report all new/modified product nodes, affected source/consumption links and any new orientation leaves; their lifetimes/parent links are part of the geometry bookkeeping. The geometry phase need not read any DP values. A changed tournament first-loss seam/root can be detected along O(K) positional ancestors.

Then computing the new actual side actions and these word aggregates adds O(g+K), not O(gK), work:

1. Before rewiring, trace the old root-to-p expression path by parent pointers from the unique action/root label handle. After constructing the new geometry, trace the new path. Both have length O(K); retain only still-live old node identities.
2. Mark the reported new/modified product nodes, new action orientations and explicitly changed source links/root. The set of such metadata changes is O(g+K).
3. If a point x≠p retains its orientation, the actual fixed-side subtree interval/contents can change only if p is inside its old or new fixed-side subtree interval. Indeed a point change either changes an internal key or payload, or changes the nearest-greater guard. A guard can move inward to p (p previously internal), or outward from p (p newly internal); all other nearest-greater guards cannot move due to the sole p edit. A mere guard key change without interval change does not change the action. If p is internal old/new, A_x is on the corresponding root-to-p expression path. Its entire dependent ancestor chain in that expression is also on that path.
4. A shared untouched product node can contain a changed stable-orientation action only if it belongs to one of these old/new chains; descendant leaf identities in a shared node are unchanged. An action whose orientation changes has a new oriented leaf not present in the old live expression, so ancestors containing that newly inserted leaf cannot be shared untouched product nodes. They are charged to g. The same applies to former/new global max handle. If an unchanged action receives a structurally different source word but the actual fixed branch is the same, its semantic value is unchanged; do not propagate a representation-only change beyond it.
5. Compute marked live nodes children-first using a dirty-child count at each marked node, constant indegree/outdegree plus one stored parent; each marked edge/node costs constant. Nodes outside this set are either unchanged aggregates or unchanged actions with a different evaluation factorization. All stored values are restored accurately.

This is a *lifting lemma*, not an implementation of fast geometry. If a temporal algorithm revives a historical inactive subtree, its aggregate need not equal the immediately previous live state. To use the lemma, every borrowed word handle must have a separate certificate of current action values (e.g. immutable atom actions in §B), or explicitly pay for its stale entries/recomputed nodes. No generic automatic constant-time historical revival is claimed. Likewise all one-color query views must reuse current actions or pay for their own refresh. This states exactly what side-action publication needs from the geometry engine.

## B. General frozen-atom macro skeleton: reduce tree DP to O(m) *specific* mixed products

This part uses an arbitrary contiguous partition of an array into m nonempty unchanged atoms I_1,...,I_m. It need not follow the fixed positional tournament. In each atom I_i let c_i be its maximum (champion), h_i its key. Define its two immutable facing words:
- A_i = suffix records scanning I_i from its right endpoint toward c_i, exclude c_i, ordered by increasing key. Each x in A_i has a strictly larger point on its left *inside I_i* (c_i suffices), so its nearest greater left q is inside I_i. The action u→F_x(D=[q+1,x−1],u) is independent of all keys/payloads outside I_i.
- B_i = prefix records scanning from its left endpoint toward c_i, exclude c_i; mirror, fixed right branch, hole left.

The fixed child state in these actions is its genuine Cartesian subtree in the atom, and remains genuine in a larger array as long as that atom is unchanged. This follows from the elementary fact that the subtree of a max-Cartesian point is the open interval between its nearest greater left and right guards; its fixed-side child is the corresponding part. These are oriented actions. The orientation here is toward the corresponding atom exterior, not necessarily the first-loss orientation of a different positional tournament. Do not conflate the two.

### Macro tree and edges

Construct the max-Cartesian tree T_M of the m champions in atom order, in O(m) comparisons. It is exactly the minimal champion-containing ancestor skeleton of the full Cartesian tree T, suppressing nonchampion degree-1 vertices. Indeed:
- The full root is the maximum champion.
- The LCA of c_i,c_j in T is the maximum array point between them, which must be the maximum among champions c_i,...,c_j (endpoint champions dominate the entire remainder of their own atoms).
- Each nonchampion x on the champion skeleton has exactly one child subtree containing a champion. If both sides contained champions outside its own atom (its own champion is a strict ancestor of x), then x's subtree interval would cross both boundaries of its atom and contain its own larger champion, contradiction. Thus contraction yields exactly T_M, with preserved left/right child orientation.

For a macro edge c_i→c_j let [L_j,R_j] be the atom index interval of the macro subtree at c_j. The immediately adjacent boundary atoms a=L_j−1 and b=R_j+1 (if they exist) have champions strictly greater than h_j; these are the nearest-greater champions to the two sides. Parent c_i is one of them (when both exist, the smaller key).

**Claim.** The nonchampion points of the actual T path strictly between c_i,c_j are exactly the sorted merge of the following two word sections, in increasing key:

    A_a restricted to (h_j,h_i),  B_b restricted to (h_j,h_i),

where absent atoms give empty words.

Necessity: any such path point x has h_j<key(x)<h_i. It cannot lie in an atom within [L_j,R_j], whose champion is ≤h_j. It cannot be farther away than the two adjacent boundary atoms: the interval from x to c_j would cross a boundary champion >h_j, and if that boundary champion's key were <key(x), that champion would be a strict intermediate actual ancestor too (since its own atom maximum is an ancestor of its x-side points), contradicting the macro edge with no intermediate champion. More directly a path point outside the boundary atom and below the macro-parent key would have to cross a boundary champion whose key is at least h_i, since h_i is the smaller adjacent-greater value. So key(x)<h_i cannot dominate that intervening champ. For x in the left boundary atom, its own greater champion lies outside its suffix-facing side; x must dominate every point between x and c_j, hence is a suffix record after that champion. Right is the mirror. Sufficiency: each such suffix record x dominates all points of its atom toward its right end, and the intervening whole macro-subtree atoms to c_j have max≤h_j<key(x). Thus x is the maximum on [x,c_j], making it a strict ancestor of c_j. Its key below h_i places it strictly below c_i on the same ancestor path. Mirror right. Distinct keys give unique key order, the inverse of ancestor depth.

Every such path action has the fixed-side branch inside its own immutable atom and hole toward c_j, so cached A_a/B_b values are literally correct.

### Macro-empty side

If c_i has no macro right child, either i=m or h_{i+1}>h_i (otherwise the immediately next lower champion would belong to its macro right subtree). Its actual right subtree extends from c_i+1 to immediately before the first point >h_i in I_{i+1}, or array end when absent. It is a concatenation of its own atom suffix after c_i and the adjacent atom prefix before that first greater point. The seam product is exactly the sorted merge

    A_i restricted to key<h_i,  B_{i+1} restricted to key<h_i

(with empty missing atom). This evaluates the right subtree by applying the product to e. Every record has fixed guard in its own atom, including the outermost record: on the first side c_i is larger, on the other side its adjacent champion is larger, and the first >h_i guard is within that atom. Thus no stale terminal action. Mirror for macro-empty left: merge A_{i−1}|key<h_i with B_i|key<h_i.

### Postorder DP, exact operation count once products supplied

For each macro edge compute its one mixed action product P_{ij} as specified. For each absent macro child compute its empty-side mixed product Q_{i,s}. In a postorder of T_M set

    child_state(i,s) = P_{ij}(state(j)) if macro child j exists on side s,
                       Q_{i,s}(e) otherwise;
    state(i) = F_{c_i}(child_state(i,left),child_state(i,right)).

By contraction, the first line expands exactly the real chain of intermediate nonchampions, with correct off-path subtrees; the second line evaluates c_i exactly. Empty-side case covers its real no-champion subtree. Thus state(global champion) is exactly the desired full-tree DP. There are m−1 macro edges and m+1 macro-empty sides in a binary tree with m vertices. Therefore **exactly 2m mixed product requests (allow empty), O(m) construction/application/DP work beyond obtaining the immutable word sections and mixed products**. No per-word-length action refresh, no duplicate publication. Each atom's one champion gets newly computed only once; arbitrary noncommutative actions are allowed. This reduction also applies to any interval consisting of whole atoms. For query endpoints inside atoms, split at them to get a refined partition; its new subatoms' nonchampion facing actions are still invariant wherever their fixed guard and branch were unchanged.

This is a genuine reduction of the missing mixed-word subproblem to *specific laminar boundary pairs*: macro nearest-greater boundary atoms of a macro-subtree interval, with two thresholds (child and parent champion); plus adjacent atom empty-side pairs. It does not demand arbitrary disconnected atom joins. The latter has the free-semigroup obstruction proved in Cartesian-chronological-mixed-braid.md. It also does not bound how to obtain all these mixed products online, how to avoid scanning O(B) macro nodes per arriving cold query, or how to build/certify the new one-color word section handles after a temporal cut. These remain the geometry/chronology cost issues.

### Static base extraction (optional simple helper)

In a fixed frozen full-array snapshot with O(n log n) preprocessing, all oriented action labels for every point can be computed from its ordinary Cartesian tree in O(n) time. A suffix-record word of an interval is a path in the previous-greater tree from its right endpoint to its largest record; prefix records use next-greater tree. Exclude the terminal largest record; all oriented fixed guards are within the interval. Then static ordered monoid product of any such path section, with specified endpoints, is obtainable in O(1) after an O(n log n)-time/space centroid decomposition: for each original node store ordered path products in both directions to every ancestor centroid in the centroid decomposition tree, excluding the centroid (or use entry/exit convention consistently). LCA of the two endpoints in centroid tree gives the separating centroid on the actual unique tree path; their stored products plus centroid label produce ordered product. The centroid LCA can be O(1) after usual static Euler-tour RMQ, and arrays indexed by centroid decomposition depth. Every decomposition level scans each component linearly; total O(n log n). This needs no monoid inverse, and is affordable once per length-Θ(n) temporal phase for an O((n+q)log n) aspirational bound. This is only a static base helper: it does not give O(B) sparse child-window monoid path processing by itself.

### Semantic smoke test

Independent light executable check: generated 30,000 random distinct-key arrays of length 1..32 and random nonempty contiguous atom partitions. Used fully noncommuting tree-serialization DP F_x(L,R)=(x L R), with the fixed branch represented literally as a string and a one-hole context as prefix/suffix. Computed both facing words from actual atom subtrees, all macro-edge sections and empty-side sections by the formulas above, and compared to full-array Cartesian-tree serialization. All passed. This is a semantic check, not a complexity proof or end-to-end dynamic implementation.
