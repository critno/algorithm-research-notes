# Stronger per-root matching error via all-vertex-deleted parity-Kruskal integrals

This supplements PARITY-KRUSKAL-UPPER-PROFILE-CERTIFICATE.md and PARITY-EXPOSURE-AND-WITNESS-EXACTIFICATION.md. It provides a reusable graph-data-structure result independent of weighted matching.

## Theorems

For critical odd G with real costs, any p_v>=U(v), define a_e=c_e+p_u+p_v, P=sum p, A(G)=sum of ascending Kruskal edge lengths on odd+odd merges, Δ=P−A(G). For G-v similarly let A(G−v) be parity-Kruskal sum on its graph (possibly disconnected; every final component even because G-v has PM). Put η_v=A(G−v)−A(G). Then

  0 <= p_v−U_v <= Δ−η_v,
  η_v >= ell_v,

where ell_v is integrated even-component lifetime of v from previous note. In particular η_v=Δ certifies the individual root exactly. This strengthens the simultaneous uniform error bound without another matching oracle.

More generally, for a weighted undirected graph with connected odd order and all vertex-deleted graphs having only even final components, all η_v can be computed in O((m+n) log²(m+n)) deterministic comparison/arithmetic time, using only MST, HLD, local union-find and meld-by-size balanced search trees with elementary lazy affine transforms. The restriction on final parities ensures the merge lists have equal lengths; the underlying integrated odd-component data structure itself works for arbitrary graphs on a bounded threshold interval.

## Error identity

At threshold t let C_v(t) be component of v in G_t={e:a_e<=t}. Let o(t) count odd components overall. Every near-perfect matching missing v has at most (n−1−o(G_t−v))/2 edges with length <=t, by summing floor(size/2) across G_t−v. Matching edge count r=(n−1)/2 equals number odd+odd merges in G−v (all final components even) and in G (one final odd component). Therefore sorted weights of optimum M_v dominate sorted parity merge weights of G−v, giving

  U_v + P − p_v = a(M_v) >= A(G−v).

Subtract A(G) to obtain claimed error. For any threshold,
  q_G(t)−q_{G−v}(t) =
  (1+o(C_v(t)−v)−1_{|C_v(t)| odd})/2 >=0,
since sum of odd-component counts elsewhere cancel, and deletion from even component leaves odd total, hence at least one odd piece. This difference>=1 whenever C_v(t) even. Integrate over [min a,max a] to get η_v and η_v>=ell_v.

Consequently compute all η from integrals of B_v(t)=o(C_v(t)−v) and I_v(t)=1_{|C_v(t)| odd}:
  η_v = ((t_max−t_min)+ ∫ B_v − ∫ I_v)/2.
For n=1 separately η=0. Outside [t_min,t_max] difference0.

## Offline dynamic tree structure for all B_v integrals

### Fixed tree and local partitions

Choose fixed MST T sorted by real weight with stable tie IDs, root T and heavy-light decompose on full tree. Sweep original edges ascending; process T-edges before non-T chords at same length, since changes at same threshold have zero time duration. At threshold active T edges span exactly G_t components (MST bottleneck property). For each vertex v retain a port for each active incident T edge. Removing v splits its active tree component into branches, one per port. A non-tree edge x-y (deleted if endpoint v) joins two such branches precisely when v strictly internal on its unique T path; for that v it merges the two corresponding ports. Thus connectivity classes in G_t-v correspond exactly to groups of such ports under the union-find closure of all inserted chords; this is true even if a group contains several child directions and parent direction.

For each v maintain local DSU on its incident ports, activated at corresponding tree-edge link. Each group stores one parity bit, equal to parity of combined vertex count on its side after deleting v. Then B_v is sum of group bits. Total port activations 2(n−1); total local unions O(n) because each successful union reduces group count.

### Efficient enumeration of local chord unions

When chord x-y is inserted, decompose T path into O(log n) heavy segments. At endpoints/transitions/LCA handle every internal vertex not wholly in a single heavy straight segment explicitly (O(log n) points): find its two outgoing port directions and DSU-union. In interior of a straight heavy segment, the pair is parent port and heavy-child port. Maintain ordered marks on HLD numbering marking vertices where both those ports are active and still distinct in local DSU. Mark activates at most once (both tree edges become active); mark erased forever once these groups merge, since DSU only coarsens. Enumerate marks in the interior range, union and erase. Check mark after *every* local union, including explicitly handled transition points, because a merge involving a light port may make parent/heavy groups equal. Each enumerated mark charged to one of O(n) deletions. Total explicit chord point work O(m log n), range lookup O(m log² n), successful unions O(n). MST cycle property ensures all ports called at chord insertion already active.

### Link of tree components and parity flips

A T edge p-c (p static parent of c) when activated joins components A containing p and B containing c. Since active graph is a forest of fixed rooted T, c is highest vertex of B, and each component has a highest vertex root(A). If |B| odd, for every v in A except p, exactly the old group pointing towards p receives all B vertices, hence flips parity; p instead creates a new separate port group pointing to B, bit |B| mod2. If |A| odd, every v in B except c flips its group pointing towards c (its parent port group); c creates new parent-port group bit |A| mod2. This shows which abstract operations need support; no other groups change. Apply flips before adding new edge/ports. Sizes kept by ordinary component DSU.

For each vertex distinguish at most two live slots:
- U: group containing its parent port if active;
- H: group containing its heavy-child port if active AND distinct from U.
All other groups are ordinary. U absent at current component root, H can be present independently. Each group represented exactly once. Local DSU representatives maintain membership flags for these two designated ports; when groups coalesce with designated ports, update slot membership carefully (if both become same, use U and H disappears).

To flip group towards p at all v in A except p:
1. Flip every active U slot in component A.
2. Along root(A)-to-p path, for each vertex v strictly before p, true direction is next child on that path. In a straight heavy-segment interior it is heavy child. If H present (distinct from U), undo U flip if U exists and flip H; if H absent the needed group is U and already correct (heavy port guaranteed active here). Implement entire interval using range-conditioned flips; for v=highest vertex with U absent the H correction still works. At light-edge transition v, explicitly inspect child port group; if it differs from U, undo U if active and flip actual group (possibly H or ordinary). There are O(log n) transitions.
3. At p undo U flip if active; p previously should not receive any flip (new group created separately).

For B, flip entire active U if |A| odd; since c has no active U initially, no exception. All other vertices receive exactly required parent-side flip. New groups then activate, and components meld. This requires O(log n) interval operations plus O(log n) explicit point operations per T-link.

### Time integration and efficient meldable representation

For each group with current parity bit p∈{0,1}, represent accumulated integral by J such that total integral since creation up to current time t is J+p t. Initialize new group at t0 with J=−p t0. A parity flip at time t changes state by
  p' = 1−p,
  J' = J+(2p−1)t.
This affine map composes; it preserves integrated value at flip and updates future slope. Finalizing group at t contributes J+p t to its owning vertex accumulator. On union of two groups, finalize both, create xor-parity group at current time. If a distinguished slot changes representation due to port activation, local union or relabel, push pending lazy tags to point first; finalize and reset affected slot(s) at time t if convenient. This neither loses nor double counts integral. Ordinary groups retain own affine state independently; only explicit point operations or local merges ever touch them.

Maintain one balanced ordered BST for each active connected component, keyed by static HLD order of its vertices. Each record has two distinguished slot states plus classification bits U-present and H-present (H always distinct). Lazy affine transformations for each slot and each of the at most four classification categories implement:
- flip all present U in entire component;
- on given HLD interval, if H present, flip H and any U (undo path step).
Classification changes only in explicit point operations, push tags along the path first; fixed-category tags apply exactly to records that currently have that category, and classification does not change under a lazy flip. Standard split/join balanced BST, or augmented AVL with interval recursion, supports whole-component lazy tag O(1), range/point operation O(log n), with constant tags per node/category. No dynamic HLD needed: active T paths are fixed T paths. A heavy interval consists of connected consecutive vertices in fixed HLD order, hence in one active component; searching within its BST retrieves exactly those path vertices.

On component merge, push all lazy tags in the smaller component BST during traversal, then insert each of its concrete records into larger BST, ordinary insertion pushes pending tags before changing subtree, so older updates do not accidentally apply to new records. Union by size gives each record O(log n) migrations, O(n log² n) total. Group states tied to vertex records survive move. Local DSU representatives point to slot or ordinary group records, with flags U/H. Each port activation, local successful union, and O(log n) explicit light-path operation can access/update needed slots in O(log n). There are O(n) group creations/merges and O(n log n + m log n) explicit path-transition operations overall.

### Final readout and time

At t_max, finalize all current groups including distinguished slots (flush lazy BSTs) and add to per-vertex accumulators, yielding ∫B_v. The other integral ∫I_v is simple ordinary component Kruskal merge-tree accumulation: each component lifetime [creation,merge] contributes its length iff odd to all leaves below it; propagate ancestor sums. Start components singleton at t_min, final root lifetime ends t_max. Equal-weight intermediate operations contribute zero duration, and their exact final state per threshold is correct. Combine formula for η.

Sorting O(m log m), HLD O(n), T-links O(n log² n) interval/point updates and BST migration, non-tree chords O(m log² n) lookups/explicit points plus O(n log n) successful local unions. Space O(m+n) excluding standard HLD and balanced BST constant tags (O(n)); mark ordered set O(n). Final result O((m+n)log²(m+n)) deterministic arithmetic/comparison time.

## Application and limit

Adding η_v refinement to parity Δ permits tighter nonuniform intervals and exact certified roots without a new matching call. One can use lower edge lengths b^-_uv=c_uv+p_u+p_v−(Δ−η_u)−(Δ−η_v), upper b^+=a, apply two MST bottleneck trees for safe slack deletions and upper-tree component lower-boundary gaps for robust positive blossoms, as in prior nonuniform filter. This data structure improves verification and safe filtering, not the number of weighted oracle calls required in general.
