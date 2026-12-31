# Two logarithmic improvements for deterministic fully dynamic longest common substring

## Main theorem

Maintain two strings S,T over ordered one-word integer keys under arbitrary single-character insertion, deletion, and substitution in either string. Query their exact longest common **contiguous** substring length in O(1), with an attaining pair of positions in polylogarithmic time. On the fixed-capacity word RAM model of our previous deterministic main proof, let N bound total length, L=Theta(log(2N)), and k=O(1+log* N) be the number of iterated Cole–Vishkin color reductions used per parse layer. Then the previous construction improves to

  \(O(k^2 L^5)\) deterministic amortized time per edit,
  \(O((n+1)\operatorname{polylog}N)\) space and initialization time,

where n is current total length (within the same phase convention as the previous main proof). This improves the previous O(k L^7) deterministic result by two full logarithmic powers (with one extra log-star factor), and the published Las Vegas amortized O(log^7 n) bound of CGP [Theorem 4.1, arXiv:2006.02408v2](https://arxiv.org/html/2006.02408v2) in the polynomial-capacity case. If employing an independently established exact historical substring comparison backend with O(L^3) or faster LCE, the same construction gives O(k L^5); the main theorem deliberately uses the already proved O(k L^3) historical LCE from the prior construction, so claims O(k^2 L^5), not that conditional refinement. This is not a worst-case update theorem.

This is a proof delta against our existing [deterministic dynamic LCS main proof](MAIN-PROOF.md) (referred to below as Old Main), which already includes the deterministic parser, exact historical comparisons, common anchor lemma including periodic shifts, local refresh and phase rebuilding, as well as CGP's bicolored-point backend. The changes here are (1) replace the description-count bound on anchor width by the geometric footprint bound below; (2) replace CGP's heavy-subtree rebuild updates in the weighted tree-pair backend by a single-edge hysteretic switch with sparse path-membership updates. No other Old Main ingredient is assumed faster than originally proved.

Primary prior check: CGP revised 8 April 2026, Lemmas 4.4, 4.5, 4.9, 4.10 and the wrap-up after Lemma 4.10 show O(log^2 n) context changes, O(log^5 n) weighted-tree update dominated by re-registering every label in rebuilt subtrees, and O(log^7 n) total amortized. The point structure itself is deterministic O(log^2 n) amortized. We use that same point structure, and change the number of re-registrations. General internal LCS of two arbitrary interval queries is not solved here; its conditional Strong SetDisjointness tradeoff is a different model. Targeted check of CGP and our previous proof identifies the precise two removed factors; no claim is made that all other recent research has been exhaustively excluded.

## 1. Anchor width depends on physical footprint, not whole descriptor size

Recall the Old Main parser. At each stage j, A_j is a sequence of physical nodes (terminals for j=0). Compress maximal equal-label runs to B_j run nodes. Then split B_j by locally consistent deterministic markers into A_{j+1} blocks, each containing at least two and at most a constant number of B_j nodes. Color reduction depth k gives an interior marker context of O(k) adjacent B_j nodes; after reduction the palette size is fixed. A stretch without an available interior marker has O(k) B_j nodes, including endpoint neighborhoods.

For a common substring X of either text, Old Main computes an occurrence-independent description by peeling exceptional fringe groups at each level:

* the active core consists of whole consecutive A_j nodes;
* if uniformly one A_j label, stop;
* otherwise peel first and last maximal runs of the core (possibly clipped portions of larger B_j runs), one group per side;
* the middle consists of whole B_j nodes;
* if fewer than two fully internal usable markers, stop and explicitly record these O(k) middle B_j nodes;
* otherwise peel O(k) B_j nodes from each end of the middle to its first and last usable marker, leaving a core of whole consecutive A_{j+1} blocks, and continue.

Old Main bounded each accumulated fringe by the number O(kL) of groups emitted so far. A group has a physical container but their total groups can grossly overestimate how many higher-layer nodes the fringe intersects.

**Physical fringe lemma.** At every reached stage j, the entire accumulated left fringe of X (the contiguous interval from the start of X to the current left A_j core boundary) intersects O(k) physical A_j nodes; similarly the right fringe. This is a bound on actual physical nodes at stage j, uniform in j, not on number of descriptor groups or fringe characters.

Proof. Initially both fringes are empty. Let F_j be the number of A_j nodes intersecting the old left fringe. When raising to stage j+1, every old fringe A_j node belongs to exactly one B_j run parent, so old fringe intersects at most F_j B_j nodes. The newly peeled first core run, regardless of potentially enormous number of A_j children, is part of a single B_j run parent. The newly peeled short B_j border before the first usable marker has O(k) nodes. Thus the enlarged left fringe intersects at most F_j+1+Ck consecutive B_j nodes for an absolute constant C. The union is contiguous (overlap can reduce counts). Each A_{j+1} block has at least two B_j children, and at most two of the blocks intersecting a contiguous interval can be clipped boundary blocks. Thus the number F_{j+1} obeys

  F_{j+1} <= (F_j+1+Ck)/2 + 2.

(The fraction plus 2 is conservative and includes a partial initial A_j/B_j node and the endpoint at the new marker.) Hence induction gives F_j <= C' k for an absolute C'. The symmetric argument holds for right fringe. Raising is done only when actual A_{j+1} complete blocks exist, so no terminating singleton-layer exception is needed. The old fringe intervals may start/end inside a large higher-level run, but the reasoning counts intersected parents, not their multiplicities. Endpoints are half-open and only positive overlaps are counted. QED.

Consequently the width Q of anchor contexts (both type A and type B in Old Main) may be set to C''k with a sufficiently large fixed constant, independent of height L. Check both cases of the anchor lemma:

- Final core is nonuniform. Its peeled first and last A_j runs each lie in one B_j parent (these parents distinct), plus O(k) explicitly recorded whole B_j nodes in between. Earlier accumulated fringes each meet O(k) A_j nodes by the lemma, hence O(k) B_j nodes. The common split immediately after the first final run is still an actual B_j boundary in both texts. Both sides of X are covered by Q B_j nodes around the split for Q=O(k), without counting lower-level groups individually.
- Final core is uniform Y^e inside a maximal physical run. Both earlier fringes meet O(k) A_j nodes. The Old Main periodic argument uses only this footprint bound: if left fringe is not a suffix of val(Y)^Q, fewer than Q full Y copies precede the core in its run, else the fringe would lie entirely in those copies and be such a suffix. Choose the common split at beginning of the core. If left fringe is compatible, choose end-of-core split; as long as more than Q copies remain to the right, right fringe fits in those copies with one spare copy, and shifted left fringe equals suffix of its old occurrence followed by one Y. Shifting the whole occurrence by one Y length preserves X. Same canonical description gives same relative split; repeating until near the run end yields a selected rightmost-Q cut. Old Main's anchor context includes the whole own run plus Q outside A_j neighbors on both sides, enough since the physical fringe count is O(k). This proof applies separately to the two occurrences and preserves a common split. No explicit enumeration or actual shifting of copies is needed by the maintained algorithm.

Thus all anchor correctness statements remain valid with Q=Theta(k). Uniform k fixed across parser versions is important for the common split test (as in Old Main); it is not a per-occurrence width derived from current string height.

## 2. Sharper context refresh

Old Main Section 4 already gives O(k+Q) refreshed context records per layer, not O(Q^2), using the actual changed central B_j run range from the O(k)-node A_j replacement plus at most two large clipped boundary runs:

- type B: O(k+Q) cuts in/near the actual modified B_j range;
- type A: central runs except the at most two huge clipped boundary runs have total O(k) A_j child count; each exceptional run uses only O(Q) anchors. Outside that exact B_j range, refresh only runs intersecting the Q neighboring A_j-node bands on either side, not Q B_j runs. Complete runs inside a band have total <=Q A_j children, and the at most one outer clipped run per side has O(Q) anchors, regardless of its full exponent.

Nothing in that proof requires Q>=kL; only Q>=a suitable multiple of k and the anchor footprint correctness. With new Q=Theta(k), actual regenerated/withdrawn context pairs per character edit are O(k L), since H=O(L). Initial anchors are O((n+1)k) and historical root/ghost retention remains near-linear across a phase. Endpoints and witnesses are computed via the same local balanced sequences and immutable roots.

If retaining the old CGP weighted-tree update O(L^5), this already yields O(k L^6) amortized LCS time since exact comparison overhead O(k L^4) per insertion is <=O(L^5). The next independent improvement removes another logarithm.

## 3. A faster deterministic weighted-bicolored-tree backend

We use the point structure of CGP Section 4.4, Lemma 4.10, unchanged: on a multiset of weighted-coordinate red/blue points it maintains the maximum min(x,x')+min(y,y') and a witness in O(log^2 M) amortized time per point insertion/deletion (M bounds the polynomially many leaves/points). In particular it is comparison based and real string-depth integers retain their true values for score calculations. Multiplicities or same-coordinate ties are handled by CGP's perturbation-for-comparisons and active witness IDs.

We need two rooted weighted compacted tries with corresponding leaf IDs and colors. Each physical leaf is inserted at most once per phase (a unique virtual terminal gives distinct leaf IDs). On deleting an active pair the physical leaves remain **ghosts** until phase rebuild, as in Old Main/CGP Lemma 4.7. Only real-depth values of LCA between distinct leaf IDs matter and do not include the virtual terminal. The trie structural operations are edge subdivision with fixed old depths, attachment of a new leaf, active-label activation/deactivation. All physical leaves, active or ghost, count towards subtree size. We prove that the answer maintenance given these structural operations costs O(log^4 M) amortized per label update, not the O(log^5 M) of CGP's full subtree re-registration. This is a separate backend result and does not presuppose the improved anchor lemma.

### 3.1 Hysteretic heavy paths

At each internal node v choose one real heavy child h; all other children are light. At initialization choose a largest subtree child. Thereafter keep the current heavy child unless some light child b has subtree leaf size >2s(v)/3. Then switch heavy edge locally from v->a (old heavy) to v->b (new heavy). Here s(v) is the number of physical leaves below v, ignoring active status. There is at most one violating child, and after the switch all other children have size <s(v)/3. At steady states every light edge reduces subtree leaf size by a factor <=2/3, so every root-to-leaf path crosses O(log M) light edges.

Stable branch identities: a real child branch at a fixed node is treated as the same branch if its entering edge is subdivided by a new internal node, even though the child endpoint pointer changes. Existing branch subtree and old leaves persist. New branch creation begins with its new leaf. This matters for the charging intervals below. There are no physical deletions before phase rebuild.

For trie edge subdivision p->b by v with an old subtree b and new leaf child z of v, make b the heavy child of v and z light (b has >=1 existing leaf). If p's old edge to b was heavy, the edge to v remains heavy; otherwise it remains light. Old existing leaf membership path IDs are preserved: the incoming heavy path has merely received a new internal vertex v; if the branch at p was light, its existing path extends upwards to include v under the same path ID. All old leaf attachment string-depths stay unchanged because no old branching depth changes. At a new leaf attachment to an explicit internal node keep its current heavy edge and add new light leaf, except an initially childless root/new node chooses its first child heavy. No old leaf membership changes at such attachment. The initial subdivision/attachment may create a light fraction violation only on the ancestors of that inserted leaf where its branch was light. A heavy-child insertion increases both its and the parent's size, making every other child ratio smaller; nonancestors have no changed size.

Thus inspect only the light edges on the inserted leaf's path (computed after physical insertion but before any heavy switches for this insertion). Perform any required light-to-heavy switch at these parent nodes; one switch at a node fixes that node and other nodes' subtree sizes/heavy choices are unchanged. This precomputed list suffices, regardless of switch processing order. Even during this batch of switches, all light edge fractions are <=5/6: before switches an old light child ratio after one additional leaf is <=(2s/3+1)/(s+1)<=5/6 for old s>=1, and newly created light edges have ratio <=1/2. Switches only restore tighter ratios. Consequently intermediate path enumeration is also O(log M).

### 3.2 Exact switch charge

Consider a switch at v, at size s=s(v), to previously light branch b. Let s0 be the size at the last time v chose its heavy child (initialization, creation, or previous switch). At that time every other branch had size <=s0/2: true for a largest-child initial choice, for new v with old subtree heavy, and after a switch all other branches are <s0/3. If b was created later its earlier size is zero. Stable branch identity makes edge subdivisions immaterial to this accounting. Immediately before the switch b has size >2s/3, while s0<=s. Therefore the number q of physical leaves inserted inside branch b since the last choice is

  q > 2s/3 - s0/2 >= s/6.

All these q insertions used b while it was a light branch at v. Charge O(s) affected-leaf work at this switch to those events. At one node v, the time intervals between successive heavy choices are disjoint, so each insertion into a light branch can be charged at v at most once. At insertion time the leaf traverses O(log M) light edges (including one possibly new light edge from subdivision), so over I physical leaf insertions the sum of all charged leaf masses is O(I log M). This is a precise global accounting, not multiplication by the number of all ancestors of a leaf. Inactive ghost deletions do not change physical sizes, so cannot trigger a switch, preserving the monotone proof. Reinitialization is handled separately by the usual phases.

### 3.3 Navigation and efficient topology

Maintain a rooted ordered Euler bracket sequence of the compacted tree: opening/closing positions of each node have stable handles; the subtree is their interval. Insert a leaf or subdivide an existing edge by splicing O(1) brackets (inserting the new parent's opening before, closing after the old child's interval as needed). Weight each physical leaf with one. A balanced order-statistic sequence gives subtree leaf count by interval sum in O(log M) time without updating all ancestor counters. The order of siblings here is arbitrary; trie lex ordering can still be in its separate key dictionary. A compact trie has O(s) vertices inside a subtree with s leaves, so enumerating actual leaves in a selected subtree via its bracket interval takes O(s) or conservatively O(s log M) time. Unique virtual terminals ensure no unary internal stretches requiring a separate count argument.

Represent each heavy path by a mutable balanced sequence of its physical tree nodes ordered by increasing string depth, with stable node handles into the balanced sequence and parent pointers in that structure. This supports finding a node's path head/ID and splitting/joining paths in O(log M) time. Its head's entering light edge goes to the ordinary trie parent of that head; hence enumerating ancestor heavy paths from a leaf uses O(log M) head jumps with O(log M) cost each, and yields each attachment node (defined below). Stable path ID is associated with the balanced sequence root object and can be reassigned in O(1) after a split/join; no loop relabels all moved elements with a new path pointer. Parent pointers in the path rope are updated by the ordinary local balanced-tree operations. Compact edge subdivision inserts a node at a known position on a path rope. Maintain ordinary trie parent pointers and explicit string depths, which never shift for old vertices. Inserting an internal depth d can still locate its edge by searching at most O(log M) heavy-path heads and then a predecessor by depth on the containing path, with O(log^2 M) conservative time. This is the same needed navigation role as the Old Main Section 5.1 depth search; its trie lex predecessor/successor comparison procedure is unchanged.

Inspect the O(log M) light ancestors on a new leaf path using this navigation and Euler subtree-size queries. Thus trigger detection itself costs O(log^2 M), not a scan of all ancestors. All operations on the topology are within the final bound, including the O(log M) path-rope splits/joins per local switch.

### 3.4 Leaf registration invariant and sparse repair

For each physical leaf u in one trie, define its membership list to consist of all ancestor heavy path IDs p (including its own path) and the string depth a_p(u) of the deepest vertex of p ancestral to u. Equivalently this is the attachment node whose light subtree contains u, or u itself if u is on the path. The list has O(log M) entries and is computed by the jumps in Section 3.3. A registered active label with corresponding leaves u in trie 1 and v in trie 2 contributes one point of its color and label ID to the dynamic point structure for each pair of these memberships:
  structure (p,q): point (a_p(u),a_q(v)).
Inactive ghost labels contribute none.

For any two opposite-colored label IDs, their leaves' LCA depths in each tree equal the maximum over common ancestor heavy paths of the minimum of the two corresponding attachment depths. Indeed the earlier attachment on a shared path is a common ancestor, so each min is <= actual LCA depth; taking the path containing the actual LCA attains equality. The two dimensions' maximizing paths can be chosen independently, and both labels appear in the resulting paired point structure. Therefore the maximum of all point-structure bichromatic scores is exactly the desired sum of two LCA string depths (LCP lengths for distinct trie keys). A heap over nonempty path pair maxima yields the optimum and both witness IDs. This invariant is the CGP reduction, independent of the particular heavy-path maintenance.

Now examine the **single switch** v:a->b. Old heavy path H contains v and its continuation into a. Split immediately below v: retain the old path ID H for the prefix, create a new path ID A for the suffix beginning at a. The old path B beginning at previously light child b is concatenated to the H prefix, retaining H and retiring B. All other heavy paths retain their identity, internal vertex sequence and order.

For a leaf below a:
- membership in H remains but its attachment becomes v;
- membership in new A is added with its former attachment in the old H continuation;
- every other membership and attachment unchanged.

For a leaf below b:
- old membership B removed;
- attachment in H moves from v to its old attachment on B;
- all other membership entries unchanged.

A leaf outside these two subtrees has entirely unchanged memberships and attachments, even if it belongs to H (its attachment lies at v or earlier). Descendant light paths below a or b retain their path IDs and depths; only their jump-to-parent path may now be reached via a different H/A link, which the ordinary trie parent and rope handles identify. Thus there are at most **two changed entries** in the membership list per affected leaf, not O(log M). This remains true for leaves on the moved paths themselves.

Implement a switch by enumerating the old a,b leaf subtrees via Euler ranges. For each active affected label record old switched-tree membership list and opposite-tree list before the topology change. Execute the path splits/concat. Recompute switched-tree list and compare by path ID and attachment depth (O(log^2 M) navigation plus polylog list comparison). For each removed or altered old entry, delete its Cartesian products with the unchanged opposite-tree list from the corresponding point structures; for each new or altered entry, insert its products. Because <=2 entries changed and opposite list has O(log M) entries, there are O(log M) actual point edits per affected leaf. The cost is O(log^3 M) amortized per leaf (CGP point edit O(log^2 M), plus O(log M) search of point-structure dictionary/heap and witness management), not O(log^4 M). Ghost enumeration overhead is charged to the same subtree leaf mass. If switches happen in the other trie later, process them separately with the then-current opposite memberships, so every operation preserves exactly the desired point invariant and no stale pair registrations survive. Transient intermediate statuses need not answer queries; final active labels are consistent.

Path-pair structures with retired path IDs can be deleted when empty (no new points ever use retired IDs); their metadata is at most the number of actual created registrations, near-linear polylog under our amortized physical insertion bound. Point multiplicity/witness IDs are kept even where coordinates duplicate, as in CGP. Each point edit raises/lower heap key of at most one path pair.

### 3.5 Total backend complexity

Inserting/deleting one active label's ordinary O(log^2 M) point registrations costs O(log^4 M) amortized; for its two new physical leaves, first insert them inactive, handle all structural switches, then activate the label after both leaves exist. Deactivation does not physically delete either leaf. The sum of switched leaf mass over I physical leaf insertions is O(I log M) by Section 3.2. Each processed leaf costs O(log^3 M) amortized in point structures, totaling O(I log^4 M) over all switches. Other topology/search work is lower order. Hence the CGP weighted-bicolored-tree update backend admits O(log^4 M) deterministic amortized time, plus whatever exact string-key search time is needed to specify its local trie insertion. Its active storage remains O(M log^{O(1)} M) for memberships, point structures and heap; inactive physical leaves/old metadata are likewise within the phase's near-linear polylog physical record bound. There is no claim of O(log^4 M) worst-case point update because the switch can still move a large subtree and the CGP point structure is amortized.

## 4. Combining both improvements with the established parser

In one phase there are only N^{O(1)} physical trie leaves including ghosts, so log M=O(L). Old Main's exact historical lex comparisons use O(k L^3) LCP/LCS and O(L) comparisons per new key, plus O(L^2) insertion-locus navigation; thus O(k L^4) per pair. We have not changed this bound. The improved weighted-tree backend is O(L^4) per pair, and with k>=1 exact comparisons dominate or tie. The phase's O(k L) refreshed context pairs per text edit therefore cost

  O(k L) * O(k L^4) = O(k^2 L^5)

amortized time. Actual parser updates, immutable root/band endpoint access and witness-rank updates of Old Main are smaller polylog terms. Exact length and realizing starts follow from its anchor maximum formula. All use its deterministic phase model; no random labels or fingerprints are introduced.

Initialization builds the parser and O((n+1)k) anchor pairs, initializes the weighted-tree data structure by insertion; time O((n+1)k^2 L^4) plus lower-order parser overhead. Rebuild once per Theta(n+1) edits as in Old Main, charging its O(k^2 L^4) work per edit, within the stated bound; this also releases historical roots, dead trie leaves and path records. Storage remains near-linear polylog because there are O(nk) live anchors, O(k L) registrations initiated per edit (before backend point multiplicity), and only Theta(n+1) edits per phase. The fixed capacity allows word-size and comparison-tree bounds to remain O(log N). If a separate exact historical LCE backend is available to reduce comparison cost to O(L^3), then O(L^4) tree update dominates and O(k L^5) follows; we do not use that extra assumption in the main O(k^2 L^5) theorem.

## 5. Verification and scope

Two independent finite tests accompany this proof.

- check_anchors_constant_footprint.py builds explicit deterministic parse trees with four color-reduction rounds, checks actual physical fringe recurrence at every raise, identical descriptor/tag of embedded common substrings in different contexts, and physical anchor validity and periodic shifts using *one fixed width Q=108* independent of height. This tests the new footprint claim rather than setting Q to the descriptor length.
- check_hysteretic_heavy_paths.py simulates physical leaf insertions into arbitrary compact-tree nodes and edge subdivisions, stable parent branch identity, local hysteretic switches and light-insertion charge. For every switch it explicitly compares all old/new leaf membership maps, checking at most the two stated path IDs change in each affected subtree and no others change. It also compares min-attachment-depth maxima to true LCA depths. This is a structural oracle test, not a performance implementation of Euler/path ropes or CGP's range tree.

Actual results:
- 3,610 common-substring pairs, 21,912 total stages, 14,692 actual raises, maximum physical fringe 7 nodes; 4,400 B anchor checks, 2,820 type-A anchor checks, 10,279 actual periodic shifts, all PASS (Q=108, four reduction rounds).
- 7,770 physical leaf insertions, 2,515 edge subdivisions, 17,583 observed light visits, 153 local switches, 1,129 switched leaf mass, 2,258 membership changes, 77,700 LCA/min-coordinate checks, all PASS; charge bound checked at every switch.
These tests validate the new mathematical lemmas, not wall-clock complexity of the unchanged full dynamic LCS system.
