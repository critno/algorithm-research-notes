# From fixed-red even-dimensional orthant coverage to fully-online dynamic red coverage

## Scope

The companion manuscript EVEN-SKYLINE.md proves a phase lemma (its Lemma 2): for fixed positions of at most g red records with online arbitrary weight updates, and at most B online insertions/deletions of uniformly downward blue orthants starting empty, in dimension d=2k≥4, coverage can be maintained in total Õ(g+h+B^k) time over h red weight changes, with Õ(g+B^k) space, and polylog time per red-weight change. Its key constructions (dyadic coordinates and projected bucket weights, grouped signed vertices by witness time, local Euler-tour trees) require a fixed red coordinate universe during a phase. This is enough for skyline, but by itself **does not** allow arbitrary new red coordinates.

Here is a direct extension to fully-online arbitrary red insertions/deletions/weight changes, and arbitrary same-orientation (e.g. downward) blue orthants, with m live reds and n live blues:

    Preprocessing and space: Õ(n+m).
    Blue edit (amortized): Õ(m^{1−1/k}+polylog(n+m)).
    Red edit (amortized): polylog(n+m).
    Covered-weight query: O(1).

The result is deterministic and inherits exact arbitrary-real coordinate model. It depends on the phase lemma in EVEN-SKYLINE.md being correct; no independent re-verification of all geometric claims is asserted here. For odd dimensions we already have the earlier direct bound; for d=2 the companion manuscript does not state this lemma (its g≤B≤K argument needs k≥2).

## 1. Keep a persistent range tree of the complete blue set

Maintain a persistent dynamic d-dimensional orthogonal range tree over *all* live blue vertices, with distinct record identities to handle duplicates and closed coordinate queries. Red point x queries its upper dominators using the canonical upper-orthant decomposition. Use deterministic weight-balanced search-tree rebuilding and path-copying of primary/associated range structures, so each global blue edit has polylog amortized work/allocation; fixed-dimensional range-tree query and membership decomposition use polylog many canonical nodes. Retain the current root and the few frozen roots described below. Reclamation by reference counts costs at most total node allocations, including initial preprocessing.

Every red group may take a snapshot of this tree as its OLD blue set at a new group phase. Freezing its root takes O(1). It is not required to scan n blue vertices. A group's old-blue snapshot is deletion-only relative to its group phase; all blue vertices inserted afterward belong to its recent set A. The same global blue insertion/deletion can thus be OLD in some red groups and RECENT in others.

For each fixed red group phase, initialize the old-blue witness list using its frozen tree: canonical query blocks for a red record x, reverse registrations, and the number of still-positive blocks. For a frozen node v, the initial count is directly stored in the snapshot. Maintain a sparse map of the number of old-blue deletions touching v. On deleting an old record, traverse its membership nodes in the frozen range tree, increment the corresponding sparse overlay; whenever a block becomes empty, scan its registrations once. Initial setup costs Õ(g), because it involves only g fixed red record queries, **not** n blue enumeration. Sparse overlay space is polylog times the maximum recent phase deletion count. Red deletions/weight updates act on the same group records, so no coordinate-rank rebuild required.

Let U be the fixed red group records with old-blue coverage count zero, active weight equal to their live red weights; all other records have active weight zero. Each record's old-blue cover status changes at most once during that phase (old blockers only delete). Its active weight can undergo arbitrary external red edits. Feed these active weights into the phase structure for the group's recent orthants A. If C_group is its total recent-covered active red weight, group's overall covered weight is

    weight(all live group records) − weight(active U) + C_group.

Thus each group can maintain one cached scalar, all groups' scalars sum to the total covered red weight.

## 2. Each group uses its OWN blue block length

A red group contains g historical insertion records (some may be deleted with weight zero). All positions are fixed for the lifetime of the group. Give this group its own blue phase length

    B_g = ceil(g^{1/k}).

After every B_g global blue edits while the group survives, restart the group's old-blue snapshot and rebuild its Õ(g) witness/weight structures from the current live weights. Recent A begins empty. During each phase canonical old-blue witness events induce at most g activations (and external red edits can induce additional weight updates, each polylog). The phase lemma uses Õ(g+B_g^k)=Õ(g) geometry/initial-phase work, plus this many polylog weight changes. Therefore over t arbitrary blue edits during a group's lifespan, total work is

    Õ(g + t g^{1−1/k})

apart from external red-edit polylog cost and the shared global blue tree update. The first term covers a partial last phase as well. Peak space per group Õ(g), since B_g^k=O(g). A group can be discarded midphase; its state has this size and its disposal work is covered by its Õ(g) initial/group-rebuild charge. No future red or blue operation needs to be known.

The independence of B_g is crucial. Starting a small red group and feeding it a full global recent-blue set of size B=m^{1/k} could cost B^k≈m, ruining polylog red insertion. Starting it fresh with ALL then-current blue objects frozen as old permits initialization in Õ(g) even for a new singleton.

## 3. Binary age groups of red insertion records

Use standard logarithmic insertion groups on the red side. Inserting a fresh red record makes a size-one group. Merge two equal-size adjacent age groups repeatedly as in a binary counter, constructing the final new group of size g from its red records (including dead records with weight zero, or deleting dead records at an outer epoch rebuild). Every new group starts with fresh old-blue snapshot of the current global blue tree and an empty recent A. Group creation and disposal are Õ(g), not depending on n or current largest recent set elsewhere.

For red deletion and weight modification, find the record's group via dictionary; update its raw weight. If it is currently old-blue-uncovered, also update its corresponding phase-structure active weight and group U scalar; otherwise leave active weight zero until its possible future activation, then use the latest raw weight. A deleted record becomes weight zero and never activates with nonzero weight. Reinsertion is a fresh record with a fresh identity. Store pointers to live raw-weight records. Old canonical reverse registrations of dead records can remain during the group's own blue phase because g is historical capacity, not live count.

As in the standard logarithmic method, every insertion record participates in O(log m) group merges until the red epoch is reset, so the total Õ(g) creation, initialization and partial-phase disposal terms over all groups sum to Õ(number of red insertions polylog m), plus initial construction. No group merge requires scanning n blue records.

To keep historical red count proportional to current-scale m, reset the red epoch after Θ(m) fresh insertions or a constant-factor red population capacity change (standard hysteresis). At epoch restart discard old groups and build the power-of-two decomposition of all live red records afresh, with zero recent A and frozen current blue roots. Cost Õ(m); charge to Θ(m) red edits that prompted the reset. If m is very small use constant-size direct per-red coverage counts. At every time the number of groups is O(log(m+2)), each has historical size g, and ∑g=O(m) up to a constant factor using the active capacity epoch. Red updates other than insertion/merge/epoch rebuilding only affect one group and polylog global bookkeeping.

## 4. Time, memory, and aggregate

Each global blue edit updates the global persistent tree once, then applies its event to every current red group, depending on whether the blue record is old or recent in that group's phase. Each group's total work is bounded as above. Geometric sizes or simply concavity imply
    sum_groups g^{1−1/k} = Õ(m^{1−1/k}).
Thus the total sustained blue cost is Õ(m^{1−1/k}) plus global tree polylog. All extra per-group initialization and terminal partial-block costs Õ(g) are charged to red group creation, initial preprocessing, or preceding complete blue phases. External red updates are polylog amortized. The global scalar sum of group cached coverage contributions is changed by replacing the affected group contributions at every operation. During red merges subtract disappearing groups' contributions and add the new correctly initialized group's contribution. Query is O(1).

Memory for group-local coverage structures and old-blue registers is Õ(sum g)=Õ(m). Frozen range-tree snapshots for O(log m) current groups may refer to different phases. A group's snapshot is at most B_g edits old, or currently from its creation; so the number of blue vertices in that snapshot is O(n+B_g)=O(n+m). Even bounding each snapshot separately gives Õ(n+m) overall space with the logarithmic number of snapshots. Sparse old-blue deletion overlays add Õ(sum B_g)=Õ(m). Reclamation work is charged to the once-only allocations of initial/global-tree and local geometry records. No copying of the whole global blue tree at a group phase is performed.

## 5. Precisely what transfers, and what does not

The extension applies to a uniform orthant orientation (all downward, or one fixed reflected orientation). It is a dynamic **discrete** coverage theorem with arbitrary red positions, not a volume theorem.

Arbitrary boxes can be mapped to downward orthants by lifting red point x to (x,-x) and a box [l,u] to (u,-l); the dimension becomes 2d. For d-dimensional arbitrary boxes this leads to blue exponent 1−1/d, which matches the old generic asymptotic exponent rather than improving it.

Our separate comparable-box discrete Klee construction clips each box to O(1) immutable coarse product cells. Those clipped boxes are mixed-prefix/suffix orthants, with orientation varying per blocker. The UInt grid/Fenwick proof DYNAMIC-DISCRETE-KLEE-CONGRUENT-BOXES-ALL-D.md was specifically generalized to mix orientations and remains valid with exponent (d−1)/(d+1). The stronger even-dimensional proof **cannot simply be substituted** into those local cells.

Concrete obstacle: its Appendix A.4 states that the signed-vertex induced graph for a witness q, when nonempty, roots at q itself, and a local parent move stays in that graph until all axes are owned by q. For down orthants any point strictly dominating q covers the entire orthant of q, so indeed no such signed-vertex witnesses survive when q is hidden. With mixed orientations, a blocker can cover q's corner while leaving part of its other faces exposed; for example inside a large 2D square the lower-left orthant ending at (1,1) intersects an upper-right orthant beginning at (1/2,1/2), which covers the first corner but not its bottom/left parts. Sign families cannot be reflected independently and their counts added, since their union overlaps. Different exposed portions of q's incident graph can become disconnected. Hence the localized-root traversal, edge-crossing forest bound, and disappearance/rebirth discovery need fresh proofs. One could preserve the tie-time property using upper endpoints (z,+τ) and lower endpoints (z,−τ), but that alone does not establish the needed graph topology or decomposition. No improved comparable-cube exponent from Ultra is claimed here until this geometric gap is repaired.
