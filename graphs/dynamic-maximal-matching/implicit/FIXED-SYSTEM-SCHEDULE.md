# Worst-case dyadic refresh schedule for the explicit fixed-system CKS matcher

December 28, 2026. Conditional only on the disjoint-steal-chain
local repair/interface lemma from the parallel Hexagon route.
This document closes the long base-refresh schedule within one
fixed common P6/P7 support guard. No whole-matching ghost flip
is used for these refreshes. Crossing incompatible support
guards is a separate outer handoff problem.

## 1. Fixed-system setting and local interface used

Let n be the vertex bound of the fixed high backend. Fix a
k-level CKS guard and z (k<=polylog n), q=max(1, floor(n/z)).
We aim at worst-case soft-O(z+q), primarily z≈sqrt(n).
The guard has cared set S and support colors, and preserves
the usual P6/P7 restrictions and cheap B/U/inserted-edge queries.
The underlying graph may change by one physical edge per
real update. The guard/support-color family is fixed over the
refresh phase, apart from physical deletions of its edges
(and the ordinary CKS inserted-edge handling).

Maintain a **logical** base/support matching C, using only
edges legal for the common P6/P7 guard. Maintain an **actual**
explicit maximal matching P via the disjoint steal chains
lemma. In that lemma:
- each chain starts from a logical-C-free A vertex and has
  O(k) vertices/missing logical edges, with increasing hole
  layers; chains are vertex-disjoint; the remaining actual
  edges are intact logical base or neutral edges among holes;
- at most D=|S\V(C)| chains exist;
- real edge updates and local logical edits can dissolve
  affected chains, restore their remaining logical edges,
  remove conflicting neutral edges and repair only newly
  exposed holes, in time soft-O(z+q+D) per O(1) changed
  logical/physical edge, with polylog explicit recourse;
- batch version: change a set of logical edges atomically,
  dissolve each chain intersecting removed logical edges
  or newly covered chain roots only once; do explicit
  matching mate edits and update CKS free-status indexes
  by the NET actual coverage changes before repairing.
  Work includes O(number of changed logical edges + k times
  affected chains) explicit edits; expensive repair calls
  are bounded by the number of net newly exposed endpoints
  and affected chains, not the number of unchanged-cover
  interior vertices. Neutral conflicts at chain ends or
  newly logically covered roots cost the same endpoint/chain
  budget. The result is maximal at the next quiescent boundary.

These are the exact assumptions inherited from Hexagon's independent
chain proof; see the corresponding standalone proof. Importantly,
logical C edges may be missing from actual P temporarily, but
that deficit is represented by bounded disjoint chains, not
permanently accumulated CKS steals. Arbitrary logical support
matching C with few holes is supported. The refresh below
only changes C, not actual P directly.

## 2. Choose a fresh target color and freeze an augmentation plan

Divide real updates into refresh phases of q updates (up to
rounding/constant factors; handle q bounded by constant directly
as discussed later). At start a logical base C0 leaves D0
cared vertices uncovered, with D0=soft-O(q) from the previous
completed phase or supplied initialization.

Choose a support color T0 (a matching) minimizing the number
Q1 of uncovered S vertices. CKS source arXiv:2605.00797v1
Section 5.4 gives the standard counter argument: support
colors have total S-missing incidences at most O(n(k+1))
initially and each physical deletion adds at most two
because colors are edge-disjoint. During the fixed-system
horizon of at most O(n) physical updates, minimum over z
colors is Q1=O(n(k+1)/z)=soft-O(q). Maintain individual
counters in an indexed minimum structure; a deleted color
edge changes only its own counter. The proof below needs
only existence/availability of a color with Q1=soft-O(q).
Take T0's CURRENT physically surviving edges at selection.

Freeze immutable snapshots of C0 and T0 (persistent mate maps
or equivalent, O(1) root-reference creation, polylog update
overhead). The selected target plan remains this snapshot
throughout the phase. A subsequently deleted snapshot edge
is permanently marked dead for this plan, even if the same
physical edge is later reinserted. Do not add newly available
target edges until a future phase. Real insertions are still
processed by the actual matcher, but need not insert logical
support edges. This precise convention prevents stale replay.

Examine alternating components of C0 union T0. Only select
the CKS non-problematic augmentation paths:
- a path has at least one endpoint v in S unmatched by C0
  and matched by T0;
- if its other endpoint is matched by C0 but unmatched by T0,
  it must lie outside S (otherwise the path is problematic
  and is skipped);
- if the other endpoint is also unmatched by C0, flipping the
  path is beneficial or harmless for its cared coverage.
A component containing two qualifying endpoints is selected
only once. Ignore all cycles/common pairs and components with
no qualifying S-hole. There are at most D0 selected paths.

Every initial S hole that is not repaired by this design is
either itself unmatched by T0, or is the S-free endpoint of
a problematic path whose opposite endpoint is a distinct
T0-unmatched S vertex. Charge these injectively: endpoints
of distinct components are distinct. Thus at most Q1 initial
S holes are deliberately left unrepaired. On selected paths,
every S vertex originally covered by C0 will be covered by
T0 at the complete flip (the possible endpoint losing coverage
is outside S). This is the coverage-reset property of the
original CKS augmentation.

For each selected path, list its T0 edges in traversal order.
Partition that list into consecutive blocks of at most L=z
target edges (L>=1). Let p0 be their total count. Since target
edges across selected paths are disjoint,

    p0 <= O(n/L + D0) = soft-O(q).

Store for every target vertex on such a path its path ID and
target-edge index. Each vertex belongs to at most one selected
target edge position. A block is simply a path interval of
these indices; it is not a separately built graph.

## 3. Logical core invariant under arbitrary block order

Processing a block means installing each of its surviving
T0 edges in C and removing all conflicting logical C edges.
Skip dead target edges. No other logical edge is added during
the phase; ordinary physical deletions delete any currently
logical matching edge if incident, while physical insertions
do not change the logical base. In particular a deleted old
C0 edge is not restored upon a later insertion.

Already installed surviving target edges cannot conflict with
another target edge (T0 is a matching), so logical progress
never destroys them. All logical edges used obey the common
support guard. Arbitrary block order and later dyadic splits
are permitted.

At any time, a cared vertex matched in both C0 and T0 can
become logically uncovered only if:
- a snapshot C0 or T0 edge incident to it was physically
  deleted (dirty), or
- it lies on an unprocessed selected target edge whose old
  C0 edge was removed by installing an adjacent target edge.

The second case is a boundary between processed and unprocessed
target-edge positions in an original selected path. If P_b
fully processed blocks/sub-blocks have occurred, there are at
most 2 P_b such boundaries. If skipped dead targets split a
processed interval, charge their endpoints to the physical
deletion count. All snapshot edge deletions charge O(1) dirty
endpoints each. Also count S vertices initially uncovered in
C0 or missed by T0. Thus for any prefix with r physical updates,

    D <= D0 + Q1 + 2 P_b + O(r).                       (1)

Splitting an unprocessed block does not change C or create
a frontier; only processing a sub-block does.

After ALL selected block positions have been visited, every
selected surviving target edge is installed. S holes which
remain are the deliberately unresolved at most Q1 old holes
from Section 2, plus O(r) endpoints charged to snapshot edge
deletions. Thus

    D_end <= Q1 + O(r),                                (2)

independent of D0. Late real updates after finishing the
sweep can still remove at most two logical matched S vertices
per physical deletion, already included in O(r).
This prevents accumulating old deficiencies over successive
refresh phases.

## 4. Block blocker counts with small global incidence

The goal is to process a whole contiguous block cheaply
when it intersects few current steal chains and few damaged
snapshot records. A blocker count is an overestimate; it
need not be exact distinct-chain cardinality.

For each current steal chain, add one unit mark at every
selected target-edge index incident to a vertex of that chain.
Include its logical-free root, missing logical-edge endpoints,
and if useful its terminal neutral mate (at most one extra).
Deduplicate within a chain or allow constant endpoint
overcounting. There are O(k) marks per chain. If a root/chain
vertex has no selected target position, it adds none.
A block containing any chain affected by installing its targets
(i.e. a logical edge removed by them or a root newly covered)
must contain such a marked position.

For each physical deletion of a snapshot C0 or T0 edge,
mark its incident selected target positions (at most two),
only once for this plan. If a physical edge belongs to
both snapshots, the constant doubles harmlessly. These marks
remain even if the graph edge is reinserted: the snapshot
record is dead. Total damage marks O(r).

Define a pending block's blocker count as the sum of marks
over its target positions. Because pending blocks are disjoint
intervals of the snapshot positions and there are <=D chains,
each with O(k) marks, total count over all pending blocks is

    A <= c (k D + r)                                   (3)

for one absolute constant c (allowing k+1 instead of k).
It is crucial this is a global incidence count, not a
worst-case bound per block. A chain may be destroyed and
re-created repeatedly; its marks are removed/inserted online,
so (3) holds for the CURRENT chains at every instant.
No total lifetime chain-dissolution bound is assumed.

A length-one target block has O(1) marks: its only two
vertices each belong to at most one of the vertex-disjoint
chains (and constant terminal-neutral incidences), and each
has only constant incident snapshot C0/T0 edge records which
can be marked dead once. Hence a sufficiently large
polylog threshold always regards a length-one block light.

Implementation:
- per selected path a balanced range-sum tree of point marks;
- per path an ordered interval dictionary of pending blocks;
- per dyadic depth a minimum-priority structure of its blocks
  keyed by their current blocker count.

A point mark edit updates the range tree and the one pending
block, if any, containing that point (find by predecessor
interval). Update that block's priority entry. Range sums
support splitting a block and computing both child counts
in O(polylog n) without scanning its vertices.
When a chain changes, update its O(k) stored marks on
creation/dissolution (at most polylog work per such event).
When a physical snapshot edge is marked dead, do O(1) point
updates. Processed intervals are removed from the dictionary
and their future marks do not affect pending block priorities.

## 5. A light block is an inexpensive atomic batch

For a contiguous block with blocker count b:
- It has at most z target edges, and each target installation
  deletes at most two logical edges. All logical changed
  edge IDs can be found by explicit mate access in O(z
  polylog n). Skip dead targets.
- At most b current chains have vertices touching the changed
  logical edges/root positions; dissolve each such chain once
  by the local batch interface. This uses O(k b) extra edits.
- Logical matched/free statuses change at only O(1+b) vertices.
  In an uninterrupted live contiguous interval, only its
  two outer boundaries can change coverage, since all
  internal vertices had old C0 edges and acquire T0 edges.
  Physically deleted old/target records and skipped gaps
  add O(1) exceptional endpoints per damage mark; earlier
  processed neighboring blocks affect only the outer boundaries.
- Apply all intact logical mate edits atomically, removing
  neutral conflicts at newly logically covered holes and
  restoring affected chain structures. Untouched internal
  originally-covered vertices stay covered. The actual net
  coverage changes before repair are O(1+k b) by the chain
  batch interface (conservatively allow k per affected chain).
  There is no ProcUpdate on every internal vertex just because
  its mate changes: CKS's \hat S, H and inserted-edge
  indexes depend on the matched/free bit, so update them
  only at net bit changes after the atomic batch.
- Repair the O(1+k b) newly exposed/affected holes with the
  existing disjoint-chain rematch procedures, restoring
  actual maximality. Update chain marks as they change.
  Base deficit remains (1) logically, actual support loss
  is bounded by the chain invariant O(kD).

If b<=polylog n and D=soft-O(q), this costs worst-case
soft-O(z+q), with explicit actual matching edge recourse
O(z+polylog n) and only polylog net actual coverage changes.
All intermediate matching states are private; the final
actual matching is maximal before another real update or
scheduled task is exposed.

Even a heavy block can be split cheaply because a split
only changes the interval plan, not the logical/actual
matching or any coverage bit.

## 6. Dyadic heavy-block scheduling

Set dmax=ceil(log_2(max(2,L)))+1. Let the light threshold be

    E = K (k+1) dmax,

for a sufficiently large absolute constant K chosen below.
Initially all p0 blocks are at depth zero. Work in increasing
depth order. For the current depth:
1. If a block of this depth has blocker count <=E, process
   it atomically using Section 5 and remove it.
2. Otherwise all remaining blocks at this depth are heavy.
   Split any one such block into its two consecutive halves
   (lengths differ by at most one), place both at depth+1,
   and remove their parent. A length-one block is always
   light, so every split makes progress.
3. When no block remains at this depth, move to the next
   nonempty depth. Counts are maintained even for next-depth
   blocks, but they are not processed until their depth.

Other blocks at the current level may become light after
a physical update or a preceding processed block's repair;
then rule 1 applies again. We do not assume their heaviness
is permanent. No new block ever arrives at a depth *while
that depth is being processed*, because all splits are sent
strictly to the next depth and earlier depths have finished.

Here is the key self-bounding accounting. Let s be the total
number of splits in any prefix, p the number of processed
blocks, and T=s+p the number of internal scheduling tasks
(ignore O(dmax) empty-depth advances). Each split creates
two children from one pending parent. Thus at every prefix,

    p <= p0+s,  and  T<=p0+2s.                         (4)

Fix a depth where a split ever occurs. At the FIRST all-heavy
moment at that depth, every remaining block has >E marks.
By (3), their number is at most A/E at that moment.
There can be no later additional blocks at this same depth.
Therefore the total number of splits performed at that
depth, regardless of subsequent changes of marks, is <=A/E
at this first all-heavy moment. Some may become light and
be processed; this only reduces splits.

For a phase with at most q real updates, (1) and (3) give,
throughout any prefix of T tasks,

    A <= c' (k+1)(D0+Q1+q+T),

for an absolute c'. There are at most dmax split depths.
Sum the preceding first-all-heavy bounds:

    s <= dmax * c'(k+1)(D0+Q1+q+T)/E
       <= (D0+Q1+q+T)/100

by K>=100c'. Combining with (4) yields

    T <= O(p0 + D0 + Q1 + q) = soft-O(q).              (5)

This inequality applies to every prefix, not merely to a
completed sweep. It therefore guarantees there cannot be
more scheduled tasks: after the explicit worst-case bound
in (5), the pending structure must be empty (otherwise a
new light processing or heavy split task is available).
There is no assumption that one can amortize a large
repair of too-heavy block in a single real update.
Every processing is light, every split cheap.

During the entire schedule, (1) and (5) imply D=soft-O(q).
Thus the local chain repair bound used to obtain (3) and
the light-block work is self-consistent. Equivalently one
can use the prefix inequality up to the first potential
violation of such a large bound; the inequality contradicts
that first violation.

## 7. Worst-case phase preparation and service budget

The plan in Section 2 can be built in O(n polylog n)
from the immutable snapshot: enumerate matching records,
discover alternating components, choose relevant paths,
list T positions and initial blocks. This would be too
expensive synchronously at a phase boundary, so prepare
it by instruction slices while continuing real updates
using the existing logical base/chain interface.

At phase start choose the least-deficient color from the
current counters and freeze C0,T0 in O(polylog n) (root
references plus min selection). During, say, the first
constant fraction of the q real updates, spend a sufficiently
large fixed polylog times z operations each on plan building.
Because q z=Theta(n) except harmless small cases, this
finishes within that fraction. During preparation C merely
loses physically deleted edges; its defect grows O(q).
Record all physical deletions since the snapshot (at most q).
At preparation completion, initialize blocker marks by
enumerating current active chains (O(kD)=soft-O(q)) and
the logged deleted snapshot records (O(q)), and build the
interval/priority structures (soft-O(n) work can be included
in the sliced plan build; the final live mark population
costs only soft-O(q)). The final live mark initialization
fits a single soft-O(z+q) update, or can be separately sliced
with logs if desired.

During the remaining constant fraction of the phase, each
real update runs its ordinary graph/chain maintenance and
then a fixed polylogarithmic number L_service of available
scheduler tasks. The constant and polylog exponent can be
chosen from the explicit upper bounds in (5) and initial
D0,Q1. Their total capacity exceeds the worst entire
T=soft-O(q) bound even with all phase physical deletions.
Consequently every selected block is finished before the
phase boundary. If the plan finishes early, continue ordinary
updates with the finished logical base; do not generate new
target positions midphase.

Each task individually costs worst-case soft-O(z+q), and
L_service only contributes another polylog factor. Each
real update therefore costs worst-case soft-O(z+q), has
explicit edge recourse soft-O(z), and only polylog net
actual matched/free endpoint changes (combine the task
reports, suppress endpoints whose bits revert). Every task
restores actual maximality before another is exposed.

For q bounded by a constant, n=O(z), so scan/build the
O(n polylog) plan on one real update and execute the
O(1)polylog tasks within that allowed bound; alternatively
use a direct scan/rebuild matching at this nonsublinear
parameter extreme. The balanced z≈sqrt(n) regime has
ample integer margins for the fractions used above.

By (2), the completed refresh leaves D=Q1+O(q)=soft-O(q),
so the next phase starts with the same controlled deficit,
not an increasing sum over previous phases. The support
color-miss counters must remain valid over the fixed-system
horizon; CKS's original bound for O(n) real updates is
sufficient as discussed in Section 2.

## 8. Scope

This is a complete conditional fixed-common-guard scheduling
lemma given the disjoint-chain batch repair interface. It
removes the amortized O(n)-length base-augmentation update
without using a ghost-selected actual matching:
all actual edge changes are explicit and low-recourse,
while the expensive rematch work is charged to low blocker
counts, not path length.

The actual logical base may differ from the original P0 or
from the full chosen color on unselected paths/cycles; that
is intentional. The required invariant is near-covering S,
and (2) proves it resets. Temporary actual support holes
from disjoint steal chains are separately bounded by O(kD).

Changing to a new incompatible P6/P7 guard, or introducing
a cared set not previously near-covered by C, is not handled
by this refresh schedule alone. An outer algorithm that can
switch complete instances by pointer may use this fixed-system
backend without demanding explicit inter-instance recourse.
An outer layer requiring explicit smoothing across different
support systems needs an additional handoff proof.
