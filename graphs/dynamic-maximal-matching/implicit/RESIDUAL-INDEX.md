# Oriented residual matcher with batched degree-state reclassification

December 28, 2026. Independent local data-structure lemma for the
density-sensitive dynamic maximal matching construction. This is
the low/residual maintenance interface, not the complete outer
exponent theorem.

## 1. Required abstract interface

Let G=(V,E) be a dynamic undirected graph (parallel edges can
be distinguished by ID; no matching loops). At every quiescent
boundary, let H denote the high-backend graph and R the residual
graph, with

    E(G) = E(H) union E(R).

The high backend maintains a maximal matching P in H. The
local matcher maintains a matching M_L in R using only vertices
uncovered by P. Thus their union is a matching.

There is a low-eligible vertex set L (the states Cold/Rise/Fall
in the target construction) such that:
- every v in L has original degree O(t) for one fixed threshold t;
- every residual edge has at least one endpoint in L;
- a single status reclassification at v changes the residual
  inclusion and/or chosen direction only of its own incident
  edges, with degree O(t) at that transition;
- changes from the high backend are delivered as **net** vertices
  whose P coverage bit differs at the two quiescent boundaries.
  P's internal edge rematches, including implicit whole paths,
  need not be exposed if the matched/free bit remains the same.

An ordinary original edge insertion/deletion may also change R.
A transaction may batch many such events. Internal high-backend
changes during the batch are invisible to this local matcher.
The outer algorithm must supply final P coverage and final R
classification before the local maximality restoration. The
lemma does not prove any high-backend recourse bound or guarantee
that H union R covers G; these are outer invariants.

The conclusion: with O(n+m) additional space and initialization
O(n+m), maintain M_L maximal in the subgraph of R induced by
vertices uncovered by P. Each local transaction with h net P
coverage-bit changes, b status-switch vertices, a ordinary edge
edits and c explicit residual edge-record changes is processed
in worst-case

    O(t (h+b+a) + c)

elementary list/array operations. If edge-ID lookup or dedup
uses deterministic comparison dictionaries, multiply harmlessly
by O(log(n+m+2)). In the stated transition model
c=O(t b+a), so O(t(h+b+a) polylog n) suffices. Importantly, a
single switch costing O(t) incident classifications does not
trigger O(t) separate O(t)-cost matching searches.

## 2. Orient residual edges and index only free tails

Orient each residual edge so its tail lies in L, choosing a fixed
tie-break when both endpoints qualify. This orientation is
bookkeeping, not a directed edge of the matching problem.
Each vertex has at most O(t) outgoing residual edges: only
low-eligible vertices may have any. A hot/high point can have
arbitrarily many incoming residual edges.

For every vertex store:
- pcov[v]: whether P covers v;
- lm[v]: its M_L mate and edge ID, or empty;
- free[v]: whether neither matching covers v;
- Out[v]: list of residual outgoing edges;
- InFree[v]: list of incoming residual edges whose *tail*
  has free bit true.

The last list does not depend on v's own free bit. Each oriented
residual edge record stores its tail/head and intrusive link
pointers for its Out entry and, if present, its InFree entry.
Insertion, deletion, or reversal of one record changes O(1)
list entries. If a vertex's actual free bit changes, iterate
only Out[v] and insert/remove each record in the corresponding
head's InFree list. The cost is O(t), even when v itself has
extremely many incoming residual neighbors: their index entries
depend on those tails, not on v.

To find a free residual neighbor of an actually free vertex v:
1. If InFree[v] is nonempty, use its first edge, whose tail is
   indeed actually free by the exact index invariant.
2. Otherwise scan Out[v] and check free[head].

This tests every possible incoming/outgoing neighbor and costs
O(t). For a high vertex with no outgoing edges it is constant
time. For a low vertex it is bounded by the low-tail outdegree,
not by any other vertex's degree.

Adding an M_L edge between two actually free vertices sets their
lm records and changes both free bits to false; update their
Out index contributions. It creates no new exposed vertex.

## 3. Atomic structural batch, without intermediate matching queries

Do not repair maximality separately after each changed residual
edge during a degree-state migration. Treat the complete
reclassification and supplied high-endpoint changes as one
transaction.

Maintain the stored free bits from the previous quiescent state
until the structural edits below are finished. They are allowed
to be stale during the private batch; they always agree with
the interpretation of the current list indexes as old-free
tail membership, and no free-neighbor query is performed until
they have been corrected.

Step A: apply the final residual edge-record changes.

- Remove old Out and InFree entries for R edges that disappear
  or reverse, insert final entries (or reverse). The free-tail
  test uses the still-stored old free bit, so the lists after
  this step represent final orientation with old-free tails.
- If a deleted residual edge belongs to M_L, delete its lm
  records and record its endpoints as touched. Do not yet update
  their stored free bits. Reorienting a retained residual edge
  does not affect its matching membership.
- Record as repair seeds every reclassified vertex and, for
  each ordinary new residual edge, at least one of its endpoints
  (both is fine, only a constant factor). Every newly added
  residual edge arising from a state switch is incident to a
  reclassified vertex, so there is no need to seed both
  endpoints of each of O(t) changed edge records.

For batching multiple switches, compute the final state flags first
and reclassify each edge record according to those flags; duplicate
encounters from two switching endpoints may be skipped or applied
idempotently. Matched-edge deletions are likewise idempotent.
All final tails meet the degree cap.

Step B: apply the supplied final high matching coverage-bit changes.

For each vertex whose pcov changes, update its bit and mark it
touched. If P newly covers a vertex with a remaining M_L mate,
delete that M_L edge (both lm records) and mark its endpoints
touched. If both endpoints newly covered, delete only once.
No vertex can carry a P edge and an M_L edge in the resulting
partial state.

Step C: correct free-tail indexes once per actual free-bit change.

The touched list includes all changed pcov vertices and endpoints
of deleted M_L edges. For each touched vertex compute its actual
new freedom from the now-final pcov and lm values. Compare with
the stored old free bit; if different, update that bit and all
its final Out list's InFree contributions. If it newly became
free, append it as a repair seed. The resulting indexes are now
exact for final R orientation and final partial matching.

It is essential that per-record reclassification in Step A uses
the old stored free bit (even when an M_L edge was privately
deleted), and that the Out update in Step C uses the final
orientation. This avoids stale index entries or scanning an
unbounded obsolete orientation.

## 4. Greedy repair of only seeds

Process repair seeds in any order, deduplicating if convenient.
If a seed is still actually free, query a free residual neighbor
as in Section 2, and add their M_L edge if one exists.
If a seed is no longer free, skip it. Every insertion only
changes two free bits to false and updates their Out contributions.
No new exposure or recursive rematch is caused by these insertions.

Correctness:
At the previous quiescent boundary no residual edge joined two
actually free vertices, by maximality of the old local matcher.

Consider a final residual edge uv that has two free endpoints
just before Step 4. If it was an old residual edge, at least one
endpoint was not free at the old boundary (otherwise previous
maximality failed). That endpoint is newly actually free after
Steps A--C and is a seed. If it is a new residual edge, at least
one endpoint is a seed by the explicit insertion/state-switch
seeding rule.

During Step 4, free vertices only become covered; no additional
vertex becomes free. Consequently when the relevant seed is
processed, either it is already covered, is matched by searching
a free neighbor, or has no free residual neighbor. In all cases
that uv cannot remain uncovered at the final boundary.
Therefore M_L is maximal among P-uncovered vertices of R.

Finally, if an original graph edge uv had both endpoints free in
P union M_L, then both are uncovered by P. If the edge lies in H,
maximality of P contradicts this; if it lies in R, restored
local maximality contradicts it. Since H union R covers E(G),
the final combined matching is maximal on all of G. Edges
may belong to both H and R without invalidating this argument.

## 5. Worst-case work and net reporting

Step A handles c edge-record changes in O(c) list work, without
one matching search per record. The only deleted M_L edge caused
by a reclassified vertex is possibly its one current matched
edge. Across b state switches and a ordinary edge deletions,
there are at most O(b+a) such deleted matched edges, even if
the changed residual edge count is O(t b+a). This follows just
from M_L being a matching and all switched records being
incident to switched vertices.

Step B can delete at most h additional M_L edges, one per
newly P-covered vertex. Thus there are O(h+b+a) touched vertices
and actually changed free bits in Step C. Each update costs
O(t). The repair seed count is O(h+b+a): touched newly free
vertices, b switch vertices, and O(a) ordinary edge insertion
seeds. Every seed triggers at most one O(t) search and one
M_L insertion with two O(t) index updates. Total
O(c+t(h+b+a)) worst-case. All lists/records and vertex arrays
occupy O(n+m) space.

If an outer interface wants net actual P union M_L cover/free
changes, use a small dictionary keyed by touched and repair-matched
endpoints: remember each endpoint's first old full-free status,
its final status after all edits, and report only net changes.
The number of these endpoints is O(h+b+a). This does not require
reporting all internal P matching edge changes; only net P
coverage bits were needed.

Initialization: orient every residual edge, set P coverage bits,
initialize lm empty, greedily build M_L by a single residual
edge scan accepting both-free endpoints, then construct Out and
InFree lists using final freedom. O(n+m). The threshold t and
degree cap must be consistent with outer status transitions.
If a global threshold reset reclassifies many vertices, its work
is charged to their actual number/degree; no free global rebuild
is claimed.

## 6. What this does and does not establish

This closes the precise residual orientation/in-neighbor index
and atomic reclassification interface. A hot vertex with a huge
number of residual low neighbors can become P-free or P-covered
without scanning that incoming neighborhood. A migration involving
O(t) edge records has O(t) index work plus only a constant
number of local matching repairs beyond the supplied net high
changes, avoiding the potential t^2 blowup.

The complete outer density-sensitive bound additionally requires
valid high-backend instances, enough net P endpoint recourse
control, bounded degree during transitions, and correct timing of
H/R coverage. Those assumptions are not established by this lemma;
it can be used whenever the outer construction supplies them.
