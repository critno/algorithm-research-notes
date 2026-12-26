# Nested minimum ordered boundaries and optimized slabs

Further supplement to OPTIMAL-RANK-JUMP-RP.md. These are adaptive
structural exact RP bounds, not unrestricted sparse improvements.

## 1. Boundary interpretation of jump-volume LP

For rank x respecting all source/sink terminal copy indices, define
S_q={v:x(v)<=q} for q=0,...,l-1, and directed head boundary
    boundary(S)={v notin S : exists arc u->v with u in S}.
Assume y_v=min(x_v,min incoming x_u), as at the LP optimum.
Each v is in boundary(S_q) exactly when
    y_v <= q < x_v.
Hence sum_v J_v=sum_q |boundary(S_q)|.

For each q define f_q^* as minimum |boundary(S)| over all S
containing BOTH terminal copies at indices <=q and excluding
BOTH copies with indices >q. Other vertices unrestricted.
Every such cut counts all outside heads, including terminal
copies if appropriate. This cut objective f(S) is submodular.
For a fixed head v, its indicator is 1[v notin S and some
predecessor belongs to S]. If v lies outside both S,T, that
indicator is coverage OR and satisfies submodularity. If v
belongs to one but not the other, union indicator0 and
intersection indicator <=that of the set not containing v.
If both contain v all terms0. Summing preserves inequality.

For q<r, if S minimizes f_q and T minimizes f_r, their
intersection is feasible q and union feasible r, because
required included-terminal sets increase and excluded sets
decrease. Submodularity + individual optimality imply
f(S intersect T)=f_q^*, f(S union T)=f_r^*. At fixed q,
minimizers closed under intersection, so unique inclusion-minimal
minimum set exists, call S_q^min. It follows
S_q^min subset S_r^min (their intersection is another q-minimizer,
minimality forces equality to S_q^min).

Therefore all per-q independent optimal cuts admit a nested
family. Turn any such nested family into a valid integer rank:
x(v)=first q whose S_q contains v, or l if none. Terminal
copies of index i enter exactly at i, with sentinels S_-1=empty
and S_l=whole vertex set. Its jump objective equals
sum_q f_q^*. Conversely every rank has each boundary size at
least f_q^*, so minimum jump volume Jsum* equals sum_q f_q^*.

In particular **ANY** optimal ranking recovered from the integer
min-cost flow in OPTIMAL-RANK-JUMP-RP.md must attain all individual
minima simultaneously: each term >=f_q^*, their sum equals
sum f_q^*, so equality termwise. This gives in ONE nearlinear
integer MCF a compact nested family of minimum head-boundary cuts
for all ordered terminal-prefix/suffix splits, plus all sizes
b(q)=f_q^*. Compute sizes by simple interval event sweep over
[y_v,x_v), O(N+l). Thus both optimal jump sum and optimal
maximum ordered head-boundary width b*=max_q b(q) are available.
No need l individual maxflows; compact rank represents cut sets.

For clarity, each min head-boundary cut can also be represented
by an ordinary edge cut in binary-label auxiliary graph: X_v
inside (x_v=0), Y_v inside when some predecessor or itself
inside; capacity1 edge Y_v->X_v, infinite edges X_u->Y_v and
X_v->Y_v. Required fixed X-terminal memberships. This is a
monotone ordered family, but our single MCF derivation avoids
dynamic maxflow implementation assumptions.

## 2. Balanced forward-separator recursion using ranks

At a local detour piece K with terminal interval I=[L,R], split
at midpoint q. Pick as pivots all vertices from the global
head boundary boundary(S_q) present in K. They may be core or
terminal copies. Compute exact pivot-through candidates on K
via forward/reverse SSP and sparse per-index prefix/suffix
minima. Then delete these pivots from K. There is no remaining
arc from S_q intersect K to K minus S_q, since any such arc's
head was a pivot.

Every surviving valid low->high detour would start inside and
end outside, impossible without a pivot. Every low->low
surviving detour stays inside since its start inside and no
outgoing crossing. Every high->high surviving detour stays
outside, since if it entered inside it cannot exit to its
target. Thus recurse only on inside piece with low index
interval and outside piece with high interval. Terminal
copies fixed by ranks, and copies removed as pivots had all
their detours processed. Any irrelevant copies can be discarded
as terminal-only sources/sinks. Exactly captures all possible
forward detours. Depth log(l+1), pieces disjoint per level.
All direct non-P arcs processed separately if desired; no
extra cross-half SSP needed. Source/target pivot handling
valid because one distance list then has only fixed endpoint.

This is §10.3 of integrated note with separators from one
precomputed optimal nested family, avoiding local maxflow.
Per-piece time O~((1+|boundary(S_q) intersect K|)N_K).
As each global boundary size <=b*, total O~(N(1+b*)) plus
the nearlinear integer MCF and potential recovery from rank
optimization. Often much better than uniform slab bound
N sqrt(Jsum*) when all ordered head boundaries small. Actual
local-boundary profile gives sharper sum complexity even if
b* large.

If using local min FORWARD cuts instead, one may choose minimum
CORE/terminal vertex separator between low *sources* and high
*sinks* only (not both endpoint copies assigned sides). This
may be smaller than global head-width bound. Give each terminal
capacity1 if deletable (as pivots); super attachments infinite.
After deleting cut, use R reachable from low surviving sources,
which excludes all high surviving sinks and has no edges to
complement. Same recursive proof. This is exact with nearlinear
integer maxflows at each level; bound by corresponding local
separator profile. Rank-based global family is simpler and
simultaneously certifies sum/max boundary measures.

## 3. Nonuniform slabs optimized in O(l log l)

Given any ranking, choose an arbitrary set Q of cut indices as
grid boundaries. Hub set is union of head boundaries at selected
cuts; count <=sum_{q in Q} b(q). Evaluate every hub as a global
pivot via two SSSPs. A hub-avoiding path cannot cross ANY selected
boundary upwards. Therefore every forward detour avoiding hubs
stays entirely in one induced slab, because endpoints ordered
and any downward exit would need eventual upward crossing.
Process remaining failures within each slab locally.

Let P_j be cumulative graph-size measure for vertices of rank
<=j (include each vertex and its incident degree, so induced
slab vertices+arcs <=P_j-P_i for slab ranks (i,j]).
P_-1=0. Sum increments O(N). A slab's number of internal
failures is at most j-i, so local naïve Dijkstra work bounded
by O~((P_j-P_i)(j-i)). This includes extra constant if actual
count j-i-1; upper bound harmless. For final boundary j=l
define b(l)=0 (no actual hub). Upper bound for any chosen
partition:
    N sum_{q in Q} b(q) + sum_blocks W(i,j)
where W(i,j)=(P_j-P_i)(j-i).
Plus O~(N) preprocessing. Minimize this expression by chain DP:
    D[-1]=0,
    D[j]=N b(j)+min_{-1<=i<j} [D[i]+W(i,j)].
Store minimizing predecessor for final D[l], reconstruct
selected cuts. The actual hub union, often smaller than sum,
is found by checking whether selected q belongs to any v's
[y_v,x_v) using a prefix count over cut indices; process each
hub once. Actual induced slab sizes also often smaller than
measure upper bound.

The row functions are Monge. For i<i', j>i', define
    W(i,j)-W(i',j)
      = (i'-i) P_j + (P_{i'}-P_i) j + i P_i - i' P_{i'}.
Since P_j nondecreasing and i'-i>0, this difference is
nondecreasing in j. Adding constants D[i]-D[i'] preserves.
Hence a later row i' once no worse than earlier row i, stays
no worse for every future j. Maintain lower envelope of inserted
rows with increasing row ids and first column where each is
optimal (tie-break later row). At query j advance past expired
front segment and evaluate its active row. Once D[j] computed,
insert row j, valid only for future columns >=j+1.
Compare it to last candidate on that candidate's future
active segment; if new dominates entire segment pop the last,
repeat. Otherwise binary search first future crossover where
new <=last using monotone difference, append at that threshold
if it exists, else discard new. The old last row would be
optimal among previous rows beyond its start, so this hull
update exactly represents lower envelope. Each row inserted,
popped or discarded once; each comparison search O(log l)
on bounded integer column indices. Total O(l log l) arithmetic
operations, O(l) space. Handle l=0 trivially.
This is simply an online Monge row-minimum optimization, not
a new generic Monge-DP theorem.

Using optimal rank from unit/integer MCF gives optimized slab
upper bound among *all index partitions for that rank*, no
metric weight spread assumption. Uniform slabs are special
case, so bound no worse than O~(N(1+sqrt(Jsum*))) (up to
constant/small O(N) terms) from prior appendix. In cases where
many cuts costly only in a few rank ranges, nonuniform
partition can be substantially cheaper. Also choose min with
balanced forward separator recursion, attachment inversion,
SCC-local pivot and direct naive baseline. No worst-case
uniform subquadratic statement.

