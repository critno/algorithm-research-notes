# Replacement paths with few positive reduced heads

Independent adaptive supplement to ADAPTIVE-RP-INTEGRATED.md.
Arbitrary real nonnegative original weights, supplied shortest P.
After reweighting by d_s, all arc weights nonnegative and P arcs
zero. Split P into source/sink terminal copies as before (remove
exact P edge records). Let H be the detour graph of N=O(n+m) size.
Let h be the number of DISTINCT HEAD vertices of strictly positive
reduced arcs in H. Reverse formulation uses number of positive
TAILS instead, so take min of the two bounds.

Exact deterministic comparison/arithmetic time
    O~((h+1)N + h^3).
No magnitude dependence. h<=number of non-tight original arcs
<=m-n+1 on the trimmed reachable original graph (a shortest path
tree has n-1 tight arcs). Thus near-arborescent graphs can be
handled by the excess-edge parameter even when strongly connected
and with large attachment-inversion area. This is not a generic
sparse subquadratic bound: h may be Theta(n).

## 1. Zero path labels and zero-only detours

Let H0 consist of zero reduced-weight arcs. Condense SCCs of H0.
For every H vertex v compute
    alpha(v)=min index i such that S_i reaches v by zero path,
    beta(v)=max index j such that v reaches T_j by zero path,
with infinities for empty sets. Initialize source/sink terminals
by zero-length paths and propagate min/max labels on zero
condensation DAG. O(N) work. If a zero-only detour crossing
failure q exists, some sink T_j with j>q has alpha(T_j)<=q.
Conversely any such pair gives zero excess replacement.
Offer 0 on each nonempty [alpha(T_j),j). Direct positive arcs
between path terminals are handled naturally below, no need
to remove them separately. Exact P edge records remain excluded.

## 2. Macro graph for positive arcs

Let F be the h distinct positive heads. A nonzero detour splits
at its positive arcs into zero paths between them. Its first
positive arc e=(u,v), v in F, is preceded by a zero path from
an allowed S_i, iff alpha(u)<=q. Its last positive head z has
a zero exit to an allowed T_j iff q<beta(z).

For every x,y in F define virtual directed arc weight
    M_xy = min { cost(e) : e=(u,y) positive, x reaches u in H0 }.
An empty set gives infinity; include self arcs if desired.
Witness is the corresponding zero path from x to u then
positive arc; H's terminal copies ensure no internal P
vertices. Compute all M by one zero reachability traversal
from each x followed by scanning positive arcs, O(hN);
condensation DAG propagation equivalent. Keep witness IDs if
needed. Macro arc weights positive. Let D_xy be macro shortest
path distance (zero on diagonal). Floyd-Warshall or h Dijkstra
runs on dense macro, O(h^3); sparse macro adjacency may be
faster. Recover path witnesses on demand; no need output all
expanded original paths.

For each positive head y define first-entry step function
    in_y(q)= min {cost(e): e=(u,y) positive, alpha(u)<=q}.
Sort records by alpha, group equal indices and maintain prefix
min; ignore unreachable alpha. A total of O(m) records across
all heads. Nonincreasing as q increases.
For each y define exit function
    out_y(q)=min_{z in F, beta(z)>q} D_yz.
Sort positive heads by beta once, and for each y take suffix
minimum of its corresponding D_yz. Nondecreasing step function,
<=h changes; all out functions O(h^2+h log h) work.

**Exact formula.** Minimum excess of any detour crossing q
that uses at least one positive arc is
    min_{y in F} [in_y(q)+out_y(q)].
For direction <=, take an actual cheapest first-entry arc and
zero path from S_i with alpha(u)<=q, chosen macro shortest
path from its head y to z, and zero exit to sink T_j with
beta(z)>q. Lifting all macro arcs gives a valid detour walk;
simplify nonnegative cycles if repeated. Thus offered value
is achievable and cannot underestimate. For >=, take an
optimal positive detour, split at each positive arc, choose
first head y,last z. First cost at least in_y, subsequent
cost at least D_yz>=out_y(q); all zero segments cost zero.
So its value at least a formula candidate.

For each y merge the breakpoints of in_y and out_y, obtaining
O(#entry records for y+h) piecewise-constant intervals, offer
their sums to global range min. Total offers O(m+h^2),
range-chmin O~(m+h^2+l). Combine zero-only offers from §1 and
add original shortest D. Infinity if no candidate.

## 3. Word masks: optional speedup

Plain comparison model O(hN) macro build already suffices
for the displayed theorem. In hybrid real arithmetic + ordinary
word-RAM Boolean mask model, block the h head vertices into
groups of at most w=Theta(log N) bits. For each group propagate
from heads on zero condensation DAG, OR masks of reachable
head origins at every vertex u. Time O(N*ceil(h/w)), memory
can process one block at a time; zero SCCs give exact masks.

For each positive-head target y, list positive arcs e=(u,y) with
real key cost(e), mask of source heads reaching u. Need minimum
key per bit. The masked-minima primitive has simple deterministic
O(number records * log(w+1) + w) time using comparison sorting
within blocks of 2w items. In a sorted block sweep in ascending
key, assign each not-yet-assigned bit to first item whose mask
contains it, using word AND/NOT. Keep only winners with their
assigned disjoint masks (<=w records). Compression preserves
min per color across unions. Recompress all outputs in blocks
of 2w repeatedly, total list sizes decrease geometrically
when longer than 2w (worst remainder output <=min(w,r)),
so sorting work O(original records log(w+1)); explicit output
w bits or only occurring bits by standard bit enumeration.
For shorter lists use actual length, no preallocated universe.

This is the real-key comparison adaptation of prior
WORD-RAM-SMALL-WEIGHT-LINEAR.md §9 (block proof for word keys).
§15.1 of that note also gives a Las Vegas O(N+h²) real-key
masked-minima construction for h=O(log N) via sampled thresholds
and chunk tables, but deterministic log(w) overhead is simpler
and enough. Do not claim constant-time sorting of arbitrary
real keys. Using all head blocks gives macro build
    O~(N*ceil(h/w)+h²)
up to log(w) comparison factors, then usual macro APSP h³.
Integer w-sized keys may use stronger small-set sorting from
the previous work, subject to that proof's precise model.
No word bitpacking is required for the main comparison theorem.

## 4. Boundaries and relationship to other adaptive results

All constructions maintain original reduced costs exactly;
zero tests exact. Negative original weights with feasible
potential use same proof, adding its acquisition cost.
Few positive heads is a DIFFERENT parameter from attachment
ambiguity and rank-jump volume. It is often useful if most
edges tight (e.g. shortest-path network with few toll/jump
arcs), but can be large on generic weights. Off-path SCC
localization and separator choices remain compatible: can
apply to local subgraph with suitable sentinel exact arrival/
exit labels. Sentinels may be represented by added weighted
arcs, so count their positive endpoints in that local h;
do not silently preserve sparsity of positives across arbitrary
summarization.

The macro compression is analogous to independent zero-cover/
scarce-positive-head arborescence techniques, but RP objective
reduces to time-indexed entry/exit envelopes instead of
arborescence duals. No claim of prior-art novelty before deeper
screen, and no unrestricted RP improvement.

