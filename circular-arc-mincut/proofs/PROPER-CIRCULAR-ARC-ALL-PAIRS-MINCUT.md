# All-pairs edge connectivity of proper circular-arc graphs

Private stronger supplement, December 26 2026. Uses the proper circular model, lifted endpoint orders, oriented edges, gap loads and dynamic update structure in PROPER-CIRCULAR-ARC-GLOBAL-MINCUT.md. All graph edge capacities are unit.

## Theorem

For distinct vertices s,t of a supplied proper circular-arc graph, if any pair has BOTH clockwise orientations then the graph has universal vertices and

    lambda(s,t)=min(d(s),d(t)).

Otherwise let P(s,t) denote the set of circular gaps along the clockwise ordered route from s to t (gap after s through gap immediately before t); P(t,s) its complementary gap route. Define gmin(s,t)=min_{g in P(s,t)} c(g), with c the oriented gap load. Then

    lambda(s,t)=min(d(s),d(t),gmin(s,t)+gmin(t,s)).

Each term in the right expression gives an exact separating-cut descriptor when it attains the minimum: if a terminal degree ties, use its singleton; if the two-gap sum is strictly smaller than both degrees, use the circular segment bounded by the attained gaps containing s (or t on other side).

With the dynamic model of the companion note, deterministic O(log^2(N+2)) worst-case vertex insertion/deletion and O(log^2(N+2)) arbitrary pair value/cut descriptor query, O(1) cached global mincut, O(N) space. Valid for any proper circular arcs of positive length < circumference, not just unit. Closed vs common half-open convention, identical arcs with lifted tie IDs, as in the companion proof. No claim for arbitrary weighted capacities nor general nonproper circular arcs.

## 1. Universal vertex case

If graph has a universal vertex w, every s-t partition has cut capacity at least one of d(s),d(t): take the terminal v on the side opposite w. Each same-side neighbor u of v is adjacent to w, and mapping it to crossing edge uw, along with all original crossing edges incident to v, gives d(v) distinct crossing edges. Thus lambda(s,t)>=min degrees, upper bound via singleton. (If v has no same-side neighbor, original crossing edges already suffice.)

As proved in PROPER-CIRCULAR-ARC-GLOBAL-MINCUT.md, a double-oriented pair covers the circle and properness implies both vertices universal. Hence the easy formula applies whenever maintained double-pair count is positive. Some no-double graphs might also have universal vertices, but the formula below remains valid there.

## 2. No-double case: upper bound

Each undirected edge has a UNIQUE oriented clockwise order segment between its endpoints, determined by later start lying in the earlier arc's clockwise sweep. It obeys cyclic umbrella: i->j implies every intermediate vertex connects in clockwise orientation to both endpoints; the whole span is a clique.

For any two gaps g,h in the two respective routes P(s,t),P(t,s), the circular segments they delimit separate s,t. Actual cut capacity equals c(g)+c(h)-2|C_g intersection C_h|, at most their load sum. Singleton cuts likewise yield upper bound by degrees. Thus lambda(s,t)<=the theorem RHS.

For disconnected s,t, one missing oriented-consecutive gap lies on each of the two clockwise routes; otherwise that route's consecutive edges form a path linking s,t. Cyclic umbrella means no oriented edge spans such a gap, so each route minimum is zero and formula holds. More generally if s,t connected but other components exist, the proof below still works with a minimum cut whose two portions of THEIR connected component are induced connected, or apply it to that component's contiguous circular order: across other components lie no edges, and each route gains zero gaps only where it leaves the component. To avoid any issue, we explicitly handle components at the end of §4. First assume G connected.

Take any minimum s-t cut (S,T), s in S,t in T. If its capacity L>=min(d(s),d(t)), upper bound forces equality and we're done. Otherwise suppose L<both terminal degrees. We establish that there is a contiguous circular-segment minimum of this same value; then prove its two gap loads add exactly.

## 3. Move to an auxiliary directed cut whose optimum is monotone

### Two forbidden same-color seam crossings of the original optimum

Let the s-seam be the circular gap immediately BEFORE s, and the t-seam immediately BEFORE t. These are rank gaps, even if consecutive equal start coordinates occur; the orientation is by lifted rank order, not by arbitrary geometric crossing of a tie.

No oriented edge with both endpoints in T may span the s-seam. Indeed such an arc would pass through s and its entire contiguous S run: its T endpoints must lie outside the run. Let l,r be the T vertices immediately bracketing that S run in circle order. Cyclic umbrella gives oriented edge l->r spanning the run. Every S neighbor u of s is adjacent to at least one of l,r: within the run both; outside the run, the unique oriented edge arc between s,u exits/enters through one of those boundaries, hence u adjacent to that boundary by umbrella. Assign each same-side neighbor u the distinct crossing edge ul or ur, plus keep every original crossing edge incident s. Thus L>=d(s), contradiction. No need to assume the whole S/T induced sets connected for this injection. The symmetric argument shows no S--S oriented edge can span the t-seam.

Consequently an edge arc spanning BOTH seams must cross the original optimum (if both endpoints T forbidden s, both S forbidden t).

### Split the circle into two halves

Cut the order at s-seam and t-seam. Half A consists of ranks from s clockwise to predecessor of t; half B consists of ranks from t clockwise to predecessor of s. For the auxiliary problem order A clockwise (from s toward t), and order B in REVERSE clockwise order (also from s toward t, ending at t). Terminal s is first vertex of A; terminal t last vertex of reversed B. A half could have just one vertex.

Build a directed cut objective on these two linearly ordered halves, with s pinned S, t pinned T. Every original edge is assigned exactly one of four kinds according to its UNIQUE oriented edge arc:

1. **No seam traversed.** Its endpoints lie in the same half. Orient the retained edge from earlier to later in that half's chosen s-to-t order (so reverse its clockwise orientation in B). Its contribution is one iff it points from S into T. In any coloring this is at most actual undirected crossing indicator, and for a monotone coloring with S prefix in each half it is equal to the indicator.

2. **Only s-seam traversed.** Its endpoints lie in different halves. Replace contribution by two source-spokes, that is a unary cost of 1 for each endpoint assigned T (s-side complement). For the original optimum the contribution equals actual edge cut indicator because a T--T edge spanning s-seam is forbidden. For arbitrary colorings this unary sum overestimates or equals actual edge crossing cost (T--T gives 2 vs 0). Any endpoint equal to s simply has pinned zero unary cost.

3. **Only t-seam traversed.** Replace contribution by unary cost 1 for each endpoint assigned S. Exact for original optimum because S--S across t-seam forbidden; otherwise upper bounds actual cost. Terminal t contributes pinned zero.

4. **Both seams traversed.** Charge a constant 1 independent of coloring. Exact for original optimum (necessarily cross) and upper bounds actual crossing in any coloring.

Write a(v) for source-spoke multiplicity of v and b(v) for sink-spoke multiplicity, so local unary cost is a(v) if v in T and b(v) if v in S. The auxiliary objective is the sum of outgoing directed intra-half cuts, these unary weights, and fixed constant. Its minimum is <=L because the original optimum has exactly/at most its true cost in these terms.

### Monotone structure of unary counts and intra-half arcs

Within either half in its chosen direction from s toward t, source-spoke a(v) is NONINCREASING and sink-spoke b(v) NONDECREASING.

For half A, any s-only seam edge to a vertex j is oriented clockwise from a B vertex u into A through s-seam. For any preceding i of j within A, cyclic umbrella gives u->i, still s-seam-only (shorter order segment). Thus each counted s-only neighbor of j also counted for i. Conversely t-only seam edge from i into B traverses every later j within A, so j's sink-neighbor set contains i's.

For reversed half B, the same statements hold with roles of incoming/outgoing swapped: an s-only edge from later-in-reversed B vertex j into A spans each earlier-in-reversed B vertex i, hence also i->A; a t-only edge from A into earlier-in-reversed B vertex i spans every later-in-reversed B j. No extra seam is introduced when shortening these edge arcs. So the same monotonicity holds for both halves.

The intra-half edges oriented forward in chosen order satisfy usual umbrella monotonicity: if an earlier vertex is joined to a later, every intermediate pair inherits the appropriate edges, and they remain no-seam edges since their order segment is a subsegment. For B use the reversed no-seam order, which preserves the undirected umbrella before directing forward.

### Exchange proof of monotone auxiliary cut

Choose a minimum auxiliary coloring with smallest total |S|. If in one half an adjacent inversion i in T,j in S exists, neither is a pinned terminal: s first in A, t last in B, and the other terminal absent from the corresponding half. Let A_i,A_j count earlier S vertices with retained directed arcs to i/j; B_i,B_j later T vertices receiving arcs from i/j. (i->j itself has tail T and head S, enters none of these counts.) By umbrella A_j<=A_i, B_i<=B_j.

Moving i alone from T to S changes aux cost by
    B_i - A_i - a(i) + b(i).
Moving j alone from S to T changes it by
    A_j - B_j + a(j) - b(j).
Their sum is <=0 by all four monotonicities. Both moves are feasible in auxiliary problem, so minimum optimality forces each change >=0, hence both zero. Moving j alone then lowers |S| with no cost increase, contradiction. Thus each half is monotone S-prefix then T-suffix, allowing an empty prefix in B or all prefix in A. The two S prefixes unite into one circular segment around seam s, and the complementary T segment around seam t. Terminals separated.

At this monotone aux optimum, each intra-half directed term equals its true undirected edge crossing, and unary/constant terms overestimate or equal theirs. Hence its ORIGINAL graph cut has capacity <=aux optimum<=L. By L minimal, this is a true s-t minimum cut, contiguous in the circular order, as required. We did not constrain alternative aux colorings to obey the forbidden same-color seam restrictions; those restrictions were used ONLY to ensure original optimum cost upper-bounded the new auxiliary minimum. Unary/constant overestimates make the final monotone solution valid without those restrictions.

## 4. Its two boundary loads sum exactly

Let g,h be boundaries of this contiguous s-t cut of value L<d(s),d(t). If some oriented edge arc spans both gaps, then its endpoints lie on one side, and the entire opposite contiguous segment V lies inside its clockwise order span. Every vertex in V is adjacent to both opposite endpoints by umbrella. In particular the terminal v in V can map every same-side neighbor u to a crossing edge with one fixed opposite endpoint, plus all its original crossing edges at v. Images distinct, giving L>=deg(v), contradiction. Thus C_g,C_h disjoint. The cut capacity is exactly c(g)+c(h). Its boundaries necessarily lie one on each of P(s,t),P(t,s), so theorem RHS<=L. Together with immediate upper bound this proves formula.

### Disconnected graphs

If G disconnected, each connected component is a contiguous circular-order segment, because no edge can span a missing oriented gap and there are at least two such gaps separating components. If s,t same component, restrict to its vertices as a linearly ordered arc segment. All edges in that connected component orient along that line (the complementary circular side contains a missing gap which no edge spans), so it is a proper interval umbrella graph in that line order. Degrees unchanged. One route between s,t in the original circle is the internal line route; the other crosses at least one zero-load missing gap. Therefore circular formula reduces to the proper interval all-pair formula from ALL-PAIRS-EDGE-CONNECTIVITY.md. If s,t different components each route has zero gap as noted earlier. If double pair exists graph connected by universal vertices. This handles all cases.

## 5. Dynamic pair queries

Maintain global double-pair count, degree sequence, and oriented circular gap load points via the full seam/tie-safe insertion/deletion update algorithm of PROPER-CIRCULAR-ARC-GLOBAL-MINCUT.md, using the O(N)-space implicit affine lower hull. Double count positive: pair value is lesser terminal degree, obtained via usual rank point queries in O(log N).

Otherwise get terminal ranks and their degrees. If s<t in chosen seam order, P(s,t) consists of gap ranks s,s+1,...,t-1; P(t,s) consists of t,...,N and 1,...,s-1. Compute each route's minimum c and attaining gap via O(log N) canonical subtrees, each implicit-hull min descent O(log N). Constant number of rank ranges ⇒ O(log² N) total. If s>t exchange their labels for value, then interpret returned segment with requested orientation. Choose singleton terminal if its degree attains value; else return the two attaining boundary gaps, with the segment containing s as the S side. By theorem this descriptor has exactly returned capacity.

All updates remain exactly O(log² N) and linear storage as in companion proof; arbitrary pair queries require no additional persistent structures. Global cached query can continue using min degree / two smallest distinct gaps formula or universal case, also within update budget.

The no-double formula was sanity-tested on random unit circular-arc families through n=9 for all pairs with no mismatches, and variable-length proper circular representations through n=11 for the global theorem. The derivation above is independent of these finite checks.

Scope: supplied proper circular model, unweighted unit capacities. The proof is a characterization, not a claimed novelty result before dedicated literature comparison. Existing proper interval all-pair theorem is recovered by choosing a zero-load seam outside a linear interval model.
