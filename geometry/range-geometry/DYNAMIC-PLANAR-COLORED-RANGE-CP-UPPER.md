# Exact dynamic planar bichromatic range CP at the OMv operation frontier

## Theorem (space-intensive)

Let N bound the number of live points, arbitrary real plane, two fixed colors, query axis-aligned rectangle Q. For any integer 1≤b≤N, exact bichromatic closest-pair queries admit an online fully dynamic data structure with:
- O~(N/b) amortized polylog-factor time for each insertion/deletion;
- O~(b+1) worst-case query;
- O~(N²/b+N) space and initial construction/preprocessing.
Use ordinary dynamic planar Euclidean nearest neighbor and BCP black boxes with polylog amortized updates, polylog worst NN query, O(1) BCP answer, nearlinear space/build. Chan, *Dynamic Geometric Data Structures via Shallow Cuttings*, SoCG 2019, https://doi.org/10.4230/LIPIcs.SoCG.2019.24, Corollary 10 and Theorem 11, give O(n log n) build, O(log² n) amortized insertion, O(log⁴ n) amortized deletion, O(log² n) nearest-neighbor query and BCP global heap minimum; their cutting construction is deterministic (Lemma 8), and O(n log n) explicit space suffices here. Our independently researched deterministic worst-case planar point NN/BCP backend could substitute, but the wrapper remains amortized due primary range-tree rebuilds and large threshold transitions. All exactness is independent of randomized time when using a Las Vegas backend.

With b≈√N, both operation exponents 1/2 (up to polylogs), matching the conditional OMv exponent sum barrier proved in the separate lower-bound note, which allows polynomial preprocess. Space O~(N^{3/2}); no nearlinear-space claim. The static variant can store only pair minima, achieving O~(N+(N/b)²) space, O~(N²/b+N) preprocessing, O~(b+1) queries. At b=√N static space nearlinear but build O~(N^{3/2}). Improving colored exact time/space remains interesting.

## 1. Canonical subsets and heavy pair summaries

Maintain independent dynamic weight-balanced binary coordinate trees T_x,T_y, leaves point IDs sorted by (coordinate,ID). For each pair of nodes u,v with nonempty intersection S_uv=X_u∩Y_v (the points under both nodes), store explicit live point membership dictionary, and a dynamic planar nearest-neighbor data structure for each color subset. Ordinary point updates touch O(log²N) such intersections. Total membership O(N log²N). Node-pair lookup by balanced maps; each node has list of its nonempty intersections for disposal during rebuilds. This is the same independent x/y range-tree product used in the uncolored grid proof.

Call an intersection large if its size passes a threshold with hysteresis: promote when reaching ≥2b, demote when falling ≤b. Therefore any existing large intersection has size>b (except initialization during an edit), any small one size<2b. If b=1 this includes most nontrivial nodes; constants immaterial. Keep list H of all large intersections, count O~(N/b) by total membership.

For every ordered pair (A,B)∈H×H (including A=B), maintain an ordinary exact whole-set planar BCP data structure on red points of A and blue points of B. Overlap of A/B is harmless: the two colors are disjoint, and query will only use fully included subsets. Store its current pair or infinity. Number of ordered pairs O~((N/b)²).

The total input size summed over all these BCP structures is at most
    |H| Σ_{A∈H}|A| + |H| Σ_{B∈H}|B| = O~(N²/b).
Thus space includes actual copies held by pair backends, not just output records. Construction by generating all intersections and inserting their points into local dynamic structures costs O~(N); all large pair BCP instances cost O~(N²/b) using nearlinear preprocessing or sequential inserts from empty, including both colors. No assumption of sharing dynamic state between independent pair backends.

## 2. Query

Obtain O(log N)-size canonical disjoint covers C_x,C_y for Q's respective coordinate ranges, with full tie groups included according to query boundary. Their nonempty intersections are O(log²N) disjoint canonical subsets, covering precisely Q∩S. Partition these into large and small.

For every ordered pair of selected large subsets (A,B), query their stored BCP answer (red of A, blue of B). This covers all pairs with both endpoints in large selected subsets, including same subset. Number of tests O(log⁴N).

For every small selected subset, enumerate all its points (≤2b), at most O(b log² N) points total. For each p, find its closest opposite-color point in the entire Q by querying the opposite-color nearest-neighbor data structure in each selected canonical subset, keeping the best. All returned points lie in Q. This covers every valid pair with a small endpoint exactly: if actual optimal pair has one such endpoint p, its best opposite-color Q-neighbor no farther than optimal and thus also optimal. Return minimal among all candidates, or none if no mixed-color pair. Time O~(b+1) worst-case using per NN polylog worst-case query. Ties arbitrary; coincident opposite-color points return exact 0 when present, same-color duplicates allowed. Queries need no dynamic rebuilding.

## 3. Incremental updates

On point change, update coordinate trees and current intersection memberships. Absent primary tree rebuilding, O(log²N) intersections change. For each such A currently large, forward point edit to all ordered-pair BCP structures where A is the relevant red side or blue side; at most 2|H| structures, only one role for actual color. If A=B, resulting identical BCP update issued once. Also update corresponding local NN. This costs O~(N/b) amortized per ordinary point operation. Multiple changed intersections may induce both red and blue sides of pair structures only if distinct points/roles; changes are performed after a complete operation, not observed mid-update. If same actual point belongs to both A and B, its color only belongs one side.

A membership set A crossing promotion threshold initializes all pairs with it; if |A|≈2b, the summed input sizes of new pair structures at current H are O(|H| b + Σ_{B∈H}|B|)=O~(N). On demotion discard all pairs incident to A, same time upper bound for freeing stored structures. Membership changes require ≥b edits between promotion and demotion (and between demotion and promotion). Thus O~(N) transition work charged over Ω(b) edits induces O~(N/b) amortized per local membership edit, with O(log²N) local membership edits per point operation. Existing large A whose size grows well beyond b never triggers repeated creations except paired changes as usual. If A becomes small/empty, pair records removed. Handle initial classifications and large set existence for newly recreated nodes under next section rebuild accounting rather than hysteresis charge.

## 4. Coordinate-tree rebalancing and affected pair construction

Use the same independent weight-balanced primary tree rebuild strategy as in uncolored proof: a k-point subtree in T_x may be rebuilt at cost charged to Ω(k) edits into that subtree since last balanced construction. T_y analogous. For every old node u within replaced subtree, discard all old intersection objects with x node u (reverse adjacency lists make disposal local). Their total membership O~(k). For every newly created u, generate new intersections with current y-ancestor memberships of its points, total O~(k). Surviving x ancestors retain node IDs and their left/right leaf-order coverage except actual point edits, so not invalidated. Rebuild secondary local membership dictionaries and dynamic NN by nearlinear build from their points. New large intersection classification can use threshold ≥2b; old vs new classifications need not preserve hysteresis counter, since construction costs charged here and each new state can require Ω(b) future edits before transition. If created instance initially size between b and 2b, choose small, but could reach 2b in one edit; initial hysteresis credit of O(N) per such size≥b membership set can be charged to subtree rebuild as well (or classify all newly created with size≥(3b/2) large, giving Ω(b) distance to next transition). Choose midpoint classification to avoid this bookkeeping.

Let T be list of large old or new affected intersections. Total membership size among T is O~(k), and |T|=O~(k/b) because every large intersection has >b points. Pairs newly needing construction or disposal are those with at least one endpoint in T. Their total input size is bounded by
    O(|H| · Σ_{A∈T}|A| + |T| · Σ_{B∈H}|B|)
      = O~((N/b) k).
Extra T×T cost included in H enlarged to old∪new, still O~(N/b). Charge this factor to original Ω(k) edits for the primary rebuilt subtree; standard tree rebuilding has O(log N) ancestor-depth factor in amortized analysis. Thus primary rebuild costs preserve O~(N/b) amortized per point operation. Auxiliary backends independently amortize their forwarded edits by standard linear potential summation; initialize/free whole structures with charged nearlinear construction/destruction cost and account initial setup as above. Peak old/new transient states constant-factor O~(N²/b). This gives fully online arbitrary coordinate, not merely fixed universe.

## 5. Static version with smaller memory

For static input, build ordinary independent coordinate range trees and all intersection point subsets' static red/blue Euclidean NN structures, total O~(N) space and preprocessing. Mark large intersections size≥b (or 2b). For every ordered large pair (A,B), compute just its exact BCP witness by scanning the smaller of the relevant color subsets and querying its opposite-color static NN of the other subset. Alternatively compute ordinary static BCP nearlinearly in |A|+|B|. Keep the answer only, no pair-specific point copies. Space O~(N+(N/b)²) and construction O~(N²/b), since there are O~(N/b) partners for each large intersection and total membership O~(N). Same query procedure above.

Better preprocessing exploiting special group geometry is open here. The min-plus-product reduction in the other note explains why simultaneously polylog query and nearlinear preprocessing for general exact colored problem would be a major gain. Our static tradeoff isn't a formal lower bound for nearlinear-space preprocessing.

## Scope

This wrapper uses only ordinary dynamic planar BCP/NN and canonical subsets; it does not need geometric spread, floor, bounded integer coordinates, or the uncolored grid packing. It works even for arbitrarily close same-color points and exact distance. It intentionally retains superlinear space at balanced dynamic time. A stronger nearlinear-space dynamic frontier is not proved. 
