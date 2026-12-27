# Odd-cycle-packing-sensitive real weighted matching at arbitrary or prescribed cardinality

## Theorem

Let G be loopless undirected with arbitrary real costs. Let κ be its maximum number of vertex-disjoint odd cycles. For any prescribed cardinality r, or when cardinality is unconstrained, minimum-cost matching can be computed in

  O(T_bip(m+n) + T_pot(m+n) + T_card(m+n) + (κ+1)(m+n log n)).

T_bip is respectively minimum-cost bipartite matching of exactly 2r edges (integral flow with unit vertex capacities), or perfect assignment in the double cover with zero diagonals. T_pot is directed conservative SSSP for recovery of feasible flow/assignment prices. T_card is an optional unweighted feasibility test for cardinality r. In the unconstrained case omit T_card. κ is not an input, and a supplied odd-cycle transversal of size k bounds κ<=k. Sign flip yields maximum weight versions. The arithmetic precondition is exact arbitrary real addition/comparison in those oracles. With Matoya's claimed Dec 2026 real-weight assignment/real-cost bounded-integral flow results and near-linear cardinality matching in their appropriate model, the stated bound is conditional near-linear for κ=polylog(n), not for unrestricted κ.

We use Gabow's weighted b-matching search (Data Structures for Weighted Matching and Extensions to b-matching and f-factors, arXiv:1611.07541, Section 4.2 and 4.4). It starts from arbitrary partial b-matching with feasible dominated edge duals and matched edges tight, singleton blossom forest z=0. Section4.4 explicitly initializes from such a bipartite-derived M,y then counts remaining degree deficiencies; each weighted search/augmentation costs O(m+n log n), with success if perfect b-matching feasible. Our initial state meets exactly these conditions. Min cost version simply flips the max weight signs. For unconstrained cardinality we also describe a linear-size gadget avoiding b-matching if desired.

## Prescribed r

Check 0<=r<=floor(n/2); return empty for r=0. If desired compute unweighted maximum matching and reject r larger than it, so augmented perfect b-matching existence guaranteed.

### Bipartite optimum and prices

Double every original vertex into L,R. For each undirected edge uv create arcs u_L->v_R and v_L->u_R of cost c_uv, capacity greater than 2r (unit source/sink capacities dominate). Source s arcs to every L cap1, and every R arcs to sink t cap1, both cost0. Send prescribed integral flow 2r, obtaining directed bipartite matching P. Feasible because doubling both orientations of any r-edge original matching gives 2r.

For its optimal residual directed graph there is no negative cycle; take distances h from an added zero super-source. Define

  λ = h(t)−h(s),
  a_i = min(0, h(s)−h(L_i)),
  b_j = min(0, h(R_j)−h(t)).

Every L->R forward arc residual, so c_ij>=h(R_j)−h(L_i)>=a_i+b_j+λ. For used edge its reverse residual shows equality of raw terms. For used L vertex the reverse L->s implies h(s)<=h(L), hence raw a<=0; for used R vertex reverse t->R implies h(R)<=h(t), hence raw b<=0. Thus clamping preserves equality for occupied arcs. For unused L/R respectively the forward source/sink arc implies raw a>=0 or raw b>=0 and clamped 0. Thus these are complementary optimal duals for cardinality-2r bipartite matching with vertex inequality constraints and exact cardinality λ.

P's transpose P^T is another optimum of same actual cost; summing the inequalities shows complementary equality for every selected edge in transpose and zero price for vertices unused in transpose. Let y_v=(a_v+b_v)/2<=0. Both orientation inequalities give y_u+y_v<=c_uv−λ; each selected original undirected edge in P or P^T is tight. If a vertex has degree one in the directed selection (only one copy occupied), one side unused in P and other in transpose, so a_v=b_v=0, hence y_v=0. Completely unused vertices also y_v=0.

### Rounding and deficiency

The union of selected directed arcs projects onto disjoint directed paths/cycles, indegree/outdegree<=1. If both orientations of same undirected edge selected, keep that one unit edge; no other selected arcs touch endpoints. Every other projected edge counts half unit of fractional matching. A half-path has endpoints y=0. Round even-length paths/cycles to alternating edges with exactly half count; an even-length path leaves only one of its endpoint vertices free. Odd-length paths allow either floor or ceil half edges, respectively leaving both endpoints unmatched or matching both; internal vertices matched in either. Odd cycles must take floor half length, leaving one vertex free. All selected edges tight; any unmatched vertex of negative y arises only from an odd cycle. Number q of odd cycles <=κ (disjoint original cycles).

Let o be count of odd paths and B number of rounded edges if every half component uses floor and unit edges kept. Since 2r directed edges, r−B=(q+o)/2 integer. Round exactly min(o,(q+o)/2) odd paths upwards; achieved s<=r, d=r−s=max(0,(q−o)/2)<=q/2. No other free negative-price vertices except ≤q odd-cycle remnants.

### Dummy b-matching

Add one vertex d0 of degree demand b(d0)=n−2r, all original vertex demands b(v)=1. Original edges now cost c−λ, new edges v-d0 cost0, each unique. No loops. An exact b-matching has exactly r original edges because all n original vertices receive one incidence, exactly n−2r of them matched to dummy. Conversely any r-edge matching extends uniquely to perfect b-matching via dummy edges. Parallel copies cannot cause issues because all original vertices demand1. Cost of original matching shifted by fixed −rλ.

Initial partial b-matching contains rounded s edges. Let g=n−2s=b(d0)+2d be number exposed originals and h<=q of them have y<0. Attach a=min(b(d0),g−h) of zero-price exposed originals to d0. Assign y_d0=0. Feasibility y_v+y_d0<=0 holds for every new edge, and all newly matched edges tight. Old selected tight, z=0 singleton forest. Total deficiency in degree units

  g + b(d0) − 2a

is <=2q: if zero-price exposed suffice, equals g−b(d0)=2d<=q; otherwise equals 2h−2d<=2q. Thus at most q weighted b-search augmentations complete the perfect b-matching, each O(m+n log n). Restore actual cost by rλ. The proof uses arbitrary real λ, no cost scaling or numerical bounds beyond the two oracle interfaces.

## Unconstrained cardinality

Add diagonal self-loop cost0 in *assignment double cover* only, i.e. arcs v_L->v_R. Solve perfect assignment, recover complementary prices by conservative residual SSSP (or difference-constraint graph on rows). Symmetric y_v=(a_v+b_v)/2 now obeys y_v<=0 because a_v+b_v<=0 from diagonal; no separate λ. If selected a fixed point, y_v=0 by equality. Reverse assignment optimum too, so all selected non-loop edges tight after symmetrizing. Round every even cycle to half alternating edges, odd cycle to one-free near-perfect, ignore fixed points. Free negative-price vertices only at most q<=κ from odd cycles.

Add dummy d0 with b(d0)=n, originals b=1, edges v-d0 cost0 and dummy self-loop d0d0 cost0 (one loop contributes two to degree as in Gabow b-matching convention). Original edges unchanged. Every original matching M of s edges extends: n−2s original unmatched vertices match dummy, plus s copies of dummy loop to fill remaining 2s degree. Any perfect b-matching projects to an arbitrary original matching with same cost. Initial rounded matching plus all zero-price exposed original attachments is tight with y_d0=0; fill dummy remaining degree by as many cost0 loops as possible. If h<=q negative-price free originals remain, dummy residual deficiency is h mod 2. Thus total deficiency h+(h mod2)<=q+1 and at most O(q+1) b-search augmentations. No exact-cardinality guarantee from this dummy-loop version; the prescribed-cardinality construction above forbids loops and specifies b(d0).

### Alternative ordinary perfect-matching gadget

If avoiding b-matching implementation, build one K4 per original v, with port for v (new edge cost0), left/right ports and internal fourth vertex. Connect right port of gadget i to left port of i+1 with one cost0 edge. No external connections at chain ends. If n odd replace final K4 by a triangle of its three ports. All gadget internal edges cost0. For any subset S of original vertices to be matched to their private ports, internal chain has a perfect completion iff |S|≡n (mod2): choose inter-gadget edge selection by parity propagation, because a K4 is perfectly matchable after removing 0 or2 of the three ports, and (last) triangle after removing 1 or3. At end there are at most two ports with available external edges, so parity sufficient. Since any original matching leaves |S|=n−2|M| originals unmatched, every one extends exactly; projection and cost preserving.

For fractional warmstart connect all zero-price exposed originals to their ports. If count parity matches n, fill internal gadgets as above. Otherwise leave one designated final gadget vertex free: internal fourth vertex when final K4 (turns block into triangle), unused right port when final triangle (turns into edge of its two active ports). Now parity requirement flips, so fill all other gadget vertices. All dummy vertex prices zero, all gadget edges tight; original free count h plus at most one dummy free. Weighted ordinary perfect matching search O(m+nlogn) per augmentation solves after O(κ+1) searches. Although expanded graph itself has many odd cycles, complexity is counted from the proved tight partial matching deficiency, not from its odd-cycle packing.

## Limits and relation to existing work

Gabow Section4.4 already uses bipartite double cover and tight dual warm-start to reduce arbitrary b-matching degree size; we specialize/generalize this approach by bounding actual rounding deficit by vertex-disjoint odd cycle packing of original graph and handling prescribed cardinality through a fixed-flow symmetric dual and one capacitated dummy. No general near-linear exact weighted matching claim follows when κ large. The theorem applies to min-cost maximum-cardinality as well: find maximum cardinality r by unweighted matching oracle, then use prescribed-r version.
