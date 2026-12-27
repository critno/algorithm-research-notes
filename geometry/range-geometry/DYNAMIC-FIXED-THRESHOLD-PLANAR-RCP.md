# Dynamic planar rectangle close-pair threshold queries at a fixed radius, no spread bound

## Statement

Fix an arbitrary real radius δ≥0 at initialization. Maintain arbitrary planar real-coordinate points under fully online insertions/deletions, at most N live points. For any axis-aligned query rectangle Q, determine whether two distinct live IDs inside Q have Euclidean distance ≤δ (or <δ), returning any such pair. Deterministic amortized polylog update, polylog worst-case query, nearlinear space and initialization, with NO coordinate spread, known frame, floor, or bit extraction assumption. It is crucial that the radius is fixed across queries; this is not arbitrary variable-threshold exact RCP.

Moreover at that fixed radius, dynamic rectangle threshold reporting outputs all k qualifying unordered pairs in O~(k+1) query time, or up to t in O~(min(k,t)+1), while retaining polylog amortized updates and nearlinear space. This follows by replacing the static threshold tests/median/range-reporting in the separately proved variable-threshold reporting recursion by these dynamic operations. The output-sensitive bound uses only a witness if a pair exists, not the globally closest pair. The prior recursion's charging and early-stop logic remain valid.

This uses the same canonical-decomposition argument as POLYNOMIAL-SPREAD-DYNAMIC-PLANAR-RCP.md, but replaces all dyadic grid levels with one dynamic constant-radius geometric partition. Full proof below for this different model.

## 1. Fixed radius landmark cells, no floor

Assume δ>0 and set h=δ/8. Maintain independently on the x-axis and y-axis a balanced ordered set of fixed numerical centers, pairwise distance strictly greater than h. Assign each live point's coordinate to one center within distance h upon insertion: find predecessor/successor centers by ordinary real comparison, choose either eligible (e.g. closest), and if neither is within h create a new center at that actual coordinate. Store assignment in the point record, not recomputed after later edits. A center remains fixed even if its original creating point is deleted; remove it only when the count of currently assigned coordinates at that center becomes zero. No other point ever changes assignment. Centers remain mutually separated, and their total number ≤N on each axis. Assignment and count edit O(log N).

A product cell C is specified by one active x-center and one active y-center. All its members lie in a square of side 2h centered at those coordinates, though assignment squares may overlap. The cells are disjoint member classes because each point stores a unique assignment; their physical squares need not partition space. Diameter of all members of a cell ≤2√2 h<δ (strict). For any pair p,q with distance ≤δ, the x-centers of their cells differ by ≤δ+2h, and so do y-centers. Since centers on each axis separated by >h, each center has at most O(δ/h+1)=O(1) other centers within that range. Call product cells neighbors if both coordinate-center differences ≤δ+2h. For any actual point insertion/deletion we can enumerate all possible neighboring product cells by scanning O(1) ordered nearby centers on each axis and taking their product. Include a cell as its own neighbor. Missing cells treated empty. The neighbor relation for existing center pairs is fixed for their entire lifetimes. Adding a new center creates potential adjacency only incident to newly occupied cells; no old neighbor coordinates change. Removing an unused center occurs after its last assigned point has gone, hence no occupied cell or stored edge still uses it. This eliminates any global rebucketing due to arbitrary real coordinate updates.

## 2. Canonical structures and stored representatives

Maintain independent dynamic balanced coordinate trees T_x,T_y and every nonempty node intersection S_uv, exactly as in polynomial-spread RCP proof. Each point in O(log²N) such intersections. Query Q decomposes in each axis into O(log N) disjoint canonical blocks. For each intersection S_uv and each of its occupied landmark cells:
- store one arbitrary representative, and any two representatives if at least two members;
- max-x within left child of u and min-x within right child, if existing;
- max-y within lower child of v and min-y within upper child.

Store exact actual distances and witness IDs for the following edges:
(a) for each distinct neighboring occupied cell pair, edge between their arbitrary reps; for each cell with ≥2 members, edge between any two reps in that same cell. Keep min-multiset H_uv.
(b) for ordered neighboring cells including self, x-left extreme of first cell and x-right extreme of second. Keep dynamic 2D range minimum indexed by the x coordinates (a,b) of left and right endpoints; filter a≥Q.left,b≤Q.right for a query spanning split. 
(c) same for y-lower and y-upper.

All records generated from actual points; duplicate records allowed and indexed by center pair/role. Query bounds include original coordinate ties (use stable key order for assigning tree sides). Distances squared avoid roots. The min indexes are ordinary dynamic balanced fixed-dimensional orthogonal range minima. Space O(N polylog N), constant number of neighboring occupied cells per cell at this fixed radius. Every update to a membership changes one cell's representative lists and at most constant incident ordered neighbor pairs, using O(polylog) dictionary operations. As in polynomial-spread proof, primary node rebuild with k-point subtree deletes all intersection IDs involving old rebuilt nodes and regenerates memberships involving new nodes, cost O(k polylog N) using reverse incidence lists, amortized polylog by weight balancing. All intersections share global fixed landmark centers/assignment of point IDs, so rebuilding primary trees requires no change to them.

Separate dynamic 5D transformed-coordinate range-min supports constant-size nearest L∞ lists to any query corner in a quadrant, same as prior proof. Handle coincident sites using separate duplicate-position rectangle index if desired (return zero pair immediately); alternatively δ>0 existence unaffected by duplicate reps chosen distinct by ID. When δ=0 nonstrict, just this duplicate index is sufficient; strict δ=0 always false. For positive δ and strict threshold, same-cell edges still have distance<δ. Below write ≤δ, same proof for <δ.

## 3. Query and correctness avoiding the minimum-distance scale assumption

In the polynomial-spread proof we knew a level with cell diameter below true optimum δ*. Here fixed cells may have diameter much greater than δ* even though <δ. Adapt the proof as follows.

Take Q's canonical x/y covers. Query all H for fully included intersections (same x,y canonical blocks), all R^x for intersections of an x-LCA split of two distinct x canonical blocks and a full canonical y block, all R^y symmetrically. For two endpoints in different canonical blocks on both axes, query each x/y LCA split intersection's opposing quadrants for 5 nearest L∞ live Q-points to their common corner, exactly as Gupta–Janardan–Kumar–Smid opposite-quadrant lemma. Test all returned actual pair distances against δ. All candidates valid in Q; if none qualifies answer NO.

Claim 1: if a qualifying pair lies in one landmark cell and its endpoints share a canonical block on at least one axis, the algorithm detects some qualifying pair.
- If both canonical blocks same, their common intersection S_uv contains two members of the cell, and H's same-cell rep pair lies fully Q, distance<δ.
- If x blocks differ but y block same, consider the x-LCA split. Both left and right cell-side extrema exist; both lie in Q since the extrema move inward relative to the x bounds and the entire y canonical block is included. These endpoints are distinct (opposite child subsets), and their distance<δ. The self-cell record is in R^x; similarly if x block same and y differs.
This claim does not rely on any global optimality and is noncircular.

Claim 2: if a qualifying pair lies in distinct cells and its endpoints share both canonical blocks, its cells are neighbors. In the full intersection S_uv, either its arbitrary reps are the desired endpoints, yielding qualifying edge, or at least one different rep lies in same cell as its true endpoint, both in Q and sharing both canonical blocks. Claim 1 applies to that same-cell pair.

Claim 3: if a qualifying pair lies in distinct cells and exactly one canonical axis block differs, e.g. x blocks differ and y same, use ordered neighboring cell cross x split record. Each extreme rep lies in Q because x coordinate moves inward inside current side and all its y-block members satisfy Q. If both equal true endpoints, the record qualifies. Otherwise some true endpoint and its modified rep form a same-cell pair in Q sharing the y canonical block (the x block may or may not differ), detected by Claim 1. Symmetric y case.

Now if any qualifying pair exists, take an actual Q closest pair p,q (only for proof). If its endpoints share at least one canonical axis block, Claims 1–3 find some qualifying witness (which need not be the globally closest). If its endpoints differ in both axis blocks, their two LCA splits classify them in opposite quadrants. The standard constant-nearest opposite-quadrant argument applies to this true globally minimum pair: if p is not among the 5 nearest L∞ in its Q-restricted quadrant, these 5 points fit in a side-δ* square at corner (where δ*=||p−q||₂); two in one of four half-side subcells have distance<δ*, contradiction. Thus both endpoints retrieved, and tested witness qualifies. If δ*=0, the duplicate check handles it. Coordinate split ties use total-order rank side classification and weak real quadrant inequalities, so the packing argument is unchanged. This proves exact threshold decision.

Number of intersection and split-pair queries polylog N as before. No geometric scale search and no physical spread dependence.

## 4. Output-sensitive dynamic fixed-radius reporter

Use the already proved X/Y median recursion for static variable-threshold close pairs:
- at each x recursion node's Q' ask fixed-radius witness oracle; prune iff none;
- split by x rank median; for cross x pairs restrict strip of width 2δ centered at split; recurse y rank medians with same witness pruning;
- for each cross x/y split small box of side≤2δ, range report points, brute force pairs with opposite split sides and actual threshold.
Every qualifying pair has unique x LCA and y LCA in corresponding strip, so output once. Dynamic range count, rank median and report supplied by ordinary balanced orthogonal range trees. No data changes during query. The witness oracle returns any pair, enough for pruning and early-stop dictionary. Exact reporting work proof: each actual qualifying pair appears in at most O(log²N) charged tasks, boxes partition into constant diameter-<δ subcells, m_B²=O(k_B+1). Thus O~(k+1) time. To stop after t distinct outputs, give each active node's qualifying witness to dedup output dictionary, and use cap before brute force: if m_B² too large relative t, one small subcell has >sqrt(4t+4) points; report only enough and enumerate ≥2t valid distinct pairs, guaranteeing termination. Completed boxes charge to already seen pair dictionary. Same proof as static early-stop, now dynamic backend polylog rather than static CP. δ=0 report coincident ID pairs via separate group counts; strict δ=0 empty.

No exact dynamic arbitrary radius selection is implied: the one geometric partition and all candidate neighbor records depend on the fixed δ. Different radius requires a different instance, or explicitly paying setup for a new radius. A set of K specified radii can be maintained by K independent copies in O~(K) updates/space factor, polylog query for each radius. Polynomial-spread exact algorithm maintains logarithmically many scale copies but additionally uses distance-min records and a sufficiently small scale for every true δ*.
