# Output-sensitive witnesses for dynamic width-two WLIS and width-two deletion distance

Private optional addendum, 2026-12-26. This extends the value-only results in WIDTH-TWO-DYNAMIC-WLIS.md, WIDTH-TWO-FULLY-DYNAMIC-POSITIONAL.md and DELETION-DISTANCE-WIDTH-TWO-DYNAMIC-WLIS.md. Those remain the stable value-theorem manuscript cutoff. This note uses their existing dynamic range/clipped matching summaries; it does not change their update algorithms.

## 1. Statement

In the fully dynamic width-two point set, arbitrary 2D-rectangle maximum-weight increasing-subsequence queries can also report an attaining chain of K points in O((K+1) polylog(n+2)) time, with the previous polylog updates and n polylog space. Consequently the fully dynamic algorithm parameterized by current deletion distance k to width two can report an attaining chain in any query rectangle in O((k+K+1) polylog n), with the same maintained polylog structural updates. The witness may include zero-weight current active points (they remain legal points and contribute zero); if a zero-weight point is physically deleted it is never included. Output-sensitive K counts the actual reported points.

The new mechanism extracts a minimum vertex cover's complement by implicit residual-flow traversal, using range matched-mass sums and union-of-interval updates instead of materializing all greedy matching edges.

## 2. Residual reachability for one selected two-chain subgraph

Given a rectangle intersection inside one width-two component, take selected chain intervals A[a..b], B[c..d]. If either empty, all selected points lie in an increasing chain; report them. Otherwise consider the bipartite capacitated incomparability network on selected points, with source-to-A capacities a_i, B-to-sink capacities b_j, and each A→B incompatibility arc of capacity larger than total selected vertex weight. The companion width-two proof computes a canonical optimal greedy flow value without materializing individual flow edges.

Let Y_i be greedy consumed-or-discarded demand coordinate after source i, starting Y_before=B(c-1)=D0. Let Z_i be the coordinate just before matching that source, after any lower discard, so its MATCHED MASS occupies the cumulative-demand interval (Z_i,Y_i]. For retained sources in the clipped query, Z_i=max(Y_prev,L_i) and Y_i=min(Z_i+a_i,min(R_i,D1)); for no eligible selected neighborhood (skipped prefix/suffix sources) set Z_i=Y_i=Y_prev. Both Y_i and Z_i are nondecreasing in source order; all matching intervals are pairwise disjoint in order, with possible gaps discarded. Endpoints equal if source matched zero.

For any source prefix of the selected A interval, the existing clipped-query summary computes in polylog time both final consumed coordinate and matched total (the proof already composes f and g; simply expose f's final coordinate in addition to g). Thus Y_i and prefix matched totals are individually queryable in polylog time. For arbitrary source subrange [i,j] within selection, its TOTAL matched mass under the full query's greedy flow is difference of two prefix matched totals (not a newly restarted greedy computation). A single source's matched mass m_i similarly, and Z_i=Y_i-m_i also follows directly. Its unsaturated source residual is a_i-m_i≥0.

For a demand range B[c',d'] within selection, its cumulative mass interval is (D_lo,D_hi]=(B(c'-1),B(d')]. A residual backward edge from any point in this range to A_i exists exactly when m_i>0 and (Z_i,Y_i] has positive-length intersection with (D_lo,D_hi]. If D_lo=D_hi no positive flow comes from these zero-demand masses. Otherwise candidate source indices satisfy

   Y_i > D_lo AND Z_i < D_hi,

a suffix and prefix respectively by monotonicity, hence one contiguous source interval. Find it by binary searches using prefix summaries; then retain only m_i>0. This characterizes all backward residual A vertices reachable from any B in the indicated range, independent of which exact B index carries a positive flow portion. Real half-open mass intervals handle ties/zero capacities exactly.

All A→B original incompatibility arcs have positive forward residual capacity (choose capacity >total mass), so reaching A_i reaches every selected B in its geometric incompatibility interval [l_i,r_i] intersected with [c,d]. This interval is obtained from geometry by the two coordinate searches.

For any maximum flow, vertices reachable from source in its residual network define a minimum cut. Thus if R_A,R_B denote reachable A and B vertices, minimum weighted vertex cover is (A minus R_A) union R_B, and its complement R_A union (B minus R_B) is a maximum-weight independent set in the incomparability graph, i.e. an attaining strictly increasing original chain. Proof: no forward unsaturated infinite arc can cross cut, so the displayed set covers every incompatibility edge; source/sink residual condition gives minimum cut capacity equal flow value. Conversely complement independent and maximizes total weight. No extra assumption about unweighted matching integrality is needed.

## 3. Output-sensitive implicit BFS

We need find R_A,R_B using only the greedy summaries, without listing potentially Θ(n²) incomparability edges or Θ(n) flow edges when the final chain is short.

### 3.1 Find unsaturated sources

Source can reach precisely A vertices with positive residual source capacity a_i-m_i at its first step. For any source subrange, query its total supply by prefix sums and subtract its matched mass via prefix matched-total differences. All summands a_i-m_i≥0, so if result zero, no unsaturated vertex in that range. Recursively bisect the selected A index interval, testing this residual sum and skipping zero subranges; at a single positive leaf report unsaturated source. This costs O((U+1) polylog n) for U reported unsaturated sources (each positive leaf has O(log n) ancestors, plus zero siblings). Mark them reached and enqueue. U≤|R_A|≤K.

### 3.2 Maintain reachable demand intervals

Maintain a balanced ordered disjoint-interval union of reached B indices. For each newly reached A_i, compute its selected B neighbor interval [l_i,r_i]∩[c,d] and add it to the union, merging neighboring/overlapping intervals. Identify the newly covered pieces (gaps in the old union intersected with this added interval). These are disjoint index ranges, all newly reached B. Their total number over all expansions is O(|R_A|+1): inserting one interval creates at most 1 new union interval; if it overlaps/merges m prior intervals, it produces at most m+1 newly covered pieces, and total removed union intervals is at most total inserted intervals. Thus processing newly covered pieces never depends on their total number of B points. Zero-capacity B vertices participate correctly in the union (forward residual arcs still infinite) but yield no backward edges if their range total mass zero.

### 3.3 Find newly reachable matched sources from a demand range

Keep temporary point marks of already-reached A indices (queue or processed), and a sparse indexed sum data structure storing m_i at each marked A index. Marks are inserted once; a dynamic sparse dyadic tree over selected A ranks stores O(|R_A| log n) nodes, supports mark/add and interval sum in O(log n), without O(n) initialization. Matching weights and coordinates are fixed for the duration of this query.

For each newly covered demand range B[c',d'], if its cumulative mass zero do nothing. Otherwise find the contiguous candidate A index interval by strict Y_i>D_lo and Z_i<D_hi via polylog binary searches as in Section 2. We need enumerate only UNMARKED sources of positive matched mass in it. For any tested A subrange, get total matched mass from prefix summary differences, subtract sum of matched masses already marked in that subrange via temporary sparse tree. This is exactly sum of m_i over unmarked indices, all nonnegative. If zero skip entire subrange. Otherwise recursively bisect until finding a positive leaf, mark that A, and enqueue it. All unmarked positive A in candidate interval have positive-length flow intersection with this B mass range by the candidate inequalities. Marking them is exactly residual backward reachability. Once marked, never enumerate again; later subrange tests subtract their masses.

Each such enumeration costs O((newly marked count+1) polylog n) because every recursive internal node with positive unmarked mass has an eventually reported positive leaf in its subrange (or its state may reduce to zero only after that leaf is marked), and the other children are skipped. The temporary tree ensures repeated overlaps with old matched sources do not enumerate them again. Thus across O(|R_A|) newly covered B ranges, total polylog work per reached A and per range.

Process A queue until empty. At termination we have exactly the residual closure of source: started with all positive source residual A, every forward reachable B inserted via all their neighbors, and every positive backward matched A reached via mass intersection. Conversely every generated mark has explicit residual-edge reachability. The union therefore represents all R_B, regardless of how many B vertices are in it.

## 4. Produce chain and handle components

Output all marked A points and all B points outside the interval union. Iterating these disjoint complement ranges reports exactly B minus R_B; no need scan reached B points. Sort marked A points in x order (or collect by mark tree traversal), enumerate complement B in order, and merge the two lists by x. Their union is independent in the incomparability graph by Section 2, so sorted sequence is a valid increasing chain. Complexity per selected two-chain component O((|R_A|+|B minus R_B|+1) polylog n). This equals O((K+1) polylog n). If one selected layer empty, report all selected points directly (chain valid, nonnegative weights).

For global rectangle queries in full width-two structure, components ordinally ordered in both coordinates. Iterate fully contained interior records and boundary records as in the value query. A fully contained nonempty nonsingleton component contributes at least one point in the canonical witness: if any weight positive, optimum positive; if all weights zero, source has no residual A, R_A=R_B=empty and B side nonempty, so canonical complement contains B. A singleton run reports its selected points directly. There are only two boundary records which may be empty; handle them by induced rectangle proof. Thus number of inspected nonempty records is O(K+1), and their reported witnesses concatenate by ordinal order. This avoids iterating an arbitrary number of zero-output full records. Temporary mark/interval structures can be freed after each record; peak query memory O(K polylog n) or n polylog n.

## 5. Parameterized core-plus-dirty witness

In the dirty DP of DELETION-DISTANCE-WIDTH-TWO-DYNAMIC-WLIS.md associate an argmax source ID with every maintained scalar maximum and source record.

* Case I two maxima M0=max c and M1=max(c+y) each carry their own source ID. The exact transfer equations pick an attaining input term, so carry its source ID. In a constant f map M1'=M0'+constant inherits the new M0 ID. For a new activation add the source ID at both maxima. A terminal clipped query max(M0,M1-T)-C chooses an attaining existing source. Ties may be resolved arbitrarily or by a fixed source order.
* Case II ordinary source range maxima retain source IDs; in ordered pair monoid M retain the source ID of the attaining term. Combining left-source + right-ell maxima preserves that left source ID. The ell position need not be retained: it certifies the flow-derived scalar, while actual attaining clean chain is later recovered directly by clean rectangle witness query.
* Case III range maximum c retains its source ID. For every dirty target v compare transition values with its baseline clean-prefix initialization, recording the selected previous dirty u or null if baseline chosen.

After global/rectangle optimum is computed, select its attaining final dirty point or clean-only case. If dirty, follow predecessor pointers backward to reconstruct the chosen chain of dirty points (strict x increase makes it acyclic). For each consecutive pair, and initial/final gap within query rectangle, call the width-two dynamic clean witness query on its open rectangle. Each returns exact clean optimum used by the DP because no coordinates/weights change during this query. Concatenate gaps and dirty originals in order. Dirty dp predecessor transitions already account point weights. Total report cost O((|D|+K+1) polylog n), and |D|<=3k.

This adds witness output sensitivity to the value theorem without changing dynamic updates, partition maintenance, or dirty batch asymptotics. Production implementation remains unbuilt; the proof uses only exact companion summary interfaces plus ordinary sparse marker trees/range binary searches.

