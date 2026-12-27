
# Block-diagonal global shortest paths and directed-gate distance oracles in aligned Monge graphs

Private Dec 26 follow-up, not a public novelty claim.

## Model and main results

Let W be an exact finite-real aligned Monge oracle on n ordered vertices (same row/column order), with every offdiagonal arc present, no self-arcs. Assume no negative directed cycle (else detect one first in linear time via the earlier SSSP theorem). The earlier two-reverse-edge/path-bound argument is sharpened in the compact route: for every s<t there is a lex-optimal (cost,hops) simple path with no descending edge wholly inside [s,t] and at most one visited vertex below s and one above t; likewise reverse for s>t. Consequently, for endpoints belonging to any interval block B, at most two path vertices outside B, and if there are two they are on opposite sides. The outside vertices form at most two runs; a run is a 2-arc bridge with one outside vertex or a 3-arc bridge with two opposite-side outside vertices. We use this consequence rather than repeat the existing structural proof.

The blocks below are consecutive intervals covering some or all ranks, ordered with pairwise disjoint interiors, and at most one common endpoint between neighbors. Let b_B=|B|, b_max=max b_B, n_B=sum b_B=O(n).

**A. Batch multi-source diagonal-block closure.** A partition into disjoint blocks, with arbitrary real initial labels (or infinity) per vertex, encodes separate source sets for every block. For each vertex v, compute min_{s in its own block} seed(s)+D(s,v), where D is the global shortest-path metric, i.e. paths may pass outside the block. Deterministic O(n log(n+2)) time and O(n) working words, with compact predecessor witnesses.

**B. All block-internal pairs.** Given blocks as above, precompute exact GLOBAL distances and shortest walk witnesses for all ordered pairs s,t in the same block in deterministic O(n log(n+2)+n b_max) time and O(n+sum_B b_B^2) space. This is not APSP across arbitrary block pairs.

**C. Directed-gate oracle.** A forward gate j permits inserting j into any ascending crossing i->k (i<j<k) with no extra cost; backward gates analogously. All forward and backward gates can be determined by O(n) offdiagonal queries. Include ranks 1,n as virtual gates in either orientation (no strict crossing is possible at ends). Consecutive forward gate intervals define forward blocks; backward gates define backward blocks. Applying B to both systems yields exact distance oracle:
  preprocessing O(n log n + n max gap),
  space O(n + sum forward gap sizes^2 + sum backward gap sizes^2),
  O(1) arbitrary directed pair distance query.
The witnesses give a genuine shortest path in O(n) time even when local witnesses overlap (loop erase). If gates occur in both directions and are used as common boundaries, the simpler local-only theorem in Sec 6 improves preparation to O(sum gap sizes^2) and provides output-sensitive paths. No arbitrary input general APSP improvement beyond this gate parameter.

All arithmetic comparisons on finite dimension lex vectors are allowed as in earlier notes.

## 1. Exact bridge closure given external-bridge matrices

For block B=[l,r] define:
 E_left(u,v)=min_{p<l} (W(u,p)+W(p,v));
 E_right(u,v)=min_{p>r} same;
 E_LR(u,v)=min_{p<l,q>r} (W(u,p)+W(p,q)+W(q,v));
 E_RL(u,v)= reverse outside roles.
Empty candidate sets absent. Here u,v belong to B; diagonal entries u=v of these bridge matrices are actual closed walks, not original self-arcs. Each bridge matrix is Monge in u,v, by min-plus multiplication closure of Monge rectangles (swap heads of crossed optimum assignments; equivalently standard Monge product inequality). Each retains realizing exterior vertices. For lex path cost/hop objective each matrix adds fixed hop count 2 or 3, respectively, preserving Monge. 

Given local labels d, compute exact shortest-path closure WITHIN B by O(b_B) earlier aligned-Monge SSSP from all seeds. Then relax simultaneously using all four bridge matrices (matvec via SMAWK, O(b_B)) and retain old labels, followed by a new within-B closure. Repeat bridge+closure twice. All labels are realized by actual walks in global graph from sources in B, so no value can beat true global distances. Conversely choose a globally lex-optimal path from the best block seed to target, and minimize its reverse edge count among those. The structural path theorem implies at most two external runs of the specified types; all intervening subpaths lie in B. Consequently algorithm covers it. Even if seeds arbitrary real, shortest paths starting at a minimizing seed obey the same structure; infinity seeds skipped. This proves exactness.

Witnesses: local closure can return lex-tight predecessor with strictly smaller hop count unless final label equals its seed; a final matvec finds a tight predecessor when needed. At closure start store seed label provenance; each bridge has actual p or p,q and prior-stage origin u. Retaining fixed O(1) phase records per v permits path tracing. For single source all finite lex final labels are shortest cost/hop, hence no repeated vertices. For multiple seed labels use consistent hop origins and same argument for each recovered path.

## 2. Batch external bridges with an on-demand envelope (A)

For each block B and exterior p, define
 M(B,p)=min_{u in B}(d_u+W(u,p)).
If a block has no finite seed it may be omitted entirely; complete local closure ensures all labels finite otherwise. Treat lex (cost,hops) with one additional hop in M.

For each of the exterior intervals p<l_B and p>r_B, M is lower envelope over b_B Monge rows plus d constants. The minimizing row indices are nondecreasing in p. Insert rows in rank order; for a newly inserted row, its difference to any preceding row is nonincreasing with p, so binary-search first strictly better column against the last envelope row, pop rows whose full retained interval is replaced, append surviving breakpoint if nonempty. Earliest row wins ties. Each insertion/pop O(log n), so O(b_B log n) construction and O(b_B) row-breakpoint space. Query M at arbitrary external p by binary search O(log(b_B+2)).

M is Monge in ordered block index B and exterior column p on every rectangle where evaluated. For B1<B2 choose attaining u1 in B1,u2 in B2. These satisfy u1<=u2 even for shared block endpoint, and ordinary Monge interchange compares the two crossed-column assignments with uncrossed ones. Row constants cancel, giving Monge.

### Single outside vertex
Find for every destination v the minimum of F(v,p)=M(B(v),p)+W(p,v), over p<l_B (left) or p>r_B (right). On each valid rectangle this is Monge in v,p, since B(v) is nondecreasing and W transpose Monge. The mask is just monotone upper/lower staircase (known symbolic totally monotone padding), so two SMAWK searches take O(n) entry queries, each O(log n). Empty row intervals skipped, witness includes attaining u from envelope.

### Two consecutive outside vertices
For each v, minimize F(v,p,q)=M(B(v),p)+W(p,q)+W(q,v) with p<l_B(v), q>r_B(v), and mirror p>r_B,q<l_B. Feasible triples form sublattice under coordinatewise min/max: l_B,r_B nondecreasing in v, and lower/upper comparisons preserved by meet/join. All pairwise terms satisfy submodularity where needed, including M under block ordering; each cross evaluation in the submodularity inequality stays exterior because the merged triples remain feasible. Thus the componentwise smallest minimizing pair (p_v,q_v) is nondecreasing in v, by the usual meet/join tie argument. For fixed v, objective as a function of p,q is Monge (W(p,q) plus row/column constants), with rectangular exterior intervals. Solve v-midpoint recursively with its p/q search intervals narrowed by outer solved minimizers, as in ALIGNED-MONGE-MEAN-SSSP.md. At each level, the total candidate p widths and q widths are O(n) (neighboring intervals share at most an endpoint). For a fixed midpoint, first binary-search the M envelope at the left endpoint of its narrowed p interval in O(log n), then scan across consecutive p indices and envelope breakpoints to obtain all row constants in time proportional to p interval length. Now SMAWK has O(1)-time entries. Thus entire plane search O(n log n) time: O(n) scanning/SMAWK work per level and O(log n) initial lookup per solved midpoint. If a block lacks either side skip its v's for this orientation. Ties lex and origin by deterministic earliest row.

Block-local closures take O(n); O(1) total rounds of these bridge computations and closures give A. Only current per-block envelopes and linear-size result/witness arrays needed. No explicit n×n matrix.

## 3. Materialize every bridge for every block more efficiently (B)

We can avoid repeating the batch A for each source by narrowing all exterior candidate ranges globally in advance.

For E1, define scalar parameter consisting of endpoint pairs (u,v) of a block, with both moving nondecreasingly. The smallest minimizing p is nondecreasing in either endpoint: objective W(u,p)+W(p,v) submodular in u,v,p, and exterior side masks over increasing blocks preserve sublattice. Therefore each block's minimizers over every pair in B lie between minimizers at the two corner pairs (l,l), (r,r), regardless of u<=v or u>=v. Compute all corner pairs (two per block, sequence coordinatewise nondecreasing) via one masked Monge search per side over n exterior columns, O(n) time. Resulting restricted p intervals across blocks of that side are ordered, sharing at most one endpoint, total lengths O(n). Empty blocks skipped.

For E2, same monotone minimizer proof using four-variable cycle/path-decomposable objective W(u,p)+W(p,q)+W(q,v). For a fixed block, extremal p/q choices simultaneously bounded by corner choices. The corner sequence across blocks has both endpoints u,v nondecreasing; thus (corner index,p,q) is submodular on its feasible meet/join domain. Compute all corner pair minimizers by the fixed-coordinate midpoint-SMAWK plane search of earlier 3D lemma, O(n log n) work; valid because O(n) total corner count, p/q rank universe n, each fixed plane Monge, monotone smallest optimizer. Do independently for LR, RL. Again restricted p intervals and restricted q intervals each have total lengths O(n), including ties.

For block B and one orientation, let r_p,r_q be its narrowed exterior intervals' lengths. For E1, fix each v∈B and run SMAWK on rows u∈B, columns p (weight W(u,p)+W(p,v)); O(b_B+r_p) per v yields all entries and p witnesses. For E2, fix v, first run SMAWK on rows p, columns q for W(p,q)+W(q,v), giving intermediate minima and q witnesses. Then SMAWK on rows u∈B, columns p with W(u,p)+intermediate(p), gives complete E2(·,v) and both witnesses. Cost O(b_B+r_p+r_q) per v, temporary O(b_B+r_p+r_q). Store only b_B² final bridge costs and witnesses. No intermediate p×v matrix necessary. Overall:
 O(n log n + sum_B b_B² + sum_B b_B*(r_p+r_q))
 = O(n log n+n b_max).
The final stored E1/E2 still represent actual full global bridge minima, not approximate restricted ones, because the monotone corner bound proved containment. Each is Monge as explained Sec1.

Run Sec1 for each block source individually using materialized bridge matrices: O(b_B) work per source, O(sum b_B²) total. Store O(b_B²) final distances and constant number of per-phase predecessor words for each source. Blocks can overlap at a shared endpoint, so use their own labels and matrices, but total block lengths O(n). Corner order still nondecreasing, M/product Monge comparisons with equal shared endpoint rows remain valid. This proves B.

## 4. Forward/backward gate detection and decomposition

A forward gate j means W(i,j)+W(j,k)<=W(i,k) for all i<j<k. Backward similarly with i>j>k. It suffices in complete graph to check the nearest triple:
 forward defect Delta_j^+=W(j-1,j)+W(j,j+1)-W(j-1,j+1),
 backward defect Delta_j^-=W(j+1,j)+W(j,j-1)-W(j+1,j-1).
Indeed A(i,k)=W(i,j)+W(j,k)-W(i,k) increases with i<j and decreases with k>j by two Monge inequalities, so maximum at nearest triple. Reverse by reversing both axes. Such gate iff corresponding defect<=0. The minimum legal finite diagonal completion at interior j equals max(Delta_j^+,Delta_j^-): adjacent Monge 2×2 inequalities involving j,j as anti-diagonal yield exactly these lower bounds; the others involving that diagonal as main-diagonal are upper bounds, preserved by decreasing diagonal. Because a finite completion exists, replacing every inner diagonal by its individual lower bound preserves all adjacent inequalities (then full Monge); endpoint diagonal choices irrelevant to gates. Thus common forward/backward gates exactly correspond to admitting nonpositive virtual diagonal in this sense. No actual diagonal query needed.

If s<t and j is forward gate strictly between them, any s->t walk has an ascending edge crossing j or already touches j. Inserting j into that edge is no dearer. Consequently D(s,j)+D(j,t)<=D(s,t); triangle inequality gives equality. Iterating for every intervening forward gate (in increasing rank) gives an exact additive decomposition. This argument does not need backward gate condition, nonnegative individual arc lengths, or a shortest path staying inside each gap. It uses global D, which B computes correctly even if local pair paths detour outside their gap. For s>t use backward gates. Complete graph means finite distances under no neg cycles. Precompute gate-to-next-gate cumulative sums separately in each orientation (the appropriate directed distances from B). For a query in one gap return stored local-pair global distance. Otherwise add two endpoint-to-boundary distances and difference of cumulative intergate sums. s=t=0; if s,t at a boundary use any consistent gap assignment; 1,n virtual boundary gates harmless.

Witness concatenation: each local pair has a global simple optimum with at most two vertices outside its block, so concatenating all local witnesses along the ordered gate sequence gives O(n) total walk length (blocks overlap only at endpoints). Its total cost equals optimal global distance. Any cycles in this walk have nonnegative weight; if positive they could be removed to improve optimum, contradiction, so all removable cycles cost zero. Stack loop erasure returns a shortest simple path in O(n) time. Do not assert output-length-sensitive time after erasure when only directional gates; for genuine common gates Sec6 has disjoint-local witness support.

This proves C. If maximum directional gap small, subquadratic preparation and compressed storage. For a worst-case W with no directional gates, one gap size n and bounds revert to explicit quadratic APSP.

## 5. Other distance queries and global objectives

In complete graph, forward gate prefix costs F(g) enable one fixed target-coordinate transform
 A(v)=F(left_forward_gate(v))+D(left_forward_gate(v),v).
For s<t beyond s's forward gap, D(s,t)=A(t)+D(s,right_forward_gate(s))-F(right_forward_gate(s)). Analogous fixed B(t) reverse transform for t<s outside backward gap. Thus arbitrary contiguous target-rank interval for any source splits into at most five pieces (far left, local left, source, local right, far right). Far distance arrays are fixed up to source constant; local rows stored by B. Precompute ordinary RMQ min/max and prefix sums per local row and on two global transforms. Then exact min/max/sum distance from s to any contiguous target-rank interval O(1), same asymptotic preprocessing/space. In particular all eccentricities, radius, diameter, sums of distances etc. O(n) after oracle. Far witnesses from argmin/max as above. A rank-space wavelet tree on each array adds logarithmic overhead to count distances <=threshold (source constants just shift thresholds) if desired.

## 6. Common-gate stronger locality and sparse gate testing

If j is both forward and backward gate, ANY edge strictly crossing j can insert j. For endpoints in [L,R] where L,R consecutive common gates, a global shortest path can be converted into one wholly within [L,R]: each maximal excursion below L or above R can be entered/exited through the corresponding gate by insertion, then erase the resulting repeated gate closed walk (nonnegative). Cost cannot increase, so exact. Thus compute gap-local APSP with local SSSP O(sum b_B²) time/space (no external matrices) and use gate prefix sums. If k interior vertices are not common gates this sum O(n+k²). For linear-preprocessing variant, only run SSSP and reversed SSSP from both local endpoints in each gap, O(n), yielding O(1) cross-gap queries and O(b_B) inside one gap using a new SSSP. Path witnesses across gaps are local and disjoint except boundaries, hence recovered in output-length time. This applies even to arbitrary sparse monotone legality masks if all chosen gates satisfy insertion property and original no negative cycle.

Sparse gate detection using only legal arcs: row legality [L_i,R_i] with endpoints nondecreasing. Consider j whose own position is within its legal interval (self arc still absent). If any ascending i<j<k arc is legal, then nearest j-1->j+1 is legal and both its legs via j are legal, by endpoint monotonicity. More generally any crossing arc can be split into legal legs via j. If nearest crossing absent, no ascending crossing exists. If present, nearest defect as above bounds every legal crossing defect: iteratively compare i with j-1, then k with j+1 using finite Monge completion on four offdiagonal legal entries (all needed intermediate arcs legal by monotone endpoints and gate self position), obtaining same monotonicity inequality. Hence testing nearest legal triple gives exact forward insertion property for these j; mirrored backward. If j not self-position legal, conservatively do not mark it (unless absence of any crossing independently certified). Common-gate locality and direct decomposition need no full oracle for illegal entries.

Block algorithms A/B and directional gate oracle extend in full if an O(1) evaluator of the finite completion is supplied even on illegal arcs: put primary violation P_ij=(L_i-j)_++(j-R_i)_+, a Monge nonnegative finite matrix by endpoint monotonicity, lex weights (P_ij,W_ij), plus hop tie. The penalized graph is complete; lex negative cycles correspond exactly to legal negative cycles, so prior no-negative-cycle reasoning transfers. Distances with minimum primary=0 have original legal distance as secondary; positive primary means unreachable. Gates for the legal-distance decomposition may still be tested in actual graph as above. For A/B with ONLY legal-arc oracle, masked bridge envelope complications (empty planes) are not asserted solved here. The common-gate direct local algorithm still works.

## Scope
This is a representation-sensitive exact structural result. It does not claim unrestricted n^{2-epsilon} APSP or a general Monge APSP bound when independent row/column vertex permutations are supplied. No historical priority asserted without matching literature review; uses known Monge matrix search, min-plus closure, and original short-path structural theorem as primitives.

