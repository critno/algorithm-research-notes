# Exact arbitrary substring/substring queries for sparse weighted alignment grids

Research note, Dec 26 2026. This extends the sparse semi-local construction to arbitrary four-boundary rectangular queries, including piecewise-constant horizontal rewards. It uses the guide schedule of the weighted range-LIS note and Hexagon arXiv:2612.06589v1, but replaces the first-point envelope machinery and fractional-letter argument by general planar mechanisms. All arithmetic is exact real arithmetic. No dense-input subquadratic claim.

## 1. Theorem and scope

The alignment grid has vertices (x,y), 0<=x<=n, 0<=y<=m; vertical arcs increase y by one and have weight zero. Each column x=1..n has horizontal arcs (x-1,h)->(x,h) for all integer heights h, with rewards c_x(h) specified by contiguous constant bands. It may have supplied diagonal arcs (x-1,h)->(x,h+1), arbitrary real rewards d_x(h), at M specified cells. Parallel diagonals combine by maximum. Let K count horizontal band descriptors, including implicit default-zero gaps (so O(K+n) after completing partitions). The size parameter is N=2+n+m+M+K.

A query (l,r,a,b), 0<=l<=r<=n, 0<=a<=b<=m, asks the maximum path weight from (l,a) to (r,b). The path is confined to that rectangle automatically. Deterministic preprocessing and space N*2^{O(log N/loglog N)}*polylog N = N^{1+o(1)}; exact query O(log^7 N) conservatively on comparison/real RAM. For M sparse match cells, zero horizontal/vertical rewards this is arbitrary weighted substring-substring alignment, now with piecewise-constant horizontal rewards as a genuine extension. Separable vertical costs telescope to endpoint offsets. Arbitrary dense real grid costs require their actual input size. No affine gap-state model or arbitrary crossing shortcut arcs are claimed.

A fixed integer grid may be rank-compressed when appropriate; arbitrary real boundary coordinates require location in the supplied grid and appropriate definitions of crossing edges. The theorem as stated is for integer coordinate bounds. The earlier weighted rectangle-LIS oracle gives a faster O(log* N) rank-value query for the diagonal-only case; the general horizontal-band extension here proves the simple polylogarithmic schedule.

### Normalization

For each column add the same known constant sigma_x>=0 to every existing horizontal and diagonal arc crossing it, so all such rewards are nonnegative. Every valid path crosses each column exactly once by a horizontal or diagonal arc. Therefore subtract sum_{x=l+1}^r sigma_x at the end. Vertical arcs remain zero. Set R=sum over columns of the maximum normalized crossing-arc reward. All actual path scores lie in [0,R]. Fix P=1+R. These choices are global, also for reflected grids and all index cuts. No rounding of real rewards.

## 2. Augmented profiles and the planar inequalities

Fix a right boundary B and a left boundary X<=B. Write F_{X,a}(t) for maximum score from (X,a) to (B,t), when a<=t. Extend to every cap t by

    F_{X,a}(t) = F_{X,a}(a)-P(a-t),  t<a.

All profiles are nondecreasing in cap, with each unit jump in [0,P]; this follows on the legal region from vertical zero arcs and score bound R, and on the illegal region from the definition. The same jump bound holds across the junction.

For any a<b at the same X, F_{X,a}>=F_{X,b} coordinatewise, and F_{X,a}-F_{X,b} is nonincreasing on the entire cap domain.

Proof on t>=b: lower floor can walk vertically to higher floor, giving order. For b<=t1<t2, optimal paths from lower floor to t2 and higher floor to t1 intersect in the planar monotone grid. Exchange suffixes, giving F_a(t1)+F_b(t2)>=F_a(t2)+F_b(t1). This is the decreasing-difference claim. On a<=t<b, the other profile has slope P, so difference is nonincreasing there too and remains nonnegative by its value at b. Below a both have slope P and difference is constant. Thus entire augmented comparison holds. No unit-weight assumption.

For the right-side guide comparison define a normalized continuation, simply a constant translation of the augmented profile:

    G_{X,a}(t)=F_{X,a}(t)+Pa-F_{X,a}(a).

For t<=a this equals Pt, and for t>=a it is Pa plus the legal score minus its diagonal-cap baseline.

**Planar valley lemma.** If X'<=X (longer source interval), then D(t)=G_{X',a'}(t)-G_{X,a}(t) is a valley: every sublevel set is an interval. If a'>=a, D is nondecreasing.

On common feasible caps, take any t1<t2<t3, a maximum path P2 from (X',a') to cap t2, and maximum paths Q1,Q3 from (X,a) to caps t1,t3. At column X, P2 visits an integer-height vertex. If it is below or equal to a, it must intersect Q1 (it ends above Q1); if above or equal, it must intersect Q3 (it ends below Q3). Exchange at an intersection, giving D(t2)<=D(t1) or D(t2)<=D(t3), respectively. Endpoint score translations do not affect the inequalities. Monotonicity when a'>=a follows by considering P1 to t1 and Q2 to t2; P1 at X is above/equal to a and their terminal order reverses, so splicing gives D(t1)<=D(t2). Degenerate same column or shared vertex is harmless. This uses ordinary planar embedding of horizontal, vertical, and unit NE diagonal arcs; intersections are shared graph vertices.

Extend below common floors with normalized continuations: below both, D=0. If a'<a, on a'<=t<=a, D=Pa'+F_{X',a'}(t)-F_{X',a'}(a')-Pt is nonincreasing, meeting the common-domain valley at t=a. If a'>a, the intermediate difference is nondecreasing by the same P-jump bound; it joins the nondecreasing common-domain part. Equal floors trivial. Thus the lemma holds globally.

The same proof works after x/y reversal of a block, reflecting geometric coordinates and reversing paths. Vertical zero arcs stay vertical zero; horizontal bands and supplied diagonal weights reflect without expansion.

## 3. Backwards floor-profile histories in near-linear total size

The earlier sparse-semi-local note used forward cap profiles. Here use backwards floor profiles so every floor can be queried via stored-profile components, avoiding a first-event description for horizontal bands.

Suppose O_a(t) are augmented profiles of columns X+1..B. Prepending column X gives exactly

    H_a(t) = max_{h>=a} { c_X(h)+O_h(t),  d_X(h)+O_{h+1}(t) },

omitting absent diagonals (h<m). For t>=a this is ordinary crossing-column recurrence: the path moves vertically before selecting its one crossing arc. Terms whose destination height exceeds cap t have artificial score at most R-P<0 and cannot win over feasible nonnegative terms. For t<a the horizontal term h=a yields the intended new diagonal-cap score minus P(a-t); every candidate with destination height >=a+1 has an extra penalty at least P>R and loses. Hence recurrence exact on the entire augmented domain.

For a horizontal band [l,r] with reward c and no diagonal sources inside, since O_h decreases coordinatewise in h, its best candidate for floor a in [l,r] is c+O_a. Process floors descending, taking the already-completed H_{r+1} as g (none at top). Then for all a in that band,

    H_a=max(O_a+c,g).

For a singleton source a carrying a diagonal d, first construct g=max(H_{a+1}, O_{a+1}+d), then H_a=max(O_a+c(a),g). All O read immutable previous column. A missing H at the top is omitted. Split horizontal partition at singleton diagonal sources, so O(K+n+M) total bands/singletons over the full grid. Because any old lower floor dominates in decreasing-difference order over every higher floor, the lower-floor candidate minus the maximum of higher-floor candidates is nonincreasing (minimum of nonincreasing differences). Thus both singleton maxima and band updates are strict prefix/suffix splices: lower-floor candidate wins a prefix, higher envelope a suffix, tie arbitrarily. Every updated floor profile is its true H, not a temporary competing state.

### 3.1 Inner persistent jump trees

Represent a nondecreasing P-Lipschitz profile by its base F(0) and persistent complete binary segment tree over jump positions 1..m, padding with zero jumps as needed. Each node stores mass (sum of jumps), handles of two children. Intern leaves by exact real jump weights and internal nodes by child handles; use deterministic balanced dictionaries. An absolute label includes cap interval and handle; additive profile constants are not part of the label.

Uniform constant add only changes base. For max of two profiles with one crossing (strict winner prefix, other suffix), compare values at aligned subtree endpoints using masses and offsets. Descend one path to locate transition. Reuse whole prefix/suffix subtrees at their original locations; compute the single boundary jump from the two retained values. This takes O(H) operations and new nodes, H=ceil(log_2(N+1)); all jumps remain [0,P], since max preserves monotonicity and Lipschitz bound. Fully equal, entirely winning, or single-cap cases are trivial. Exact interning also permits first differing jump comparison on a suffix interval in O(H): clip boundary, skip equal handles, descend mismatch.

### 3.2 Outer persistent floor tree and collapsed lazy update

Use a complete segment tree on floor a in 0..m, padding with duplicates at m if needed. All true profiles are ordered pointwise by floor: lowest floor maximum, highest floor minimum. Store each node's current actual extreme profiles. Its children may be stale at its last sync. A sequence of uniform band operations is pointwise a map f -> max(f+U,V), because composing constant add and constant-profile chmax has this form. Let old minimum at sync be m0; current actual minimum m*=max(m0+U,V). For EVERY stale member f>=m0,

    max(f+U,V)=max(f+U,m*).

Therefore keep only total pending constant U and actual current min profile m*, no separate V. Pure adds also satisfy this identity. If no pending operation, U=0 and m*=m0, giving identity. Updating a fully covered node computes true updated extremes via one-crossing splices, adjusts U by the added constant, and stores them. For partial cover, push the collapsed map to children first. To push to any stale extreme f, its final f_new=max(f+U,m*) is an actual current floor profile, whose floor is no higher than that of m*. Hence f_new-m* is nonnegative and nonincreasing in cap by Section 2. Strict f+U>m* equals strict f_new>m*: a prefix. Thus push has one-crossing splice even if stale comparison signs on ties are otherwise troublesome. Add U to each child's pending additive tag; child min becomes the computed actual updated min. Reset parent's pending tag after synchronization. Reassemble extreme pointers from children. Path-copy all modified nodes for persistence. No chronological update can create a floor-order inversion because every processed floor's band update is exactly its final new-column H, and uniform pushes are justified by final profiles within the covered node.

A subtlety: while processing a column by descending disjoint bands, global mixture of processed H and unprocessed O need not satisfy Monge across the boundary. Do not invoke cross-boundary comparisons for this mixture. Every full-node update lies wholly in an unprocessed band and compares its old extreme with a genuine higher-floor candidate for the completed column. Every older pending tag pushed within an untouched band refers to profiles at its last completed uniform operation, where its full floor interval is homogeneous in processed status. A node covering both processed and unprocessed bands is touched only as a partial ancestor; push it before the first partial update, and leave its pending tag reset after rebuilding. Subsequent pushes of reset nodes are identity and can be skipped. Store extremes by floor indices even in the mixture; they are required as pointwise min/max only when a node is homogeneous, tagged, or in completed snapshot. This invariant follows directly from disjoint band partition and initial reset after partial descent.

Range add+chmax of one band touches O(H) canonical nodes and ancestors; O(H^2) elementary operations/new inner nodes. Extracting an old singleton source (immutable old root) applies at most H collapsed tags bottom-up, each O(H), and can create temporary exact inner roots; include these in operation bound. Store every completed column's outer root.

### 3.3 Extracting a left profile WITHOUT new labels

At a snapshot, to get floor a, follow its outer root-to-leaf path, reading stored actual minimum profile m_i and pending U_i at each ancestor. Each tag is f -> max(f+U_i,m_i); composition with the leaf profile therefore expands to a maximum of at most H+1 actual stored profile roots plus scalar offsets. Explicitly each stored m_i receives only the sum of pending constants above it, and the leaf gets sum of all pending constants. Reset/identity tags can be omitted. This exact expression requires only O(H) reading/offset work and does not create any new inner labels. It is the main reason guide preprocessing counts the stored history labels rather than all (x,floor) pairs.

For a right profile, when explicit jump comparison is needed, apply tags bottom-up to actual stale child profile; each completed synchronization state satisfies the true comparison with the historical node minimum, so each splice O(H), total O(H^2). Normalize G by scalar translation only; jump root unchanged.

### 3.4 Baseline shared initialization

For the empty word F_a(t)=-P(a-t)_+ at all caps. Build all m+1 baseline inner roots (P-jump prefix through a, then zeros) and one outer tree once globally in O(mH) elementary work/space; all cut histories share it persistently. Do NOT rebuild or scan it at each cut.

A baseline inner label has at most one transition P->0. It needs no prebuilt guide: when added to a reflected right G, whose reversed increments lie in [-P,0], the contest score is nondecreasing through P-jump part then nonincreasing through zero-jump part. Max at breakpoint, with smallest-max tie handled by binary search in first monotone part. Cost O(H^2) given cap-value reads O(H); all-0 and all-P included. This rule applies to any such label, regardless origin. Each newly allocated nontrivial label in a history has all descendants either allocated previously or shared baseline, hence number at absolute locations is O((events+1)H^2), not O(m) per cut.

## 4. Fractional floor interpolation with multiple rewards in one row

This resolves the obstacle that would prevent directly applying the unit-letter guide argument to multiple diagonals or horizontal bands.

For fixed current X, adjacent floor y,y+1, put G0=G_{X,y}, G1=G_{X,y+1}. By the planar lemma, G1-G0 is nonnegative and nondecreasing (it is zero for t<=y). Set D=max_t(G1-G0), attained at cap m. If D=0 profiles coincide. Otherwise define, for 0<=theta<=D,

    G_theta(t)=max(G0(t),G1(t)-D+theta).

These are conceptual fractional profiles only; endpoints G0,G1 exact. Each site score in a contest with fixed left term is max(A_t,B_t+theta), a two-branch form. This does not require rational weights or expansion into copies.

**Fractional valley lemma.** Compare any future earlier/equal X'<=X and integer floor y' against G_theta. Difference G_{X',y'}-G_theta is a valley. If y'>=y+1, it is min of two nondecreasing differences from the planar lemma, hence nondecreasing.

For y'<=y, on caps t>=y, G_theta is the best physical path from either adjacent floor y or y+1 at column X with a distinct constant source bonus (the normalizing constants and -D+theta). At cap t=y the y+1 option is infeasible; its artificial continuation value Py-D+theta<=Py cannot improve G0, so ignore it. In a three-cap valley test, paths Q1,Q3 for the interpolant may start at different adjacent floors, but future path P2 has an INTEGER boundary vertex at X. It lies <=y or >=y+1. In the first case it lies below/equal Q1 and must intersect it toward its higher terminal; in second it lies above/equal Q3 and must intersect it toward its lower terminal. Swapping preserves each option's starting bonus because both starts stay fixed. Thus difference is valley on t>=y. On t<=y current interpolant is Pt, independent of theta; below both floors difference zero, then nonincreasing through y by the jump bound. Join to the valley. This proves claim globally. The argument uses exactly adjacency of *integer* floor rows and unit-column crossing arcs.

Reverse site coordinate s=m-t in a contest. With smallest-site tie rule, winners are separately nonincreasing as history length row x or floor y increases. For three sites i<j<k, if at a row/floor (integer or fractional) score(j)<=score(i), score(j)<score(k), a future integer query with row no smaller cannot have j winner: to strictly beat i and at least tie k, j must gain strictly more than both, contradicting valley. This holds at fractional current y by the preceding lemma.

Consequently a site skipped by the integer floor winner change from k to i<j<k cannot win at any equal/later row. Proof using the two-branch interpolation: at theta=0 smallest constant maximizing site is k and at theta=D smallest increasing maximizing site i. More explicitly: if smallest constant maximizer c and smallest slope maximizer s coincide, no winner change. Otherwise winner can only be c before the global branch crossing and s after, ties choosing the smaller. Since winners change from k to i<k, c=k,s=i, with crossing theta*=max A-max B in (0,D] (at theta=0 crossing tie would already pick i). At theta=0 score(j)<max A since j<k, so A_j<max A. If B_j<max B, at theta* j loses to both i,k, forbidden by strict bracket. If B_j=max B, choose theta just below theta* with max B+theta>A_j; j ties i or loses to it but loses strictly to k. Same bracket, so no future revival. Missing or tied constant branches are handled by smallest winner rule. Thus all skipped sites eliminated, with no per-cell weight assumption.

## 5. Guides for any fixed absolute left jump label

Build balanced index tree on columns. Each query with l<r finds its separating index cut X, between columns l and r. At that cut store left histories of suffix columns ending at X, and right histories after reversing x and y in varying prefixes from X. Each uses backwards floor-profile construction of Section 3. Total non-baseline events across cuts O((n+M+K)H); baseline shared globally.

Every path splits at some height t in [a,b] on cut column X:

    optimum = max_{a<=t<=b} (F_left,a(t)+F_right,m-b(m-t)),

where F_right is the reflected prefix history. Vertical motion along cut can be assigned to either side; every path has such a split vertex. Conversely concatenate any pair. Replace right by G only for choosing winner: translates score by constant independent of t.

For left query profile use Section 3.3 maximum of O(H) stored roots plus offsets. For each root decompose legal site interval [a,b] intersect [1,m] into O(H) aligned inner jump-tree nodes, each fixed absolute label with its own local additive base. Site t=0 if legal is considered explicitly. For a label on [s,e], left term f(t) is normalized prefix jump sum inside that label; all score constants can be restored afterward. The contest over its fixed sites I=[s,e] is

    f(t)+G_{x,y}(m-t),  t in I,

with current right history row x and floor y. This direct interval decomposition avoids the bonus/clamping trick of the earlier range-LIS proof. All sites are legal for the actual query. Guide construction can nevertheless probe any integer right floor because G continuations are defined everywhere.

### 5.1 Activity and direction, independent of weight magnitudes

A consecutive site block J=[a0,c0] is active at row x if some integer floor winner on full I lies in J. Active row set is an interval. Find first candidate row e with winner at floor m <= c0 (monotone). For any x>=e find first integer floor y with winner <=c0; active iff winner>=a0. If failure at y=0, monotonicity rules out all later rows. If failure at y>0, adjacent winners skip every site of J, so Section 4 rules out all later revival. Bisection finds first failure row f; cost O(H^2) exact winner probes. Store for active interval [e,f) witness winner t at final row x'=f-1 and a floor y' attaining block.

Direction test at query active row x<=x': let g'=G_witness, g=G_query, D=g'-g valley. At s0=m-t, inspect first differing jump of g' vs g strictly after s0. If g' jump smaller, D falls below D(s0) somewhere to the right in cap coordinates, so by valley all caps <=s0 have D>=D(s0). Right-of-t sites gained at least as much as t to witness and did not beat t there; none can beat t at query (ties prefer t). Thus winner<=t. Otherwise first change is rise, or equality throughout, so D>=D(s0) on all caps>=s0 (a strict increase cannot be followed by a decrease in a valley). Smaller sites gained at least as much as t and lost strictly at witness; they lose at query. Thus winner>=t. Compare first jump via exact interned handles O(H). Right profile explicit extraction O(H^2) once per probe/query, witness roots retained. Score read O(H).

### 5.2 Guide schedule

Use the same guide recursion as WEIGHTED-RECTANGLE-LIS.md Section 6 (Hexagon ranges). For a nontrivial absolute label height d, choose stride h and recursively expose h levels of binary interval tree, stopping early on trivial labels (Section 3.4). Store each exposed node's activity interval in contest on original I; terminal sublabels have their own smaller solver and witness if active. Construct immediate child solvers first, so any exact winner probe on I calls both immediate child solvers and compares their winners, no circular dependence.

Lookup maintains a current guide node and one pending smaller solver (initially constant first site). At each internal node, if left child inactive descend right. Else find rightmost active left terminal by activity tests; apply its witness direction. Leftward: descend left and retain pending. Rightward: descend right, replace pending by that terminal's solver. Invariant: full winner is either in current interval or is pending solver's winner no later than current interval. Inactive children excluded; direction excludes entire opposite side except possible boundary winner in the last active terminal; later left terminals inactive. If global winner lies in terminal, it is local smallest winner too. At final terminal query its own smaller solver plus pending and compare. At most two recursive smaller calls; O(H^2) other elementary work. See cited weighted range note for same invariant, detailed edge/tie conditions.

A guide exposes O(2^h) nodes; per activity/witness O(H^2) probes, each gathers one right profile O(H^2) and invokes two already-built immediate child solvers with cost Q_child. Extra construction O(2^h H^2 (H^2+Q_child)). For trivial baseline-derived labels use O(H^2) direct monotone/unimodal lookup; no guide.

Let q=ceil(log_2(H+2)), k=ceil(H/q)+q. Partition heights 1..H bottom-up into <=q groups of lengths k,k-1,... (truncate last); a label in group j uses stride k-j, reaching earlier group or trivial. Then Q_j<=2Q_{j-1}+O(H^2), Q_j=O(H^2 2^j)=O(H^3). Immediate children may be in same group but already constructed by increasing height, so per-guide build O(H^4 2^k). Number nontrivial absolute left labels across cuts O((n+M+K)H^3). All baseline subtree labels are handled directly; new ancestors reuse absolute descendants, don't create unseen copies. Total H^8 2^k factor conservative incl balanced interning dictionaries O(H) and all history/probe memory (and baseline O(mH)). This is N^{1+o(1)}.

A query reads O(H) left stored components, each has O(H) canonical labels in legal interval. Extract current right profile O(H^2) and normalize scalar. Call each label solver O(H^3) elementary lookups; restore left base/component offset and invert right scalar normalization for exact scores, compare all sites, subtract per-column shift. With dictionary overhead and scratch rollback, O(H^7) safe. No query needs a newly constructed left guide or floor-dependent labels. Temporary right extraction can be interned then rolled back; retain only prebuilt witness roots. All exact IDs fit O(log N) bits.

We can extract a full path by recursively choosing optimal cut height from value query and solving both halves (base column selects horizontal/diagonal plus vertical movements). O((r-l+1)polylog N + output vertical-arc count) witness bound; base column band/diagonal max over legal height interval can use static range maximum over descriptors, O(log N). For zero horizontal reward and sparse matches, zero-score subrectangles can be traversed without listing zero edges, yielding selected-positive-diagonal witness O((k+1)polylog N) with k selected matches.

## 6. Relation to the other results and primary sources

- Alexander Tiskin, Semi-local string comparison: algorithmic techniques and applications, Mathematics in Computer Science 1(4), 571–603 (2008), DOI 10.1007/s11786-007-0033-3; extended monograph arXiv:0707.3619. Standard semi-local boundary viewpoint, unit-Monge algorithm and concatenation.
- Alexander Tiskin, Semi-local longest common subsequences in subquadratic time, Journal of Discrete Algorithms 6, 570–581 (2008), DOI 10.1016/j.jda.2008.07.001.
- Gawrychowski, Gorbachev, Kociumaka, Core-Sparse Monge Matrix Multiplication (arXiv:2408.04613, ESA 2025): weighted core context and weighted range-LIS open question.
- Korogi, Near-Linear Preprocessing for Range Weighted LIS Queries (arXiv:2610.20983): earlier weighted one-dimensional interval oracle.
- Hexagon, arXiv:2612.06589v1: two-dimensional range LIS, guide activity/lookup and size/query tradeoff. Here those geometric guides are reused after proving new augmented profile and fractional floor lemmas for weighted planar paths.
- SPARSE-WEIGHTED-SEMILOCAL-ALIGNMENT.md: direct O((n+m+M+K)log² N) semi-local grid method. The present theorem is a different arbitrary-rectangle data structure using nearlinear N^{1+o(1)} resources and polylog query.

Primary references for arbitrary substring-substring LCS exist (e.g. Yoshifumi Sakai, A data structure for substring-substring LCS length queries, Theoretical Computer Science 911, 41–54 (2022), DOI 10.1016/j.tcs.2022.02.004), and unit match rectangle-LIS already reduces to geometric LIS. The specific general sparse arbitrary-real reward-band oracle above is not claimed from those sources. The result's actual parameter is sparse input size N, not merely string length in a dense match model. Independent novelty and full proof review remain appropriate before external manuscript claims.

### Focused sanity check

1,500 random grids through 7 by 7 with many arbitrary horizontal rewards and multiple diagonals per column: exact integer array recurrence, all raw floor ordering/decreasing differences and P-jump inequalities, 748,935 integer nested-history valley comparisons and 2,475,736 fractional-profile comparisons at theta=0,D/3,2D/3,D passed. Rewards multiplied by 3 for exact fractional tests. An initial floating-point-only run showed a roundoff-level false strict valley violation, corrected by exact scaled integer testing. This supports but does not replace the preceding proofs.



## 7. Corollary: sparse vertical weights and obstacles
# Sparse vertical weights and obstacles: direct potential extension

This addendum applies to both SPARSE-WEIGHTED-SEMILOCAL-ALIGNMENT.md and SPARSE-WEIGHTED-RECTANGLE-ALIGNMENT.md.

Let vertical reward v_x(h) be the arc (x,h)->(x,h+1). It is specified by base values v_0(h) (m numbers) plus L supplied changes Delta_x(h)=v_x(h)-v_{x-1}(h), combining duplicates. All numbers arbitrary real. This includes sparse arbitrary nonzero vertical edges: input listing L0 nonzero entries at (x,h), default zero, produces at most 2L0 changes with boundary entries in v_0.

Use potential phi(x,y)=sum_{h<y} v_x(h). Reweight every arc u->v by w'(u,v)=w(u,v)+phi(u)-phi(v). Transformed vertical reward zero. For horizontal edge (x-1,h)->(x,h), c'_x(h)=c_x(h)-sum_{z<h}Delta_x(z). For each x, this is a piecewise constant function with at most old horizontal band boundaries plus number of vertical changes at x. Thus total transformed horizontal descriptors O(K+n+L). Supplied diagonal (x-1,h)->(x,h+1) similarly gets transformed weight, still exactly M supplied cells. Offline sorting the L changes by x and using a Fenwick tree of vertical weights computes potentials at every diagonal endpoint in O((n+m+M+L)log N), including the base. The potential at arbitrary query endpoint is base-prefix plus 2D orthogonal prefix sum over change events with (column<=x,height<y), O(log² N) query by standard range tree or persistent prefix sums, O((m+L)log N) setup/space. Original distance is transformed optimum +phi(target)-phi(source). Hence previous algorithms apply with N=2+n+m+M+K+L, unchanged exponents. Signed horizontal/diagonal weights are normalized by the existing constant shift per column.

This also turns the static arbitrary-rectangle theorem into a sparse monotone-grid exact distance oracle with sparse missing horizontal/vertical edges and arbitrary sparse diagonal arcs. Complete each missing horizontal/vertical edge at reward -Q, where Q>2R and R bounds absolute score of any path using only genuine arcs (e.g. maximum path length times maximum absolute genuine weight, or sum absolute sparse rewards). Any path using a missing arc has score <=R-Q<-R, whereas any allowed path has score >=-R. Thus report unreachable iff computed original optimum <-R. Missing horizontal isolated cells are extra band boundaries; missing vertical penalties are sparse vertical nonzero entries. Sparse forbidden vertices remove incident arcs (and check query endpoints). For shortest paths negate all genuine weights before applying longest-path oracle; the missing-edge completion still uses negative reward. This covers comparable monotone grid endpoints, not unrestricted planar shortest paths, and the input size includes all sparse changes/obstacles.

More general vertical weights given by piecewise-constant bands along y in each column can yield piecewise-affine transformed horizontal rewards. That case is not automatically included by this addendum: varying affine slope changes the within-band maximizer floor. Arbitrary affine gap-open penalties likewise require different state geometry; in fact simple gap scoring with no matches and fixed nonzero horizontal length already violates the anti-Monge inequality at the zero-vertical-length boundary, so the current planar exchange is not directly applicable.



## Related-work correction (Dec 26, follow-up search)

Jaehyun Koo and Dario Moschetti, Near-Linear Time Maximum Weight Clique for Objects Inscribed in a Circle, arXiv:2611.37563v1 (27 Nov 2026), https://arxiv.org/html/2611.37563v1, already proved the weighted compatible bichromatic quadrant structure (Theorem 6), interval variant including weighted range LIS (Corollary 8), and O(n log^2 n) weighted circle/circular-arc/clique (Corollaries 2–3), more generally circle trapezoids and polygon-circle graphs (Theorems 1 and 4). Their Section 5 Lemmas 20–21 and the persistent outer segment tree implement exactly the scalar range-add and true-min chmax collapsed lazy primitive independently rediscovered here. Credit their prior algorithm; do NOT claim novelty of that primitive or those previously solved bounds. Their Sections 1.1 and 1.3 explicitly state that a subquadratic weighted core-size bound was not known, and mention the O(n) WLIS core question. The structural core bound and explicit extraction via newly created absolute jump values here are separate contributions, as are the general sparse weighted alignment transitions with many diagonals per column / horizontal reward bands, and the arbitrary rectangle oracle via normalized planar valley, adjacent-floor interpolation, and stored-root component decomposition. Cite Koo–Moschetti for the lazy technique in all manuscript uses.

Focused primary-source comparison found Tiskin's rational fixed-score expansion and unit-Monge results, Gawrychowski–Gorbachev–Kociumaka (ESA 2025, arXiv:2408.04613) core-sensitive multiplication, Gorbachev–Kociumaka (STOC 2025) integer-cost core bounds O(W times perimeter), Gorbachev (arXiv:2610.01311v2) approximation schemes for general arbitrary-real dense boundary cores, Carmel–Tsur–Ziv-Ukelson (CPM 2016, DOI 10.4230/LIPIcs.CPM.2016.17) almost-Monge nonplanar bridge extension with bounded integer costs/dense-grid time, and Sakai (TCS 2022, DOI 10.1016/j.tcs.2022.02.004) quadratic-time unit substring-substring oracle. No identical sparse arbitrary-real explicit supplied diagonal plus horizontal-band model theorem was located in this follow-up search. Claim the actual scope, not subquadratic for dense full edit-distance input.
