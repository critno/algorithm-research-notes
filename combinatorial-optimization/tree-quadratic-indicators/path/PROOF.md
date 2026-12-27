# Exact quadratic optimization with indicators on a path in O(n log n)

Research note, 2026-12-27. This concerns a continuous-variable mixed-integer optimization problem with unary indicators; it is not integer-valued convex cost flow.

## 1. Result and comparison

Input: an n×n symmetric positive definite tridiagonal matrix Q, arbitrary real vectors c,λ. Solve exactly

    min_{x in R^n, z in {0,1}^n}  (1/2)x^T Q x + c^T x + λ^T z
    subject to x_i (1-z_i)=0 for all i.

The support graph of Q can be a union of paths; solve each component separately. There is a deterministic algorithm in O(n log n) real field operations/comparisons and square roots of nonnegative reals, with O(n log n) words, returning a global optimal x,z and exact value. No margin, condition number, or real magnitude bound is required. The conservative version with a segment tree for range Gaussian transforms is O(n log² n) with the same asymptotic storage. Rational inputs yield a rational optimal witness and value of polynomial bit length. Intermediate breakpoint/algebraic comparisons have bounded algebraic degree and polynomial coefficient bit lengths (details §10). Square-root comparisons are essential to the stated real model, not addition/comparison-only.

Prior work:
- A. Bhathena, S. Fattahi, A. Gómez, S. Küçükyavuz, *A parametric approach for solving convex quadratic optimization with indicators over trees*, Mathematical Programming 218 (2026), 291–336; online publication May 2025. https://arxiv.org/abs/2404.08178 and publisher full text mirror https://d-nb.info/1370796560/34. Their Equation (9) is the scalar subtree DP/conjugate recurrence; Proposition 1 proves a consistent function's conjugate has at most N+2 quadratic pieces; Algorithms 1/2, Theorems 1/2 give O(n²) time and memory on paths and general trees. Their Algorithm 4 (Theorem 3) is a linear-time monotone-stack computation of one conjugate, potentially scanning O(n) at each step. This earlier recurrence, piece structure and convex-conjugate insight are fully credited.
- Their earlier graph-decomposition path approach, arXiv:2110.12547, https://arxiv.org/abs/2110.12547, is a different polynomial-time exact algorithm.
- Same authors, *Solving Convex Quadratic Optimization with Indicators Over Structured Graphs*, arXiv:2603.02103 (March 2026), https://arxiv.org/abs/2603.02103 and https://optimization-online.org/wp-content/uploads/2026/03/Tree_Decomposition_oo.pdf. Their near-linear/linear bounds on broader structured graphs depend on width, volume growth and a suitable margin parameter; the present path theorem does not assume a margin.
The new mechanism is a time-persistent kinetic envelope: certificate a local triple once against all future Gaussian elimination transforms, so a step need not scan every extant quadratic branch. Targeted primary-source screening did not find the same unconditional near-linear worst-case bound on arbitrary SPD tridiagonal Q. This is not a claim for general trees or graphs.

## 2. Normalize and reduce to convex conjugate envelopes

Inside a connected path component, fix signs of x_i successively so every off-diagonal Q_{i-1,i}=-w_i<0 (w_i>0); a diagonal ±1 congruence preserves SPD, solve with the correspondingly signed c, undo at the end. Let d_i=Q_{ii}>0, set w_1=1 as a dummy. When λ_i≥0, minimizing over z_i gives penalty λ_i 1[x_i≠0]. If λ_i<0, choose z_i=1 always, so penalty is the constant λ_i, even when x_i=0.

Let f_i(x) be the optimal objective of the prefix 1,…,i when x_i=x, counting its penalty; let F_i=f_i* (ordinary convex conjugate even though f_i can be nonconvex). Set F_0=0 on R. Because every principal submatrix of Q is SPD, all restricted problems are coercive and optima attained. The prefix recurrence gives

    g_i(x)=d_i x²/2+c_i x − F_{i-1}(w_i x);
    f_i(x)=g_i(x)+λ_i 1[x≠0]   if λ_i≥0,
           g_i(x)+λ_i            if λ_i<0.

Consequently define the operator

    T_i F(y) = sup_x [ F(w_i x) + y x −d_i x²/2−c_i x ] −λ_i.

For nonnegative λ_i,

    F_i(y)=max{ F_{i-1}(0),  T_i F_{i-1}(y) };

for negative λ_i simply F_i=T_i F_{i-1}. This holds also for λ_i=0; the constant then cannot create an open active interval because the unrestricted conjugate is already at least −g_i(0). These are the scalar equations of the earlier DP. Our algorithm accelerates repeated exact conjugate transformations.

Every F_i is the upper envelope of finitely many convex quadratic functions, each corresponding to a prefix support pattern (or the constant for x_i=0) and obtained by exact Gaussian elimination. F_i is finite and convex. Every branch transformed by T_{i+1} becomes strongly convex: fixing its prefix support and allowing x_{i+1} yields a SPD principal quadratic system, whose Schur complement is positive; the resulting quadratic coefficient in the conjugate is the reciprocal of that Schur complement (possibly plus an existing positive quadratic term after a multistage transform). At a one-step transform, the coefficient d_i−w_i² a of the scalar maximization is positive for every stored child quadratic of coefficient a. This is the same SPD fact used by Bhathena et al., Lemma 1.

We store only the active open intervals of F_i, in increasing argument order, with their quadratic polynomials. Equal adjacent polynomials are coalesced and singleton active intervals need not be stored (continuity covers their values and some neighboring branch provides a valid argmax). Nonadjacent equal polynomials may occur; these are distinct occurrence records. An occurrence has a permanent ID and birth time, and can be clipped/split with new IDs.

For distinct adjacent active polynomials q_L,q_R at a stable prefix boundary, q_R−q_L changes from negative to positive at that boundary. Its degree is ≤2 and it has exactly one root with positive derivative; this uniquely specifies the breakpoint by a quadratic formula. In particular F has a genuine upward derivative jump there. Horizontal affine constant branches are included; adjacency is still a crossing of different quadratics.

## 3. Constant-size Gaussian range transform

After changing variable t=w_i x (w_i>0), T_i has the kernel representation

    (T_i F)(y)=sup_t [F(t)+K_i(t,y)],
    K_i(t,y)=−A t²/2+B t y+E t+G y²/2+L y+D,

where
    A=d_i/w_i², B=1/w_i>0, E=−c_i/w_i,
    G=L=0, D=−λ_i.

For any consecutive range s+1,…,v, compose **only** these T operators, ignoring the newly inserted max constants (which are dealt with as separate records). The range transform T_{s,v}=T_v∘…∘T_{s+1} has a kernel of the same form with B>0. Eliminating intervening continuous variables is exactly a Schur complement of a SPD path principal submatrix. Explicitly for kernels K1(t,z), K2(z,y), the expression depending on z in their sum is −(A2−G1)z²/2 + (B1 t+L1+E2+B2 y)z. The difference A2−G1 is positive because it is the Schur-complement diagonal of the internal variable in a SPD subproblem. Maximizing in z gives:

    A=A1−B1²/J,        B=B1 B2/J,
    E=E1+B1(L1+E2)/J,  G=G2+B2²/J,
    L=L2+B2(L1+E2)/J,  D=D1+D2+(L1+E2)²/(2J),
    J=A2−G1>0.

This already supports O(log n) range transforms by a segment tree of constant-size kernels. The positivity also holds if the input at time s is any full active quadratic q of F_s: q(t)=a t²/2+b t+c0. The coefficient A−a is strictly positive for T_{s,v}, since allowing the full support associated with q together with the future continuous variables is a principal SPD system; optimizing out the eliminated variables gives this positive curvature in t. For a constant record a=0 this is immediate.

### O(1) arbitrary range by invertible affine lift

For a kernel K and a differentiable quadratic branch with marginal p=f'(t), its free maximizing input t and output marginal z=(Tf)'(y) obey

    y=(A t−p−E)/B,       z=G y+B t+L.                  (1)

This is an invertible affine map (t,p)→(y,z) with determinant 1. The corresponding function value changes by
    f_out = f_in + K(t,y),
which is f_in plus a fixed quadratic polynomial in t,p after substituting y from (1).

Represent this map as an ordinary invertible 7×7 matrix on the lifted coordinates (t²,tp,p²,t,p,1,f_in). Squaring/multiplying the affine output coordinates yields the upper six rows, an invertible representation of the affine map on polynomials of degree at most two (the inverse affine map induces its inverse). The last row has coefficient 1 on f_in, plus the quadratic polynomial K. Thus the full matrix is invertible. Composition corresponds to matrix multiplication; maximizing each eliminated internal variable is exactly its first-order stationarity equation, which is valid by the SPD positivity proved above.

Precompute prefix products M_v=M(K_v)…M(K_1) and their inverses (constant-dimensional Gaussian elimination). Range s+1,…,v is M_v M_s^{-1}, O(1) field operations. Read its affine map rows as

    y=u11 t+u12 p+u13,
    z=u21 t+u22 p+u23.

Comparing (1), recover B=−1/u12>0, A=B u11, E=−B u13, G=u22/u12, L=u23−G u13. To recover D, evaluate the last row on t=0,p=−E,f_in=0; then y=0 and f_out=K(0,0)=D. This yields every needed range kernel in O(1) operations. For zero-length ranges just retain the original polynomial/record; no kernel is needed.

A record born at time s stores its exact quadratic polynomial q. At any later time v its full polynomial Q_v=T_{s,v}q is computed from the range kernel in O(1): letting J=A−a>0,

    Q_v(y)=G y²/2+L y+D+c0+(B y+E+b)²/(2J).         (2)

This representation incorporates all later global −λ_i shifts. No record's coefficients are explicitly rewritten at every stage.

## 4. Ordered restricted candidates are pseudolines

Let q_i be the exact polynomial on an open active occurrence interval I_i=(l_i,r_i) of F_s at a stable time s. Treat its restriction to the closed interval as a function with value −infinity outside. Distinct records have ordered, non-overlapping interiors; their closed intervals may have a common endpoint or a positive gap if we select a subsequence. For a future stage v>s, with no further max insertions in the selected transform, define

    H_i^{s,v}(y)=sup_{t in [l_i,r_i]} [q_i(t)+K_{s,v}(t,y)].

Its unconstrained input maximizer is (B y+E+b_i)/(A−a_i), and restricted maximizer t_i(y) is its clamp to [l_i,r_i]. Infinite endpoints are permitted. Thus H_i consists of at most three explicit quadratic pieces, has derivative

    (H_i)'(y)=G y+L+B t_i(y),

and each candidate evaluation and piece restriction is O(1). Even when q_i is constant, A−a_i>0 ensures a unique maximizing input.

For occurrence i<j with intervals ordered, t_j(y)≥t_i(y). The difference H_j−H_i is strictly increasing for all y:
- if the intervals have a positive gap, immediately t_j>t_i;
- if they touch at a0, they were adjacent genuine distinct active polynomials at snapshot s, so q_j'(a0)>q_i'(a0). Both optimizers can equal a0 only if B y+E≥A a0−q_i'(a0) (left interval upper clamp) and simultaneously B y+E≤A a0−q_j'(a0) (right interval lower clamp), which is impossible.
Their difference tends to opposite signs as y→±infinity: to the left use an interior point strictly smaller than every point in the right interval, whose linear B y t term eventually beats any right-boundary clamped maximizer; similarly to the right. If the outer interval is unbounded, its unrestricted quadratic maximum only strengthens this inequality; the opposite interval has finite nearer endpoint. Therefore there is a unique crossover θ_{ij}^{s,v} of the two candidates, and i wins to its left, j to its right. Compute it in O(1) operations plus square roots by enumerating the O(1) overlap intervals of the at most three quadratic pieces, solving equality and identifying the unique valid root. No numerical bisection in the actual algorithm.

For ordered triple i,j,k, j is everywhere dominated by max(H_i,H_k) exactly when

    theta_ij >= theta_jk.                            (3)

Otherwise j strictly beats both between these crossing values. More generally an ordered family of restricted candidates has the usual pseudoline stack property: if all successive crossovers are strictly increasing, each candidate wins on the interval between its adjacent crossovers, by transitivity of the ordered pairwise inequalities. The first and last win at their extremes. Thus if any member of a remaining ordered list is not a strict winner over any open interval, some consecutive triple satisfies (3). This uses no assumptions on polynomial differences outside the restricted domains.

### Why a full polynomial suffices in the actual profile

At a stable time t the true F_t is its ordered envelope of active quadratic polynomials, convex and continuous. Applying T_{t+1} to the max equals the max of the transforms of the restricted active pieces, since they partition the full function. An input maximizing t at an old finite breakpoint between two distinct active polys cannot occur: the maximized expression F_t(x)+K(x,y) has a strictly upward jump of its one-sided derivatives there; a local maximum would require left derivative≥0 and right derivative≤0, impossible. Thus every globally winning transform attains its maximum strictly inside an old active interval, and its value on the resulting open winning interval is exactly the full transformed polynomial (2). By the pseudoline property, the surviving order of occurrences is a subsequence of the old one; no extra occurrence is created by a T step alone.

If the same polynomial occurs twice with a positive-width gap where the envelope is strictly higher, the transformed full polynomial cannot have its two occurrences become adjacent: at all outputs for which its unique unconstrained input optimizer lies inside that gap, the true transformed envelope strictly exceeds it. Such outputs form a nonempty interval because (B y+E+b)/(A−a) is strictly increasing. If both occurrences survive, that gap separates them. Identical adjoining records can be merged in a canonical representation; in the above recurrence a genuine positive-width constant insertion never produces an adjacent duplicate, because every transformed previous polynomial is strongly convex whereas the new one is constant. Singleton winners are ignored.

This also provides the lineage rule: for a record whose identity survives from snapshot s until stage t, its full polynomial is the range transform of its polynomial at s. At every point inside its current active occurrence interval, the *restricted transform from its snapshot interval* equals the true F_t. Indeed this holds at s; a later winning occurrence has its unique previous optimizer in its own old active interval, so inductively achieves the same value via its snapshot restriction. Other max insertions only raise the envelope; retaining an occurrence on some interval preserves this equality there. At its finite boundary the equality follows by continuity. If an insertion trims or splits an occurrence we create a new ID at that stage, so the lineage for valid old records is never ambiguous.

## 5. Kinetic certificates: one event per newly formed triple

A certificate is associated to three current consecutive record IDs i,j,k and an integer snapshot stage s when their exact ordered active intervals were known. Normally s is the current stable stage. During next-stage deletion cleanup it will be the preceding stable stage; the three source intervals may then have gaps because some intervening records have just been removed. §4 only requires ordered disjoint interiors, so this is allowed.

The certificate schedules the earliest future integer stage v>s at which (3) holds for their *snapshot-restricted* functions under T_{s,v} with all intervening max insertions omitted. The future T operators are known from input. This failure predicate is monotone:
if H_j^{s,v}≤max(H_i^{s,v},H_k^{s,v}) pointwise, then every subsequent T preserves the pointwise inequality and commutes with maximum,

    T(max(h,g))=max(Th,Tg),

as an immediate property of the supremum definition. The range composition identity therefore makes failure permanent for that fixed certificate. This is not an analogy to geometric motion; it is an exact monotone domination statement between entire functions. Binary search the integer stage from current/next stage through n, or use n+1 if never fails. Each test computes one range kernel and two restricted crossovers of §4 in O(1), so certificate construction O(log n). If using only segment-tree range kernels, cost O(log² n).

Store scheduled events in a min-heap by integer stage. An event is valid only while the three record IDs remain consecutive in that order and the certificate generation is unchanged. On any adjacency change make new certificates for newly formed triples and invalidate destroyed triples. If same IDs become consecutive again after a temporary neighbor insertion, their generation is updated. Old invalid heap entries are simply ignored. The data attached to each certificate include exact three snapshot polynomials and intervals; they are O(1) records, no profile copy.

## 6. Critical proof: processing scheduled deletions is both safe and complete

The algorithm begins a stage v (v=t+1) with the exact stable profile at t. Conceptually apply one T_v to every previous restricted occurrence, giving the ordered pseudoline candidates G_r(y)=T_v(q_r|I_r^t)(y). Their maximum, before inserting the new constant, is the correct transformed value. We do not materialize all these candidates. A winner on a positive-length open interval is unique there except at isolated pair crossings; its maximizing input lies strictly inside its own old interval by §4.

We process every valid heap event with scheduled failure ≤v. When event for triple i,j,k is valid, remove its middle record j. The following argument proves that every such removal is safe even if several events fire together, and that processing all of them leaves exactly all genuine active occurrences.

### Soundness, including simultaneous deletions

First suppose the event was created during current cleanup with snapshot s=t. The test is directly G_j≤max(G_i,G_k), so j cannot be a strict winner on a positive-length interval of the full one-step envelope.

For a preexisting valid certificate from s<t, the three records have retained their identities and consecutiveness up to the preceding stable stage t. Write H_i,H_j,H_k for their snapshot-restricted transforms T_{s,t}. By §4 lineage they equal the true F_t on their respective current active intervals and are at most F_t everywhere. At the actual previous i/j breakpoint both H_i,H_j equal F_t (continuity); hence that breakpoint is their unique crossover. Likewise for j/k. Therefore on the open current active interval I_j^t, H_j is strictly larger than H_i,H_k, and equals F_t there. Outside that interval H_j is dominated by H_i or H_k. The latter includes infinite ends and boundary ties.

A due certificate at v states T_v H_j≤max(T_v H_i,T_v H_k). Suppose for contradiction that G_j wins strictly on an open interval of the full one-step envelope. Pick any interior output y where it is the unique winning occurrence. Its unique optimizing input a lies strictly inside I_j^t (no kink can maximize). By lineage T_v H_j(y)=T_v F_t(y). For either neighbor H_i or H_k to achieve this value under T_v, its maximizing input must also be a global maximizing input for T_v F_t. This input is unique: y has a unique winning occurrence, each restricted quadratic maximization is strict concave. Hence that input must equal a. But both neighbor H functions are strictly lower than F_t at a. This contradicts due domination.

Thus a certified deletion never removes any record with a nonempty open strict winning interval in the actual full transformed profile. This argument refers to the full original one-step envelope at stage v, not merely the remaining candidates, and does not require the two witness neighbors to remain undeleted forever during the cleanup. Accordingly simultaneous events cannot create a cyclic removal of all winners. Ignoring isolated tie points is safe because the envelope is continuous and every such point is covered by neighboring surviving polynomial pieces.

### Completeness, including inherited certificates and newly adjacent triples

After processing all due valid events (and any new due events they generate), suppose a remaining record j is not a genuine open winner. The remaining G candidates still have the same full envelope, by soundness, and are an ordered family with unique pair crossovers. By §4 some consecutive triple i,j,k in the remaining list has G_j≤max(G_i,G_k). (If the list has fewer than three items, all its records win at an extreme; this case cannot arise.)

If the certificate for this triple was just created with snapshot s=t, its test fails at v directly, so it is due, contradiction.

Otherwise its valid earlier snapshot s<t has remained consecutive through stage t, and its H_i,H_j,H_k at stage t satisfy the same boundary relations used above. In particular,

    H_j ≤ max(H_i, H_k, q_j|I_j^t),

pointwise: on I_j^t equality with q_j; outside, domination by one of its two snapshot neighbors. Taking T_v and using monotonicity and commutation with max,

    T_v H_j ≤ max(T_v H_i, T_v H_k, G_j).

Furthermore H_i,H_k agree with their current polynomials on their respective active intervals, so T_v H_i≥G_i and T_v H_k≥G_k. The assumed one-step inversion G_j≤max(G_i,G_k) implies

    T_v H_j ≤ max(T_v H_i,T_v H_k).

Hence the earlier certificate's own failure predicate is true at v; by monotonicity and the binary-search deadline it also must be due. Contradiction. This proves that no inactive middle occurrence is missed by relying on old snapshot events.

### The previous-snapshot rule during cleanup

When an event deletes j, its neighboring record(s) may form new triples while the current stage profile is not yet fully cleaned. Do **not** attempt to compute their current active intervals. All those surviving records were present at the preceding stable stage t, whose persistent profile is accessible. Use their actual previous-stage polynomials and intervals as the new certificate snapshot s=t. They are ordered disjoint intervals, possibly with strictly positive gaps if deleted records formerly lay between. Binary search earliest failure from stage v onward; if it is v, immediately queue another current-stage event. The above soundness and completeness arguments exactly cover this case. Once all due events exhausted, every surviving record truly wins on an open interval of the transformed profile, and their breakpoints can be computed by the full-polynomial positive-derivative crossing rule. Thus the induction reconstructs the exact stable profile without scanning all records.

## 7. Inserting the zero-indicator constant

At stage v, obtain h=F_{v-1}(0) by a search in the previous persistent ordered envelope; this is precisely −g_v(0). Perform the deletion cleanup of §6 under T_v. The current profile equals Fbar=T_v F_{v-1}, before adding the optional indicator constant. For λ_v<0 no insertion is needed.

For λ_v≥0, F_v=max(Fbar,h). Because every q branch just transformed is strongly convex, Fbar is strongly convex and tends to +infinity at both extremes. Thus its strict sublevel set Fbar<h is empty or a single bounded open interval (L,R). If empty or singleton equality, ignore the constant. Otherwise:
- Find the minimum of Fbar by binary search on the monotone one-sided derivatives at its implicitly ordered breakpoints; within one selected quadratic use its stationary point, or the appropriate kink. The strongly convex envelope has a unique minimizer.
- On each side of the minimizer, binary search the active pieces by values at their breakpoints, monotone on that side. Solve the one quadratic equation defining the appropriate root L or R (exact roots of degree≤2). The tail pieces cover −∞/+∞, so locate both roots when the strict sublevel interval exists.
- Replace the entire open interval (L,R) by the constant h. Remove every fully covered record and create a new constant record. A partially covered end occurrence is replaced by a fresh ID with its current polynomial and truncated interval. If the new interval lies strictly inside one occurrence, replace it by two fresh exterior IDs and the constant. Dominance at boundaries follows continuity; both sides still meet at exact equality.
Each stage creates at most three new IDs (two boundary remnants and one constant). A discarded record is never reintroduced; a polynomial may recur through a new occurrence after splitting, but such IDs are counted fresh. Thus total IDs and total deletions over all stages are O(n). Rebuild certificates for all newly formed consecutive triples with any modified ID or adjacency, now from the current stable stage v. Existing triples whose adjacency and IDs unchanged remain valid. A trimmed occurrence always gets a new ID: certificates referring to its old larger interval are not silently retained. A constant insertion only affects a contiguous list interval, so the number of local adjacency changes is within a constant times the number of discarded/created records.

## 8. Data structures, work and persistence

Keep current records in a doubly linked ordered list for adjacency validation, and in a persistent AVL/BST ordered by immutable labels. A record stores its birth stage, birth polynomial and immutable order key. For a simple real-field implementation assign rational midpoint key between current exterior neighboring keys (end sentinels 0,1); inserting at most three records takes O(1) key operations each, bit length O(n). Keys remain unchanged in all persistent versions. Keep root for each stable stage. Path copying insert/delete takes O(log n) nodes; query predecessor/successor in any version O(log n).

In any stable version at stage t, the actual left/right boundary of record i is the equality root with positive derivative between its predecessor/successor full quadratics evaluated at t using (2). For outer record use infinite boundary. All active nonzero-length adjacent records have genuine distinct polynomial crossings, as shown. Hence the predecessor, successor, boundary values and candidate polynomial of any occurrence in any snapshot can be found in O(log n) (using O(1) arithmetic per boundary crossing). The ordered labels are only identifiers of order; they are not numeric breakpoints.

To locate profile piece containing argument y, descend the persistent BST and compare y with the current record's implicit left boundary. At a visited node its predecessor is the maximum-key record of its left subtree if present, or the carried predecessor from an ancestor; first/last record pointers in subtrees allow this in constant time. Thus O(log n) boundary comparisons, each O(1). The separate binary searches for convex minimum and sublevel endpoints in §7 similarly use monotone derivatives/values at ordered finite breakpoints, O(log n) probes. If using rank-based binary search, retrieving the rank naively costs O(log n) per probe; instead use a BST descent with carried predecessor/successor exactly as for argument lookup. For minimum, search the first finite left boundary b_j whose right derivative q_j'(b_j) is nonnegative; these derivatives are monotone with j. If the preceding left derivative at b_j is nonpositive then this kink minimizes, otherwise the zero derivative of the preceding quadratic does. If no such finite boundary exists use the last quadratic; the sentinel at −infinity is treated as negative derivative. Denote the minimizer by y*. For a strict sublevel, its left root lies in the piece immediately preceding the first finite left boundary with predicate (b_j>y*) OR (F(b_j)≤h), a monotone false-to-true predicate; its right root lies in the piece preceding the first finite left boundary with predicate (b_j≥y*) AND (F(b_j)≥h), also monotone. If no finite boundary qualifies use the last piece. The −infinity sentinel never qualifies. Equality at a boundary is allowed, and choose the appropriate quadratic root in the located piece. Each predicate uses one implicit boundary and a polynomial evaluation, both O(1) during a BST descent. Once the relevant piece is found, solve its quadratic for the root. Thus each search takes O(log n) field/sqrt operations after the O(1) range transform. O(log² n) conservative time also suffices if using simpler rank lookup.

For events use a standard min-heap of triples, deadlines and generation. The current alive/next/prev IDs verify consecutiveness in O(1). On deleting a middle record, all affected triples have changing adjacency in a constant-size neighborhood; recompute at most a constant number using the persistent preceding-stage snapshot as described. During insertion with many deletions, update neighbors in total proportional to number removed/created; no need build certificates for transient unstable triples inside the bulk surgery. Generation/alive check invalidates stale heap entries. Total adjacency changes O(n), certificate constructions O(n), and heap records O(n). Each certificate costs O(log n) search among known future stages with O(1) restricted crossing computations. Each stable snapshot is just the current persistent BST root after O(#edits log n) new nodes. Its full numeric transformed coefficients are never materialized.

Total:
- prefix 7×7 transform matrices/inverses O(n);
- O(n) record edits, each O(log n);
- O(n) certificate creations, each O(log n), and O(n) heap events including stale ones, each O(log n);
- O(n) stable stage evaluations and constant-insertion searches, each O(log n), plus amortized enumeration of removed IDs (visit each removed once; BST successor or current linked list).
These give O(n log n) arithmetic/comparisons/square roots and O(n log n) words. Segment-tree range transforms replace the O(1) factor by O(log n), yielding robust O(n log² n) alternative. No dependence on a scale of entries and no statistical margin appears.

## 9. Recovering an optimal mixed-integer witness

The final optimal value is min_x f_n(x)=−F_n(0). For stage v=n,…,1, query the persisted envelope version F_v at argument y_v, starting y_n=0. Select any active quadratic representation attaining F_v(y_v), and put

    x_v = q'(y_v),       y_{v-1}=w_v x_v     (v>1).

If selected record is the constant inserted at stage v, q'=0, so x_v=0, and the recurrence indeed queries F_{v-1}(0). For any nonconstant selected branch, it is the transformed full quadratic on its active interval; its derivative is the actual optimizing x_v in the definition of the ordinary conjugate because its quadratic Gaussian optimizer is unique. At a breakpoint the left or right active branch gives a valid optimizer (the relevant old interior argument attained as in §4); choose either. If λ_v>0, the transformed branch cannot choose x_v=0 and be optimal, because the zero branch has larger value by λ_v in that case. For λ_v=0 either z choice at zero is optimal. Set z_v=1 iff x_v≠0 when λ_v≥0; when λ_v<0 set z_v=1 always. Undo the input sign normalization on x.

This is ordinary dynamic-programming reconstruction: the chosen x_v is an optimizer for the current conjugate recurrence and the child argument makes its prefix optimal; induction proves the recovered entire vector attains −F_n(0). Query cost O(log n) per stage on the persistent version, O(n log n) total. All constraints x_v(1−z_v)=0 hold. No construction of an exponentially large support family is performed.

## 10. Exact algebra and scope of the operation claim

Full quadratic branch coefficients for rational data are rational with polynomial bit length: each corresponds to fixing a concrete support pattern and optimizing a SPD rational quadratic on its chosen principal submatrix, which reduces to rational Gaussian elimination/Schur complements of size ≤n. A branch constant inserted at stage i is F_{i-1}(0), likewise the optimum for some support pattern, hence rational of polynomial length. No prior irrational breakpoint enters these full coefficients. The prefix 7×7 lift entries/products/inverses are rational; each stage's matrix has polynomial input bit length and multiplying n constant-size matrices adds at most linearly to bit lengths after clearing denominators. Constant-size inverses have polynomial bit length as well. Dyadic immutable ordering labels have O(n) bits.

A stable breakpoint is a root of equality of two full rational quadratics, a degree ≤2 algebraic number. Snapshot intervals always store these full-polynomial roots, not arbitrary nested algebraic descriptions. The constant insertion L,R also are roots of full rational quadratics against a rational constant. For computing a certificate's restricted transform, only its stored interval endpoints and rational range kernel are used. The at-most-three pieces use clamp thresholds and coefficients obtained by fixed algebraic operations on these endpoints. A pair crossover is a quadratic root over the compositum of a constant number of such degree≤2 numbers; comparing the two crossings in a triple remains bounded algebraic degree and polynomial coefficient bit sizes. The number of radicals involved in any such test is a fixed constant independent of n. Intermediate certificate roots are for tests only, not stored as new snapshot endpoints. Since reconstructed witness starts with rational y_n=0 and uses derivatives of rational quadratic coefficients, it is rational. Thus the theorem genuinely has a strongly polynomial number of real field and square-root/comparison operations, with polynomial-size exact rational/algebraic records on rational input. It does not claim a near-linear bit-operation count or an addition-only model.

λ_i<0 is handled by subtracting its constant as in T_i and skipping the indicator insertion, because z_i=1 dominates z_i=0 whenever x_i=0 and is required otherwise. Disconnected path components due to zero off-diagonals are solved independently. Arbitrary SPD matrices with tree support but branching are not addressed: their recurrence sums differently transformed child envelopes and the present time-monotone single-prefix certificate proof does not immediately extend. The 2026 broader structured-graph results remain distinct.

## 11. Targeted experimental evidence

The independent prototype reference_test.py implements exact logical scheduling on small instances but uses floating-point arithmetic, explicit O(n²) range kernels, scan-based list manipulations, and numeric bisection for the restricted pair crossing (rather than the production constant-size quadratic-root routine). It validates the mathematical event mechanism, not the claimed optimized data-structure runtime.

A run on 350 randomly generated diagonally dominant SPD paths of length 2–9 compared:
- returned objective against exhaustive enumeration of all 2^n support masks and the corresponding SPD tridiagonal quadratic optimum;
- active envelope value before and after every insertion against the complete unpruned exponentially growing family of full quadratic polynomials at representative probe points and all finite active breakpoints;
- each certificate's earliest stage and failure-suffix monotonicity against all its future stages;
- reconstructed primal x,z objective against final DP value.
All passed, 72 kinetic deletions, maximum relative envelope-value error 2.3844185761336046e−15.
An additional 120 random non-diagonally-dominant SPD paths generated by bidiagonal LDL^T passed the same tests, 107 kinetic deletions. These are sanity experiments; the proof of exact event scheduling and arithmetic uses the lemmas above.

The separate range_lift_test.py used exact Python Fraction arithmetic to check the 7×7 prefix inverse/extraction identity against direct Schur kernel composition on 1,271 randomly selected path subranges, all passed. This directly exercises §3 independently of the numerical reference scheduler.
