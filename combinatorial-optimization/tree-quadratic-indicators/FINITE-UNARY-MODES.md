# Tree-sparse quadratic optimization with finite scalar modes
Date 2026-12-27. Extension of the regional kinetic profile algorithm in
BASE-REGIONAL-PROOF.md and its batched-rope
O(n log n) implementation in BATCHED-REGIONS.md.

## 1. Theorem and genuine scope

Let Q be a symmetric positive-definite real n by n matrix with forest support,
and c arbitrary. At each vertex u the input provides:
- p_u full-domain modes, with costs r_{u,j}(x)=a_{u,j} x²/2+b_{u,j}x+d_{u,j},
  a_{u,j} >= 0, defined on the entire real line;
- q_u singleton modes with respective prescribed real values t_{u,j} and costs
  eta_{u,j}, each available only at x=t_{u,j}.
At least one mode is available at every vertex (p_u+q_u >= 1). Define rho_u(x)
as the minimum cost over modes available at x, or +infinity if none.

Minimize .5 x^T Q x + c^T x + sum_u rho_u(x). In addition to its exact value, output
a minimizing x and a minimizing mode at every u. Set P=n+sum_u(p_u+q_u).
There is a deterministic O(P log(P+1)) time and persistent O(P log(P+1)) word
algorithm in the same real field plus fixed-degree exact algebraic root/QE
model as the batched tree indicator theorem. The straightforward individual
split implementation is O(P log²(P+1)). All counts are independent of magnitudes,
conditioning, mode counts per vertex, and tree degrees.

The indicator case is exactly p_u=1 (constant cost lambda_u), q_u=1 (t=0,
cost zero). Mixed discrete/continuous choices, truncated quadratic robust
loss min{a(x-b)^2, cap}, multiple sensor/outlier hypotheses, and joint MAP
over local mixture labels and scalar Gaussian variables are natural newly
covered cases. The latter is a maximum over labels, not marginal MAP under
a log-sum of mixture densities. No mode interaction across edges is allowed.
Interval-restricted quadratic modes and arbitrary continuous piecewise
quadratic nonconvex unaries are *not* covered by this proof. A lower envelope
of unrestricted quadratics is the important condition, specifically its
globally valid branch lower-bound direction. One may also allow a_{u,j}<0
whenever Q+diag(min_j a_{u,j}) is SPD (put 0 at vertices with no full mode);
absorb these minima into Q and subtract them from the local full-mode curvature.
For singleton modes subtract the same local quadratic evaluated at t.

Each assignment of modes fixes some coordinates and adds a nonnegative diagonal
matrix on the remaining principal SPD block. Thus its constrained quadratic
has a unique minimizer; there are finitely many assignments and some is
feasible. This establishes existence and all ensuing Gaussian Schur
denominators' strict positivity.

## 2. Exact DP and global polynomial witnesses

Sign-flip coordinates along each rooted component to make off-diagonals
Q_{uv}=-w_{uv}<0. A sign flip just sends b to -b and t to -t in the local modes.
Set D_u=Q_{uu} and C_u=c_u after this change. Define F_u(y) as the maximum
of y x_u minus the subtree cost, including all descendant unary costs and
internal edges but not the parent edge. Then
  F_u(y) = sup_x [ y x - D_u x²/2 - C_u x - rho_u(x)
                  + sum_{v child} F_v(w_{uv} x) ].
Leaves follow the same formula with empty sum. The optimal component cost is
-F_root(0). For each fixed mode assignment this supremum is a full-domain
univariate convex quadratic (including affine if x_u is fixed). This follows
from inversion of its free SPD block, or scalar Schur elimination. Therefore
F_u is the upper envelope of finitely many full-domain convex quadratics/affines.
Every stored active polynomial lies below F_u throughout R, not just its stored
active interval. Distinct adjacent active polynomials have a strict upward
derivative jump: they exchange strict order, hence their quadratic difference
has a simple root. Duplicate polynomials coalesce; isolated ties do not require
records. At a finite y any active polynomial's derivative gives the exact x_u
of one optimal subtree solution.

Write G_u(x)=sum_v F_v(w_v x).
For p_u>0 let rho^f_u=min_j r_{u,j} over the full modes. Then
  J_u(y)=sup_x [yx-D_u x²/2-C_u x + G_u(x)-rho^f_u(x)].
For each singleton mode separately define
  L_{u,j}(y)=t_{u,j} y-D_u t_{u,j}²/2-C_u t_{u,j}-eta_{u,j}+G_u(t_{u,j}).
We have F_u=max(J_u,L_{u,1},...,L_{u,q_u}). If p_u=0 simply omit J_u.
Importantly singleton lines are based on the actual descendant envelopes,
not on a branch guessed from the full-mode solution.

## 3. Linear complexity for the local mode envelope

The lower envelope of p distinct full-domain real quadratics has at most
2p-1 maximal polynomial intervals. Remove identical polynomials and ignore
isolated ties. Along the axis, consecutive labels differ, and the sequence
cannot contain a,b,a,b for distinct labels: each alternation between the
two strict orders requires an intervening root, but their difference has
degree at most two.

For completeness the forbidden-pattern length bound is elementary. Take the
first symbol a, appearing k times. Split into the k gaps immediately after
each occurrence until the next occurrence or end. The first k-1 gaps are
nonempty, and no other symbol can appear in two gaps, else a,b,a,b. By induction
the total gap length is at most 2(p-1) minus the number of nonempty gaps.
Add k to obtain <=2p-1.

Compute the envelope in O(p log(p+1)) comparisons/field/square-root ops by
divide-and-conquer on the quadratics. Merge two sub-envelopes by scanning
their ordered interval boundaries. On each common interval only two polynomials
are compared and their at most two real intersections are solved; merge equal
adjacent records. Each intermediate envelope size is linear in its number
of labels, so each recursion level costs O(p). Constants and affine modes
are included. At each actual mode change, -rho^f has a strict upward derivative
jump. Its active polynomial -r_j is a globally valid lower bound for -rho^f.

## 4. Regional kinetic step is unchanged

Choose a heavy child h as below, with w=w_{uh}>0, and define
  H_u(x) = sum_{v != h} F_v(w_v x) - rho^f_u(x).
It has an ordered piecewise-quadratic representation with <=1+sum_{v != h}(R_v-1)
+2p_u-2 pieces, where R_v is the number of active records of F_v. At a leaf
use a dummy heavy profile F_h=0 and w=1. Merge the light sum and local mode
envelope by ordered scans. Each active polynomial H_R(x)=a_R x²/2+b_R x+d_R
is a globally valid lower bound for H_u: the child branch polynomials are
globally lower bounds by section 2, and the negative unary mode is globally
lower by section 3. Its curvature a_R need not be positive. At each genuine
cut between distinct pieces the derivative strictly jumps upward, since one
or more summands do and none jumps downward.

Use t=w x and split the heavy profile at all rescaled H_u breakpoints.
On a region with fixed H_R the full-mode transform uses exactly the kernel
  K_R(t,y) = -A_R t²/2 + B t y + E_R t + D_R,
  A_R=(D_u-a_R)/w², B=1/w, E_R=(b_R-C_u)/w, D_R=d_R.
For every heavy active full polynomial q(t) of curvature gamma, the selected
mode assignment represented by q and by all light branches/internal unary
mode yields a free SPD Schur complement at x_u. Hence A_R-gamma>0. This holds
for all q, not merely those active in region R. Adjacent distinct source
polynomials in G_u-rho^f have upward derivative jumps, so a maximizing x of
the full-mode transform cannot occur at such a cut. A polynomial boundary
shared by truly identical pieces is removable.

The regional kinetic proof uses exactly:
(1) strict positivity of each local quadratic concavity denominator;
(2) a common positive B across all regions;
(3) ordered source intervals, with strictly upward genuine source derivative
    jumps;
(4) the globally valid lower-bound property for H_R when applying an old
    certificate after a cut.
All four continue to hold. In particular the proof of safe expiration of an
old triple certificate uses H_R<=H_u *globally*, including outside the
current region, and does not require H_R's curvature to be nonnegative.
The proof of completeness compares restricted actual adjacent-region
envelopes and likewise uses only these properties. The 7-by-7 affine
symplectic lift, theta' = B²/(A_R-theta) for a nonexpired certificate, and
fixed-degree QE to construct triple thresholds are exactly as in the
indicator proof. Consequently the same regional algorithm obtains J_u with
at most the number of split heavy source records: each survivor has one
active output interval, and no new records are introduced by Gaussian
transformation itself. Source intervals stay fixed during cleanup; boundary
certificates are refreshed using actual neighboring split records. No
clamped boundary polynomial can become a global maximizer over an interval,
by (3).

If p_u=0, skip this regional transform entirely. The finite set of singleton
lines is handled directly by its upper hull in O(q_u log(q_u+1)); this is
still an envelope of full convex (affine) polynomials. In either case
evaluate G_u(t_{u,j}) before changing the heavy root, using a binary search
in the merged light sum and in the unchanged heavy profile (after multiplying
by the w factor). The cost is O(log(P+1)) per singleton, regardless of the
degree of u.

## 5. Singleton insertion

When p_u>0 the base J_u is the maximum of finitely many strictly convex
quadratics from assignments where x_u is free, so its values minus any
affine line tend to +infinity at both ends. Preserve that property as
other singleton lines are inserted. Let F denote the current convex profile
and ell(y)=t*y+k the new singleton line. The strict improvement set
  I = { y : F(y)-ell(y)<0 }
is empty or one bounded open interval by convexity. Equality-only
intervals can be ignored. If nonempty, its endpoints are found in O(log(P+1))
time by monotone search in the ordered profile: first locate a minimum
region of F-ell using nondecreasing one-sided derivatives, then locate the
zero on each side by the monotone boundary function values. Inside each
endpoint's record solve a quadratic or linear equation with exact
comparison. Flat minimizing intervals, exact equality at existing boundaries,
and linear records cause no difficulty: select the extremal appropriate
boundary, skip zero-length records. Replace I by ell; at most two existing
boundary records are truncated/split and one new line record is inserted.
Delete all completely covered records.

A balanced persistent record rope locates and replaces these consecutive
pieces in O(log(P+1)) plus a charge for any records retired. Invalidate
certificates that cease to be adjacent; only O(1) new adjacency certificates
near the two splice endpoints are required, exactly as in the final constant
trim in the indicator algorithm. Recompute them on actual stable source
intervals. If p_u=0 the direct line hull is also equipped with its consecutive
triple certificates for use at the parent (O(q_u) fixed-degree QE calls).
The next Gaussian transform turns every free affine/convex record into a
strictly convex polynomial again. It is not necessary to build the envelope
of singleton lines separately when p_u>0.

## 6. Piece and time accounting

At vertex u define local input weight g_u=1+p_u+q_u and subtree weight
W_u=g_u+sum_v W_v. Choose the maximum-W child as heavy. Let R_u be the stable
profile length. For p_u>0, the number S_u of nonempty split source records
before Gaussian cleanup is at most
  R_h + (sum_light (R_v-1)) + (2p_u-2),
with a dummy R_h=1 for a leaf. Bound by sum_v R_v+O(g_u). Each stable singleton
insertion creates at most a constant number of records and deletes or
truncates old ones. Even if the two endpoint trims are implemented as new
IDs, count the retired endpoint IDs and the O(1) new IDs per insertion.
In particular R_u <= sum_v R_v + O(g_u), so R_u=O(W_u).
A p_u=0 direct line hull adds at most q_u records and discards the donor
child live profile records. Think of a logical token on each current
frontier record during postorder, not on its persistent versions.
Replacing a node's child frontier by its output removes those child tokens
and adds its output. The light and unary cuts introduce at most the stated
number relative to all child tokens. Therefore the total number of true
Gaussian retirements and singleton retirements, including p_u=0 discards,
is O(sum g_u)=O(P) by telescoping. Structural splits allocating new persistent
versions are charged separately using batch joins/splits.

For details of that separate charge use the batched-regions proof verbatim,
with W in place of subtree size. Set
  Phi_u=W_u log W_u - sum_v W_v log W_v.
The sum of Phi_u over the forest is at most P log P. Let b=W_h and
a=sum_light W_v. The Huffman merge of light piece lists and their scaling
cost O(Phi_u) in total at this node, including O(a) scanning:
each list length O(W_v), and its weighted merge work is controlled by
sum_light W_v[1+log(a/W_v)], bounded by Phi_u since W_u>=2W_v
for every light child. If no light, the sum is the zero function.
Compute local mode envelope separately in O(p_u log(p_u+1)); its merge
with the light sum costs O(a+p_u).

At most O(a+p_u) cuts split a rope of O(b) records. Batch median partition
and rejoin of the surviving regional ropes takes
  O((1+a+p_u)[1+log(2+b/(1+a+p_u))])
with sizes capped where necessary. The contribution from a is O(Phi_u):
for 0<a<=b it is O(a[1+log(1+b/a)]), bounded by the binary entropy of
weights a,b, and for a>b the cost O(a) is also bounded by Phi_u because
all individually light weights are <=b. The extra p_u cut work is
O(p_u log(P+1)), using subadditivity of k(1+log(2+b/k)) on k>0.
The case a=p_u=0 is relevant only to p_u=0 (no transform). Constant overhead
per node is O(n); a single region with no cut is transformed lazily in O(1).
Boundary metadata reinitialization and final cross-region certificate
reinstallation cost the same batch entropy by the batched-regions proof:
O(1) per boundary to collect cached source neighbors, plus O(log regional
size) updates. True deletions, including cross-region events, each cost
O(log(P+1)) and total O(P log(P+1)). Persistent copying allocates no more
words than the total operations. The O(q_u log(P+1)) singleton queries and
splices plus sorting direct line hulls sum to O(P log(P+1)) too. For p_u=0
we need not extract individual retired records from persistent ropes:
their live frontier tokens are discarded en bloc; even scanning them is
charged to the O(P) retirements. Light profile merges and singleton queries
remain within the same weight entropy.

Thus all node profiles are built and retained in O(P log(P+1)) field,
comparison, and fixed-degree root/QE operations and words. Use the simpler
unbatched rope theorem for O(P log²(P+1)) if desired.

## 7. Recover full solution

For each component query F_root at y=0 in its immutable root. At node u
with input y, choose an active polynomial at y (either branch is valid at
a genuine crossing), let x_u be its derivative there. By its full mode
witness the derivative is exactly a maximizing x_u of the original
subtree problem at y. Choose a cheapest available local mode at this x_u
by scanning all p_u full modes and checking equality with all q_u
singleton values. If the witness used a different local mode, replacing
it by a cheapest available one cannot worsen the solution, so the value
remains exact. Recurse to v with input w_{uv} x_u. Each child conditional
subproblem is independent and solved exactly by its retained F_v. This
recovers optimal x and mode labels in O(n log(P+1)+P) work. Undo sign flips.

## 8. Complexity boundary for arbitrary Hessian sparsity

The forest condition is not simply a technical limitation of the profile
representation. The identical binary indicator special case with rational
coefficients is already NP-complete at bandwidth and pathwidth two.

Primary citation: M18, "Exact indicator quadratic optimization at bandwidth
two," September 22, 2026 (AI-generated research note, version commit 84c6be7),
https://github.com/SECQUOIA/agent-swarm-research/blob/84c6be7aad17d085e5343e789885c1cbcbbd4e07/minlp-notes/results/indicator-quadratic-treewidth-two-hardness.md .
Theorem 1 fixes any rational 0<theta<=1/10, and from SUBSET SUM produces a
rational strictly SPD matrix K with bandwidth 2, support a chain of triangles
of maximum degree 4, pathwidth/treewidth 2, diagonals 1+theta²,
off-diagonal in {0,-theta,theta²}. It satisfies
(1-3theta)I <= K <= (1+3theta+2theta²)I; every indicator penalty is strictly
positive, no binary variable fixed, and no extra coupling constraints.
The proof gives a fixed additive gap with exponentially large coefficient
magnitudes, polynomial encoding length. It explicitly does NOT prove strong
NP-hardness. Corollary 2 rescales to unit diagonal and spectral closeness
to I for any fixed epsilon. A second construction in the note gives exact
hardness with all penalties one and linear coefficients bounded by nine
using instance-dependent small rational edge coefficients; extremely small
gap is allowed.

This is also cited and independently checked by Fattahi and Gomez,
"Probabilistically Exact Convexification of Mixed-Integer Quadratic Optimization
with Indicators," arXiv:2611.15492, November 2026,
https://optimization-online.org/wp-content/uploads/2026/11/main_prob_convexification.pdf .
Their introduction footnote 3 explicitly states that the authors independently
verified the cited AI-generated proof; bibliography item [14] identifies the
same commit and note. It is prior work, not a hardness result from our algorithm.
As the original indicator penalty is a subcase of these finite unary modes,
our positive forest and existing negative pathwidth-two results give a natural
sharp sparsity boundary in the rational bit-complexity model. Do not infer
that every real-RAM algebraic algorithm lower bound follows immediately from
NP-hardness; the arithmetic/bit models differ.

For reference the 2025 exact indicator-tree O(n²) results are in
"A parametric approach for solving convex quadratic optimization with indicators
over trees", Math. Programming, DOI 10.1007/s10107-025-02222-3, arXiv:2404.08178.
The March 2026 tree-decomposition paper arXiv:2603.02103 obtains a distinct
margin/volume-growth-dependent result. Targeted search of tree quadratic unary
mode/robust/switching Gaussian optimization did not identify an exact
O(P log P) algorithm for this full unrestricted-mode/SPD-tree model;
a definitive priority assertion needs broader literature review. The
present addendum is a mathematical extension of the regional kinetic theorem,
not an independently implemented mode solver.

