# Rank-select slope dictionaries: fixed-dimensional real transit features

Extension of SLOPE-RANK-FVS-3-2.md. This generalizes its FINAL
supplied-FVS lemma to some arbitrary-real times without requiring
integer/rational commensurability. For the complete general-graph
3/2 algorithm, retain the earlier polynomial intrinsic time
dynamic range R assumption for pruning. No general arbitrary-real
time 3/2 claim.

## 1. General slope dictionary

In the final FVS DAG, d_pv(lambda)=min_P [c(P)-lambda*t(P)]
and min/max optimal transit times give the left/right derivatives
as before. Suppose that for each p,v all attainable transit sums
lie in a supplied FINITE multiset D_pv of candidate real values,
with cardinality at most N^{polylog N} and with an exact rank
count and uniform range-sample routine costing N^{o(1)} (or
polylog N). They may contain spurious values and repeated values.

For a strict bracket (l,r), define the remaining dictionary copies
for p,v by the interval (max_time_pv(l), min_time_pv(r)]. Every
genuine interior slope jump has at least one such dictionary copy
(the larger actual time at that jump), and conversely every
dictionary copy in that interval crosses a genuine interior
slope jump. Thus zero remaining copies iff all distance functions
are affine on (l,r). Sample uniformly across rows and then within
the selected interval. The exact derivative-threshold comparator
is unchanged for arbitrary real threshold t:
    max_time(x)<t -> x<B,
    min_time(x)>=t -> x>B,
    min_time(x)<t<=max_time(x) -> x=B.
The single-source parametric DAG breakpoint localization still
costs O~(N^1.5), because it only compares affine real expressions.
Remove all copies at B by inward derivative endpoint choices.
Uniform rank pivot yields O(log(total dictionary cardinality))
expected iterations. Rank counting all kN rows per iteration
costs k N^{1+o(1)}. Thus the same N^(1.5+o)+kN^{1+o}+k^3
supplied-FVS exact ratio theorem holds.

## 2. Fixed-dimensional real transit coefficients

Suppose each original time is represented as
    t_e = theta · a_e, a_e in Z^d, ||a_e||infty <= N^C,
where theta in R^d is supplied, d fixed, and t_e>=0 with no
zero-time directed cycle. The times may be irrational and
arbitrarily close; coefficients may have signs. Port auxiliary
edges use zero coefficients. Each DAG path has aggregate vector
z=sum a_e in integer box [-L,L]^d, L=O(N^(C+1)).
Use the multiset D={theta·z : z in that box}, counting all
coefficient tuples, even if two give equal times. Its size
(2L+1)^d is polynomial for fixed d. Every min/max path-time
computation stores a corresponding aggregate vector along with
the actual scalar time (ties choose any one attaining it).
So endpoint times are identified as theta·z_l and theta·z_r.

Use Frank–Tardos real-arithmetic bounded linear-form sign
compression on theta, preserving all sign/zero comparisons
theta·(z-z') for ||z-z'||_1 <= 2dL. A bounded integer vector
theta_hat of O(d^3+d^2 log(dL)) bits is sufficient and computable
in poly(d,log L) operations; real version explained in
LOW-DIMENSION-AND-LEX-SCALES.md §3 (exact orthogonal projections,
bounded-denominator approximation followed by rational
simultaneous Diophantine approximation, integer lex composition).
We use theta_hat ONLY to count/order candidate transit sums,
NEVER as replacement transit coefficients in the actual
cost/ratio optimization. For fixed d, the dictionary count in
(theta·z_l,theta·z_r] equals number of integer points
    z in [-L,L]^d,
    theta_hat·(z-z_l) >= 1,
    theta_hat·(z-z_r) <= 0.
By Barvinok fixed-dimensional integer lattice-point counting,
time poly(log N) for fixed d. To sample a uniform tuple, unrank
by coordinate-prefix box restriction with binary search and
count calls, O(d log L) counts. Output actual threshold theta·z.
This meets the primitive in §1. No time magnitude limitations
are needed for the supplied-FVS lemma itself.

A time gauge also allowed: if
    t_e = q(head)-q(tail) + theta·a_e
with exact supplied vertex q, then all p-to-v path times shift
by the same q(v)-q(p), so use per-row dictionary D_pv =
q(v)-q(p)+D and subtract this shift when counting.
The original edge times still must be nonnegative, or at least
the original cycle time must be positive and other prerequisites
of the ratio problem verified; in the main general-graph
algorithm retain the nonnegative time assumption.

Sources: Frank–Tardos, Combinatorica 7 (1987), 49–65;
Barvinok, Mathematics of Operations Research 19 (1994), 769–779.
For the elementary d=2 special case with positive basis
a,b and nonnegative counts i,j<=L, can avoid Barvinok:
count ia+jb <= T by
    sum_{i=0}^L clamp(floor((T-ia)/b)+1, 0, L+1),
using the clipped exact-real floor-sum reciprocal recurrence in
EXCEPTIONAL-RATIO-FLOORSUM.md. Sample i via prefix count binary
search, then uniform valid j. This is polylog operations and
requires no rational commensurability of a,b.

## 3. Consequence for general graph ratio cycles

When these fixed-dimensional time features are supplied and
intrinsic time range T1/T0 <= N^C' (T0=min-cycle bottleneck time,
T1=max arc time), use the bounded-transit assignment/pruning
analysis in BOUNDED-REAL-TRANSIT-5-3.md §1–2. Set phi=N^(-1/2),
H0=N^(1/2) polylog N, then use new slope-dictionary FVS solver
with all residual active arc tails included in F, just as
SLOPE-RANK-FVS-3-2.md. Each affine slope retains its original
real time throughout. k=O~(sqrt N), weak ED + matching gap
batches N^(3/2+eta'+o), return paths N^(3/2+o), final
N^(3/2+o), so conditional O_eta(N^(3/2+eta)).
This covers two arbitrary positive real time types + zeros,
polynomial intrinsic range, as a particularly simple case.
The previous 5/3 bound continues for unrestricted real times
within the same range even absent a low-dimensional dictionary.

