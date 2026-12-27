# Online append-only path quadratic optimization with indicators

Addendum to *Exact quadratic optimization with indicators on a path in O(n log n)*. The theorem here is on the same SPD tridiagonal mixed-integer model, but future vertices need not be known. The exact arithmetic oracle is somewhat stronger: fixed-degree real algebraic root isolation/comparison (equivalently fixed-size fixed-degree semialgebraic decomposition), in addition to field operations. The original offline O(n log n) proof needs only field operations and square roots; it remains valid separately.

## Theorem

Given a growing path with SPD tridiagonal Hessian at every appended prefix, arbitrary real c,λ, and each new edge coefficient supplied when the next vertex is appended, maintain the exact optimal objective of each prefix with O(log(n+2)) amortized arithmetic/algebraic operations per append and O(n log(n+2)) storage through n vertices. Query the optimal objective of any stored prefix in O(log(n+2)); recover a complete optimal x,z for prefix length r in O(r log(n+2)) operations. All described operations are deterministic and exact in a real field augmented with bounded-degree algebraic root operations. This bound is independent of numerical magnitude and margin. There is no need to know future Q,c,λ or future path length, and no integer-stage binary search for certificates. Worst-case individual append may delete many old records, so the stated update bound is amortized.

Prior work and offline recurrence, exact Gaussian kernels, record lineage, critical deletion soundness/completeness, stable profile representation and reconstruction are exactly as in the main path manuscript; see also Bhathena et al. Mathematical Programming 2025 (https://arxiv.org/abs/2404.08178), which already discusses online inference implementation but gives a quadratic worst-case static algorithm. This addendum replaces only the scheduling of kinetic events.

## 1. A continuous threshold for an ordered triple

At a stable snapshot s consider three ordered active record intervals I_i<I_j<I_k (interiors pairwise disjoint; endpoints may touch if the records were adjacent). Their quadratics are q_r(t)=a_r t²/2+b_r t+c_r. If two intervals touch, their distinct active quadratics have increasing derivative at that endpoint, as in the main proof.

Let a_max=max_r a_r. For A>a_max and scalar y define

    H_r^A(y)=sup_{t in I_r} [ q_r(t)−A t²/2+y t ].

Use closed intervals and infinite bounds as needed. The optimizer is unique, t_r(y)=clamp((y+b_r)/(A−a_r),I_r). For ordered records H_j^A−H_i^A is strictly increasing with a unique crossover, and similarly for H_k^A−H_j^A (ordered intervals and the no-simultaneous-clamp argument from the main proof). Thus j is not a strict winner anywhere if and only if

    H_j^A(y)≤max(H_i^A(y),H_k^A(y)) for every y.       (D_A)

This is equivalent to the left crossover being ≥ the right crossover.

### Monotonicity in the actual real penalty A

For A>A'>a_max, directly complete a square:

    H_r^{A'}(y)
      =sup_z [H_r^A(z)−(z−y)²/(2(A−A'))].

Proof: exchange the two suprema; maximizing z for fixed t gives z=y+(A−A')t and adds (A−A')t²/2 to the earlier objective. All suprema are finite because A'>a_r. This transform is order-preserving and commutes with maximum. Hence if (D_A) holds, (D_{A'}) holds for every smaller valid A'.

The active set is open: if some y gives strict domination by j, the three H values are continuous in A on A>a_max and the inequality remains strict for a neighborhood. For completeness, for all sufficiently large A the middle record is active somewhere. Choose t0 strictly inside its nondegenerate interval, at positive distance from both other intervals, and y=A t0−q'_j(t0). At t0 the middle objective is its own strictly concave maximizer. For any t in a different interval the loss contains A(t−t0)²/2 while the remaining difference is a fixed quadratic polynomial in t; on points bounded away from t0 this latter expression divided by (t−t0)² is uniformly bounded, including unbounded intervals. Thus for large A the middle wins strictly.

Consequently either failure never occurs on A>a_max, or there is a finite threshold θ>a_max with

    (D_A) holds iff a_max<A≤θ.

Equality is included because the active set is open. Represent the never-failure case by a sentinel −infinity. In particular no threshold at +infinity is needed.

## 2. Computing θ in a constant-size algebraic problem

For each r enumerate its clamp status: lower endpoint (if finite), upper endpoint (if finite), unconstrained interior. In each valid status H_r^A(y) is either

    c_r + (y+b_r)²/[2(A−a_r)]

or, for a fixed finite endpoint t0,

    q_r(t0)−A t0²/2+y t0.

Clamp validity is given by linear inequalities comparing y+b_r with (A−a_r) times each endpoint. Enumerate at most 3³ status combinations. Since A−a_r>0, clear the denominators in the pair inequalities H_j^A>H_i^A and H_j^A>H_k^A exactly. The result is a fixed-size conjunction/disjunction of strict or weak polynomial inequalities in the two variables (A,y), of universally bounded degree (at most three for the cleared pair differences, linear for clamp restrictions). Unbounded endpoint statuses are simply omitted.

Use exact constant-size fixed-degree semialgebraic decomposition to project the set of points satisfying both strict winner inequalities to the A-axis. For example a two-dimensional cylindrical algebraic decomposition uses leading coefficients, discriminants, subresultants/resultants, isolating and comparing roots of bounded-degree univariate polynomials; sampling the finitely many sign cells determines the existential truth. All the numbers of polynomials, degrees and dimension are absolute constants, so this takes O(1) operations in the specified bounded-degree algebraic-root model, including degenerate polynomial coincidences (use exact zero tests and standard subresultant cases rather than assume a generic simple resultant). The result is precisely the active interval (θ,∞) relative to A>a_max, or the whole valid interval. Return its unique lower threshold or the never-failure sentinel.

The constant-size algebraic primitive is a stronger model than square roots alone. No assumption is made that θ is obtainable using only nested square roots. A standard reference for bounded-degree real algebraic sign decomposition is the cylindrical algebraic decomposition / real quantifier-elimination framework (e.g. Basu–Pollack–Roy, *Algorithms in Real Algebraic Geometry*, 2nd ed., 2006). Here the input dimension and all degrees/counts are fixed; no numeric precision loop is part of the stated oracle.

For rational Q,c,λ, the q coefficients are rational polynomial-bit as in the main paper, and snapshot endpoints are roots of equality of two rational quadratics (degree ≤2). Thus the coefficients of the constant polynomial systems lie in an algebraic extension of uniformly bounded degree, with polynomial-height representations. The selected θ also has uniformly bounded algebraic degree and polynomial coefficient length by constant-size algebraic elimination. The constant may exceed 2.

## 3. Möbius evolution of a threshold

Suppose a current future transform has kernel

    K(t,y)=−A t²/2+Bty+Et+G y²/2+Ly+D, B>0.

Common quadratic output and affine bijective argument y↦B y+E do not affect pointwise dominance over the entire output axis. Consequently a triple certificate created at the snapshot is due under this transform exactly when A≤θ (within the allowed SPD range A>a_max).

If the current transform does not yet cause failure (A>θ), what is the relative threshold for an *additional* transform of current output with input penalty α? Its effective snapshot input penalty is, by Schur composition,

    A_eff = A − B²/(α−G).

The denominator α−G is positive for any actual future appended SPD segment. Therefore

    A_eff≤θ   iff   α≤ G + B²/(A−θ).

The updated threshold is

    theta_new = G + B²/(A−theta_old).               (M)

This fractional linear map is strictly increasing on theta_old<A. It has the same form as the evolution of the curvature of a full quadratic branch. A never-failure sentinel can stay a sentinel: if no valid snapshot A could cause failure, no actual future positive-definite extension (whose kernel satisfies A_eff>a_max) can do so. Such certificates can be omitted from the priority queue.

If the certificate was born at stage s, store θ_s and its snapshot time. At any later stable stage t where it has not been due, evaluate its relative threshold in O(1) using the prefix range kernel (main proof §3):

    θ_t = θ_s,                               if t=s,
    θ_t = G_{s,t}+B_{s,t}²/(A_{s,t}−θ_s),    otherwise.

This is just (M) for the composed kernel. It permits comparisons between two heap entries without rewriting all entries or calculating any future path.

## 4. Online heap/event algorithm, including stale entries

Maintain exactly the stable persistent ordered record profile and adjacency versions of the main theorem. Its current prefix t is known. Use a max-heap of finite-threshold certificates, comparing them by their current relative value θ_t via the O(1) range formula above. Never-failure certs have no heap entry (still track their adjacency version if needed). Validity is identical to before: three IDs consecutive in order, correct current adjacency generation.

When new vertex v=t+1 arrives, sign-normalize the new off-diagonal and form its kernel K_v with penalty A_v.
1. Retrieve the potential new constant F_t(0) by current profile search.
2. While heap nonempty and its maximum relative threshold is ≥A_v, pop that heap entry. If stale (record deleted or adjacency generation changed) discard it with no other action. If valid, delete its middle record. Recompute the constant number of newly adjacent triples using the *preceding* stable snapshot t (which may give pairs of intervals with gaps), calculate θ_t by §2, and push their finite thresholds. Process further maxima including these newly created certs until the comparison fails.
3. At this point **every heap entry, even stale ones, has θ_t<A_v**. Advance the transform stage from t to v. Formula (M) applies uniformly to every entry, is strictly increasing, and has positive denominator for all entries. Therefore the existing heap order remains valid without any update or scan. The prefix matrix products are simply extended by the new invertible 7×7 matrix; comparison uses the new time. Remaining stale entries are still legitimate numerical priorities until eventually popped; importantly, we popped every crossed threshold before applying the map, not just valid entries. Thus no stale priority ever passes a pole and silently corrupts the heap ordering.
4. The proof of validity/completeness in the main manuscript's §6 now applies verbatim: a due threshold is exactly (D_A) for the current composed range transform. It is equivalent to the old snapshot triple condition; soundness/completeness never used a known future deadline, only exact validity of that condition. During deletion cleanup use previous stable snapshot to create new neighboring certificates, as before. After processing all due maxima the remaining records are exactly the positive-length winners of the transformed profile.
5. Perform the optional new indicator constant insertion by searching the convex envelope sublevel interval, as in the main proof §7. This can discard records and create at most three new IDs. Invalidate affected certificates, calculate θ_v from the new stable snapshot, and push finite entries. Stale entries stay in numerical heap and will be popped later or at most O(n) accumulate count. Store the new persistent root.

All heap comparisons use exact real algebraic comparisons, not floating-point threshold arithmetic. To evaluate θ_t from original snapshot when its stage equals current t, no division/transform is needed (use θ_s directly). The sentinel −infinity does not require fractional arithmetic.

If a new path component starts (off-diagonal zero), solve its prefix independently starting F_0=0 and keep the already completed components' exact objective constants; old event heaps can be disposed. Standard online sign normalization fixes each new sign relative to the predecessor.

## 5. Work bound and reconstruction

There are O(n) occurrence IDs in total over n appends (at most three inserted per optional constant), hence O(n) deletions and O(n) adjacency changes/certificate constructions. Each certificate computes its first threshold in one constant-size algebraic decomposition, rather than binary search in known future integer stages. Every heap entry is inserted at most once for its certificate version and popped at most once (stale entries included). All actual heap pushes/pops take O(log(n+2)) comparisons. Since at stage advancement a strictly monotone common function changes all existing priorities, no heap maintenance cost is incurred for the global transform. Profile searches/insertions/deletions and prefix matrix append are as in the main proof, O(log(n+2)) per search or record edit, O(1) per matrix. Total O(n log(n+2)), so O(log(n+2)) amortized per newly appended vertex. A single append may delete many old records, as allowed.

Persistent profile root at each stage, O(n log n) nodes total, permits the same exact objective query and backward primal/indicator recovery. No static future stage is needed. Rational data retain polynomial encoding bounds: threshold degree bounded at birth, later relative values are fractional linear transformations with rational prefix-range coefficients of polynomial bit lengths, preserving that degree. Every heap comparison of two such values uses at most a fixed compositum degree.

This is an online path theorem, not a general branching-tree theorem and not a worst-case polylogarithmic update claim. The original offline algorithm remains preferable if only square roots and field operations are desired. The existing tests of the old scheduler establish the shared kinetic logic on small examples, not an independent implementation of the semialgebraic threshold solver.
