# Exact tropical planar matching decomposition along uncrossed support chords

This is an additional constructive size theorem, beyond fixed-rank and biconnected-block mimicking. In general it uses exponentially many boundary cost oracle calls to find a separator witness. It does not give a polynomial-time algorithm for arbitrary nonbipartite planar matching mimicking.

## Theorem

Normalize a planar matching boundary signature f so that the empty state is feasible and f(empty)=0, by zero pendant twists and subtraction of the common cost. Define its pair support P on the boundary terminals: xy is a support edge iff f({x,y}) is finite.

Let u,v be two boundary terminals (not necessarily a support edge) such that their straight chord in the convex cyclic drawing is crossed by no support edge. Let L,R be the open boundary arcs between u and v; no support edge joins L to R. Then f equals, exactly in min-cost semantics, the composition of two planar matching signatures on L+{u,v} and R+{u,v}, glued only at u and v. These signatures are restrictions of the original one with appropriate fixed boundary states. An explicit witness finder uses at most 2^{k-2} normalized cost queries (up to a constant factor).

Consequently any noncrossing dissection by uncrossed chords can be recursively realized by matching signatures supported on the individual cells; the pair support inside each cell is a subgraph of the original restricted support. The total number of terminal occurrences over the cells is O(k). If the final cells have sizes at most b, and each belongs to the already proved bipartite-after-twist, <=4-terminal, noncrossing-support or other O(cell-size^2) mimic class, the resulting planar graph has O(kb) size. This is a SIZE theorem beyond the block-cut decomposition, valid even when P is 2-connected. It is not an assertion that every P can be dissected this way into small cells.

## 1. A witness selection using only exact real costs

For even S subset L and even T subset R with f(S),f(T) finite, define

  H(S,T) = f(S union T union {u,v}) - f(S) - f(T).

The value infinity is allowed when the first state is infeasible. Choose S*,T* maximizing H. The domain is nonempty (S=T=empty), finite, and depends only on feasible boundary sets. Enumerating all even S,T gives the bound above. We do not require computing any partition function, exponential, logarithm, or infinitesimal.

Define the new normalized left and right signatures by

  f_L(X) = f(X union T*) - f(T*)  (X subset L+{u,v}),
  f_R(Y) = f(Y union S*) - f(S*)  (Y subset R+{u,v}).

These are realizable by the original planar graph with terminals outside the indicated side either mandatory or removed according to T* or S*. This operation is planar, and the cyclic order is inherited. Both empty states have normalized cost zero. If the original separator chord is absent in support, S*=T*=empty already suffices (proof below), so such a separator is free.

## 2. Pfaffian chart: what the restrictions do

For beta>0 let Z(X) be the (positive weight exp(-beta c)) planar matching partition function, and let P(X)=Z(X)/Z(empty). Its normalized skew chart A has A_xy=P({x,y}) for x<y in any linearization of the cyclic order, and P(X)=Pf(A[X]) for even X (zero odd). This is the usual planar matchgate/Pfaffian identity; all coordinates are nonnegative. The support is independent of beta and is exactly the finite pair-support graph defined using f.

Since there are no L--R pairs, for even S subset L and even T subset R,

  P(S union T) = P(S) P(T).

There are no crossing matching edges between the two sides of the separator chord, so Pfaffian signs split across the sides. In particular, writing a=A_uv with the appropriate positive unordered convention,

  P(S union T union uv)
     = P(Suv) P(T) + P(S) P(Tuv) - a P(S)P(T).       (1)

Explanation: in a matching monomial with even S,T, either u and v are paired directly, or both assigned to one side and matched there. The direct pair is counted in both first terms and subtracted once. There is no monomial with u on one side and v on the other, since each even side would then leave an odd number of vertices. Formula (1) does not require P(S),P(T)>0.

For P(S)>0,P(T)>0 put r_L(S)=P(Suv)/P(S), r_R(T)=P(Tuv)/P(T). Every r is nonnegative. The ratio

  g(S,T) := P(STuv)/(P(S)P(T)) = r_L(S)+r_R(T)-a

is nonnegative. The cost-limit of g is precisely H(S,T), including infinity for zero.

The left partition function normalized by fixing T* is P_L'(X)=P(XT*)/P(T*). It is again a positive planar matchgate chart. Its pair coordinate for xy within L is unchanged (factorization); for pair u,x or v,x with x in L, the one endpoint must be assigned to L because T* is even and all cross L--R edges are absent. Thus these coordinates also are unchanged. The only changed coordinate is

  a_L' = P(uvT*)/P(T*) = r_R(T*).

Similarly the right chart changes only uv to a_R'=r_L(S*). This uses that we fixed even feasible states on the other side, so the empty normalization is positive. If a changed coordinate is zero, just omit it. No other support edge is created.

## 3. Gluing and the tropical cancellation-free estimate

Glue the two realizations by identifying their u and v terminals, making internal vertices disjoint, and retaining u,v as optional boundary terminals. Every chosen terminal belongs to exactly one of the two matched boundary subsets; u,v can each be assigned to either side, but never matched in both. The normalized partition function is the sum over such assignments of products of the local normalized partition functions.

You can expand this into Pfaffian terms of their two skew charts. Chords in the two disjoint half-polygons do not cross, so the sign is the product of within-side signs. The only pair available in both charts is uv, which can be combined as a sum of the two weights. Thus the glued partition function is exactly the Pfaffian chart of A with only the unordered uv coordinate changed to

  a' = a_L' + a_R' = a + g(S*,T*).

This identity is valid at each beta for the actual restricted planar graphs, normalized by their respective positive empty partition functions. It need not be valid for arbitrary later tropical mimics at the partition-function level, because we only require their min costs. Their glued optimal costs are the same minimum of sums, so the replacement remains valid.

For X not containing both u,v, the Pfaffian is unchanged. For X containing u,v write S=X intersect L and T=X intersect R. The edge uv crosses no support edge, so its Pfaffian coefficient is positive for every boundary subset containing it, and the change is

  P_new(X) = P(X) + g(S*,T*) Pf(A[X minus uv]).

If S,T are both odd, the last Pfaffian is zero (no L--R edges). If both even, it is P(S)P(T), again zero if either factor is zero. In the latter nonzero case P(X)=g(S,T)P(S)P(T).

Now take the zero-temperature min-cost limit val(Q)=lim_{beta->infinity} -log Q/beta, with val(0)=infinity. Each quotient here is of finite matching sums, so its limit exists in this sense; product adds, nonnegative sum takes minimum. The selected pair satisfies val(g(S*,T*))>=val(g(S,T)) by definition of H. Hence the extra positive contribution always has valuation at least that of P(X), and in particular is identically zero if P(X)=0 and P(S)P(T)>0 (because H then attains infinity, requiring P(S*T*uv)=0). For all X,

  val(P_new(X))=val(P(X))=f(X).

This proves the exact tropical decomposition. It permits overcounting of positive partition terms, but never improves or introduces a boundary matching cost. The choice S*,T* is based entirely on exact f values, even in ties involving cancellation of Pfaffian expressions. No weak inequality is substituted for exact feasibility.

If original a=0, take S*=T*=empty: r_L(empty)=r_R(empty)=0 and g=0, both local pair charts are unchanged. This covers uncrossed chords not already in support.

## 4. Recursive dissection and size

Choose any collection of pairwise noncrossing uncrossed chords between original boundary vertices. The diagonals form a dissection of a convex polygon. Apply the split theorem along one diagonal, recurse in both subpolygons. Each split changes or removes only the shared diagonal's pair coordinate; every other originally noncrossing chord remains uncrossed, and no new pair appears except possibly a diagonal that was originally absent (in that case choose empty/empty and preserve absence). Thus every recursive step has valid hypotheses and every cell's pair graph is a subgraph of the original restricted pair graph. The sum of cell side counts is k+2d=O(k), where d<=k-3 is number of diagonals (degenerate k<3 trivial).

Local costs can always be queried as restrictions of the original f with cumulative fixed terminals outside the current polygon, subtracting its empty cost. At a recursive split, the witness sets refer only to vertices in that cell's sides outside the shared endpoints. They are disjoint from all earlier fixed-outside sets. Thus composing restrictions incurs no new graph computation; each oracle evaluation is a single original boundary-constrained matching optimization. It may, however, take exponentially many such calls to find witnesses on large intermediate polygons by the brute procedure.

If each final cell is in a class with O(s^2) planar mimic and polynomial oracle construction, apply that result and glue along shared endpoints. Adjacent polygons have disjoint interiors; common terminal vertices are identified. Each gluing step is exact by the theorem and additivity of local min-cost optimization. Sum sizes O(sum s^2)=O(kb). Normalize offsets by adding mandatory disjoint edges as needed, then restore original boundary twists. No assumption is made about computability of a suitable dissection beyond finding uncrossed chords in the original support (which itself needs O(k^2) feasibility queries). Standard chord intersection tests and choosing a noncrossing subset are polynomial combinatorial work.

## 5. Efficient witness optimization when a side has bipartite pair support

If a side's current pair support is bipartite and contains uv, the exact minimum of its r(S) at every beta is found by a single greedy base computation. If uv is absent the split is already free, so assume it exists. Color the side support and twist one color to get a fixed-rank positroid (as proved in PLANAR-FIXED-RANK-AND-BLOCK-MATCHING-MIMICKING.md). u and v lie in opposite colors and are adjacent in that side's cyclic order. The r(S) are adjacent-column replacement ratios of its nonnegative Plucker coordinates:

  r(S) = Delta_{B+v}/Delta_{B+u}

after choosing which of u,v is the denominator column and, if necessary, reversing the cyclic order so they are the first two columns u,v, followed by the remaining columns. Reversal preserves nonnegative coordinates modulo a common sign in fixed rank. Here B ranges over bases of the matroid obtained by contracting u and deleting v, exactly the denominator-positive even states S disjoint from u,v. The ratio normalization by the same empty partition function cancels.

For distinct remaining x<y in order and common X of size rank-2, the three-term Plucker identity is

  Delta_{uXx} Delta_{vXy} - Delta_{uXy} Delta_{vXx}
       = Delta_{uvX} Delta_{Xxy} >= 0.

Coordinates use increasing order; reordering the common X in the relation gives exactly these signs (u,v precede all other columns, x<y). Thus whenever both denominators are positive, replacing x by y cannot decrease the ratio. The lexicographically first basis B0 in the contraction/deletion minor has a path to every other basis using only exchanges of an element for a larger one. For completeness, from any basis B different from B0 take the smallest element x in B0 minus B; every y in B minus B0 is larger than x, because otherwise B0 would fail lex minimality at the first differing position. By basis exchange in the reverse direction (the fundamental circuit of x with respect to B) some y in B minus B0 can be removed; replace y by x and repeat. The path strictly increases overlap with B0. Reversing the path gives the required increasing exchanges. This proof works for zero numerator too.

Therefore B0 minimizes r_beta for EVERY beta, independently of weights and leading-coefficient cancellations. Its associated even boundary set finds the minimizing ratio with O(side-size) feasibility calls by greedy. If both sides are bipartite (or otherwise have efficient beta-wise minimizers), these choices minimize g(S,T)=r_L+r_R-a for every beta, and consequently maximize H. In that case the exponential witness enumeration is unnecessary. This is useful as a special optimization primitive, not a general polynomial algorithm for arbitrary-side splits.

Correction to the standard greedy exchange justification: when returning from arbitrary B toward B0, take the smallest element of the symmetric difference B0 triangle B. Since B0 is globally lexicographically minimal and all intermediate sets are bases, that element belongs to B0. Thus every element in B minus B0 is larger; fundamental-circuit exchange indeed permits the desired replacement.

For an arbitrary nonbipartite side, computing an appropriate minimum ratio without exponential oracle calls is open in this approach. In contrast to the adjacent Plucker relation, the analogous Pfaffian relation contains a difference of two cross-product terms, not a predetermined sign. One cannot simply use the same greedy rule.

## Sources and scope

The positive partition-function chart uses the established planar matchgate identities (Cai and Gorenstein, Matchgates Revisited, Theory of Computing, https://theoryofcomputing.org/articles/v010a007/), and the optional efficient case uses the elementary Grassmann Plucker identity and matroid basis exchange. The specific separator transformation with a maximizer of the exact cost ratio, allowance for harmless positive overcount, and recursive cell compression are the new arguments here. General polynomial-size or polynomial-preprocessing planar nonbipartite mimicking is not proved.
