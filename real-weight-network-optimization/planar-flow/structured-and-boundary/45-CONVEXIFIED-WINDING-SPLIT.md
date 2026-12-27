# Convexified winding split: Õ(N^{3/2}) preprocessing and polylog exact two-face events

## Refined headline

For the fixed directed planar two-designated-face dynamic maxflow problem of 44 (finite arbitrary real capacities, independent changes only on specified-face incident edges, arbitrary-degree activation/deactivation of incident vertices, arbitrary s,t on one or both specified faces), exact **single-directed** maximum flow value admits deterministic strongly-polynomial
\[
 \widetilde O(N^{3/2})\text{ preprocessing/space},
 \qquad \operatorname{polylog}N\text{ worst-case update and query}.
\]
This merges the two earlier tradeoffs, improving 44's \(N^{5/3}\) preprocessing with polylog events and 43's \(N^{3/2}\) preprocessing with \(\sqrt N\) query. We change only the temporary individual static winding oracle used in 44's output-sensitive periodic core recovery. All other proof parts of 44 (linear periodic core by finite-strip MSSP averaging, exact sparse density recovery, fixed-B self cut handling, periodic Monge dynamic cross transfers, zero-home-spoke simplification) remain in force.

The key insight: interior-anchor winding distance profiles may be **nonconvex** (41 contains explicit counterexample), but one may *convexify* them in a separator factorization of any **opposite-boundary** winding distance. The whole opposite-boundary profile is genuinely convex and has a common supporting tilt, which guarantees no underestimation from allowing convexified intermediate states. We do not claim actual interior winding queries can be answered by their convex hull.

## 1. Static geometric interval and global tilted metrics

Use the same padded static annulus graph and short transverse separating dual cycle C of k=O(N/d) anchors as 44. Both original home token boundary chains are separated by C; all home token private copies lie on their appropriate opposite boundary components of the annulus. The padding arcs and token stars stay embedded in their respective sides. All base scalar dart lengths c_e nonnegative, with finite large Z validity penalties as in 44. Reverse darts exist, and artificial home boundary cycles allow all winding classes between connected home groups. If cross groups disconnected even in the padded graph, no valid cross transfer exists and no recovery needed.

Let \(F_-=F^-_{\mathrm{pad}},F_+=F^+_{\mathrm{pad}}\) be the least scalar padded costs of negative/positive essential simple cycles. They are finite, nonnegative; compute by Erickson's parametric planar sweep in both orientations as before. Write
\[
 J=[-F_-,F_+].
\]
For every real \(\lambda\in J\), all directed tilted cycles have nonnegative cost under c_e−λb_e, since every simple geometric cycle has signed winding −1,0 or +1. Let \(D_{uv}(\lambda)\) be the ordinary shortest projected path distance in the **global padded annulus** under these tilted weights. All relevant u,v in its connected component have finite distance on J. The original signed coefficients b_e use the fixed static sheet gauges; the parametric sweep may change to an equivalent unit-reference coefficient by a vertex gradient, but restore endpoint potentials to get D in the original gauge. Reversing directed routes for reverse-root computations reverses both original dart direction and seam coefficient; querying at −λ in that reversed graph gives exactly the desired D_{p,x}(λ) for an anchor x. Capacities/lengths may be asymmetric; no symmetry assumed.

For any two physical vertices u,v (including interior), define the **convexified winding profile**
\[
 L_{uv}(a)=\max_{\lambda\in J}[D_{uv}(\lambda)+\lambda a],
       \qquad a\in\mathbb Z .
 \tag{1}
\]
This function is finite (continuous D on compact J), and is convex in real a because it is the supremum of affine functions; hence its integer restriction has nondecreasing successive differences. It is a lower bound on the actual winding-constrained distance \(d_{uv}(a)\): any path of winding a has tilted value its base cost minus λa, at least D_{uv}(λ), for every λ; take minimum path cost then maximum λ. This proof does not require d_{uv} convex or even finite for every class (though our padded graph ensures all needed classes reachable). It uses the **same** J determined by the one global padded graph for every segment. Using different λ support domains on the two segments without covering the common J would break the argument, so no separate side-interval substitutions.

For each of the k separator anchors x, build just two ordinary global padded parametric shortest-tree sweeps with persistent affine-distance histories (41/37), one forward, one reverse (both parameter directions from zero). Each costs \(\widetilde O(N)\), total \(\widetilde O(kN)\). These give \(D_{p,x}(\lambda)\) for any source token p and \(D_{x,q}(\lambda)\) for any target token q. To evaluate (1) exactly for either function and an arbitrary integer a, maximize the continuous concave piecewise-affine function D+λa on J: slopes within open sweep intervals are a minus the chosen path's winding, and are nonincreasing as λ grows; binary search the anchor's globally sorted event keys for a slope sign change. Read original affine path coefficients by the persistent histories. A maximum lies at the neighboring breakpoint or a feasible endpoint; plateau and J singleton cases handled directly. Cost polylog per L evaluation. This is the same maximization algorithm as 41, but now returns the convexified value L rather than asserting equality to true interior d. Degenerate shortest cycles at J endpoints have nonnegative tilted cost; tree distance continuous there and actual minimum valid.

## 2. Exact separator decomposition with lower hulls

Let p be any private boundary token on one side of the annulus and q on the other, with the fixed base sheet conventions and intended signed displacement h in the range used by 44. Let \(d_{pq}(h)\) be the actual minimum base scalar padded length between p^0 and q^h in the infinite cover. Because these are opposite-boundary vertices, 41's Monge/essential-cycle argument gives discrete convexity of \(d_{pq}\) and bounds its successive differences inside J. Thus
\[
 d_{pq}(h)=\max_{\lambda\in J}
       [D_{pq}(\lambda)+\lambda h].
 \tag{2}
\]
There exists at least one real supporting \(\lambda_*\in J\) attaining equality: choose a λ between the left and right differences of the finite discrete convex sequence at h, both bounded by the essential cycle costs (insert the corresponding cycle at an intersection of an opposite-boundary path). If the differences coincide, that λ suffices; all endpoint zero-cycle cases remain included since J closed. This argument is about the padded scalar metric itself, not lex component interpolation. We will decode only the final exact d value afterward.

The following formula is exact:
\[
 d_{pq}(h)=\min_{\substack{x\in C\\ a\in[-A,A]\cap\mathbb Z}}
       \bigl[L_{p,x}(a)+L_{x,q}(h-a)\bigr].
 \tag{3}
\]
Here A is a fixed integer \(O(d+1)\) (or O(N)) bound specified below that covers the sheet at a separator hit of a shortest lifted path. No restriction on h−a is needed for evaluating L; its oracle works for every integer, including outside the typical strip range.

**Lower bound in (3).** Use \(\lambda_*\) supporting the actual opposite-boundary value in (2). For *any* anchor x and integer a, both terms in (3) evaluated at their possibly different maximizing λ can only be larger than or equal to their values at this one common λ:
\[
 \begin{aligned}
 L_{p,x}(a)+L_{x,q}(h-a)
 &\ge D_{p,x}(\lambda_*)+\lambda_*a+
      D_{x,q}(\lambda_*)+\lambda_*(h-a)\\
 &\ge D_{p,q}(\lambda_*)+\lambda_*h\\
 &=d_{p,q}(h).
 \end{aligned}
\]
The middle inequality is shortest-distance triangle inequality in the **ordinary global tilted graph**; no assumption that both segment lower hulls are realized or compatible in a lifted graph needed. This is why convexifying arbitrary interior segments cannot introduce a false lower cost for the supported opposite-boundary objective. The argument is exact for scalar padded lengths, even if the resulting optimal path is invalid for real token-avoiding semantics.

**Upper bound and finite integer domain.** Take an actual shortest lifted path p^0→q^h with least hops among minimum cost (existence by finite base nonnegative lengths as in pumping lemma 40). Its projection connects opposite boundaries, so it meets separator cycle C at some graph vertex x (the path may run along shared C edges; choose any encountered vertex; crossing edges in planar embedding meet at a vertex). At that occurrence its sheet label is an integer a. The two physical subwalks have signed displacements a and h−a using the same fixed vertex sheet labels. Their actual costs sum to d_{pq}(h), and their convexified values are no larger than their actual costs (inequality of (1) for each subwalk). Hence one pair x,a attains a sum ≤d_{pq}(h). By the finite-width pumping bound of 40, the least-hop optimum stays within sheet interval between 0 and h enlarged by S+O(1), where S is a bound on absolute winding of any simple projected path in the padded annulus. Section 1 of 42 proved S=O(d+1) for the chosen shortest unweighted primal reference route even with arbitrary-degree token stars; alternatively S=O(N). For the finite declared |h|≤H+2 with H=O(d+1) (or O(N)), choose \(A=H+S+10\) enlarged by a constant for any last sheet gauge shifts. Then the discovered a lies inside the stated domain. Thus the upper bound is achieved **over integers of a bounded domain known before computing entries**. Even if some unrestricted a beyond A would give an artificial lower hull sum, the preceding supporting-λ inequality holds for all integers and rules out any smaller value. All minima and maxima here are genuine, not infima over unbounded precision.

This proves (3) exactly, with no need to know any actual interior winding distances or their nonconvex unsupported segments.

## 3. Evaluate static winding entry in Õ(k)

For each fixed anchor x, the right side of (3) as a function integer a is convex: both L functions are convex by (1) and reflection a→h−a preserves convexity. Binary search the nondecreasing successive differences to find a minimizing integer a on [-A,A] (ties arbitrary fixed endpoint). Each difference uses two L evaluations per segment, each polylog via persistent global anchor sweep and its derivative-event binary search. All slopes and affine comparisons exact. Since A=O(N), O(log N) evaluations per anchor suffice. Minimize among the k anchors. Total \(\widetilde O(k)\) time per exact opposite-boundary static scalar winding entry after \(\widetilde O(kN)\) anchor preprocessing. No need to evaluate all k² ordered separator-pair combinations or solve a 2D parameter search. No dynamic quantities enter this preprocessing oracle: only immutable padded static costs. Dynamic capacity values appear later as boundary role offsets, so a high current capacity cannot invalidate the fixed scalar Z decoding. Z chosen to dominate base unpadded path costs over finite queried winding range by pumping lemma exactly as 44. We recover the TRUE scalar d rather than an artificial underestimating hull by (3); thus its validity coordinate decodes as before. Individual convexified L segment values need not decode to valid paths or even integer penalty counts; we never decode or interpret them as physical candidates. They are only scalar real values in the exact equality (3).

## 4. Consequence for the periodic core theorem and final dynamic structure

In 44 Section4, recover all O(N) nonzero densities of each opposite-boundary periodic base-row matrix via telescoping rectangle sums and nonnegative-density pruning. The count proof remains identical: finite exact strip padding, classical red/blue MSSP pivots switching subtrees with contiguous boundary targets, generic infinitesimal preservation of every original nonzero, and averaging across many exact translated row periods. O(N logN) entry probes now cost \(\widetilde O(Nk)\) total by Section3. First row/column profiles supplied by fixed boundary anchor 41; sparse 2D prefix sums yield polylog final static entry oracle and Õ(N) extra winding-core space. Static temporary \(\widetilde O(kN)\) global anchor histories can be discarded after core recovery (keep base anchor profiles), though not needed for the preprocessing-space upper bound.

Dynamic structure exactly as 44: for cross transfers use periodic two-sided Monge 39 with this compressed exact scalar metric. Actual query shifts rotate the two base home intervals into contiguous adjacent-sheet virtual blocks as 40; cross-block min remains discrete convex. Minimize valid positive macro two-cycle via integer convex optimization of cross displacements. Same-group positive cycles need not use a periodic winding oracle, because their exact sufficient cutoff B' is given by fixed-B tilted same-group self routes and bridges of 42. The zero-home-spoke shortcut lemma of 42 guarantees an optimal cut below B' uses both groups with one virtual visit each; every positive macro candidate expands to a directed cut of no larger cost. Thus final result is min of B' and best valid positive signed macro two-cycle, exact as in 44. No all-face or arbitrary-update extension is implied.

For disjoint face boundaries distance d, if d≤√N use the strip improvement of 42 with \(\widetilde O(N(d+1))\le\widetilde O(N^{3/2})\) preprocessing and polylog events. Else k=O(N/d)≤O(√N) and use the present entry+core method with \(\widetilde O(Nk)\le\widetilde O(N^{3/2})\) preprocessing and polylog events. Static storage can actually be pared after recovery to nearlinear core/anchor/Monge state on the far-face branch, but headline preprocessing-space bound conservatively includes temporary anchor histories. Same-face/overlapping boundary uses existing stronger theorem. All events after prep are polylog worst-case; no dependence on arbitrary real coefficient magnitudes. This merges both Pareto points with lower preprocessing exponent and same event complexity. It still falls short of nearlinear **construction** in the intermediate d≈√N regime; further improvement would require bypassing the k global anchor sweeps or discovering periodic core support faster without enumerating all k per query.

## 5. Near-linear final data-structure space (preprocessing workspace separate)

In both branches one can reduce the final persistent space to \(\widetilde O(N)\), while allowing the above \(\widetilde O(N^{3/2})\) preprocessing time and temporary memory. In the far-face branch the static separator anchor histories are only a temporary individual-entry oracle for density recovery; discard them after recording the two periodic cross cores, retaining their first-row and first-column boundary anchor histories, sparse 2D prefix-sum tables, and the periodic dynamic Monge state. Each of these uses \(\widetilde O(N)\).

In the small-distance branch materialize the O(N(d+1)) strip and its MSSP only temporarily. Recover its O(N) periodic core points by the same telescoping density recursion, now using the strip's polylog entries. This is \(\widetilde O(N)\) recovery work after the strip MSSP. Again keep only first row/column fixed-anchor oracles and sparse core tables, not the finite strip. Use cross-only dynamic periodic structure and fixed-B q-self cutoff rather than keeping same-boundary strip matrices. The static positive inner threshold B is finite whenever the two designated boundary vertex sets are disjoint and the primal host component connected: the slope conservativity criterion of 37 says if inner D slope were a gradient there would be a reference path using only designated-boundary edges, contradicting disjointness. Finite reverse darts then give a finite +1-cycle threshold. Hence 42's fixed-B self cutoff works also in the small-d branch; B=0 trivial. This achieves polylog events by exactly the same cross convex optimization of 44. The cofacial/overlap query branch already has nearlinear persistent space. Thus a sharper final theorem is \(\widetilde O(N^{3/2})\) preprocessing time and working memory, \(\widetilde O(N)\) retained data-structure space, polylog worst update/query. This distinction between temporary preprocessor footprint and retained dynamic memory is important.

