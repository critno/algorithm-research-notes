# Las Vegas expected linear-time exact minimum mean cycle

## Main theorem
For an aligned finite-real Monge complete digraph (offdiagonal arcs) or its monotone-interval legal subgraph described in MONOTONE-INTERVAL-MONGE-EXTENSION.md, exact minimum mean cycle value and an attaining 2- or 3-cycle, or a report of no directed cycle, can be computed in **O(n) expected arithmetic/comparison time and O(n) working space**, always correct. The deterministic fallback is O(n log n) from ALIGNED-MONGE-MEAN-SSSP.md. This is a strongly polynomial bound in the real-arithmetic model, without integer/bit-length factors or edge enumeration. It uses the exact linear-time negative-cycle decision primitive in LINEAR-ALIGNED-MONGE-NEGATIVE-SSSP.md and the 2/3-cycle structural theorem; does not require a new linear algorithm for all plane minima of a cycle-decomposable 3D Monge array.

## Decision primitive
For parameter λ finite, subtract λ from every legal weight. The finite Monge completion remains Monge, legality unchanged. The linear negative-cycle procedure (all vertices initialized zero) answers exactly whether some directed cycle has mean <λ. Strictness is appropriate. Use just detection, no witness necessary in recursive tests. To decide whether graph has any cycle at all, instead set every legal weight −1, which has constant finite Monge completion: negative cycle in that altered graph iff any original directed cycle exists.

## Constant partition recurrence
Fix r=64. For n<128 (or any sufficiently large fixed base threshold), brute enumerate all legal 2- and 3-cycles, picking exact minimum (finite or +∞). By structural theorem this is correct. Its cost bounded O(n) with absolute constant depending on base threshold.

For larger n partition ordered vertices into r consecutive groups as equally as possible; group sizes <=ceil(n/r). Form family of m=binom(r,3)=41664 subinstances, each induced by union of three distinct groups. Each subinstance has at most 3ceil(n/r) vertices. Since a global minimizing cycle can be chosen with 2/3 vertices, all its vertices lie in at most three groups and hence in some subinstance. Conversely every subinstance cycle is original-valid. Thus global optimum equals min of the subinstance optima, taking +∞ when no cycle. All subinstances remain in class: restrict to sorted vertex subsequence, Monge completion restriction valid, original legal row intervals map to monotone endpoint intervals in subsequence. Given selected indices and original endpoints, compute transformed endpoint ranks by two monotone pointers in O(subinstance size), with empty intervals handled by inverse bounds. Concatenating three chosen groups gives ordered indices directly. Legal oracle maps subinstance indices back to originals in O(1). Along recursion, store map to original IDs either directly in local arrays or construct child by indexing parent global-ID array (O(child size)); avoid growing query depth.

Visit the m subinstances in a uniformly random order, maintain incumbent value λ=+∞ and witness none initially. For each subinstance H:
- if incumbent infinite, use all-weights−1 decision to test whether H contains any cycle; skip if not;
- otherwise use exact strict test on weights W−λ to decide whether opt(H)<λ;
- recurse to compute full exact minmean of H only when test succeeds; update incumbent to returned exact value and witness, which is necessarily a strict improvement.

After all subinstances, return incumbent. Correctness deterministic conditional on any permutation: every skipped instance cannot improve incumbent (or has no cycle), and successful recursion obtains exact strict lower value. By coverage, final min globally exact; returned child witness is a legal 2/3 original cycle, mapped through ID arrays. No error probabilities due to randomization; Las Vegas only affects work.

## Expected work
Fix input instance of size n and all its m exact subinstance values. Since visit order uniform, recursive solves correspond exactly to strict record-low values (ignoring +∞). The probability that position j is a strict new record is at most 1/j by exchangeability, even with ties (strict minimum may be absent so probability smaller). Thus expected recursive count <=H_m<=1+ln m<11.64. Child size n'<=3ceil(n/64)<= (3/64+3/128)n=0.0703125 n for n>=128. Product H_m*0.0703125<0.82<1.

All family enumeration/shuffle, child restriction construction, and exact threshold tests at this node cost O(n): m and r fixed absolute constants and each child subinstance size O(n/r), with O(1)-time oracle; generate each child only when visited. Let T(n) be worst-input expected work for size <=n, using independent permutations in recursive calls. Conditional on current node permutation, recursive subinstances selected by their deterministic exact optimum values (not random running times); each chosen child has expectation <=T(floor(0.0703125n)). Hence

  T(n) <= C n + H_m T(floor(0.0703125 n)).

Induction with sufficiently large constant K>=C/(1−0.82) and base covered gives T(n)<=K n. Every execution finite (children shrink), no chance of incorrect answer. The constant factor from many subinstances is large; deterministic O(n log n) algorithm may be preferable in implementation. We claim asymptotic result, not measured speedup.

Only one child materialized at a time and processed depth-first. Parent retains vertex list/endpoints O(n), random order of fixed m triples O(1) storage in asymptotic n, best witness length <=3. Child work memory O(n') and ancestor sizes geometric, total O(n). Threshold-test scratch freed before recursion and reused. Path mapping via original IDs O(n) across stack.

## Optional variants
- Choose other sufficiently large fixed r/base threshold with H_binom(r,3)*3ceil(n/r)/n<1, trading constants; r=64 is simple explicit safe choice.
- If self-arcs included and weights still finite Monge, first check their means and use same family (every singleton lies in some three-group union). Such loops can be included in decision via direct sign check; nonempty cycles of length 1/2/3 suffice by same inversion argument. Our main no-self model uses prior theorem unchanged.
- The method is the standard randomized optimization / Chan record argument for converting efficient decision into optimization using constant-size decomposition; cite this as an established algorithmic framework, not a novel technique. New ingredients here are linear exact negative-cycle decision under aligned Monge interval legality and bounded 2/3-cycle witnesses preserving induced subinstances. Even though general cycle-decomposable Monge-array plane minima historically take O(n log n), our global minmean can be optimized linearly in expectation using graph decision. No result for arbitrary Monge 3D plane minima follows automatically.

## Related prior context
The classical small-block result of Weiß et al. (J Scheduling 2017, DOI 10.1007/s10951-016-0490-0) implies the 2/3-cycle lemma and our earlier self-contained inversion proof establishes it directly. Aggarwal–Park FOCS1988, *Notes on Searching in Multidimensional Monotone Arrays*, introduced O(n log n) plane minimum search for cycle-decomposable Monge arrays; our deterministic triple minimization essentially this framework with ordered/legality restrictions. The present linear expected optimization is different: it needs only one global optimum and a linear threshold decision (not all middle-index plane minima). A focused novelty search for this aligned-Monge graph cycle problem found no matching result; no definitive historical first assertion.
