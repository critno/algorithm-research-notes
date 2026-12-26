# Direct persistent-envelope construction of a whole real Monge matrix chain

Dec 26 2026. Prefer this proof of the explicit whole-product theorem over the earlier grid-based construction MONGE-WHOLE-PRODUCT-CONDENSED.md. The grid gadget reduction remains useful for arbitrary interval-entry queries (MONGE-INTERVAL-PRODUCT-ORACLE.md), but is unnecessary here.

## 1. Theorem and notation

Let A_1,...,A_k be conformable anti-Monge real matrices of dimensions d_0 x d_1,...,d_{k-1} x d_k, all d_i>=1, with nonnegative adjacent mixed differences

    Delta_A(s,j)=A(s,j)+A(s+1,j+1)-A(s,j+1)-A(s+1,j).

Input each in condensed representation (first row, first column, nonzero Delta triples). Let D=sum_i d_i, T=2+k+sum_l delta(A_l), S=D+T. All entries finite, no bounded bit-length or weight magnitude requirement on real RAM. Then full max-plus product C=A_1⊗...⊗A_k has core O(S log S), and its condensed representation can be computed in O(S log² S) exact real arithmetic/comparison time and space. With redundant-interface compression from MONGE-REDUNDANT-INTERFACE-COMPRESSION.md (itself adapting GGK's pairwise idea), strengthen core O(T log T), construction O(D+T log² T), output size O(d0+dk+T log T). Min-plus Monge follows by negating inputs/output.

The core estimate is global in total original inputs, not a recurrence involving intermediate product core sizes. We never actually extract intermediate cores. Exact arbitrary interval entry queries remain covered by separate sparse grid realization; this theorem constructs the whole product explicitly.

## 2. Persistent column profiles and single-crossing envelope

Use a fixed complete binary segment tree over ORIGINAL source row index s=0..d0-1. A profile f(s) is stored as base value f(0) plus persistent jump tree of values J_f(s)=f(s)-f(s-1), s>=1. Each node stores sum of jumps and two child pointers. J may be negative; no monotonicity of individual f is needed. Uniform scalar add only changes base. Point update of one jump takes O(H0) work and creates one fresh absolute jump value, H0=1+ceil(log2(d0+1)). Ordinary path-copy persistence, no canonical interning or dictionary required.

Suppose current partial product C is anti-Monge, which is standard max-plus closure (negate the min-plus Monge fact; GGK Fact7 cites Yao82). Its columns are profiles f_i(s)=C(s,i). For i<i', f_{i'}(s)-f_i(s) is nondecreasing in s, by telescoping adjacent mixed differences across intermediate columns. For arbitrary REAL scalar offsets a_i (no order assumptions on them), this monotonicity persists for f_i+a_i.

**Envelope splice lemma.** Let I,J be arbitrary nonempty disjoint ordered subsets of column indices with every i in I less than every j in J, and take envelopes L(s)=max_{i in I}(f_i(s)+a_i) and R(s)=max_{j in J}(f_j(s)+a_j). The strict winning set {s:R(s)>L(s)} is a suffix, possibly empty/all. Indeed at any strict win choose a maximizing j from J. It strictly beats every candidate of I at that s, and since its difference against EACH such candidate is nondecreasing, it continues strictly beating all of them at every later s. Choose left on ties. Thus max(L,R) is a prefix of L followed by suffix of R. This holds for ANY per-candidate offsets, even during partially completed updates; no assumption the envelope itself is an actual Monge matrix row is needed.

Find first strict right-win s* in O(H0) tree operations: compare bases at s=0 and values at terminal row; if not trivial, binary descend simultaneous aligned jump trees, using accumulated prefix masses to compare two profile values at each split endpoint. The Boolean predicate is monotone even though jumps signed. Once crossing found, reuse all aligned subtrees on each chosen side, and the single boundary jump at s*>=1 (if both sides used) is R(s*)-L(s*-1). Path-copy O(H0) nodes, recompute sums. If s*=0 or no crossing, entire root reused with its base. Critically: **a single envelope merge creates at most ONE new leaf value at an absolute source coordinate**. All other jump leaves unchanged and reused at their same absolute positions. This is true regardless of weight magnitudes and whether jump sign is positive or negative.

## 3. One new factor from existing persistent roots

Let C be current product of dimension d0 x r, with its r actual column-profile roots represented, not the extracted core. Let next factor A be r x c.

We want its output column j:

    g_j(s)=max_{0<=i<r} [f_i(s)+A(i,j)].

Build ordinary balanced outer segment tree on shared indices i. Node stores actual pointwise envelope of all candidates in its interval (persistent inner profile root+base), plus lazy scalar addition accumulator. Every leaf's profile is f_i shifted by A(i,0). Construct initial column j=0 bottom-up in O(r H0) work; each internal merge of ordered child index sets uses Section 2. Store g_0 by copying envelope root+base pointer pair. Outer tree itself may be mutable because saved inner profile snapshots are immutable and scalar bases copied by value.

For arbitrary contiguous range add of scalar z to all a_i in that interval, fully covered node's envelope base and scalar tag both increment z, no jump changes. Before partial descent push scalar tag to children bases/tags, reset parent. After descendant updates, recompute envelope of parent via one-crossing child merge. O(log(r+1)) visited nodes, so O(H0 log(r+1)) work/new inner nodes, at most O(log(r+1)) fresh absolute single-jump values. No collapsed-chmax tag at all in this direct whole-product construction. Shifts need not be nonnegative; envelope splice property from Section 2 applies to the current arbitrary offsets.

Moving from output column j to j+1, condensed A gives exactly

    A(i,j+1)-A(i,j)
       = [A(0,j+1)-A(0,j)] + sum_{0<=h<i} Delta_A(h,j).

First apply base difference uniformly to ALL candidates (one root shift); then for each nonzero density (h,j,q) perform suffix-index addition q to [h+1,r-1]. After these updates every leaf has exact desired offset A(i,j+1); root envelope is exact g_{j+1}. Partial updates in any order fine by Section 2. Save root+base. Iterate all j. Group input core triples by column (sort O(delta log(1+delta)) safe); no dense A entries consulted except its supplied first row and first column.

At end, c saved inner column-profile roots are the actual columns of next partial product. Monge closure guarantees they satisfy Section 2 for the following factor. Discard current outer tree, reuse immutable inner subtrees globally. Never extract intermediate condensed product or make time depend on its actual number of mixed differences.

## 4. Initialization and global leaf count

Initialize first factor A_1 directly from condensed data. First column profile supplied, build jump tree in O(d0) and count at most d0-1 absolute leaf values. To get each subsequent first-factor column j+1, base changes by A_1(0,j+1)-A_1(0,j); for every nonzero (h,j,q), point-increment jump at absolute s=h+1 by q. This follows from same telescoping formula as Section 3, now applied to row jumps. Each such point update creates one fresh absolute leaf. Save each actual column root. Initialization O(d0+d1+delta(A_1)H0) after sorting.

For factors l>=2, initialization of outer tree creates at most d_{l-1}-1 fresh absolute jump values (one per merge); each nonzero density causes O(log(d_{l-1}+1)) envelope merges and hence that many new leaf-value pairs. Uniform column shifts create none. All copied pointers/subtrees and reused leaves stay at same absolute source coordinate. Therefore throughout ALL stages, total number of distinct pairs (source jump coordinate, actual real jump value) ever created is at most

    L=O(d0+delta(A_1)+sum_{l>=2} [d_{l-1}+delta(A_l)log(d_{l-1}+1)])
      = O(S log(S+1)).

All leaf-pair counting is purely combinatorial; values can coincide, which only reduces distinct count. No explicit set or dictionary of these pairs is needed.

Actual time including grouping core triples, initialization, all suffix range adds, and saving column roots:

    O(S log(S+1) + H0*[d0+delta(A_1)+sum_{l>=2}(d_{l-1}+delta(A_l)log(d_{l-1}+1))])
    = O(S log²(S+1)).

Global total immutable allocated inner nodes obeys same bound. Mutable outer tree and column pointer arrays add O(sum dimensions). All operations use exact additions and comparisons plus ordinary index arithmetic. In particular O(log²) not O(log³): no balanced interning dictionary factor.

## 5. Extract final core and exact boundary

Let final actual product columns g_0,...,g_{d_k-1}. For each absolute source jump s>=1, anti-Monge implies J_{g_j}(s) NONDECREASING as j increases:

     J_{g_{j+1}}(s)-J_{g_j}(s)
         = Delta_C(s-1,j) >=0.

Every nonzero density of C is a strict increase in such a sequence for fixed s. Charge it to the distinct pair (s,J_{g_{j+1}}(s)). A monotone sequence cannot strictly increase to the same value twice, so this map injects support into the global family of created absolute jump-value pairs counted in Section 4. Consequently

    delta(C)<=L=O(S log S).

This is the whole-chain core-sparsity theorem. It does not follow by repeating a factor-2 bound at each binary multiplication.

Extract actual density triples in O(d_k + delta(C) H0) tree operations by contrasting each pair of consecutive final profile roots. At an aligned interval of source jumps, all leaf differences J_new-J_old are nonnegative. Equality of stored subtree sums therefore CERTIFIES all leaf differences zero even if trees not canonically interned. Prune equal sums; recursively open children whenever positive difference, and at a differing leaf report its exact difference as Delta_C(s-1,j). Union of root-to-leaf paths costs O(H0) per emitted density plus O(1) root tests per compared pair. Return first row C(0,j) from all stored bases, first column C(s,0) by one tree traversal/prefix running sum. Condensed output complete. All real arithmetic exact. Overall O(S log² S) time/space, as asserted.

After redundant-interface compression, use T instead of S in this entire algorithm: total compressed dimensions O(T), density sum≤original sum. Original full product core support recovered by expanding only group boundaries, cardinality EXACT equal (MONGE-REDUNDANT-INTERFACE-COMPRESSION.md §3), boundary arrays restored from offsets. Thus total O(D+T log² T), core O(T log T), endpoint vectors O(d0+dk). Optional transpose every factor and reverse sequence before processing to use smaller original profile dimension min(d0,dk) in H0.

## 6. Comparison and attribution

Russo, Monge properties of sequence alignment, TCS 423 (2012), DOI 10.1016/j.tcs.2011.12.068, §§3.1–3.3: MMT/AMMT uses ordered-column maxima trees storing transition points, persistent structural updates during a row sweep and threshold recomputation using entry/winner oracles. Core extraction Lemma13 uses nonnegative density sums to recursively prune. Theorems14/18 time explicitly depends on output core (one may transpose to choose factor input core). It does not give a global multi-factor absolute-jump-value charge. Our construction stores actual exact column-envelope JUMP TREES, each maximum splice creating one fresh boundary jump, not just winning-index transition trees, and carries the actual profile roots through all factors WITHOUT materializing their condensed cores. This yields a global count. Use appropriate attribution for ordered-envelope and density-pruning ideas. Koo–Moschetti arXiv:2611.37563v1 also prior range-add/one-crossing profile splicing in a different red-blue DP; the present simpler direct factor sweep does not need their chmax-min lazy collapse. Korogi arXiv:2610.20983 prior persistent weighted profile splicing for range WLIS.

GGK arXiv:2408.04613v2 Theorem1 bounds two-factor core ≤2(delta(A)+delta(B)), Theorem2 faster pairwise algorithm O(p+q+r+(delta(A)+delta(B))log(1+delta(A)+delta(B))). Our theorem not an improvement for a single pair, but direct many-factor computation and core bound O(total condensed size log), especially when repeated pairwise factor-2 multiplication may blow up. In a balanced k-factor tree that theorem alone gives root core up to O(k sum input densities), capped by output dimensions. Core-sum contraction (GGK Lemma13) is not a count bound for arbitrarily small nonzero real densities. GGK Appendix B.1 explicitly highlights blowup obstacle in weighted range-LIS construction. Focused primary literature search on iterative/core-sparse multiple-factor composition found no identical whole-chain absolute-jump charge or total-input logarithmic core-size result. Do not claim general constant-factor strengthening of their pairwise bound; two-factor algorithm remains useful. Static range-entry oracle is a distinct stronger query facility via grid geometry; this direct proof alone outputs only full product.

