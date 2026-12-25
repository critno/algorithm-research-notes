# Direct monotone anisotropic representative DP: deterministic nearlinear multibudget paths without transport or pivot extraction

December 25, 2026. **New main-line theorem candidate, much simpler algorithm.** For directed graph nonnegative rational edge costs in d coordinates, normalized strict budgets1, any 0<ε≤1, there is a deterministic actual-path algorithm using

   (C/ε)^O(d) (m+n log(n+2))

arithmetic operations, plus parameter enumeration and ordinary polynomial log/bit factors. It either returns a simple s–t path within1+ε in every budget or correctly reports no strict feasible path. Absolute C, no ζ dependence, no LP/MCF, no log d per dimension. It stores approximate path representatives with a finite family of anisotropic nominal bins and integer scalar objective directions. The comparator proof uses a one-sided logarithmic barrier of NOMINAL error, not actual path cost. The nominal bin vector is nondecreasing, so total variation of its difference from a strict comparator prefix is O(1) PER coordinate regardless of path length. Adaptive precision and hysteretic scalar directions make the barrier drift O(d). This avoids all pivot-search/dilation issues. It is an offline representative algorithm, not a deterministic streaming monitor that must accept every strict word, so the prior monitor lower bound does not apply.

## 1. Input and positive barrier

Remove edges violating zero budgets and discard those coordinates; d=0 ordinary reachability. Normalize others by B_i>0, remove edges with any normalized cost>1. Handle s=t and trivial graphs. For bit efficiency, H=n−1≥1, choose dyadic step h0≤ε/(100H), round normalized edge costs UP to h0 multiples, and divide by 1+H h0. This gives common rational costs c_e≥0; a strict original simple path still has every new cost≤1. Output new costs≤1+2α imply original≤(1+Hh0)(1+2α)<1+ε, where choose dyadic α∈[ε/32,ε/16]. Use ε only in analysis, algorithm α. Below strict comparator has costs≤1.

For e<α define convex increasing one-sided barrier

   f(e)=0 if e≤0; f(e)=−log(1−e/α)−e/α if 0≤e<α.
   g(e)=f'(e)=0 if e≤0; g(e)=1/(α−e)−1/α if e>0.
   s(e)=α−max(e,0), so g(e)+1/α=1/s(e).

f≥0, continuously differentiable, convex; on positive half g'=1/s², on negative half g'=0, Lipschitz bounds across0 by supremum curvature. Also

   1/s(e) ≤ (3/α) exp(f(e))

for all e<α, since e_+/α<1. Fix absolute μ=2^−10, slope grid η=μ/8, and very small absolute κ=2^−40 (κ≪μ/1000; constants below loose). For a nonnegative slope λ∈η·Z, define δ(λ) the largest dyadic power of two at most κ/(1/α+λ)². Then

   κ/[2(1/α+λ)²] < δ(λ) ≤ κ/(1/α+λ)².

No ideal error or barrier value is observed by the algorithm. It just preenumerates candidate slopes and bins.

## 2. The finite label family and algorithm

A LABEL is the pair (b,λ) of d-vectors. Choose integers t_i≥0 with

   λ_i=η t_i,    ∏_i(1+t_i)≤B*:=ceil((100/(αη))^d).

For each such λ, set δ_i=δ(λ_i); choose b_i a nonnegative integer multiple of δ_i with b_i≤1+α. A physical prefix cost vector X is compatible with label iff

   |X_i−b_i|≤δ_i for all i.

Each coordinate allows signed residual, not just lower-rounded bin. The algorithm stores ONE representative prefix walk and its exact cost vector X at each vertex and label, with scalar key λ·X, retaining smaller key among proposed candidates (ties arbitrary consistent first pointer). Labels are totally ordered first by increasing Σ b_i, then by DECREASING Σ λ_i, then arbitrary fixed tie-break. Initialize only source state at label b=0,λ=0 with zero path and key0.

Process each label in this order. At current label L=(b,λ), keys from earlier labels are seeds. Run a standard multi-seed Dijkstra-style settlement with nonnegative physical scalar edge costs λ·c_e. When settling a vertex v with finite representative X, consider every outgoing physical arc e:v→w; candidate Z=X+c_e. If Z compatible with SAME label, relax scalar key λ·Z into its unsettled target v-state. If target already settled, no improvement possible because cumulative scalar key is nondecreasing along edge. In addition, test compatibility of Z with ALL LATER labels L'=(b',λ'), and seed their vertex w state with key λ'·Z whenever smaller. Could restrict to b'≥b coordinatewise, but not necessary; order restriction alone suffices. Record predecessor state and edge on every accepted improvement. For same-label relax, predecessor settled earlier; for later label, predecessor belongs to completed label. Only settled source/vertex states generate candidates. A candidate not compatible with any permissible target is ignored. If any target state settles, return its actual representative path (erase cycles); otherwise negative.

Important: this is not assuming ordinary Dijkstra computes minimum λ·X over ALL prefix walks compatible with a bin, because different actual cost vectors can affect subsequent bin compatibility. It only ensures the following exact PROPERTY, sufficient for comparator proof:

For every settled state (v,L) and its final stored X, any physical arc e to w and ANY label L'≥L such that Z=X+c_e compatible with L', the state (w,L') is settled and its final representative X' satisfies

   λ'·X' ≤ λ'·Z.                                   (P)

For strictly later label, candidate is processed as seed before that label's Dijkstra. For same label, if w settled earlier its key≤λ·X≤λ·Z by nonnegative scalar costs and nonincreasing priority order of improvements; otherwise relaxation ensures eventual key≤candidate. (Settlement order is NONDECREASING numeric key; keys only improve downward before settlement.) This property remains valid when w=v, arbitrary zero-cost edges, and labels with λ=0. No exact min-over-all-label-compatible-prefix claim required.

Every stored representative is an actual walk. Every label has b_i≤1+α and δ_i≤κ α²<α. Thus any target path selected by algorithm has actual normalized costs≤1+2α, and cycle erasure preserves. Only completeness to prove.

## 3. Given strict comparator, construct a legal label trajectory

Let P=e_1,...,e_H' be a strict simple path (nonempty unless s=t), with true new-cost prefix S_j=Σ_{h≤j} c_eh, all S_j∈[0,1]^d. Reason existentially after algorithm. At comparator vertex j maintain a settled representative X_j and its label (b_j,λ_j) with δ_ji=δ(λ_ji). Define analysis-only errors/residuals

   e_j=b_j−S_j, r_j=X_j−b_j, |r_ji|≤δ_ji.

Induction starts at source label zeros, X_0=S_0=b_0=0, λ_0=0, e_0=0. We maintain e_ji<α and |λ_ji−g(e_ji)|≤μ, plus stronger |λ_ji−g(e_ji)|≤μ/4 immediately after an actual slope change. At each comparator arc a=c_e≥0, form candidate Z=X_j+a and S'=S_j+a. Coordinatewise following rules pick target b',λ' independently. Notation b,λ,δ,e,r for old coordinate.

**Provisional bin:** b^0=max(b, floor(Z/δ)δ). It is a δ multiple, b^0≥b, and r^0=Z−b^0 lies in [−δ,δ], since Z≥X≥b−δ. Set e^0=b^0−S'=e+r−r^0. Thus |e^0−e|≤2δ. If |g(e^0)−λ|≤μ keep λ'=λ. Otherwise choose nearest nonnegative multiple of η to g(e^0), with error≤η/2=μ/16. Let δ'=δ(λ').

**Actual monotone bin:**
- If δ'=δ, let b'=b^0.
- If δ'<δ, let b'=floor(Z/δ')δ'.
- If δ'>δ, let b'=max(ceil(b/δ')δ', floor(Z/δ')δ').

Let e'=b'−S', rtilde'=Z−b'. Note this rtilde is candidate residual; eventual stored representative may differ but must fit label.

We show these rules well-defined and satisfy b'≥b, |rtilde'|≤δ', e'<α, |λ'−g(e')|≤μ. Since old λ approximates g(e), A=1/α+λ differs from 1/s(e) by≤μ; their ratio within [1/2,2], actually within1±μα<1±.001. Hence δ≤4κ s². |e^0−e|≤2δ≤8κ s²<s/100; e^0<α, and along interval curvature≤2/s². Thus |g(e^0)−g(e)|≤16κ. If slope changes, |λ'−λ|≤μ+16κ+μ/16<2μ. Ratio (1/α+λ')/(1/α+λ) within1±2μα, so unrounded δ ratio between0.99 and1.01 and dyadic δ'/δ∈{1/2,1,2}.

If δ'<δ then λ'>λ, so update trigger g(e^0)>λ+μ≥g(e), hence e^0>e. By a≥0, b^0>b. Finer nested grid gives b'≥b^0>b, rtilde'∈[0,δ'). If coarsening δ'=2δ, ceil(b/δ')δ'≤b+δ; Z≥b−δ, so rtilde'≥−2δ=−δ', and rtilde'≤δ' by floor choice. b'≥b by construction. Same precision immediate. Hence |b'−b^0|=|r^0−rtilde'|≤δ+δ'≤3δ and |e'−e|≤5δ≤20κ s²<s/100. So e'<α and |g(e')−g(e^0)|≤24κ<μ/8. If no slope update then e'=e^0 and error≤μ. If update then error≤μ/16+24κ<μ/4. Moreover at a slope update

   |g(e')−λ| > 7μ/8

by trigger and |g(e')−g(e^0)|<μ/8.

**Order:** b'≥b in every coordinate. If b_i'=b_i, λ_i' cannot increase: an increasing slope requires e^0>e, b^0>b, and with same or finer precision b'≥b^0. Thus if whole b'=b, the new λ vector is coordinatewise≤ old λ. If b changes, sum b increases; if b identical and λ changes, sum λ decreases. Otherwise same label. Target is always later or same. This is why both signed residual and ceil in coarsening are essential; choosing ordinary floor on coarsening could break monotonicity.

We still need show chosen slopes and bins in finite family; next section gives uniform product bound. Once in family, property (P) ensures a settled (w,L') with representative X' and r'=X'−b', |r'|≤δ', and

   λ'·r' ≤ λ'·rtilde',
   e'−e = r−rtilde', so λ'·(e'−e) ≤ λ'·(r−r').       (I)

This inequality is the only use of optimization/replacement. It does not require representative path consistent with earlier comparator trajectory; only ends at same actual physical vertex. New label errors e' determined by nominal b' and comparator S', independent of which representative chosen.

## 4. Barrier drift uniform in number of physical arcs

For any constructed prefix, b_i nondecreasing starting0 and e_i<α, while strict comparator S_i nondecreasing∈[0,1]. Thus b_i=S_i+e_i≤1+α and scalar TV along prefix:

   TV_i := Σ_j |e_(j+1),i−e_ji|
        ≤ Σ Δb_i + Σ ΔS_i ≤2+α<3.                    (TV)

Even if H huge, no cumulative rounding-variation penalty. Convex differentiability gives

   f(e_(j+1),i)−f(e_ji) ≤ g(e_(j+1),i) Δe_ji.

Use |g−λ'|≤μ and summed (I) across coordinates to bound F_j=Σ_i f(e_ji):

   F_T ≤ μ Σ_i TV_i + Σ_{j=0}^{T−1} λ_(j+1)·(r_j−r_(j+1))
       = μ Σ TV_i −λ_T·r_T + Σ_{j=1}^{T−1}(λ_(j+1)−λ_j)·r_j

since r_0=0 and F_0=0. Signed final residual gives −λ_T,i r_T,i≤λ_T,i δ_T,i ≤κ α. Need bound the last sum without number of steps or oscillations.

**Hysteretic slope variation lemma.** For each coordinate independently consider interval between two consecutive actual changes of λ (starting t0=0, λ_0=0, g(e_0)=0). Let t be next change time, old λ=L throughout j=t0,...,t−1, A0=1/α+L. At previous update |g(e_t0)−L|≤μ/4 by stronger invariant. At new update |g(e_t)−L|>7μ/8, so |g(e_t)−g(e_t0)|≥5μ/8. New slope within μ/4 of g(e_t); therefore

   |λ_t−L| ≤ |g(e_t)−g(e_t0)|+μ/2 ≤2 |g(e_t)−g(e_t0)|.

At old j=t−1, |g(e_j)−L|≤μ. Last step |e_t−e_j|≤5δ_j and curvature bound above gives |g(e_t)−g(e_j)|≤40κ. Hence both endpoint values g(e_t0),g(e_t) plus1/α ≤A0+μ+40κ≤2A0. On entire scalar interval between e_t0 and e_t, g monotone and g'≤4 A0² (zero on negative half); thus

   |g(e_t)−g(e_t0)| ≤4 A0² |e_t−e_t0|
                    ≤4 A0² Σ_{j=t0}^{t−1}|Δe_j|.

Old δ_(t−1)≤κ/A0². Multiply:

   δ_(t−1)|λ_t−λ_(t−1)| ≤8κ Σ_{j=t0}^{t−1}|Δe_j|.

Successive change intervals disjoint; summing all, including final partial interval with no change (zero contribution), yields

   Σ_j δ_ji |Δλ_ji| ≤8κ TV_i.

This is precisely why slope update threshold and snap margin are separated; naive rounding could jump back and forth at a breakpoint with arbitrarily tiny e variation. Now |r_ji|≤δ_ji, so

   F_T ≤ d κ α + (μ+8κ) Σ_i TV_i
       ≤ d[κ α+3μ+24κ] < d.

All constants absolute. The argument applies at every prefix, regardless how actual representatives vary within bins. No assumption on direction variation from graph size/hops beyond hysteretic control and monotone b. This proves barrier uniform bound and no coordinate reaches α.

## 5. Existence inside finite label family; induction not circular

Since F_T<d all e_i<α and |λ_i−g(e_i)|≤μ,

   ∏_i (1/α+λ_i) ≤ ∏_i (2/s(e_i))
                  ≤ (6/α)^d exp(F_T) ≤ (18/α)^d.

For integer t_i=λ_i/η, since 1/α≥1 and η<1, 1+t_i≤(1/α+λ_i)/η. So ∏(1+t_i)≤(18/(αη))^d<B*. And b_i=S_i+e_i≤1+α, b_i≥0, a δ_i multiple. Thus chosen label belongs to enumeration.

Potential/label existence is noncircular: before looking up actual next state, temporarily use candidate Z itself as next representative, with residual rtilde'. This has |rtilde'|≤δ', and (I) at this last step holds as equality. All prior steps already proved, slope rules give e'<α and valid hysteresis, monotone b gives TV, so §4 applies to this provisional prefix and proves F'<d. Hence label exists, algorithm property (P) supplies actual stored representative satisfying (I), and §4 bound still valid for updated prefix. Induction continues along every edge of strict P. Eventually target has a settled label. If algorithm terminated earlier with target, already good. Failure only if no strict path. If strict path has zero-length edge segments, all rules still hold.

Note we never compute comparator prefix S or ideal g within algorithm. Those are existential choices among enumerated labels to prove (P) chain. The actual optimizer uses rational scalar keys, not real barriers.

## 6. Size, time, bits

Number of slope integer vectors with ∏(1+t_i)≤B* is ≤(B*)² [Σ_{q≥1} q^−2]^d≤(B*)² 2^d=(C/α)^O(d): use 1_{prod≤B}≤B²/prod². Enumerate recursively, each partial vector extends by zeros, in O(d) per prefix/leaf and parameter-polynomial arithmetic. For any enumerated λ, not only comparator-generated one,

   ∏(1/α+λ_i) ≤ (2/α)^d ∏(1+t_i)
   ∏ δ_i^-1 ≤ (2/κ)^d ∏(1/α+λ_i)² ≤ (C/α)^O(d).

Hence for fixed slope vector, #b vectors≤∏(2+1/δ_i)≤(C/α)^O(d). Total labels P0=(C/α)^O(d), independent n. Enumerate/sort by exact dyadic sums, parameter polynomial. For each label one Dijkstra-style phase settles ≤n vertices and scans ≤m outgoing arcs. Per candidate can naively test all later labels for compatibility and compute their keys using O(d) operations, so total O(P0² d m + P0 d n + P0 n log n) arithmetic, absorbed announced (C/ε)^O(d)(m+n log n). No special data structure needed. Store O(P0 n d) path cost/key/pointer data and labels. Standard binary heap adds log n on relaxation; Fibonacci heap or ordinary O(log n) factors both fit nearlinear claim. Preprocessing arbitrary rational budgets/costs charges input bit lengths.

Bit model: choose dyadic α and h0 as above; rounded/rescaled c_e are rational with common denominator 2^q+H (if h0=2^−q), q=O(log n+log1/ε). Directions grid η fixed dyadic, t_i≤B* numeric so O(d log(1/ε)) bits. δ_i computed by exact comparing dyadic powers with κ/(1/α+λ_i)²; O(d log1/ε) exponent/bit length. b_i dyadic bounded similarly. All actual representative paths follow parent pointers either to earlier labels, or earlier settlement within same label, so length≤P0 n; exact stored path cost numerators and scalar keys have O(log n+d log1/ε) bits beyond original normalization reading. No rational denominator explosion, no exp/log computations algorithmically. Standard big integer arithmetic gives polynomial log/bit factor. Return actual path following pointers and erase cycles in O(P0 n) time; after cycle erasure at most n−1 edges.

## 7. Scope and why natural

This is a new direct algorithm independent of previous smooth transport proofs. One often rounds path prefixes and keeps representative per bin; naive repeated merging can accumulate error proportional to number of edges. Here nominal bins are **monotone even as precision changes**, so error between nominal bins and a real feasible comparator has bounded total variation. Scalar representative replacement protects a chosen direction, yet unknown comparator direction can be guessed through a compact finite family of integer slopes. The derivative of logarithmic barrier makes near-boundary coordinates more expensive; precision proportional to inverse squared slope controls integration-by-parts drift. Bounded barrier sum makes product of all precision/slope levels only singly exponential in d. This turns adaptive proof into explicit state DP without any global flow/certificate or hidden endpoint recovery. Negative edge costs would break nominal monotonicity/Dijkstra and are not covered. Exact hard resource constraints are not addressed here. No external peer review; internally derived as standalone proof, suitable for focused independent verification.

## 8. Sharper explicit epsilon exponent: 3d, not a large unspecified constant

After initial proof, exact-agent observed tighter natural enumeration. Use slope integer grid λ_i=η t_i as before, but enumerate only

   ∏_i (1+α λ_i) ≤ 18^d.

The comparator satisfies this directly from §5. Choose bound 32^d instead if desired for generous constants. Number of integer slope vectors is bounded by weighted counting with exponent2:

   N_slope ≤ 32^(2d) Σ_{t_1,...,t_d≥0} ∏_i (1+αη t_i)^(-2)
           = 32^(2d) [Σ_{t≥0}(1+αη t)^(-2)]^d
           ≤ 32^(2d) [1+1/(αη)]^d ≤ (C/α)^d.

Enumerate by recursive product budget constrained to this exact rational inequality, each partial prefix extends by zeros, no numerical high-dimensional product range enumeration. For each λ, ∏ δ_i^-1 ≤(2/κ)^d α^(-2d) [∏(1+αλ_i)]² ≤(C/α²)^d. Thus ALL labels P0≤(C/α³)^d, with absolute C. No extra polynomial in 1/α beyond this exponent, other than bit/log factors.

Also do not scan every later label per candidate. From old λ, comparator §3 has |λ_i'−λ_i|≤2μ and both on η=μ/8 grid; at most 33 possible nonnegative integer t_i' per coordinate. Enumerate these C^d direction neighbors, discard violating slope product. Given λ' and hence δ', candidate Z compatible with target b' iff b_i' grid multiple δ_i' in [Z_i−δ_i', Z_i+δ_i']; interval length2δ_i' contains at most three multiples. Enumerate at most3^d bin tuples, check b_i'∈[0,1+α], optional b'≥b, and later label order via preenumerated dictionary. This preserves every comparator transition and same-label Dijkstra transition; any other proposed label irrelevant to completeness. Deterministic sorted dictionary with binary search O(log P0) or standard ordered maps sufficient. Each outgoing candidate uses C^d poly(d,log P0) work, absorbed in C^d ordinary log factors (log P0=O(d log 1/ε)). Thus sharpened deterministic arithmetic time

   (C/ε³)^d (m+n log(n+2)) · poly(d,log(1/ε))

with bit-log factors from §6. Equivalently C^d ε^-3d nearlinear graph. Store P0 n states each with d-coordinate actual cost vector and parent pointer. This is tighter than headline (C/ε)^O(d), while exact sibling's leading-one ε^-d with higher polynomial graph factor remains a distinct non-dominated result. The direction grid step absolute constant and inverse-square spatial widths are precisely the separate ε^-d and ε^-2d contributions. No claim yet of leading-one nearlinear.
