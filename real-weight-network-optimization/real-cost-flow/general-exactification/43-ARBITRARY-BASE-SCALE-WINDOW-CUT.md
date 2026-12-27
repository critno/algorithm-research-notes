# Scale-window CUT directions with arbitrary base capacities under mate-only changes

Research note, December 27. This is a one-gain CUT interface, not a laminar all-demand congestion approximator nor an affine price fitter. It is useful with the capacity-normalized paired potential. It permits polynomial multiplicative variation around arbitrary positive real base capacities, and exploits the special original cap-node mate contraction to avoid scanning every numerical scale.

## 1. Model

Use original cap-pair graph, both records at each artificial q_a having common base a=u_a>0. The current positive control weight l_e lies in [a_e/P0,P0 a_e], P0≤N^C for fixed C, though a's spread is arbitrary. Gain d=b−B_A l, balanced. Ghost activation/deactivation changes the indicator A. Original true mate contractions merge one q_a into its chosen physical endpoint; a pair has at most one such event. Other physical arc deletions or arbitrary contractions are excluded from the efficient dynamic claim. We allow fixed sparse changes of the l controls and A indicator at their own records.

We require an ordinary polynomial-range weighted maximum cut ratio oracle, returning a cut S of large |d(S)|/l(δS) within factor K, with dynamic point gain and edge-weight updates and exact or certified output. The construction here adds only an additive O(τ) tolerance to the ratio, where τ≥N^{-C} is the outer descent tolerance. It does NOT give an arbitrary relative error for near-zero ratios.

## 2. Scale windows

Sort arbitrary a by comparisons. Pick greedy bucket representatives s descending: start at maximum unused a, take all a∈[s/P,s] (P≥N² a fixed power of N), continue. Thus successive s decrease by factor at least P. For each s form window

 high a>s,
 mid L_s≤a≤s,
 low a<L_s,

where L_s=s/(P P0² N^C1), with C1 large enough to make total low weights and base capacities ≪τ λ_s, λ_s=s/(N P P0). Exact rational/field comparisons suffice; no log of input magnitude. Each physical edge is mid in O(1) windows (or O(log N) if the fixed polynomial constants are allowed varying), and its actual mid weights have polynomial spread.

Contract high edges in the window. Aggregate b on the high components. The gain contributions of high edges cancel; omit low contributions to gain. Retain all mid records with actual l and current A indicator. Actual low total weight is ≤NP0 L_s, hence omitting its divergence changes any cut gain by at most this quantity, and omitting the edges changes any cut weight by at most the same amount.

For each high component with no incident mid edge, only aggregate b(C) remains in the approximate gain. Collapse all positive isolated components into one synthetic vertex with their total positive gain, all negative isolated components into another; zero-related isolated comps can join either. The choice for a sign-oriented maximizing cut can include all positive isolated components and exclude all negative isolated components, since their mid contribution to boundary weights is zero. Keep the actual list or implicit component hierarchy for lifting membership.

Add a regularizer star from a new zero-gain vertex to every retained component and synthetic vertex, each edge weight λ_s. Thus any nontrivial physical cut has regularized denominator at least λ_s, and the extra total is at most O(N λ_s). A cut isolating only the artificial star center, or no physical component, has zero gain and is discarded. The approximate gain is balanced by construction. All extra weights have polynomial range with mid weights.

## 3. Approximation

Take a true cut S whose gain oriented sign is positive. Choose window s whose base bucket contains the largest a_e crossing S. No high edge crosses it, so S is a valid union of high comps. Its true cut denominator is at least s/(P P0). On the window choose isolated sign membership that maximizes the approximate gain; this cannot worsen it. The regularizer sum≤O(Nλ_s)=O(s/(P P0))≤O(true cut denominator). Omitted low total is tiny compared to τ λ_s. Hence the candidate window cut has gain-to-regularized-denominator ratio at least a constant factor of the true ratio minus O(τ). (When the true ratio itself is O(τ), the lower bound is vacuous and this is sufficient.)

Conversely for any returned nontrivial window cut, lift synthetic sign membership. Its true gain differs by at most o(τ λ_s), true denominator at most regularized denominator plus o(τ λ_s). Thus lifting decreases a positive regularized ratio by at most a small additive O(τ) plus a constant factor. One should handle large ratios by keeping the exact inequality |d_true|≥|d_window|−err_gain and l_true≤l_window+err_weight rather than claiming additive error alone when the ratio is arbitrarily large. Taking maximum over window certificates yields a K'=O(K) approximation with additive O(τ). In particular the outer potential can distinguish ratio ≥C K τ from ≤τ up to constant retuning.

The implementation may compare certified regularized charges without scanning all omitted records; the inequalities give valid approximate direction and conservative full-cut weighted step bound. Exact reporting of that cut on omitted low records still requires an appropriate reporter/implicit membership interface; this note does not assume it free.

## 4. Static construction and gain aggregation

Construct the maximum spanning (Kruskal merge) forest on base edge weights. All high components at all s are node/subtree groups in a merge hierarchy, with tied weights treated atomically. Each tree node component persists on an interval of scale windows; compute its b(C) once by subtree sum. Its positive or negative mass can be added to all windows in its lifespan by one difference-array range event. For each window subtract from synthetic mass the components incident to a mid edge (already explicit); total explicit component-mid incidences O(N polylog N). This avoids repeated enumeration of every isolated vertex at every numerical scale. Represent high membership implicitly by merge-tree ancestor queries. Total initial graph representation size/work O(N polylog N) plus the summed local polynomial-range oracle initializations.

For a control weight change or A-membership change, only its mid windows need explicit gain/weight updates. High contributions are canceled; low error remains bounded by its fixed cutoff. If no arbitrary contractions occur, static b(C) remains fixed. Thus the polynomial-range oracle is instantiated on a collection of overlapping local copies with bounded total record volume, never on a graph encompassing the whole arbitrary spread.

## 5. True mate contractions special recourse

At actual cap-node mate contraction, original q_a supply is u, the q_a node attaches to its selected physical endpoint. Consider a window relative to base u.

- If u>s, both original pair edges are high, and q_a and both physical endpoints were already identified. The contraction does not affect this window.
- If L_s≤u≤s, both pair records are mid. Apply explicit local merging/update according to the polynomial-range interface (if that interface only allows deletions and gain updates, use its prescribed contraction implementation). The pair is mid in O(1) windows.
- If u<L_s, q_a has no high or mid incident records, because both original edges are low. Leave its original synthetic static b contribution in the window representation, ignoring actual contraction. On lifting, assign q_a to the same side as its contracted mate endpoint. Such reassignment affects only omitted low records and changes the exact gain by at most u plus associated low active l. Total base u and l across ALL low pairs is within the chosen tiny additive-error budget. Consequently this ignored merge does not invalidate the approximation and needs no mass propagation across the numerous higher-scale windows.

For a mid contraction, q_a and mate endpoint may merge explicit vertices; if a high component previously contained q_a that would contradict mid base of both pair arcs unless an earlier allowed contraction already occurred (only one per pair). Its static gain u can be transferred explicitly. The selected q assignment on lifting always respects all actual mate identifications. Original pair base remains fixed (including a tiny-weight ghost variable); all relative controls must stay within P0 range. Physical deletions of high ghost arcs or arbitrary true tight merges would alter high components beyond this argument; that is a genuine excluded interface.

## 6. Scope

The proof gives a scale-free normalized CUT construction for one gain and the specified local update model. It does not construct a common linear router for all demands; it does not solve arbitrary-spread AFFINE/protected fitting. Static general affine fitting is separately reduced to ratio/gain in 41, and static weighted expander linear fitting is 40. Integrating them in one dynamic nearlinear normalized support algorithm still requires robust price updates and cut reporting through the window lift.
