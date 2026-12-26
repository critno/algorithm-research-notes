# Product-weighted incomparability graphs: all-pairs mincuts among minimum-mass terminals

Let P arbitrary finite poset, each vertex v has positive real mass a_v. Each incomparability edge uv capacity a_u a_v. Let a0=min_v a_v, terminal set T={v:a_v=a0}. Weighted counts p_v=Σ_{u<v}a_u, q_v=Σ_{v<u}a_u, total M=Σ a_v, degree D_v=a_v(M−a_v−p_v−q_v), score b_v=M+p_v−q_v.
Given these counts, exact local edge connectivity between ANY two distinct terminals of T admits O(n log n) preprocessing, O(1) query time, O(n) space, actual cut compact witness and O(n) expansion, real arithmetic strongly polynomial. Also weighted value tree (or terminal Gomory–Hu tree in relation to cuts of original graph) via Gusfield compact-cut acceleration O(n log n). This does NOT assert arbitrary weighted all-pairs mincut; earlier counterexample to arbitrary product-weighted global structural lemma still stands.

## Structure

For s,t∈T, suppose λ(s,t)<min(D_s,D_t); otherwise degree singleton wins. In connected underlying graph both mincut sides connected. For each internal neighbor z of terminal s, if it has some crossing edge z→w, crossing capacity a_z a_w≥a_z a0=a_z a_s. Charge such edge by distinct z and all direct s-crossing edges. If every internal neighbor crosses, total λ≥D_s, contradiction. Thus no-crossing anchor on each side. Uniform comparability direction along connected incomparability paths, orient anchors so s0<T and S<t0.

For any inversion u∈T-side, v∈S-side with u<v, same comparison argument as unweighted lemma: every internal neighbor z of u must have an edge crossing to S, because if no crossing then uniformly comparable with S; below all gives z<s0<u, above gives z>v>u, contradict u-z incomparable. If u is the queried terminal t, a_u=a0, so charged edges contribute at least its own weighted incident capacities a_u a_z. Hence λ≥D_t contradiction. Symmetrically v cannot be queried terminal s. We do not need any bound for inversion involving non-minimum-mass vertices. Thus S respects full downset(s) selected and upset(t) omitted, in anchor orientation. Weighted monotone-unary isotonic lemma from MONOTONE-UNARY-INCOMPARABILITY-MINCUT.md proves ideal minimizer under these pins: use weighted projection metric diag(a), unary coefficients −K a_v on selected downset, +K a_v on omitted upset,0 elsewhere, K large relative total capacity/min a. Existing optimum respects pins, so ideal optimum equals λ. Disconnected components handled by total poset order as before.

## Surrogate and formula

For arbitrary subset S with m=Σ_S a_v,
 C(S)=Σ_S a_v b_v−m²−2Σ_{u<v,u∉S,v∈S} a_u a_v.
This follows by subtracting internal edge weights twice from degree sum and replacing internal predecessor sums by full−outside. Surrogate H(S)=Σ_S a_v b_v−m²≥C(S), equality for ideals. Structural lemma gives true terminal λ=min(D_s,D_t,min_{S separating}H(S)).
Use exact continuous tangent −m²=min_{0≤z≤M}(z²−2zm). Finite subset and continuous compact z minima can exchange. Define
 h(z)=z²+Σ_v a_v min(0,b_v−2z).
For terminal pair of equal mass a0, orientation lower b selected, higher b omitted has penalty a0·dist(2z,[b_s,b_t]) (ordered endpoints), reversed orientation no cheaper. Thus
 λ(s,t)=min(D_s,D_t,
   a0 b_s+min_{2z≤b_s}(h(z)−2a0 z),
   min_{b_s≤2z≤b_t}h(z),
   −a0 b_t+min_{2z≥b_t}(h(z)+2a0 z)).
Assume b_s≤b_t. Use only z∈[0,M]. Formula includes equality endpoints without problems. b∈[0,2M] (strict if masses positive).

## Data structure

Sort breakpoints b_v/2 and include 0,M; compact duplicates. On each closed interval between consecutive breakpoints, h(z)=z²+A−2Bz where A=Σ_{b_v<2z} a_v b_v and B=Σ_{b_v<2z}a_v, constant inside, continuous at endpoints. Cumulative sums after sorting yield A,B for all intervals. Each of h, h−2a0 z, h+2a0 z has an explicit quadratic minimum on each interval (clamp unconstrained optimum location B, B+a0, B−a0 respectively). Precompute their minima/argmin, and static RMQ, O(n) after sort. Every queried boundary b_s/2,b_t/2 is a stored breakpoint. The three closed subinterval ranges above are unions of whole elementary intervals; point-only range evaluate h at breakpoint directly. Constant many RMQs give exact λ and z witness in O(1). O(n log n) setup, O(n) space, arithmetic/comparison model.

If singleton degree wins, output singleton. Otherwise choose all b_v<2z, force lower terminal included/higher omitted; arbitrary other zero ties. Since selected tangent minimum=λ and actual cut≤surrogate≤tangent, equality by separation, giving genuine cut. This compact threshold+forced terminal witness works for weighted terminal subset. Gusfield on terminal set only (Steiner cut oracle corresponding to submodular terminal projection; or standard terminal cut-equivalent tree theorem) can use balanced child BST by score with O(log n) splits exactly as unit supplement, obtaining terminal cut-equivalent tree values and compact per-pair full-graph witnesses O(n log n). Fundamental terminal partition realized by suitable cuts in original graph under standard Steiner GH scope.

## General pair certificate only

If terminal masses unequal, same anchor/inversion charging proves ideal-or-singleton structural lemma whenever actual λ<min(a0 Σ_neighbor(s) a_v, a0 Σ_neighbor(t) a_v), i.e. below min(a0 D_s/a_s,a0 D_t/a_t). Thus any computed ideal/surrogate candidate below that threshold certifies exactness. But larger connectivity not covered. Also unequal masses give different linear slopes in forced tangent penalties; fixed a0 RMQs no longer answer all such candidates. Not claiming an unrestricted weighted oracle or global weighted mincut theorem.
