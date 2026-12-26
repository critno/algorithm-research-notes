# Mixed edge-fault oracle with fixed low-degree budget: FPT linear preprocessing

Extends EDGE-FAULT-MINCUT-HIGH-DEGREE-GAP.md from global high-degree gap to a fixed cap on low-degree vertices, at cost of parameter-dependent preprocessing. Fix k0≥0 and t0≥0. Given n-vertex unit incomparability graph G (poset counts, plus adjacency/comparability oracle, e.g. permutation diagram), one may preprocess in f(k0,t0)·n time and words, besides original all-pairs score oracle and sorting/bucket degree ranks. Later query distinct s,t and ≤k0 arbitrary unit edge insertions/deletions relative to original G, with original λ0=λ_G(s,t), satisfying
 #{v:d_v≤λ0+4k}≤t0
where k actual number of edits. Return exact modified edge-connectivity in f(k0,t0) polylog n time, and compact band thresholds/exception labels, expand cut in O(f n) if wanted. The f factor can be enormous; not claimed practical. Fixed predefined budgets t0,k0 essential; this is not query-only FPT with ordinary nearlinear preprocessing independent of t0. No transitive orientation of edited graph required.

## 1. High core and structured optimum

Fix L0 the t0 lowest-degree original vertices (or all vertices if n<t0), tie deterministic. Hcore=V\L0, m=|Hcore|. Query threshold test guarantees every high vertex degree >λ0+4k. Compute high-induced poset counts/scores by subtracting relations to L0 and n decrease, O(n t0) adjacency comparisons. Let x_v=w_high(v)+1, h(z)=z²+Σ_high min(0,x_v−2z), z=0..m. (All x integer rank-bounded.)
Enumerate binary side assignment of L0 in preprocessing. For each, precompute U_A(v)=#original edges from high v to low vertices on B side, U_B(v)=analog to low A, each integer [0,t0]. Low-low cut capacity constant. Edits corrected later by their endpoint labels.

For query modified graph, use optimal cut S,T. If one side has no high vertices then assigning all high to other (q=0 below) covers it. Otherwise when modified graph connected, choose cut with both sides connected, split each side into connected components of original-surviving graph H=G minus deletions (remove inserted edges). Number components per side ≤k_insert+1. Every component containing high vertex v has a REGULAR non-edit-endpoint anchor c comparable in original poset to all outside its component: charge a crossing for each regular internal H-neighbor of v that crosses plus all H crossing neighbors of v. If every such internal neighbor crosses, λ'≥d_H(v)−2k>λ0+k≥λ', contradiction. Thus some regular internal neighbor no H crossing, and no H edge to other same-side components by definition. As regular, no original edge outside comp. Its comparison direction uniform along other H-connected comps (all H edges original incomparability). Anchors of all high-containing comps therefore total order.

For any comparable high vertices u in earlier anchored comp C, v in later D, inversion v<u impossible: regular internal H-neighbor z of u without H edge to D comparable to all D, its relation to anchor D gives z<v<u, contradiction. Thus all regular internal neighbors of u have H crossing edges into D (impossible for same-side D), charge as before to get λ'≥d_H(u)−2k, violating high gap. Hence high prefixes of ordered high-containing comps are ideals in induced high poset. Also no original edge between high vertices in nonconsecutive anchored comps because intervening anchor compares uniformly to both and lies in between. Anchor itself may be low, harmless; removing low vertices does not require recomputing connected components.

Merge consecutive high-containing comps with same cut-side label to get alternating bands of HIGH vertices only. Boundaries q≤2k+1. Original high-high cut equals sum of cut capacities of q nested ideal prefixes because original high edges cross at most one component boundary. Low-high costs exact unary U_side(v), low-low constant, edit corrections determined by endpoints.

Disconnected modified graph: choose modified component of s as S, all others T; it contains ≤k_insert+1 H-components. All high-containing H-components globally have regular anchor (no H crossing at all and d_H>2k), same order/no inversion/no skipped edges. S occupies at most k_insert+1 such high bands, so q≤2k+2. Low-only components assigned via fixed low labeling. Thus above structure remains, possibly q=0.

## 2. Tangent relaxation with per-vertex parity unary

Enumerate low labels (preprocessed), q=0..2k+2 and starting color, and band indices 0..q of all HIGH queried terminals/edit endpoints (O(k) pins), requiring s,t opposite final side labels (low fixed or high assigned). Added/removed edge crossing correction fixed. For q=0 all high same side, compute cost directly from low-high unary and fixed edits.

For q≥1, relax to arbitrary assignment of high vertices to bands b=0..q alternating colors. Prefix P_j contains band b<j, j=1..q. For arbitrary such assignment, high actual cut ≤Σ_j original high prefix cut capacities (cross parity edges counted odd≥1 times), each prefix cut ≤surrogate Σ_P w_high−|P|(|P|−1). Add exact low-high unary, constant low-low and edit correction, so relaxation ≥actual cut≥λ'. Structured optimum of Section1 attains equality.

Tangent integer z_j for each prefix with nondecreasing z_1≤...≤z_q, z∈[0,m]. This restriction exact since can take actual prefix sizes, every tangent dominates true surrogate. For fixed z and high vertex score x, assigning band b costs
 T_b(x)=Σ_{j>b}(x−2z_j)+U_color(b)(v),
 omitting global Σ_j z_j². Pinned high vertices fixed band. Free vertex minimizes this over b.

Let b0=# indices with 2z_j≤x. Base suffix sum Σ min(0,x−2z_j) achieved at b0. As b increases, successive differences 2z_j−x nondecreasing, so discrete convex. To minimize within opposite parity to b0, choose adjacent b0−1 or b0+1 where exists. Their base penalties are x−2z_b0 and 2z_(b0+1)−x, hence minimum distance to nearest 2z_j. Therefore free vertex optimum
 Σ_j min(0,x−2z_j) + U_color(b0)(v) + R_v(z),
 R_v=min(0, U_other−U_color(b0)+dist(x,{2z_j})).
Equal z's/ties fine (pick b0 after all passed thresholds, parity alternative adjacent). R_v nonzero only when distance<t0 since unary gap magnitude≤t0.

Unconstrained optimum of ALL high vertices (temporarily including pins) splits further using telescoping baseline unary:
 U_color(b0)=U_start+Σ_{j:2z_j≤x} Δ_j(v),
 Δ_j=U_color(j)−U_color(j−1).
Thus total =C0 +Σ_j B_j(z_j)+Σ_v R_v(z),
 C0=Σ_high U_start (add constant low-low),
 B_j(z)=h(z)+Σ_{v:x_v≥2z} Δ_j(v).
Precompute B_j for both alternating parities and all z by score buckets and suffix sums, O(n) per low assignment and start parity.

## 3. Cluster decomposition of z

Partition ordered boundaries into maximal consecutive clusters with consecutive gaps≤t0 (including equal z). Distinct clusters have gap≥t0+1. Enumerate all cluster patterns: consecutive index ranges [l,r] and for each cluster offsets o_l=0, each successive offset increment in [0,t0], span=o_r≤q t0. FPT choices. Cluster with base start Z represents z_j=Z+o_j, Z integer in [0,m−span]. Consecutive starts obey Z_next≥Z+span+t0+1.

In DOUBLED score axis 2z, neighborhoods of radius t0 around distinct clusters disjoint (inter-cluster gap≥2t0+2). A vertex with R_v nonzero lies within one cluster's bounded interval [2Z−t0,2(Z+span)+t0]. There its nearest boundary is in that cluster; b0 parity determined by preceding l−1 boundaries plus number of offsets passed. Thus correction decomposes as a sum of functions of each cluster's own Z, independent others. For any low assignment/start/Q/type, precompute scalar
 F_type(Z)=Σ_{j in cluster}B_j(Z+o_j)+Σ_{high v in cluster neighborhood} R_v^type(Z),
 with out-of-range starts +∞. R_v^type evaluated using type-local nearest distance (others farther) and passed-count parity.
Use histogram of high vertices by x and signed integer γ=U_A−U_B∈[−t0,t0]. R depends only these and parity. For fixed Z, scan O(qt0+1) integer scores in neighborhood, O(t0+1) γ bins, O(q) offset comparisons; multiply counts. Thus O(FPT·n) total per enumerated type. Outside cluster neighborhoods all corrections0, also t0=0 yields identically zero. Free objective =C0 + Σ F_type(Z).

## 4. Pinned high vertices give piecewise affine corrections

For query label assignment each high pin v has forced band b. We had included its free optimum in precomputed objective, so add T_b−min T. This difference decomposes as:
 constant U_color(b)(v)−U_start(v);
 plus Σ_j pin penalty (if b<j, max(0,x−2z_j), else max(0,2z_j−x));
 minus Σ_{j:2z_j≤x}Δ_j(v);
 minus its local R correction from whichever cluster is near its score.
All nonconstant terms separate across clusters. For fixed cluster type, pin penalties are piecewise affine in integer Z with O(q) breakpoints; baseline unary threshold terms piecewise constant. Local R correction vanishes outside an integer base range of length O(qt0+1) near x/2; simply enumerate individual positions within (singleton intervals) to encode arbitrary values there, outside0. Thus each pinned vertex yields piecewise AFFINE functions of Z per cluster, O(FPT) breakpoints, slope bounded by 2q (singleton intervals use slope0 and exact intercept). Aggregate O(k) distinct high pins (terminals+edit endpoints), so per cluster correction m_j(Z)·Z+c_j(Z) with piecewise constant integer slopes/intercepts over O(FPT) intervals, slope magnitude bounded O(kq). Add all forced unary constant differences as above. These functions can be built on query in FPT time, evaluating each breakpoint formula exactly; coordinates and scores precomputed. No n scan.

## 5. Finite automaton range matrices to optimize ordered cluster bases

Fix an enumerated sequence of C clusters (types, spans), low labels, q/start parity. Need pick one base per cluster with spacing above and objective Σ_j [F_type_j(Z_j)+m_j(Z_j)Z_j+c_j(Z_j)]. Build finite-state sequential placement automaton scanning integer base positions Z=0..m.
State (i,r) = clusters already placed i∈[0,C], cooldown r∈[0,G] before next placement, G=max span+t0, FPT. At position Z:
* skip to (i,max(r−1,0)) with cost0;
* if r=0,i<C, place next cluster i+1 at Z with cost F_type(Z)+slope_vector[i+1]·Z (if in range), transition at next position to (i+1, span+t0) (gap requirement span+t0+1). For placing last, cooldown0.
No other transitions. Start (0,0), end (C,0) after m+1 positions; complete all clusters. This exactly enforces spacing and allowed starts. Dimension D=O((C+1)(G+1)), FPT. Matrix at each position has entries transition costs, +∞ absent, min-plus product over successive positions gives minimum cost for state progression.

Preprocessing: for EVERY slope vector with each coordinate integer in the bounded range [−O(kq),O(kq)], and every enumerated low-label/cluster sequence/start, build segment tree of min-plus transition matrices over positions. Number vectors FPT in k0,t0; each build O(D³ n) time/words O(D² n). Store argmins of internal matrix products for witness reconstruction. All types/offsets/low labels enumerated FPT, so total f(k0,t0)·n. Include smaller actual budgets and all q≤2k0+2. Query if actual k=0 can use original oracle directly.

At query, after pin-label enumeration, partition entire integer axis Z=0..m at union of all cluster correction breakpoints. On each interval slopes vector constant and intercept vector constant. Fetch precomputed range product for that slope vector (O(log n) tree nodes and FPT matrix ops). To add cluster intercepts c_j valid throughout interval, for every finite matrix entry from state with placement count i to state with count j, ADD Σ_{h=i+1..j} c_h. All contributing transition paths place exactly these clusters in order, independent of cooldown, so same constant, minimizer/witness unchanged. Multiply interval matrices in chronological order. Entry initial→final gives exact min; add constants low-low, U_start, forced unary differences and edit correction. Number intervals FPT, query f(k0,t0)·log n. Store chosen intermediate states; retrieve starts by descending chosen precomputed product nodes, skipping any count-preserving subtree (no placement), so O(FPT log n) witness thresholds.

Min over low label assignments, q/start, high pin band assignments and cluster patterns. All enumerations FPT. Equality to original modified mincut established in Sections1–2, because every candidate corresponds to valid parity cut and surrogate dominates; structured optimum included, at its true prefix sizes tangent exact. No need explicitly enforce ideals, original structural property only proves equality for some optimum.

## 6. Complexity and model qualifications

Given poset count oracle and pair comparability O(1), or permutation rank representation, preprocessing high scores and unary for all low labels uses O(f n); histograms and all matrix products O(f n). Additionally original static all-pairs λ0 formula O(n) after counts. Degree bucket ranks select fixed L0, query verifies cutoff by count of vertices with d≤λ0+4k; if exceeds t0, no guarantee (fallback separate algorithm). Edits nonnegative unit edge insertion/deletion, potentially leave cocomparability. Failed/inserted edge endpoint labels classified low/high. Duplicate parallel insertions can be handled as repeated units; structural H deletion count and insertion component count use multiplicity bound k. No arbitrary weighted graph claim.
Parameter dependence exponential/superexponential in k0,t0 due type/slope-vector enumeration and matrices. This is a theoretical fixed-parameter nearlinear-preprocess, polylog-query result, not a practical replacement for ordinary strict pair single-edge sensitivity.
