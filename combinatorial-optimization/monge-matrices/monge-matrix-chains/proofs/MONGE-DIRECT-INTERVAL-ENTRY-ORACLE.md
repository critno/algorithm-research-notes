# Direct static interval-entry oracle for arbitrary core-sparse Monge matrix chains

Dec 26 2026. Preferred proof over the earlier compressed-grid gadget MONGE-INTERVAL-PRODUCT-ORACLE.md. It is purely algebraic and avoids weighted planar alignment or fractional-floor reasoning. It uses the persistent profile sweep of MONGE-DIRECT-WHOLE-PRODUCT.md and a generalized form of Akiba's guide structure [Hexagon, Dec23 2026]. The simplifying property is that the set of current winning sites over ALL output states can only shrink under extension of a matrix product.

## 1. Theorem and scope

Given conformable finite real anti-Monge matrices A_1,...,A_k of dimensions d_{l-1} by d_l in condensed representation, S=2+k+sum d_i+sum delta_l, deterministic exact comparison/real RAM preprocessing and space S^{1+o(1)}, supporting any contiguous max-plus product entry in O(log^3(S+2)) worst-case time. More conservative log^4 if including dictionary access per query, not needed for pointer-based implementation below. Report maximizing intermediate state sequence in O(number of factors * log^3(S+2)) additional time by recursively querying cuts. Min-plus Monge by negation. Arbitrary different dimensions; all entries finite; no triangular feasibility or weight-magnitude restrictions. Redundant-interface compression (MONGE-REDUNDANT-INTERFACE-COMPRESSION.md) strengthens preprocessing to O(D+T^{1+o(1)}), original state offsets and input scanning D=sum d_i, T=2+k+sum delta_l; query O(log^3(T+2)) with array state maps. All source/target labels and guide handles fit O(log S) bits. Static query model; no factor edits here.

## 2. Store exact left suffix and right prefix profiles at each balanced factor cut

Build balanced binary tree on factors. For a non-singleton interval node with split X, let its shared state set be I0={0,...,d_X-1}. For EVERY suffix l..X within its left child and every input state i at layer l-1, store the actual row profile

    F_{l,i}(t)=(A_l ⊗ ... ⊗ A_X)(i,t),  t in I0.

For EVERY prefix X+1..r within its right child and every output state j at layer r, store the actual column profile

    G_{r,j}(t)=(A_{X+1} ⊗ ... ⊗ A_r)(t,j),  t in I0.

Use the direct persistent column-product sweep of MONGE-DIRECT-WHOLE-PRODUCT.md:
- for the right, process factors A_{X+1},A_{X+2},... with fixed original source state t; retain intermediate column roots instead of only last product;
- for left, process A_X^T,A_{X-1}^T,... with fixed original source state t, using transpose/reversal property of max-plus product. Output columns of reversed-transposed product are exactly left rows above.
Both transposition and reversal of order of factors preserve required anti-Monge factor inequality/condensed support (transpose density triples). No reversal of state ordering is actually necessary.

### 2.1 Profile trees, all states including zero

Use a fixed balanced binary tree over EXACT site interval [0,d_X-1], split roughly in half, depth <=ceil(log2 d_X). Every profile f has base f(0) and jump array J_f with a dummy zero at site 0 and J_f(t)=f(t)-f(t-1) for t>=1. (The earlier direct-product proof excludes dummy position; adding it is trivial.) Value f(t)=f(0)+sum_{u=0}^t J_f(u). Inner segment tree stores mass (sum of possibly signed jumps), child handles. Leaf at dummy 0 always zero in full roots. Uniform add only changes scalar base. Max splice reuses prefix/suffix, creates at most one fresh boundary jump and O(H) tree nodes, as direct-product proof. Exact real comparisons, no rank quantization.

For any aligned node interval I=[a,b], its handle represents normalized left term f_I(t)=sum_{u=a}^t J_f(u), t in I. It differs from full f on I by constant (the base plus preceding mass), so all winning sites same. Label is (absolute interval, normalized jump handle), with arbitrary additive shift excluded. Intern exactly by real leaf jump value and ordered child handles (and fixed layout/length if needed). Balanced deterministic dictionaries O(H) per lookup, H=ceil(log2(S+2)); handles fit O(H) bits. If comparing any two right jump arrays on suffix after t, clip to aligned subtrees, skip identical handles, descend first mismatching subtree. O(H) node/leaf operations, because exact unequal handle implies some differing leaf. No probabilistic fingerprint. The two arrays have identical cut layout. This requires no dictionary lookup in query; all roots/child IDs/witness roots already built. Score access in O(H) via mass prefix+base.

### 2.2 History and label bound

Direct whole-product sweep over a consecutive factor list allocates O((sum dimensions+sum core)H²) elementary inner nodes/operations, and stores O(sum dimensions) actual column-root pointers if retaining all stages. Apply once to left reversed-transposed list and once to right list per balanced cut. A factor and its dimensions participate at O(log k) index tree levels. Total elementary operations O(SH³); exact interning dictionary can multiply by H (total operations still S polylog, handle index bits O(H)). Each cut's initial inner jump tree O(d_X) positions; distinct cut shared dimensions sum O(sum d_i) since each internal split boundary unique. Even shared all-zero or identical handles at many absolute positions are counted correctly: initial tree accounts those positions; each path-copy allocates O(H) absolute nodes, reused subtrees remain at same absolute interval and create no new descendants. Thus number of distinct absolute LEFT labels across all cuts is O(SH³), including initial tree labels and all stored profile descendants. For construction build solvers for these labels; do not create additional labels per endpoint pair. Right profiles fully materialized, not queried via a new product during a guide probe.

Single-site labels are trivial. An all-zero jump interval is NOT assumed to have first-site winner, since right profiles need not be monotone in t. It can be treated as normal label, or trivial via range-max over right profile if additionally augmented (unnecessary for bound).

## 3. Algebraic geometry of winners under longer product: no revival is immediate

Fix one cut, one left label f on nonempty consecutive site interval I of shared states, arbitrary real left term. Define

    w(r,j) = smallest t in I maximizing f(t)+G_{r,j}(t),

where r denotes right prefix ending factor (rows r=X+1,...,nodeR), j its output state (0<=j<d_r, varying dimensions allowed). Always finite.

**Claim 1 (within a row).** w(r,j) nondecreasing in j. For j<j', anti-Monge implies G_{r,j'}-G_{r,j} nondecreasing in t. If winner for j' were t'<t winner for j, then t' strictly loses to t in old contest (smallest tie rule), and gains no more than t, so still loses. Contradiction.

**Claim 2 (nested winner sets).** For r'>r, every winning site at any endpoint j' of r' already wins at some endpoint j of r. Indeed let B=A_{r+1}⊗...⊗A_{r'}. For all t,

    G_{r',j'}(t)=max_h [G_{r,h}(t)+B(h,j')].

If future smallest maximizing site t' obtains its maximum in this expression at h, then t' must be the smallest maximizer of old contest at h. Otherwise an old winning site has greater score or ties at smaller site; plugging it through the same h contradicts future optimality or smallest tie. Thus full set W(r') subset W(r). This is substantially stronger/easier than the skipped-floor mechanism in two-dimensional LIS: no fractional floor interpolation, and no requirement of coordinate evolution of endpoints j across DIFFERENT dimensions/rows.

**Claim 3 (future-profile valley).** For r'>=r and any valid j,j', difference

    D(t)=G_{r',j'}(t)-G_{r,j}(t)

is a valley (all sublevel sets intervals, equivalently a nonincreasing part then nondecreasing part, allowing flats). If r'=r, difference is monotone by anti-Monge (direction according j' vs j). If r'>r use previous expression with B: each term G_{r,h}(t)-G_{r,j}(t)+B(h,j') is nonincreasing when h<j, nondecreasing when h>j, constant h=j. Thus D is max of two functions, one nonincreasing (max of nonincreasing+constant terms) and one nondecreasing (max of nondecreasing+constant terms); either may have only constant term, h=j ensures both definable. A max of those is valley since sublevel set = intersection of a suffix and prefix. No geometry of grid or row/column height monotonicity in product length.

## 4. Activity intervals and direction

For any consecutive sub-block J=[a,b] subset I, call active at row r iff some endpoint j has full-contest winner w(r,j) in J (smallest tie rule). Claim 2 makes activity true on an initial interval of rows (possibly empty), then false forever. At a given r, by Claim1 binary-search first endpoint with w(r,j)>=a. If none, inactive; else active iff that winner<=b. This uses O(log(d_r+1)) exact winner probes. To get last active row r*, binary-search over right prefix rows using that predicate O(H²) probes; if first row inactive, no activity. Save for nonempty activity the last row r*, endpoint j* that attains J, and witness t*=w(r*,j*) within J. Store right root handle G_{r*,j*}. This works for arbitrary output dimensions and does not assume winners of fixed j change monotonically in r.

**Direction at active query (r,j), r<=r*.** Let t*=witness and D=G_{r*,j*}-G_{r,j}, valley. Inspect first differing jump of witness right profile vs query right profile at positions strictly greater than t*. If witness jump is smaller (D decreases first), then some s>t* has D(s)<D(t*). By valley all z<=t* have D(z)>=D(t*), since otherwise middle D(t*) would exceed both ends. At witness any z<t* loses STRICTLY to t* (smallest winner). As such z gained at least as much as t* to witness, it also loses strictly in query. Thus w(r,j)>=t*.

Otherwise first differing jump is larger, or all same on suffix. A valley with first strict increase cannot later decrease below D(t*); hence D(z)>=D(t*) for all z>=t*. At witness all z>t* score at most t*, and gained at least as much to witness; therefore cannot beat t* now (ties choose t*). Thus w(r,j)<=t*. This is orientation with NATURAL increasing t, smallest-site ties. Equivalently reverse site order and choose largest original t to match Akiba's cap-space convention, but implementation here uses natural order throughout. First mismatch search O(H) via exact jump handles.

## 5. Persistent-label guides (adapted from Takuya Akiba, Hexagon 2612.06589v1)

For each cut and each distinct absolute left label f on segment-tree interval I, construct a solver returning smallest maximizer for any right query (r,j). Single site trivial. Fix a stride h for a label of height d. Expose balanced site subtree h levels, stopping earlier at leaves. For every exposed node J store its activity interval and, for terminal nodes, last-active witness (we may save witnesses for all). All activity is measured in contest on original I of THIS guide, not in child-local contest. Every terminal sublabel has its own smaller solver. Construct solvers by increasing height; to compute activity/witness probes for I, exact winner on I can be found by querying its two IMMEDIATE child solvers then comparing scores with smallest tie. They already exist, so no circular construction.

### Lookup invariant

Maintain current exposed node and one pending smaller solver, initially constant first site of I. Full winner is either inside current interval or is the pending solver's winner, no later than start of current interval. At internal node:
1. If left child inactive at query row, descend right (keep pending).
2. Otherwise find rightmost active exposed terminal of left child by activity tests in its subtree. Its stored witness exists and is from equal/later query row. Apply direction from Section 4.
3. If direction says winner<=t*, descend left, retain pending (all right child sites >t*).
4. If direction says winner>=t*, descend right, replace pending by chosen rightmost active terminal's own smaller solver. All earlier left terminals and older pending site before t* excluded (if equality on boundary, new pending terminal contains that site); all later left terminals inactive, so any remaining left winner lies in chosen terminal. If a full winner lies there, it is that terminal's local smallest winner.

If current node inactive and global winner pending, descent still safe: inactive children may be traversed to a leaf, but final comparison with pending preserves global winner. At final exposed terminal query its own smaller solver and pending smaller solver, compare scores on original I with tie choosing smaller t. This returns global winner by invariant; at most TWO recursive smaller calls. All guide navigation, rightmost active terminal search at each level (<=h descents each), direction (O(H)), score comparisons O(H), other work O((h+1)(h+H+2))=O(H²). This is the same lookup shape as Akiba, now with purely algebraic activity/direction lemmas and variable endpoint dimensions.

### Quantitative schedule

One guide exposes O(2^h) nodes. Each activity interval/witness O(H²) probes, each probe uses both immediate child solvers plus O(H) score access/comparison (right profile already stored). Construction extra O(2^h H²(H+Q_child)), besides child solvers. Let H=ceil(log2(S+2)), q=ceil(log2(H+2)), L=ceil(H/q)+q. Partition heights 1..H bottom-up into <=q groups of lengths L,L-1,... (truncate last). Their sum covers H. Label in group j uses stride L-j, truncating at leaf. Descending that many levels always reaches earlier group or leaf (balanced exact tree child height at least one less). Thus Q_j<=2Q_{j-1}+O(H²) with Q_0=O(H²); Q_j=O(H²2^j)=O(H³).

Immediate children for construction may be same group but have strictly smaller height and already built. With Q_child=O(H²2^j), per-guide extra cost O(2^(L-j)H²(H+H²2^j))=O(H⁴2^L). All distinct absolute left labels O(SH³), total O(SH^7 2^L) elementary work and space, conservative extra H for exact dictionaries. Since L=O(H/log H), preprocessing and storage S^{1+o(1)}. Query solver uses only prebuilt pointers, exact real comparisons/additions, activity tests, and already materialized right jump roots; no fresh interning, so O(H³) worst-case. This proves polylog schedule without using Akiba's integer packing/rank-vector fastest-query machinery. The latter may yield stronger times but not claimed in this standalone.

## 6. Interval query and witness

For l=r, direct condensed factor entry oracle O(log² S) or prebuilt single-factor profile read; for l<r, find separating factor tree node with cut X, l<=X<r. Fetch stored left row F_{l,i} and right column G_{r,j}; both actual roots over same shared state domain. Max-plus product entry exactly max_t(F+G). Use guide of full left root absolute label on I0 (ONE solver call), additive base normalizations irrelevant to winner. Read both actual profile values at returned t O(H), sum. Query O(H³) includes locating cut O(log k). No grid, no bonus, no legal split clipping, no artificial floors, no multiple left components. All states feasible because finite matrices. To witness a path, record optimal intermediate state t at separating cut, recursively compute for left/right subproducts with that endpoint. This yields optimal state sequence, including leaf transitions; O(number of factors * log³ S) time, additive output indexing. Compression endpoint offsets and original representative-state mapping restore original query/path exactly as earlier redundancy note; recursion uses representative states internally.

## 7. Attribution / prior comparison

Takuya Akiba, Exact two-dimensional range LIS lengths in almost-linear time, **Hexagon preprint hexagon:2612.06589v1**, Dec 23 2026, https://hexagonmath.org/2612.06589v1 (PDF https://hexagonmath.org/pdf/2612.06589v1; AI-generated/Lean provenance on page). This is NOT arXiv:2612.06589. Akiba supplies activity-interval/last-active witness direction and guide shape/stride scheduling for geometric 2D unit-LIS. Here Claims1–3 show direct generalization to arbitrary finite real Monge matrix chains: winner sets actually nest under extension, and future-column differences are max of two monotone envelopes. Existing guide algorithm reused with natural-order direction sign; no fractional floors or grid realization needed. Right profiles now direct persistent jump roots generated by new whole-product sweep, with arbitrary signed real values; exact interning replaces any unit-bit comparison.

Luís M. S. Russo, TCS 2012 DOI 10.1016/j.tcs.2011.12.068; ordered-maxima transition trees and core-sensitive products. Gawrychowski–Gorbachev–Kociumaka ESA2025 arXiv:2408.04613v2 pairwise core bound/multiplication and redundant-index compression. Koo–Moschetti arXiv:2611.37563v1 prior red-blue persistent profile lazy updates, Korogi arXiv:2610.20983 prior weighted interval LIS profile merges. See direct-product and redundancy notes for exact contributions. Focused interval/subproduct oracle searches did not locate an identical arbitrary-factor real compressed theorem. Do not claim invention of guide technique; new algebraic hypotheses and application are the contribution. This proof is self-contained with the direct profile sweep (ordinary Monge closure), not dependent on sparse alignment gadget result.

### Focused sanity check
2,500 random arbitrary-dimension finite anti-Monge chains (1..6 factors, dimensions1..12, signed integer boundary weights, random positive/zero densities) with independent arbitrary signed left contest terms. Checked all right-row winner monotonicities, nested winning-site sets, 1,058,131 future-profile valley/direction comparisons, and 55,879 sample stride-2 guide lookups (using exact terminal local winners), zero mismatches. Supports the algebraic replacement for fractional-floor geometry and natural-order tie orientation; not a runtime implementation benchmark or substitute for proof.

