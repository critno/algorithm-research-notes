# Addendum: remove globally redundant interface dimensions before the Monge product grid

Dec 26 2026. Adaptation of the redundant-row/column compression idea in Gawrychowski–Gorbachev–Kociumaka (arXiv:2408.04613v2, Section 4 and Appendix A, Compress/Decompress), applied to every interface once and retaining offsets for ANY subrange endpoint. Combines with MONGE-INTERVAL-PRODUCT-ORACLE.md and MONGE-WHOLE-PRODUCT-CONDENSED.md.

Let A_l anti-Monge finite r=d_{l-1} by c=d_l (negate for min-plus). Let D=sum_i d_i and T=2+k+sum_l delta(A_l). The earlier S=D+T. After O(D+T log T) reading and compression, the entire chain has total condensed size O(T). The interval-product oracle can therefore use O(D+T^{1+o(1)}) preprocessing/space incl original port offsets and O(log^7 T) query. The entire product's explicit core is O(T log T), and condensed representation construction O(D+T log² T) time/space. Sums include original boundary arrays, so no claim of input time below D.

## 1. State groups per interface

For each internal layer i in 1..k-1, mark boundary q between adjacent states q,q+1 in 0..d_i-1 active iff some density entry of incoming A_i has column q, OR some density entry of outgoing A_{i+1} has row q. For layer 0 (global source), mark via outgoing A_1 row only; layer k via incoming A_k column only. Consecutive maximal groups separated by active boundaries.

In an inactive boundary, incoming A_i columns q,q+1 differ by one scalar independent of the row: their difference at consecutive rows is exactly minus the relevant density, zero for all rows. Likewise outgoing A_{i+1} rows q,q+1 differ by one scalar independent of the column. Telescoping over a group G, for every q,q' in G,

     A_i(u,q)-A_i(u,q') = A_i(0,q)-A_i(0,q')
     A_{i+1}(q,v)-A_{i+1}(q',v) = A_{i+1}(q,0)-A_{i+1}(q',0).

At global ends use only existing adjacent matrix.

For each internal layer group select representative b maximizing A_i(0,b)+A_{i+1}(b,0) over its states. This is exactly the representative that maximizes incoming+outgoing score for EVERY possible preceding u and following v. (For min-plus choose min; throughout use negated rewards as needed.) End-layer representatives can be arbitrary members, e.g. first. Store original state q's representative index and both possible offsets

     inOffset_i(q) = A_i(0,q)-A_i(0,b)   if i>=1
     outOffset_i(q) = A_{i+1}(q,0)-A_{i+1}(b,0)   if i<k.

Read boundary rows/columns and scan each group to choose reps/offsets in O(D+sum delta) work (using marked-boundary bool arrays).

Restrict each factor to row representatives of preceding layer and column representatives of following. Every internal layer used by a queried factor subrange can simultaneously be restricted to selected reps without losing any optimal score: replace any original path's internal state q by representative b, keeping all other states fixed, cannot decrease its incident sum; do for all internal layers in any order, since inequalities independent of neighboring states. Restricted paths are original valid paths, so maximum unchanged when endpoints also representative states.

For arbitrary query factors l..r and ORIGINAL endpoint states u of layer l-1, v of layer r, first replace endpoints by their representatives (not optimize) using the exact row/column constant identities. Then

    C_original(l..r)[u,v]
       = C_compressed(l..r)[rep(u),rep(v)]
           + outOffset_{l-1}(u)+inOffset_r(v).

These endpoint offsets apply even if l=r; row and column constant differences valid simultaneously regardless other endpoint. Therefore global internal-group elimination preserves all subrange queries, not just full product. Witness from compressed internal states is an original witness using those exact original representatives, endpoint offsets guarantee it remains optimal for specified original endpoints.

## 2. Total size and compressed core construction

Layer 0 group count ≤1+delta(A_1), layer k ≤1+delta(A_k), internal layer i ≤1+delta(A_i)+delta(A_{i+1}). Sum over layers ≤k+1+2sum delta = O(T).

Restricting factor A to representative rows r_0<...<r_p and representative columns c_0<...<c_q: each new mixed difference equals the sum of original densities in the disjoint half-open rectangle [r_a,r_{a+1}) × [c_b,c_{b+1}), by telescoping. Nonnegative density ensures a nonzero new entry consumes at least one old core element; disjoint rectangles ensure delta(compressed A)≤delta(A). Densities before first or at/after last chosen row/column may not feed new core, but do contribute to restricted boundary values.

Construct compressed core by mapping every original core entry (i,j,density) to pair of bracketing consecutive selected reps in its row/column, discard if outside bracket span, accumulate density for same new cell. Maps via scanning original index range O(dimension), or predecessor search O(log T), and sort/group pairs O(delta log T). Overall O(D+T log T).

Compute exact compressed first row/column from original boundary vectors plus density-prefix sums:
A(i,j)=A(i,0)+A(0,j)-A(0,0)+sum_{u<i,v<j}Delta(u,v).
For fixed first chosen row i0, group original core with u<i0 by column and scan column prefixes for all chosen cols. For fixed first chosen col j0, group original core with v<j0 by row and scan row prefixes for chosen rows. No dense entries needed, total O(original dimension+delta), or sorting core coordinates once. This accounts even discarded-outside-bracket density entries. Remainder represented exactly by compressed core/boundaries.

Thus entire compressed sequence condensed size O(T), with O(D) port-offset information for original endpoint queries. Use MONGE-INTERVAL-PRODUCT-ORACLE theorem on compressed factors; its compressed geometric grid dimensions and sparse reward descriptors O(T). Query endpoint maps+scalar translation O(1), then O(log^7 T) oracle. Input overhead/read/endpoint offsets O(D+T log T).

## 3. Whole product core/decompression

Obtain full product C' of compressed factors in O(T log² T) time and core O(T log T) (MONGE-WHOLE-PRODUCT-CONDENSED). Original full C entries from C' by repeating group representative rows/columns and adding original outgoing row offset at layer0 and incoming col offset at layer k. These additive offsets cancel in density.

Within any original endpoint group, adjacent rows (or columns) differ by a constant, so density zero there. At a boundary between two consecutive groups on each axis, corresponding original adjacent mixed difference equals exactly compressed adjacent mixed difference of those two reps (additive offsets cancel and representative indices consecutive). Hence original full product core cardinality EXACTLY equals compressed full product core. Expand triples by mapping each compressed row/col boundary to last original index in preceding group. Restore full first row/column using stored offsets and compressed boundary entries, O(d0+dk). Thus claimed O(T log T) density, total O(D+T log² T) construction time and output size O(d0+dk+T log T). Factor dimensions can be large independently of core, and no log factor on their redundant input scan/output boundary vectors.

This is a global simultaneous compression plus subrange-offset extension of GGK's pairwise redundant-index idea, credited accordingly. The interval and whole-chain algorithms themselves are separate grid applications, not their pairwise multiplication theorem. Signed arbitrary real constants handled directly.

Focused sanity check: 1,000 random sparse-density conformable sequences (1..6 factors, dimensions 1..7, signed arbitrary boundary integers, many zero core cells). Compared every original interval-product entry with compressed product + original endpoint offsets: 145,662 entries, zero mismatches. Also exact equality of full-product core counts in all 1,000 cases. The representative choice proof handles arbitrary real constants, end groups, and adjacent interval endpoints regardless of whether their original states were omitted at globally internal layers.

