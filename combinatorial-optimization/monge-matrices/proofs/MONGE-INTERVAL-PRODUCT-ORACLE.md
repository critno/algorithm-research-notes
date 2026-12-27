# Arbitrary interval products of real core-sparse Monge matrices via a sparse monotone grid

> **Retrospective fine-grained status correction (Dec 26, 2026).** Alman and Vassilevska Williams, arXiv:2610.06783 (Oct 5, 2026), explicitly refute the traditional APSP, min-plus convolution and zero/min/max-weight k-clique hypotheses (Sections 1.2 and 5.3, Corollary 39). See https://arxiv.org/html/2610.06783v1 . The reductions in this historical research note are therefore quantitative reduction theorems, not valid conditional lower bounds under those original hypotheses. A faster target algorithm with exponent p would imply the explicitly derived source-problem exponent; whether that improves current algorithms depends on p and the model. For integer min-plus product, https://arxiv.org/abs/2610.20297 already reports exponent 2.9964, so a reduction of the form m^2 operations at target size m^2 gives a new record only if 2+2p beats the current exponent (including preprocessing/overheads). Interpret all mentions below of “matching APSP lower”, “contradicts APSP”, “MinConv barrier”, or “Min Weight k-Clique hardness” as superseded by this correction. The constructive upper bounds and algebraic reductions themselves are unchanged; no new standing fine-grained conjecture is assumed.

Dec 26 2026. This is an application of SPARSE-WEIGHTED-RECTANGLE-ALIGNMENT.md and its sparse-vertical/obstacle corollary. It avoids explicitly multiplying any interval factors. The geometric realization is proved below so no unverified graph encoding assumption is needed.

## 1. Theorem

Let A_1,...,A_k be finite real matrices of dimensions d_0 x d_1, d_1 x d_2,...,d_{k-1} x d_k, with all d_i>=1. Suppose each is anti-Monge for max-plus multiplication, i.e. adjacent mixed difference

    Delta_{i,j} = A(i,j)+A(i+1,j+1)-A(i,j+1)-A(i+1,j) >= 0.

Given the condensed representation (one boundary row, one boundary column, and all nonzero Delta entries), define delta_l=number of core entries of A_l and S=2+k+sum_i d_i+sum_l delta_l.

There is a deterministic exact real-comparison/arithmetic RAM data structure using S^{1+o(1)} preprocessing time and space which answers any interval-product entry

    (A_l ⊗ A_{l+1} ⊗ ... ⊗ A_r)(i,j)   for 1<=l<=r<=k,

where ⊗ is max-plus (max over shared state indices of sums), in O(log^7 S) time. The same holds for min-plus Monge matrices by negation. Entry queries do not enumerate factors or state indices. With a second transposed grid oracle, report a maximizing/minimizing intermediate state sequence in (number of factors)*polylog S additional time. The theorem is static, not a dynamic matrix replacement claim. It does not materialize a full product matrix in sub-output-size time.

The condensed representation may instead use any boundary row/column; converting to first boundary row/column costs O(S log S) by grouping densities and prefix summation. All weights finite; arbitrary infinite missing transitions are not asserted.

## 2. Two elementary realizations of a single matrix

Consider a factor A of dimensions r x c. Use local coordinates in a rectangular grid, directed east and north, no diagonals. There are two orientations with r input ports, c output ports. Ordinary unspecified arcs inside a gadget have weight zero. The mandatory gate uses a separate first column/row; tangent motion along input boundary is forbidden. This is essential for arbitrary row constants.

### 2.1 Type H: left to top

Gadget rectangle [0,c] x [0,r], with input port i=(0,i), i=0..r-1 (ascending physical height); output port j=(c-j,r), j=0..c-1 (descending physical horizontal coordinate).

Delete all vertical tangent arcs on x=0. Horizontal gate (0,i)->(1,i) has reward A(i,c-1). The gate at height r is unused from legitimate inputs; may omit it. For subsequent x=2..c, set j=c-x and assign horizontal crossing reward at height y=i in 0..r-1:

    c_x(i)=A(i,j)-A(i,j+1).

At height r use c_x(r-1) (extension of last value) to preserve monotonicity. Vertical arcs elsewhere zero. Anti-Monge says A(i,j+1)-A(i,j) nondecreasing in i, hence c_x(i) nonincreasing in i. So after the mandatory gate (must cross it at input i), any path to target (c-j,r) crosses each later column at height >=i and earns at most the reward it could get at height i. A path can stay at i until the output column and then move vertically to r. Its score exactly

    A(i,c-1)+sum_{s=j}^{c-2}[A(i,s)-A(i,s+1)] = A(i,j).

Thus the gadget realizes the matrix with arbitrary signed entries, including the cases r=1,c=1. A path might reach top earlier and travel horizontally along it, but cannot beat the same telescoping bound. Tangent arcs at ordinary top output boundary are allowed and are part of the gadget, not the next gadget's input line.

Compressed size: gate has r individual heights (plus trivial unused extension). For each later column j, successive differences of c_x along i equal -Delta_{i,j}, so at most one band per nonzero core entry that crosses this j plus a base band. Extending by same last value, plus exterior default-zero boundaries, costs O(delta+r+c) horizontal-band descriptors. Compute base crossing values from A(0,j) and gate A(i,c-1) from row/column boundary+row core sums. Group/sort core by column and row; O((delta+r+c)log S) safe operations. No dense materialization.

### 2.2 Type V: bottom to right

Gadget rectangle [0,r] x [0,c], input i=(r-1-i,0) (descending physical x); output j=(r,j+1) (ascending physical y). Delete all horizontal tangent arcs on y=0. The mandatory vertical gate at height transition 0->1 and x=r-1-i has weight A(i,0); gate at x=r unused from legitimate input. For y=2..c (crossing y-1->y), set j=y-1 and at x=r-1-i give vertical reward

    v_y(x)=A(i,j)-A(i,j-1).

Extend at x=r with value for i=0. Anti-Monge gives v nondecreasing with index i, hence nonincreasing in physical x. Stay at input x through all vertical reward transitions, then move east to x=r at terminal height j+1: optimum telescopes to A(i,j). Gate tangent prohibition enforces exactly input i for row offset. Horizontal arcs otherwise zero. Similar reasoning to H applies.

Representation size: each fixed height's vertical rewards are piecewise constant in x, with changes exactly where the corresponding column's core has a nonzero entry; mandatory gate arbitrary O(r). Including outer zero boundaries, O(delta+r+c) vertical change records as used in Section 7 of SPARSE-WEIGHTED-RECTANGLE-ALIGNMENT.md. Note that these are changes ALONG x at fixed vertical-edge height, not along y at fixed x; this is precisely the potential-compatible format. No affine bands needed.

## 3. Join factors in a monotonically ascending staircase

Alternate H,V,H,V,... . Start H with lower-left (0,0). If translated H has top y=T and output x coordinates x0+1..x0+c, place next V with bottom y=T+1 and left x=x0+1. Its r=c bottom inputs at those exact x's descending, matching previous H output indices. Add a vertical *connector* of weight zero from each H output port to the matching V input port. This separate one-unit gap makes previous gadget's top tangent arcs distinct from next gadget's forbidden bottom tangent arcs.

If translated V has right x=R and output y coordinates y0+1..y0+c, place next H with left x=R+1 and bottom y=y0+1. Its r=c input ports match these y's ascending. Add one weight-zero horizontal connector to each matching input. Again separate previous right tangent arcs from next forbidden left tangent arcs.

All coordinates nonnegative, nondecreasing placement; interiors disjoint, total x extent plus y extent O(sum dimensions+k). Adjacent rectangles are separated exactly by their connector gap. Nonadjacent rectangles do not share interiors/vertices; coordinate growth ensures no unintended interface. To be entirely explicit on the ambient completed rectangular grid, designate as allowed edges ONLY:
- edges lying within a single gadget and not forbidden input-line tangents, with the weights above;
- listed matching-port connectors;
- outside edges between two outside vertices can be left arbitrary zero because no inside path can reach them.

Every edge between inside (a gadget vertex) and outside, and every cross-gadget adjacency except a listed connector, is forbidden. No diagonal edges anywhere. Number forbidden arcs O(sum gadget perimeters + k) because each non-internal arc touches a boundary vertex of a gadget of constant grid degree. Every input tangent deletion counts O(r). These records can be generated by checking boundary vertices and membership among neighboring translated rectangles (or sorting intervals for side edges); O(S log S) construction safe. Since all paths directed northeast, a path from an input port of factor l cannot enter any preceding factor and then return; to leave any factor before its target factor it must use one of its forward matching connectors. No outside route is permitted. For a target output port of factor r it cannot visit later factor and return. Hence all legal paths visit exactly the contiguous factors l..r, using some intermediate index choice for each connector. The per-factor optimal scores from Section 2 therefore give exactly the max-plus product entry (both inequality directions by path decomposition and concatenating individual optima).

Even if a previous gadget has permitted tangent moves on output line, these merely choose its actual output port before taking matching connector; they cannot change the next input state after crossing because latter tangent moves forbidden, and cannot bypass gate. The separate connector is the reason subrange queries starting at an arbitrary factor's input are correct, not only full sequence product.

## 4. Invoke sparse grid oracle

Place construction in one ambient grid of O(sum dimensions+k) coordinate-side lengths. Type H horizontal reward tables have total O(sum delta + dimensions) bands, type V vertical changes along x total same; add zero exterior gaps/boundary breaks. Barring forbidden arcs, all others zero. To fit completed weighted grid one may replace forbidden horizontal/vertical arcs by a negative penalty -Q exactly as obstacle corollary. Let R0 bound absolute total genuine reward on any northeast path (ambient path edge count times maximum absolute genuine arc reward suffices). Set Q>2R0. Any path using forbidden arc has score <=R0-Q<-R0 and loses to any legal path score >=-R0. Legal product paths exist for every requested factor entry because all matrix entries finite. Single forbidden edge contributes O(1) extra horizontal-band or vertical-change records. Thus transformed descriptor count O(S), not ambient area.

Apply vertical potential phi(x,y)=sum_{h<y} v_x(h) to eliminate vertical rewards. Horizontal bands remain O(S) by summing vertical change events; restore endpoint offset at queries. All diagonal counts M=0 for the gadgets. Exact real score shift per column normalizes signed horizontal weights without magnitudes/denominator costs. The generalized rectangle oracle gives S^{1+o(1)} setup/space and O(log^7 S) score query between any ordered gadget endpoints. This proves the value result. For min-plus, input A Monge (A(i,j)+A(i+1,j+1)<=cross terms), negate all entries to anti-Monge max-plus, return negated result.

## 5. Output-sensitive intermediate-state witness

Build also the same sparse rectangle oracle on the transposed ambient grid (exchange x,y coordinates). Horizontal piecewise-constant bands become vertical change records along new x at fixed vertical-edge height; vertical change records become horizontal piecewise-constant bands in new y at fixed column. Sparse obstacles stay sparse. Therefore this costs same S^{1+o(1)}. Do not merely transpose an already potential-normalized table densely; use the original compressed reward descriptors and transpose those.

The rectangle oracle returns not only score but an optimal split height at its chosen balanced index cut. Given any query rectangle and a specified internal vertical gridline X, find some vertex on this line belonging to an optimal path in O(log S) oracle calls: find the oracle's separating cut and optimal split t, then recurse into its optimum half-subrectangle containing X. If the separating cut equals X, its split vertex is the desired. If a target line is at a rectangle endpoint, take that endpoint; when specified line has multiple vertical visits, any split vertex on an optimum path suffices. Each recurse descends an index-tree level; omitted optimum half can always complete current optimum subpath. For specified horizontal line do the analogous with transposed oracle.

To report intermediate states for product interval [l,r], choose middle-factor connector. If outgoing H->V, locate optimal path vertex on its TARGET input horizontal line via transposed oracle. If outgoing V->H, locate path vertex on its target input vertical line. A legal optimal path enters that line via exactly one connector port and cannot move tangentially on the input line; thus the recovered vertex is unambiguously the corresponding intermediate state. Our obstacle completion cannot affect returned optimum because all maximizing paths for valid product score are legal (strict penalty gap). Split into factor intervals [l,mid] and [mid+1,r] with fixed shared state, recursively. The picked connector from a global optimal path guarantees the two independently optimized child products concatenate optimally. There are O(r-l) recursive splits, each O(log S) value/split calls and constant coordinate map work. Therefore witness O((r-l+1)log^8 S) conservative, independent of intermediate state dimensions. Base case one factor outputs endpoint states. A full monotone grid path would cost O(total path length); this avoids unnecessary coordinate moves.

## 6. Context and scope

- Paweł Gawrychowski, Egor Gorbachev, Tomasz Kociumaka, Core-Sparse Monge Matrix Multiplication: Improved Algorithm and Applications, ESA 2025, arXiv:2408.04613v2, computes one condensed product in O(n+delta log delta) time and proves product core linear (factor 2) in input cores. This note does not improve one-pair multiplication, but gives a distinct preprocessed arbitrary contiguous factor entry oracle independent of queried state dimensions/number of factors.
- Luís M. S. Russo, Monge properties of sequence alignment, TCS 423 (2012), DOI 10.1016/j.tcs.2011.12.068; core-sensitive multiplication, earlier alignment applications.
- Jaehyun Koo, Dario Moschetti, Near-Linear Time Maximum Weight Clique for Objects Inscribed in a Circle, arXiv:2611.37563v1, Section 5 prior collapsed lazy profile primitive, Section 1.4 invites Monge applications. Our sparse weighted alignment and normalized planar rectangle guide extension build from this kind of primitive, together with the geometric range-LIS guides of arXiv:2612.06589v1.
- Tiskin 2008 semi-local comparison and Algorithmica 2015 unit-Monge multiplication, DOI 10.1007/s00453-013-9830-z, prior unit-Monge semigroup algorithms and string applications.

Focused searches on interval/subproduct entry oracle for core-sparse Monge sequences found these pairwise multiplication/structured string papers, not an identical arbitrary-factor real compressed theorem. Novelty still subject to full literature review. Crucial actual parameter S includes all supplied core entries, all factor dimensions, number of factors; our construction does not require all factor product cores to stay small, and does not materialize them. It is off-line preprocessing with online static queries, not online matrix edits or arbitrary non-Monge APSP.

Additional related work: Hsien-Chih Chang and Tim A. E. Ophelders, Planar Emulators for Monge Matrices, CCCG 2020 pp. 141–147, https://hcsoso.github.io/papers/pdf/monge.pdf, construct planar graph realizations of cyclic Monge distance matrices, with quadratic vertex/edge size worst-case even for their unit-Monge metric model. We do NOT claim a physically near-linear vertex planar emulator; our grid may have quadratic area but only near-linear reward/change/obstacle descriptors, handled directly. Rectangular directed anti-Monge transfer gadgets are proved here in that model. This distinction matters when comparing with explicit planar distance oracles.

### Focused sanity check
1,000 random conformable sequences of 1–5 anti-Monge factors with arbitrary signed integer boundary values, random nonnegative densities, row/column dimensions 1–4. Explicitly constructed H/V gadgets and connectors exactly as above, computed longest paths in allowed-edge grid (equivalent to strict negative completion). Compared every entry of every contiguous product against direct max-plus multiplication: 40,545 entries, zero mismatches. The proof handles arbitrary real weights, with no integer restriction. Transposition swaps horizontal band and vertical change formats, not dense arrays. Connector target line strictly interior to full factor-interval query, and forbidden tangent arcs make its crossing port unique along a legal path.


