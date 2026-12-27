# Planar dynamic disk coverage count in square-root time

## Model and theorem

Let \(P\) be a fixed set of \(n\) planar point sites with arbitrary exact real coordinates; identical point occurrences may have multiplicities. Let \(\mathcal D\) be a changing multiset of closed disks of a fixed common radius \(R\ge0\). Updates insert or delete a disk (deleted copies must exist). We maintain the number of fixed sites covered by at least one disk, or equivalently the number not covered. A global Boolean all-covered query is a direct special case.

For every constant \(\delta>0\), a real-RAM data structure uses \(O(n+|\mathcal D|)\) space, \(O(n^{1+\delta})\) expected preprocessing on the empty disk family, deterministic \(O(\sqrt n\log^B n+\log(|\mathcal D|+2))\) worst-case time per insertion/deletion, and \(O(1)\) global query time, where \(B\) depends only on \(\delta\). The additive logarithm is optional if updates provide valid disk handles or a deletion promise. The geometric update bound remains valid for arbitrary disk radii, not just congruent disks. Initial disks can be inserted by the same operation. Exact arithmetic/comparison model follows the partition-tree source; no word-RAM algorithm for arbitrary real coordinates is asserted.

This is a direct augmentation of the multilevel polynomial partition tree, not a new geometric partition theorem. For congruent disks it matches the exponent of the independent conditional OMv lower bound, even when preprocessing is \(O(n^{1+\delta})\) for any fixed \(\delta<1/2\). It does not prove a matching exact Hausdorff result if the radius changes between queries.

## Construction

Use Matoušek and Patáková, *Multilevel Polynomial Partitions and Simplified Range Searching*, arXiv:1406.3058v2, Theorem 1.2 and Section 6, https://arxiv.org/pdf/1406.3058. For planar points and regions described by any constant number of constant-degree polynomial inequalities (in particular a disk), that source gives one recursive partition tree with linear space. At an internal node its sites are partitioned into child classes \(P_{ij}\), each represented by a geometric cell \(S_{ij}\), and an explicit exceptional set \(P^*\). Children are disjoint as point subsets, irrespective of cell geometry. The query examines all cells at each visited node: wholly disjoint cells are ignored; wholly contained cells are counted at once; otherwise it recurses. Exceptional points are tested individually. Its total worst-case query time is \(O(\sqrt n\log^B n)\) with expected preprocessing \(O(n^{1+\delta})\). This is a single tree valid for every disk anywhere in the plane, with no duplicated point classes for different query directions.

Make each exceptional point an explicit one-site child; each constant-sized leaf lists its points or their weighted multiplicities. For each tree node store:

* a uniform integer lazy-add tag, initially zero;
* the minimum cover depth over its leaves, excluding tags of proper ancestors;
* the number of sites attaining that minimum.

Min/count of empty subtrees is \((+\infty,0)\). For a nonempty leaf with multiplicity \(w\), its count-at-min is \(w\). Distinct coincident sites can be merged first; summing multiplicities preserves all range memberships. The internal node minimum is its local tag plus the minimum among children, and its count sums the counts of all children attaining that child minimum.

An insertion adds \(+1\) to depths of exactly the disk's sites. A deletion adds \(-1\). Execute the source's ordinary range-counting traversal with two changes:

1. For a wholly contained child cell, update just that child's tag and minimum by the signed unit; its count-at-min remains unchanged.
2. In each partially visited internal node, test and update its children and exceptional point leaves exactly as in the original range traversal, then recompute the min/count aggregate from all children and the node's own tag.

No downward push is necessary because each node aggregate excludes proper ancestors' tags. Directly changing a child tag and minimum commutes with its ancestor tags. Recomputing every child aggregate at an internal visited node adds constant time per already-scanned child, and exceptional points were already individually scanned. Thus the augmentation does not increase the partition traversal asymptotically, even though the tree need not have bounded degree.

At the root, all depths are nonnegative after a valid update. If the root minimum is zero, its count-at-min is exactly the number of uncovered sites. If the root minimum is positive, no site is uncovered. Empty \(P\) gives zero uncovered sites and a vacuous successful all-covered bit. Radius zero is simply a disk membership equality; the exact semialgebraic query covers it as well. Closed-boundary ties are handled using the same closed polynomial inequality as the original tree. The root query takes constant time.

All tags are nonnegative, not merely bounded in the full root-to-leaf sum: the fixed deterministic geometric traversal chooses exactly the same disjoint canonical subsets on insertion and deletion of a particular disk. Without pushes, each tag counts the active disk copies whose chosen decomposition includes that node. A valid deletion removes one such copy, and can never make the tag negative. All stored tags and minima are at most the number of active disks, so ordinary size-bounded integer counters suffice for the augmentation, independently of the real-RAM geometric construction.

## Why not simply use several faster unit-disk trees?

Haitao Wang, *Unit-Disk Range Searching and Applications*, SWAT 2022, arXiv:2204.08992, gives linear-space unit-disk range-counting with near-linear preprocessing, including expected \(O(n\log n)\) build and high-probability \(O(\sqrt n)\) individual queries. But its locality reduction (Lemma 1, Section 2.9) preprocesses the same target cell's point subset separately for each neighboring center cell, with potentially different partition trees. Such structures can independently count membership in a disk but cannot independently maintain minimum of the **sum** of several depth functions on the same points. Thus the simple lazy-min augmentation above is deliberately applied to the global multilevel polynomial tree, for which point classes are not replicated between different trees. A near-linear-preprocessing unit-disk-specific improvement would require a common laminar decomposition for all query directions, or another method to aggregate their common depth function; it is not claimed here.
