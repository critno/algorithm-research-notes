# Two obstructions and a dimension observation for general planar matching compactness

Research checkpoint, not a proof of general compactness. We record concrete tests that prevent two unsafe shortcuts and isolate a potentially useful positive-gate synthesis problem.

## 1. Actual positive planar signatures need not be Lusztig-nonnegative after a boundary twist

The preprint J. Boretsky, V. Calvo Cortes, Y. El Maazouz, *Totally positive skew-symmetric matrices*, https://arxiv.org/html/2412.17233v1, Theorem 1.4 and discussion of Theorem 1.5, gives explicit signed minors M_{j,k}(A) nonnegative for all Lusztig totally nonnegative skew charts. In its notation the Pfaffian signs have a specified alternation (Theorem 1.7). A plain positive planar matching signature is a nonnegative Pfaffian chart with the ordinary cyclic Pfaffian signs. One might try twisting boundary bits and rotating/reversing the cyclic order to get the stronger positivity notion. This is false, even for a positive-coefficient example with five terminals and eleven vertices.

Consider vertices 0..10, terminals 0,1,2,3,4 in this clockwise order. Every edge below has positive multiplicative weight 1 except (0,6), of weight 2:

  (0,5),(0,6),(1,7),(2,7),(2,10),
  (3,5),(3,8),(3,9),(4,8),(5,8),
  (5,6),(5,9),(6,7),(6,9),(7,10),(9,10).

This graph is embedded in a disk: it is obtained from a subgraph of a straight-line 3-by-5 rectangular grid with one diagonal per unit cell. The coordinates, with row increasing downward, can be taken as
0=(0,2),1=(0,3),2=(2,4),3=(2,1),4=(1,0),5=(1,1),6=(1,2),7=(1,3),8=(2,0),9=(2,2),10=(2,3).
All edges except (0,5) lie on grid sides or one diagonal of a unit cell; (0,5) is itself a unit-cell diagonal. Check each of the eight cells: at most one diagonal is listed in that cell. If a nonterminal lies on the geometric outer rectangle, push it infinitesimally into the disk or expand the enclosing curve locally so only the five designated terminals need lie on the boundary; cyclic order is preserved. Thus this is an honest positive plane graph, not merely a coordinate-nonnegative Pfaffian formal vector.

Enumerating its matchings with all nonterminals mandatory gives the signature indexed by bitmasks on the five terminals:

  Z = (2,0,0,2,0,2,1,0,0,6,1,0,3,0,0,5,
       0,4,1,0,2,0,0,3,3,0,0,2,0,3,2,0).

Every even state is positive. For each even twist t, normalize by Z(t), and in every dihedral boundary order perm define the standard skew matrix B by

  B_ij = (-1)^{i+j-1} Z(t xor {perm(i),perm(j)}) / Z(t), i<j (zero-based i,j).

The pair sign factor is exactly the gauge making the principal Pfaffian signs those of Theorem 1.7 for 1-based indices: a size-2r subset receives product sign (-1)^{sum of 1-based indices - 3r}, equal to (-1)^{sum indices - r(2r+1)} because the exponents differ by 2r(r-1). Set B_ji=-B_ij. The 16 even twists are all possible empty-feasible state charts. The 5 rotations times 2 reversals are all permitted dihedral reorderings.

Testing the integral numerators of all 160 charts against the necessary signed minors M_{j,k} gives at least one strictly negative minor in EACH chart. Thus none is Lusztig totally nonnegative. This includes the possibility of lower-dimensional cells: the obstruction is STRICTLY negative, not just a vanishing minor. The accompanying VERIFY-PLANAR-POSITIVITY-OBSTRUCTIONS.py recomputes the positive partition function by a recursive exact matching count and all signed minors using integer determinants. Vertex-coordinate rescaling by positive factors does not affect these minor signs.

This is an obstruction to that specific direct appeal to the type-D total positivity theorem; not a lower bound for planar matching mimic size. More general positive parametrizations could still exist. The cited paper already observes that Pfaffian sign positivity is weaker than its stronger notion; the example here shows the gap persists within actual positive planar matching networks even allowing the listed boundary chart choices.

## 2. Adjacent positive shears and why bare Pfaffian-coordinate positivity is insufficient

For an even planar partition-function signature z(X), a positive adjacent shear on boundary pair uv takes source pattern x on these two bits to its bitwise complement x', adding t z(source state) to each target state with t>0, all other coordinates unchanged. It is a planar positive matching gadget: twist the two bits to make the source=00 and target=11, attach an edge of weight t between the two adjacent boundary ports (use zero-state-preserving pendant paths with multiplicative 1 if needed to retain a separate layer), and undo the twists. This is a nilpotent elementary transformation with inverse subtracting t times the source. The forward operation preserves the positive Pfaffian-chart identities for every nonnegative parameter.

Given a nonnegative Pfaffian chart z, a shear in this direction can be peeled with positive coefficient if and only if every feasible state with source pattern x has a feasible flipped target, and there is at least one feasible source state. Maximal t is the minimum positive target/source ratio over these states. Subtracting it leaves all coordinates nonnegative, still satisfies the algebraic matchgate identities by invertibility of the shear as an algebraic operation, and produces at least one new zero coordinate. It is not justified that such a subtraction leaves the class of POSITIVE REALIZABLE PLANAR matchgates.

A concrete coordinate-positive but irreducible chart on six vertices has upper-triangular A:

  A01=1,A03=1,A04=1,A05=1,
  A12=1,A13=1,A15=1,
  A23=1,A24=1,A34=1,A45=1,

and all omitted pairs zero. Its nonzero principal Pfaffian masks are

  0,3,6,9,10,12,15,17,20,23,24,27,33,34,39,45,46,48,53,54,57,58,60,63.

All Pfaffians are nonnegative, no terminal is fixed, and no adjacent pair (including the circular last-first pair) has a source pattern whose nonempty feasible fiber is contained under the pair flip in the target fiber. Hence a monotone adjacent shear cannot begin peeling this vector. HOWEVER it is not an actual positive planar matching signature: for two feasible states S=3 and T=60, there is no noncrossing pairing of S xor T for which all subset flips of the paired bits give feasible states. In a real plane graph the symmetric difference of two matching witnesses gives vertex-disjoint alternating paths and cycles. The paths pair the changed terminal flags without crossing, and flipping any subcollection of the paths is feasible. This necessary property is stronger than ordinary symmetric exchange.

There are also coordinate-positive, adjacent-peel-irreducible examples satisfying that stronger SUPPORT property, so the latter alone does not suffice. One integral upper-triangular matrix A is

  0  9 13  6  3  0
  0  0 12  3  9  6
  0  0  0  0  9 12
  0  0  0  0  9  8
  0  0  0  0  0  6
  0  0  0  0  0  0

with the antisymmetric lower part understood. Its principal Pfaffian vector is

  (1,0,0,9,0,13,12,0,0,6,3,0,0,0,0,33,
   0,3,9,0,9,0,0,0,9,0,0,36,0,63,81,0,
   0,0,6,0,12,0,0,30,8,0,0,36,0,32,60,0,
   6,0,0,36,0,42,18,0,0,12,0,0,36,0,0,252).

The verifier checks no peel exists and that all pairs of feasible states indeed admit the noncrossing simultaneous-exchange pairing. We do not claim this second vector is positive-planar realizable; its actual realizability remains open in this route. Random small true planar graph/circuit tests did not find an irreducible example, but these tests cannot prove the universal reduction. The decomposition of products z(S)z(T) into nonnegative noncrossing double-matching hypercube contributions is a stronger, weighted necessary condition than the support axiom alone. It may be the right invariant, but no closed positive-synthesis theorem is obtained here.

## 3. If a peel-to-singleton synthesis exists, the number of genuine peel steps is quadratic

Regardless of the unsolved existence issue, any sequence of maximal adjacent shear peels on k boundary coordinates that strictly loses a nonzero coordinate at each step has at most D=k(k-1)/2 such steps, provided the intermediate states remain nonnegative pure spinors. Boundary bit complements, cyclic coordinate conventions, and removal of fixed coordinates are harmless reversible operations (encode removed coordinates as fixed again in reverse).

Proof. Fix the final residual state, possibly non-singleton, and the exact sequence of elementary directions/wire conventions. Reverse the peels, treating their L positive shear parameters as independent positive real variables. Every forward addition is by nonnegative terms. Therefore the support of each intermediate is independent of the chosen positive parameter values; it is exactly the support in the original reversed sequence. At each inverse step, at least one target coordinate was zero in the smaller support and its source coordinate was positive. Thus its new ratio target/source is exactly the newly added parameter. Every other target/source ratio is at least this parameter, so the maximal peel recovers it uniquely from a projective vector. Repeating identifies every parameter. Hence the map from an L-dimensional open positive orthant to the projective spinor variety is injective; it is polynomial followed by projective normalization and is semialgebraic. Its image dimension is L (or use invariance of domain locally). The spinor variety of fixed parity on k bits has projective dimension D, as seen directly from the skew-symmetric affine chart at any nonzero coordinate. Thus L<=D.

Consequently, if every positive planar signature admitted such a reduction to a singleton through positive, algebraically valid intermediate signatures, its reverse synthesis would use O(k^2) adjacent positive graph gadgets and only O(k) fixed terminal gadgets. The bound is a dimension argument and does not require tracking a potentially exponential support-loss count. It remains conditional on the existence of the reduction; the example above prevents replacing that condition by mere nonnegative Pfaffians, or even by bare noncrossing simultaneous exchange of feasible subsets.

In addition, an algebraic synthesis with parameters determined by ratios of partition functions does not automatically become a polynomial-time exact real-cost algorithm: its tropical limit must be justified, with cancellations on peel subtraction carefully handled. The prior known Le-chart approach for bipartite signatures solves this using subtraction-free inverse formulas; no such formula is assumed here for general planar matchgates.
