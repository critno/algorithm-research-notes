# Las Vegas algebraic computation-tree strengthening of the grid-membership lower bound

The grid-membership reduction used for weighted tree 2-median also proves a randomized zero-error (Las Vegas) worst-input expected Ω(n log m) lower bound in the usual bounded-arity algebraic computation model with +,−,×,÷, real square root, and sign comparisons (arbitrary real constants). This does not claim a bounded-error Monte Carlo lower bound.

## Distribution and zero error

Let D=(0,m+1)^n. The no-instance set is U={z∈D : no z_i equals an integer in 1,...,m}. It has (m+1)^n open cells of equal Lebesgue volume, each product of unit intervals. Let nu be normalized Lebesgue measure on U (equivalently uniformly sample a cell then a uniform point inside it). For every i and j∈{1,...,m}, let mu_ij be normalized (n−1)-dimensional Lebesgue measure on D∩{z_i=j}. Form a probability distribution mu mixing nu and all mu_ij with positive weights, e.g. 1/2 for nu and 1/(2nm) each hyperplane.

Any Las Vegas algorithm is correct with probability one on every input. By Fubini, for almost every fixed random tape its deterministic computation tree is correct for mu-almost every input, hence for nu-almost every no-instance and mu_ij-almost every point of every yes hyperplane. Fix such a tape. It suffices to bound its runtime distribution on nu uniformly over these tapes; then integrate again.

## Count full-dimensional accepting components at bounded depth

Consider any path of length≤h ending in no-instance acceptance. Refine it further by the sign (+ or zero) of the argument of every real square-root operation, discarding negative arguments (invalid arithmetic). There are at most 2^h such refinements per path. Construct a relaxed path domain as follows:
* enforce all strict comparison inequalities, all division denominators nonzero, and domain inequalities defining D;
* for positive square-root operations enforce strict positivity of their argument and execute positive square root;
* for zero square-root operations replace the arithmetic result by constant 0 while temporarily dropping the requirement that its argument vanish;
* temporarily drop equality-comparison requirements (continue the selected path).

The relaxed domain in input space is open, because all retained tests are strict and all retained arithmetic operations continuous on their domains. On each connected component of this open domain, every computed expression is real analytic (including positive sqrt and constant-zero replacements). Each dropped equality imposes the vanishing of one real analytic function there, whether a comparison or an argument of a zero-sqrt operation. If any such function is nonidentically zero, its zero set has n-dimensional measure zero. If all are identities, every point of that relaxed component faithfully executes the original refined path and is accepted. Thus, up to a measure-zero subset, accepting inputs from this path come only from whole connected components of the relaxed domain on which all dropped equalities are identities.

Any such complete accepting component must lie in a single no-cell. If it intersected any yes hyperplane, openness would imply a nonempty relatively open neighborhood on that hyperplane was accepted, of positive mu_ij measure, contradicting the previously fixed tape's correctness. A connected subset avoiding all hyperplanes is contained in a single no-cell.

Each relaxed path domain has at most 2^{O(n+h)} connected components, by the standard Ben-Or lifting argument. For completeness, introduce O(h) intermediate arithmetic-result variables; operation relations become polynomial equations of constant degree (e.g. xy−z=0, x−y²=0). Strict inequalities g>0 are encoded by g s²−1=0 with an extra slack coordinate, nonzero conditions g≠0 by g s−1=0. The input box uses O(n) such slacks. Positive sqrt additionally enforces result positivity. All equations have bounded degree and there are O(n+h) variables. Sum squares of equations produces one polynomial of absolute constant degree, whose real zero set has at most 2^{O(n+h)} connected components (Milnor/Thom, as in Ben-Or 1983). Projection onto original input variables is continuous and exactly the relaxed domain, hence cannot increase number of connected components. The number of accepting paths of length≤h and sqrt sign refinements is 2^{O(h)}. Therefore the set of no-cells having positive nu-volume accepted within depth h has cardinality at most 2^{O(n+h)}. Finite union of measure-zero residual portions remains null.

Since nu assigns every no-cell mass (m+1)^{-n},

Pr_{z~nu}(runtime(z)≤h) ≤ 2^{O(n+h)}/(m+1)^n,

where incorrect early answers on a null set don't affect probability. For sufficiently large m, take h=c n log(m+1) with a sufficiently small absolute positive c. The ratio is then ≤1/2 (adjust constants for small n). Hence every fixed tape that is mu-a.e. correct has expected runtime Ω(nlog m) over nu. For bounded m, use the elementary Ω(n) input-access lower bound: for any fixed no-input, the n inputs obtained by changing one coordinate to an integer must also be decided correctly with probability one. On a probability-one set of tapes all these n+1 finite inputs are correct simultaneously, so the no-input execution must access every coordinate (otherwise changing an unread variable leaves the same execution). Each operation accesses constant arity, giving Ω(n).

Integrating the previous bound over random tapes proves there exists an input with expected runtime Ω(n log m). Apply the O(n+m) arithmetic reduction to fixed-length binary-hub weighted 2-median (see weighted-tree-2median-spread-optimal-dec26.md); the lower carries over to an exact Las Vegas median solver, both continuous/discrete and with the same demand-spread parameterization. No assumptions of a uniform finite random seed space or a worst-case stopping bound are needed.

Ben-Or, Lower Bounds for Algebraic Computation Trees, STOC 1983, DOI 10.1145/800061.808735. The adaptation here explicitly handles zero-sqrt/equality branches to avoid a false inference from component count of semialgebraic leaves with lower-dimensional bridges.

