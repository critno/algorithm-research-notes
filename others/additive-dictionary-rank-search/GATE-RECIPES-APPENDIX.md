# Appendix: small arithmetic recipes instead of sparse sums

The rank search is not restricted to sums with a few repeated seed values. Assume every target can be generated from unknown bounded integers \(x_1,\ldots,x_k\) and the known constant 1 by a single-output straight-line program of at most \(g\) binary gates, each adding or subtracting two previous values (doubling allowed). Different targets can have different recipes; neither recipes nor seeds are supplied.

## Enumeration and rank search

Discard gates and inputs not reaching the single output. If a recipe has \(r\le g\) live gates and \(\ell\) distinct live input vertices, the underlying connected multigraph has \(r+\ell\) vertices and \(2r\) operand edges (counting multiplicity). Thus \(\ell\le r+1\le g+1\). This includes the known input 1 if used. Zero-gate recipes are just a seed or 1.

Describe an abstract recipe by giving a topological order of its at most \(g\) gates, using at most \(g+1\) abstract hidden-input placeholders and the known 1, and choosing two predecessors and their signs for each gate. The number of such abstract descriptions is \(2^{O(g\log(g+2))}\). Evaluating the recipe symbolically yields an affine expression \(c^T x+\gamma\); all coefficients have \(O(g+1)\) bits.

At a search state maintain a consistent system \(Ax=b\), with \(d\) active unknowns numbered by first appearance as in the main proof. A target \(y\) is forced if some recipe has \(c\) in the row span of \(A\), and its fixed affine value equals \(y\). If unresolved, branch on an abstract recipe with \(c\) outside the span, adding \(c^T x=y-\gamma\). In a genuine solution, the representing recipe for an unresolved target must have its coefficient row outside the span, so the completeness proof is unchanged. For \(c=0\) only the constant term matters, and this cannot require a new equation.

Canonicalize newly introduced variables to the next available labels. A branch using \(t\) distinct new variables needs at most \(g+1-t\) of the old active variables, so its number of label assignments is bounded by \(2^{O(g\log(g+2))}k^{g+1-t}\), including the choice and order of the new abstract placeholders. A path with \(r\) independent rows and \(d\) active variables has \(r\le d\le k\) and its new-variable counts sum to \(d\). Consequently the total state count is
\[
2^{O(gk\log(g+2))}k^{gk}.
\]
Here the factor for the count sequences, at most \((g+2)^{k+1}\), is absorbed. When checking forced representations, all unused-variable assignments may be omitted; equivalently enumerate all recipes on the active variables. If a signed recipe cancels a formally used variable so its coefficient is zero, set that variable to any fixed value and remove its dependence symbolically. Alternatively count it as an introduced variable even when absent from the final coefficient row; then \(r\le d\) and the bound remain valid, and completeness is immediate.

At the leaf use fixed-dimensional integer feasibility for the supplied seed bounds. Taking its \(k^{O(k)}\operatorname{poly}(|I|)\) cost into account gives \(2^{O(gk\log(k+g+2))}\operatorname{poly}(|I|)\) deterministic time. This includes explicit recovery of recipes. For positive recipes, constructing the seeds then executing the recipes costs
\[
O(L+kL/\log(2+L)+pg)
\]
positive additions, where \(p=|Y|\), and \(L\) bounds the seed and target positive bit lengths.

## Signed recipes and positive addition chains

If the recovered recipes use subtraction, one can still compile them to positive additions, without requiring bounded cancellation. Let all positive desired targets be at most \(2^L\), and put \(b=\lceil\sqrt L\rceil\). Prebuild both signed least residues of each seed at all multiples of \(b\) in \([0,L]\), using only the low \(L\) bits and a shared doubling table; grouped digits cost \(O(L/\log(2+L))\) per seed. This is valid also for negative seeds or seeds larger than the targets, since their actual values need not be generated.

For a target \(y\) of bit length \(\lambda\), choose the largest multiple \(a\) of \(b\) not exceeding \(\lambda-1-g\), or \(a=0\) if no positive such multiple exists. Evaluate the recipe at precision \(a\), maintaining nonnegative representatives of both signs at each gate. For either sign of a signed sum, simply add the corresponding signed representatives of the operands. Do not reduce modulo \(2^a\). Each initial representative is below \(2^a\), and the output of at most \(g\) gates is below \(2^{a+g}\) for each sign. The positive-sign output \(Z\) is congruent to \(y\) modulo \(2^a\), and if \(a>0\), \(Z<2^{a+g}\le2^{\lambda-1}\le y\). At \(a=0\), choose all residues zero. Append \(y-Z\), which occupies at most \(g+b+O(1)\) high bits (or all the bits when \(a=0\)); it is nonnegative and a multiple of \(2^a\). Zero-valued intermediate representatives are omitted.

Each prescribed recipe now costs \(O(g+1+(g+b)/\log(2+g+b))\) extra positive additions; only the shared seed preparations cost \(O(kL/\log(2+L))\). If the search fits \(gk\log(k+g+2)=O(L)\), the running time is polynomial in the explicit unary input length. For a fixed \(g\), or more generally \(g=o(L/\log L)\), and \(k=o(p)\), this gives a strict \(o(L/\log L)\) approximation for the structured instances with such recipes. It does not solve the general case in which the needed dictionary is very large or recipes cannot be made short.



## Maximum-weight coverage by one small dictionary

There is also a full-input optimization variant for ordinary \([h]\)-sumset covers. Fix a dictionary budget \(K\), and give each target a nonnegative weight. Seek a dictionary of at most \(K\) positive integers maximizing the total weight of the representable targets.

Use \(K\) nominal variables, but instead of choosing the next unresolved target adaptively, enumerate every choice of at most \(K\) target indices and a coefficient row in \(\mathcal C\) for each, retaining only choices of linearly independent rows. Check integer feasibility of the resulting basis equations and the seed bounds, and scan all targets for forced representations. Include the empty basis. Each feasible candidate yields a dictionary covering at least the weight of its forced targets.

For an optimum dictionary, select one representing row for each covered target, then choose a basis of those rows. This basis occurs in the enumeration. Every represented target of the optimum is forced in this state (its representing row lies in the basis span, and the associated solution gives its correct value). Any feasible integer solution of this particular basis therefore covers all optimum targets. Thus selecting the feasible basis with largest total forced weight gives an exact optimal dictionary. The procedure does not need to guess which targets are covered beyond the basis.

For fixed \(h\), \(|\mathcal C|=\binom{K+h}{h}-1\le(K+1)^{O(h)}\). The enumeration has at most \((K+1)(p|\mathcal C|)^K\) states; fixed-dimension IP and the scans contribute \(K^{O(K)}\operatorname{poly}(|I|)\) per state. Therefore, for
\[
K(\log(p+1)+h\log(K+1))=O(L)
\]
and fixed \(h\), this is still polynomial time in explicit unary input length. Modular carries and finite allowed errors can be enumerated in basis rows as in the main proof, adding the corresponding number of choices to the base of the \(K\)-th power; forced coverage then uses the modular or noisy test.

## Approximation from overlapping small dictionaries

Suppose there exists a family of dictionaries \(X_1,\ldots,X_m\), each of size at most \(K\), whose combined \([h]\)-sumsets cover the desired target set. Neither the dictionaries nor the assignment of targets is given. Let \(D=\sum_i|X_i|\) count seed occurrences across this family (one seed in two groups is counted twice).

Run greedy weighted set cover over all small dictionaries, with dictionary price its number of seeds. At each step, apply the maximum-coverage oracle above on the as-yet uncovered targets (all of weight 1) for each budget \(1,\ldots,K\). Pick the candidate of greatest newly covered count divided by its budget. Using the budget rather than the returned actual cardinality is sound, because an exact oracle for the corresponding smaller budget is also run. A singleton dictionary is always available for any positive target, so the process terminates.

Each dictionary covers at most \(Q=\binom{K+h}{h}-1\) distinct targets. The usual greedy charging proof gives total bought budget at most \(H_QD=O_h(D\log(K+1))\): when a comparison dictionary has \(j\) currently uncovered targets, greedy's price per newly covered target is at most its budget divided by \(j\). Assign successive charges to these \(j\)'s in decreasing order, then sum over the comparison dictionaries, which cover the whole set.

Prebuild all purchased seeds using the same powers-of-two table and grouped digits, then realize each target using any purchased dictionary that covers it (at most \(h-1\) additions). This constructs a positive addition chain of length
\[
O_h\left(L+\frac{L}{\log(2+L)}D\log(K+1)+p\right).
\]
In particular, under the displayed enumeration condition and \(D\log(K+1)=o(p)\), this gives a strict \(o(L/\log L)\) approximation for instances with such an overlapping small-dictionary cover. For fixed \(h\) the oracle can recognize groups covering up to \(\Theta(K^h)\) targets, without enumerating the group assignments or bounding the total count of their individually realized output gates. No argument is given that such a group cover always exists; shared values in the unrestricted problem may have global interactions that resist small-group decomposition.
