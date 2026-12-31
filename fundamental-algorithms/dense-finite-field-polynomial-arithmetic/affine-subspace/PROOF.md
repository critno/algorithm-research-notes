# Root weights and products over a small additive subspace of a large finite field

Research note, 31 December 2026. This develops the density-adaptive direction of [finite-field root products](../README.md) without enumerating the ambient field or computing discrete logarithms. General monomial-basis conversion for arbitrary additive subspaces remains a limitation.

## Theorem

Let \(K=\mathbb F_{p^k}\) with fixed prime \(p\). Suppose \(n\) roots, with multiplicities allowed, lie in an affine prime-field subspace \(a_0+V\), where \(\dim_{\mathbb F_p} V=d\) and \(N=p^d\). Given the coordinates of the roots in a basis of \(V\), one can compute for every \(x\in a_0+V\) the exact excluded-root product

\[
W(x)=\prod_{a\ne x}(x-a)^{m_a},
\]

where \(m_a\) is the integer multiplicity of \(a\), in deterministic time

\[
O_p\!\left(n+N(1+\log(n+1)+d)+dk\right)
\]

exact field operations and index-word operations, using \(O_p(N+n)\) field slots and words. Field elements count as exact scalars; no assumption of constant-time arbitrary finite-extension multiplication on a small binary word is made. Index words for counts, labels, or a packed representation have sufficient bits. In the dense low-affine-rank case of \(n=\Theta(N)\), the time is \(O_p(N\log N+k\log N)\), independent of the cardinality \(p^k\) of the ambient field except for rooting the basis. In particular all barycentric interpolation weights of an arbitrary distinct subset of the affine subspace are obtained within this bound. The products of other differences are meaningful for repeated roots as well; they are the leading nonzero Hasse derivative values at roots.

If the root coordinates are not given, the actual affine span can be discovered by the linearized-polynomial recurrence below. When elements are represented by their packed radix-\(p\) coordinate codes, deterministic sorting and lookup of the \(N\) enumerated field elements gives coordinates in \(O((N+n)\log(N+1))\) additional comparisons/word operations, no ambient-size table. The basis discovery needs \(O_p(nd+d^2)\) field operations. Thus the dense bound still holds with these setup steps. If only an opaque algebraic field oracle is provided, the stated coordinate-supplied theorem applies.

## Multiplicative convolution without discrete logarithms

Consider the abelian multiplicative group \(G=K^\times\), treating multiplication as addition and inversion as negation in an abstract \(\mathbb Z\)-module. An integer scalar \(a\) acts by raising a nonzero field element to the integer power \(a\), costing \(O(1+\log(|a|+1))\) field multiplications/divisions. On \(V\), define a kernel \(B(v)=v\) when \(v\ne 0\), and \(B(0)=1\), where at zero the group identity deliberately excludes the zero factor.

The group convolution of the integer multiplicity array \(A(u)=m_{a_0+u}\) with this module array is exactly the desired product:

\[
(A*B)(v)=\prod_{u\in V} B(v-u)^{A(u)}=W(a_0+v).
\]

The arithmetic distinction is essential: we have not taken a discrete logarithm in \(K^\times\), nor enumerated all its elements.

Represent the additive group \(V\) by \(d\) digits in \(\mathbb F_p\). Write the coefficient ring \(R=\mathbb Z[Z]/(\Phi_p(Z))\), \(\Phi_p=1+Z+\cdots+Z^{p-1}\). It is free of rank \(p-1\) over \(\mathbb Z\). The module \(M=R\otimes_\mathbb Z G\) can be implemented directly as \(G^{p-1}\) with coordinatewise multiplication as module addition. Multiplication by \(Z\) acts by shifting polynomial coordinates and replacing \(Z^{p-1}\) by \(-1-Z-\cdots-Z^{p-2}\). Consequently multiplication by a power of \(Z\) in this module uses a bounded number of group operations for fixed \(p\). For \(p=2\), this is just inversion since \(Z=-1\), and the transform is the ordinary multiplicative Walsh butterfly.

First normalize the kernel by pre-rooting. Since \(d\le k\), the map \(v\mapsto v^{p^{k-d}}\) is inverse to \(p^d\)-th powering in \(K\). It is \(\mathbb F_p\)-linear. Compute this map on the \(d\) basis vectors by at most \(O_p(dk)\) powering operations, enumerate all \(N\) linear combinations of their images in \(O_p(N)\) field additions, and replace the zero by one. Thus we have all
\[
\widetilde B(v)=B(v)^{1/p^d}
\]
without paying inverse Frobenius for \(N\) distinct elements. If inverse Frobenius is already an actual supplied operation in the representation, its preparation cost can be reduced accordingly; the theorem above uses ordinary field powering and needs no such primitive.

Apply the \(d\)-fold \(p\)-ary Fourier matrix \((Z^{ij})\) to \(A\) over \(R\) and to the module array \((\widetilde B,1,\ldots,1)\) over \(M\). Both transforms can be implemented via the usual coordinatewise radix stages, costing \(O_p(Nd)\) actual word and group operations. Every coordinate of the transformed integer count array has absolute value at most \(n\): it is a sum of the original nonnegative multiplicities times powers of \(Z\), whose power-basis coefficient magnitudes are at most one. The same bound holds during partial transforms, since each stage combines disjoint fibers. Integer coordinates require \(O(\log(n+1))\) bits. At each frequency multiply the resulting scalar in \(R\) by the transformed module element in \(M\), using the integer power-coordinate polynomial product reduced by \(\Phi_p\). This takes \(O_p(\log(n+1))\) field multiplications/divisions per frequency since at most \((p-1)^2\) integer scalars of magnitude at most \(n\) act on actual nonzero field elements. No arbitrary symbolic module scalar action is mistakenly treated as unit cost.

Finally apply the **unnormalized** inverse Fourier (negative exponents). The integer cyclotomic identity \(\sum_{j=0}^{p-1} Z^{ij}=p[i=0]\) holds already in \(R\), so it holds on this actual module without requiring any integer division in the field. This returns the \(N\)-fold multiple in the additive module of the convolution of \(A\) with \(\widetilde B\). In multiplicative notation it is the \(N\)-th power, exactly \(W(a_0+v)\) in coordinate zero and the group identity in the other coordinates. That is why rooting the basis once was sufficient. The final transform costs \(O_p(Nd)\). All arrays and dictionary space are linear for fixed \(p\). The proof applies to all nonzero field factors; the excluded identity at zero is used before rooting and throughout.

## Discovering and indexing the affine span

Choose one of the points as \(a_0\), and subtract it. For the running span \(V_i\) compute its monic vanishing polynomial \(L_i(X)=\prod_{u\in V_i}(X-u)\), initialized by \(L_0(X)=X\). It is linearized, with the familiar recursion for an independent new direction \(b_i\),

\[
L_{i+1}(X)=L_i(X)^p - L_i(b_i)^{p-1} L_i(X).
\]

Indeed the kernel of this polynomial is the union of the \(p\) cosets of \(V_i\) generated by \(b_i\), and the degree is multiplied by \(p\). Each new input is in the current span iff \(L_i(a-a_0)=0\). Evaluating a linearized polynomial uses repeated \(p\)-th powering and \(i+1\) terms in \(O_p(i+1)\) field operations; adding a new independent vector updates \(i+2\) coefficients in the same cost. This is an actual \(O_p(nd+d^2)\) field-operation basis search even without Gaussian elimination in the full \(k\)-coordinate ambient vector space.

Enumerate all \(p^d\) sums of \(d\) basis vectors by a bounded-branching prefix traversal, counting field additions in \(O_p(N)\), retaining the base-\(p\) index. If input field elements are encoded as canonical packed radix-\(p\) coordinate words, sort these ambient codes with indices and binary-search the roots; order comparison costs one ordinary word comparison and does not need to be a field-order comparison. This determines the multiplicity array and all query indices without an ambient \(q\)-sized primitive log table. For an abstract field-element oracle without canonical code access, instead supply root labels as assumed in the main theorem. No unaudited field-code unit-time basis conversion is hidden in that scope.

## Consequences for actual polynomial representations and remaining limits

For a root multiset of degree \(n\le N\), its values on the whole affine subspace are \(W(x)\) except set zero at each actual root. In characteristic two the Lagrange-to-Lin–Chung–Han transform of [Coxon 2018/2021, *Fast transforms over finite fields of characteristic two*, Table 1 and §§3.3–3.4](https://arxiv.org/abs/1807.07785) takes \(O(N\log N)\) exact field operations on an arbitrary ordered basis, including its polylogarithmic setup. Thus one can output the root product in the subspace's LCH/novel polynomial basis within \(O(N\log N+k\log N)\) field operations for \(n=\Theta(N)\). If \(n=N\), subtract the monic vanishing polynomial of the affine subspace first (all its values vanish), interpolate the remaining degree-\(<N\) polynomial and retain the leading vanishing-polynomial term separately. For an affine translate use the shifted basis or shift the variable to the linear subspace.

This is not an improvement for arbitrary-basis **monomial output** unless a fast basis conversion is available. Coxon's Table 1 general monomial-conversion bound is \(O(N\log^2 N)\) additions and \(O(N\log N)\) multiplications. Using our faster general polynomial multiplications in a conversion tree alone leaves its extra logarithm. We therefore do not claim a root-coefficient theorem in arbitrary affine subspaces from this value theorem.

For an initial subset of a Cantor basis in an ambient characteristic-two field with appropriate subfield tower, Coxon (the statement immediately after Table 1) supplies conversion between the LCH and monomial bases in \(O(N\log N\log\log N)\) additions with unit scalar factors. Then the new value theorem gives actual monomial coefficients of any root subset of this subspace with the same \(O(N\log N\log\log N+k\log N)\) cost. Translation can be undone by the already established fixed-characteristic Taylor-shift algorithm. This is useful when \(n=\Theta(N)\), \(k\) is not excessively larger than \(N\), and \(q=2^k\) is much larger than \(N\). In particular we do not require ambient field enumeration or that the root set be the entire subspace or a subfield. The general arbitrary-span exclusion-weight theorem needs no Cantor-basis condition.

For comparison, the usual way to compute barycentric denominator weights is to build the product polynomial, differentiate and multipoint evaluate. This generic route costs \(O(M(n)\log n)\) field operations. The present group-module approach removes the need to form a product tree or to construct a discrete-log table when the additive span is small. It is a separate value/weight theorem in its own right. If the affine span is too large (\(N\gg n\)), the explicit \(N\) term makes the method unsuitable; using the usual arbitrary-point algorithm in that regime is natural. No new result for arbitrary-point dense large-dimensional spans is claimed.

The [exact small-instance test](check_affine_subspace_weights.py) executes the \(R\)-module action and Fourier stages with ordinary field multiplications over small explicit extensions, verifying the excluded products and leading zero handling. The LCH and Cantor conversions above are cited existing algorithms, not timings inferred from the test.
