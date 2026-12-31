# Strict half-logarithmic convolution circuits in characteristic zero and sufficiently large characteristic

Research note, 31 December 2026. This transfers the Alman proof to sufficiently large characteristic and derives the polynomial multiplication bound. The result in this document is first established as an arithmetic-circuit theorem. The accompanying [uniform-execution addendum](UNIFORM-EXECUTION.md) subsequently supplies the construction and address bounds, including the uniform CRT consequence for explicit word-size residue rings. The original uniformity qualifications in §7 describe the circuit proof on its own and are superseded by that addendum. Fixed small-characteristic arbitrary fields are not covered.

## 1. Statement

There are absolute constants \(C,C'\) such that for every \(n\ge2\), and every field \(K\) whose characteristic is zero or satisfies

\[
\operatorname{char}K>(1+\log n)^C,
\]

two length-\(n\) polynomials over \(K\) can be multiplied by a division-free arithmetic circuit of size at most

\[
C'n\sqrt{1+\log n}.
\]

Division-free means that all divisions are by specified invertible **constants**, which are folded into scalar gate weights; data-dependent division is not used. The constants \(C,C'\) are independent of the field and of \(n\).

Two ingredients are new in this transfer: (i) the field-characteristic analysis of the Alman triangular-batch proof, with a sufficiently small width at the bottom, and (ii) separating the large cyclotomic polynomial-multiplication coordinates from the very small power-of-two Fourier-root coordinates used by its internal exact-half-log DFT. Charging every internal scalar operation as a multiplication in the entire large extension would not prove the theorem.

Dependencies:

* [Josh Alman, Optimal-Size Linear Circuits for the Walsh–Hadamard Transform and all Finite Abelian Fourier Transforms](https://hexagonmath.org/pdf/2612.12732v1), specifically §§3–7 and Appendices A–G.
* [OpenAI, The logarithmic exponent of finite Fourier transforms](https://raw.githubusercontent.com/openai/math/main/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/paper.pdf), §§7.1–7.5, the packing, shifted-prime choice, binomial deformation and multiplication count.
* The established [uniform arbitrary-field multiplication proof](../Uniform-Arbitrary-Field-Multiply-Taylor-Shift.md) and [known-characteristic-ring proof](../../positive-characteristic-ring-arithmetic/PROOF.md) explain the same monic central-algebra identities used below. No new analytic number theoretic conjecture is assumed. The stronger September smooth-shifted-prime theorem is not needed.

The source Alman theorem states a nonuniform rational WHT / complex DFT circuit bound; the Big O Speedrun verified endpoint is for exact complex DFT. Neither statement alone implies the theorem above.

## 2. Transfer of the sharp Walsh–Hadamard theorem to large characteristic

Write \(w\) for the number of Walsh bits, so the matrix has size \(2^w\). We claim that there is an absolute constant \(C_0\) such that the Walsh–Hadamard transform has a \(C_0 2^w\sqrt w\)-gate linear circuit over every field of characteristic zero or greater than \((1+w)^{C_0}\). Here and below bounded exceptional sizes are covered by direct transforms.

### 2.1. What is actually characteristic-dependent

The following observations concern the proofs, not a proposed reduction modulo all primes of a fixed rational circuit.

* The identity \((FN(W))^3=I_2\otimes W\) in Appendix A uses only signs, additions and commuting involutions. The path compression, mark counts and shear schedule are combinatorial/integer identities.
* Lemma C.1 (sparse matrix to cube) is an identity of commutators and permutations. The Boolean-grid/address constructions in §§6 and Appendices C,D use Boolean labels to choose permutations, not scalar division by a field element 2. Bitwise parity computations for addresses are integer/control operations, even in nonbinary characteristic.
* The exact sparse matrix algorithm of Appendix C.2 uses a grid of \(K_0+1\) distinct scalar values in each coordinate, where \(K_0=O(d^6)\) and \(d=O(\log(2t))\) is the address width of the cube for a \(t\)-sparse map. Choose values \(0,1,\ldots,K_0\) in the prime field when the characteristic exceeds \(K_0\). Its scalar Vandermonde matrices are then invertible. We will use this exact routine on upper levels only when \(t\) is a polynomial in the current Walsh bit-width, so the required field-size bound is polynomial in the root bit-width.
* The integer characteristic-polynomial identity in Lemma B.1 remains an identity over every field: \(U\) has characteristic polynomial \((X-1)^k\), hence triangularizes over that field itself. Likewise Lemma B.2 uses only invertibility of the chosen square system \(R\), the recurrence with binomial coefficients, and the invertible matrix \(R^k\). It still applies to sparse linear systems over \(K\).
* **Sparse interpolation in B.3 requires a choice over the field, not reduction of the suggested huge integer coefficients.** Keep the same Hall graph. Treat its edge weights as distinct indeterminates. Every determinant associated with a permissible deletion is a nonzero polynomial over every field: a perfect matching gives a monomial with coefficient \(+1\) or \(-1\), and no other matching has that monomial. Their product is nonzero and has total degree at most \(4b\binom{2b}{b}\) for the interpolation size \(b\). If the field contains more than this many elements, choose all weights by the elementary nonvanishing-on-a-grid lemma (or exhaustive search). The proof of B.3, and hence the time-ordered sorting of B.3/B.2, then works over \(K\). The graph and its good assignment can be constructed by finite exhaustive tests, not by assuming luck. For characteristic zero use distinct small integers; for large finite characteristic likewise. The required cardinality is exponential only in the **sorting width** \(b\), not the total matrix order \(D\) on which each projection acts.
* Appendix E.1's majority polynomial is obtained by interpolation at signs \(+1,-1\), so its coefficients have denominators powers of 2. It preserves the indicated identity and odd incidence constraints over every field of odd characteristic. Appendix E.2 uses a constant matrix \(M=(I-P)^{\otimes a}\), for a three-cycle permutation \(P\); \(I-P\) has rank two in every characteristic, and its rank factorization can be chosen with integer coefficients (two basis columns, express the third as their negative sum). Thus no hidden inverse of a large integer is needed in that factorization. The anticommutator identity in E.3 uses \(1/2\). Fourier normalizations in the Walsh case are powers of \(1/2\), valid in odd characteristic.
* The genuinely large-characteristic step is Section 5.1: the finite nilpotent exponential and triangular correction use \(1/j!\). They are valid when the characteristic exceeds all the relevant nilpotence lengths. The degrees used on the upper levels are at most the number of rows / control bits of that level, or the triangular batch length being corrected. These are bounded by a polynomial in the root Walsh bit-width in the construction below.

All combinatorial probabilities in the paper are used only for choosing fixed control structures; they do not introduce probabilities or real arithmetic into the scalar field.

### 2.2. Fixed-width induction instead of using an unknown optimum

For clarity this replaces the unbounded-record argument by a fixed-parameter induction, while using exactly the source's inequalities.

Let \(G_0\) be a sufficiently large absolute target for the normalized size \(W(u)/\sqrt u\) at bit widths \(u\). For a many-input call at width \(m\), take \(h=\lfloor\rho\sqrt m\rfloor\), with a fixed small \(\rho>0\). Then the grouping parameter \(k=\lceil m/h^2\rceil=\Theta(\rho^{-2})\) and the sparsity-log parameter in (4.1) satisfies

\[
\lambda=h\log(2k)=O(\rho\log(2/\rho)\sqrt m).
\]

Choose \(\rho\) so small that the largest Walsh width used by the sparse bound in (4.1), \(\lceil C_1\lambda^2\rceil\), is strictly below \(m\), say at most \(m/2\), for sufficiently large \(m\). Applying the inductive upper bound \(G_0\sqrt u\) on those smaller calls, the proof of Proposition 3.1 yields a triangular batch, normalized per entry by \(\sqrt m\), of cost at most

\[
C_2\bigl(\rho\log(2/\rho)G_0+1/\rho\bigr).                 \tag{2.1}
\]

Indeed (4.1) charges \(O(\lambda G_0)\) for the inside-interval calculation and §4.3 charges \(O(m/h)\) for crossing the cuts. This is the source's many-input saving with a chosen fixed interval width, not a different hypothesis that an optimal circuit or its size can be found. The construction's batch size is elementary in \(m\) with an absolute tower-height bound, as established in §§4 and 6 and Appendices B–D.

Use §5.4 to reduce a root width \(w\) a constant number of times via its second choice in (5.9), to \(O(w^\gamma)\) with arbitrarily small fixed \(\gamma>0\), and then a sufficiently large **constant** number of its first choices. The latter shrink each width to at most a fixed power of its logarithm. By using enough of them, all elementary-size auxiliary data of the final many-input call fit within the \(\log w\) batch bound of the source. This also ensures that its sorting width \(b=m\) and its entire bottom exact-sparse interpolation grid requirements satisfy the characteristic/cardinality bounds of §2.1, since any fixed elementary bound in a sufficiently iterated logarithm of \(w\) is below \(w\). This does not need a bound on individual coefficients of a preselected rational circuit.

The other exact sparse calls of the reductions are either direct addition or use Lemma 5.3 on sparsities at most \(2^{O(q)}\) where \(q=O(\log g)\) for the row-count \(g\) of that step. Thus their interpolation grid sizes are at most a polynomial in \(w\), and the large characteristic hypothesis guarantees distinct prime-field points. All factorial inverses in (5.1)–(5.3), including the outer correction, likewise have polynomially bounded index: the row count is at most the original bit-width and the triangular length at the bottom is at most \(\log w\). Copy counts/additional bit counts are unchanged by the field, since they arise from combinatorial choices and the same equations. Increasing the fixed number of logarithmic reductions if necessary handles the tower-height bound on bottom grid **and** batch sizes together. The source's preceding power reductions again make the total new bit count \(o(w)\).

The recurrence and costs in §5.4 give, from a triangular width-\(m\) cost \(a\sqrt m\), a single-input width-\(w\) cost bounded by

\[
C_3 (1+a)\sqrt w + o(\sqrt w\,G_0),                    \tag{2.2}
\]

using the exact outer correction and two half-width transforms supplied with copies by the other half. Here the constant \(C_3\) depends on the fixed number of reductions, with the reduction count/tower height bounded independently of \(\rho\). To see that the correction still fits the induction, its direct smaller Walsh costs are at widths \(v=\Theta(w/g)<w\); (5.7),(5.10) and the \(\operatorname{polylog}(w)\) factor times \(\sqrt{v/w}\) give the stated \(o\) term. All Walsh calls made to implement the sparse inside-interval calculation and the direct smaller exact transforms have smaller bit-width than the original target. Characteristic restrictions for such smaller calls follow from the root inequality.

Choose \(\rho\) first, small enough that \(C_3 C_2\rho\log(2/\rho)\le1/8\), then \(G_0\) large enough to absorb the constant \(C_3(1+C_2/\rho)\). For sufficiently large \(w\) the correction term is at most \(G_0\sqrt w/4\), uniformly in the field. Therefore (2.1) and (2.2) close the normalized-size induction with room to spare. Increase the fixed base-case threshold/constant to handle bounded sizes. Choose a fixed characteristic exponent large enough to cover the polynomial upper-level grid bounds, and then increase the base-case threshold for all the iterated-log comparisons. This proves a field-uniform \(O(2^w\sqrt w)\) linear-circuit bound in characteristic zero or \(p>(1+w)^C\).

The same circuit works coordinatewise over a commutative \(K\)-algebra because its scalar coefficients are in \(K\). We do not require the characteristic of a polynomial ring, quotient or extension to be artificially changed.

## 3. Weighted ordinary-gate bound for small power-of-two cycles

We need a slight, important strengthening of the accounting in Alman's Proposition 7.2.

Fix an absolute penalty exponent \(a_0>0\). There are fixed integers \(j,C\) such that for sufficiently large width \(w\), for a product of power-of-two cyclic axes of total width \(w\) and maximum order \(M\le\log^{\circ j} w\), the construction has cost \(O(2^w\sqrt w)\) even if:

* a Walsh call on \(v\) bits is charged \(2^v\sqrt v\), and
* every ordinary scalar gate in the other layers is charged \(M^{a_0}\).

This statement is about the construction, not merely the existence of an unspecified little-o bound.

Work in a commutative \(K\)-algebra containing appropriate primitive roots of these orders, with invertible root differences and orders, such as the finite etale cyclotomic algebra used later. The Fourier-basis identities use these invertible transforms. Every weighted sparse operation is still valid over this algebra: arbitrary scalar weights enter the W matrix of (C.1); all interpolation, triangular copy bases and generic sparse-system constants come from \(K\). The proof's other scalar divisions are the small integer constants already justified in §2. The same characteristic exponent bound, enlarged if needed, covers the construction.

At the **bottom**, §7.3 uses Lemma 7.3 with \(b=2\lceil w^{1/3}\rceil\), obtaining cost \(O(\sqrt w)\) and overhead \(O(b+M^2)\) per entry. The overhead is from the exact \(O(b^{3/4})\) overhead of that lemma, the padding and the unpaired axes; the source bounds it by \(O(b+M^2)\). The bound \(M\le\log w\) there gives \(M^{a_0}(b+M^2)=o(\sqrt w)\), so the initial triangular computation still has acceptable weighted cost. Its batch is elementary in that bottom width.

For a reduction with \(g\) rows and width parameter \(v=\Theta(w/g)\), choose the parameters in §5.4 so the strengthened (5.10) holds with exponent larger than \(a_0\) plus the fixed exponent of all the \(q^{O(1)}\) overheads in Lemma 7.4. We have \(M\le q\) throughout, as in §7.2's iterated-log argument. Therefore all extra exact sparse calls and ordinary operations, even charged \(M^{a_0}\), cost \(o(\sqrt v)\) per entry for one sharing sum. If child transforms have the claimed weighted cost, the sum of the square roots of their widths in Lemma 7.4 is \(O(\sqrt v)\); the children therefore cost \(O(\sqrt v)\) under the same charge. The restricted-volume calculation (5.2) and Lemma 5.2 give \(O(\sqrt g\,\sqrt v)=O(\sqrt w)\) at the parent, including the added scalar penalty (the scalar overhead is absorbed into the sum/addition charge). Batches and heights are unaffected.

At the outer correction, the exact radix-two direct method in §7.3 costs at most \(O(\sqrt v\log M)\) for Walsh calls and \(O(\log M)\) other operations per entry. For the weighted cost the latter becomes \(O(M^{a_0}\log M)\), a power of \(\log w\). Together with (5.7), polylogarithmic triangular lengths, and the outer reduction \(v=w^{1-\Omega(1)}\), this is still \(o(\sqrt w)\). As in the source, the other half of the data supplies the exact short batch. Increase \(j\), the parameter constants and the threshold if necessary. The argument proves the claimed weighted bound. Its bottom characteristic restrictions can be guaranteed by the same iterated-log analysis as §2; upper-level sparse exact calls only need the polynomially bounded grids.

This argument avoids replacing the unquantified overhead \(o(\sqrt w)\) by an unsupported power saving in \(w\). Only a fixed power of the **tiny cyclic order M** is being absorbed, at the precise points where the source has the needed slack.

## 4. Small root coordinates and large scalar coordinates must be kept separate

Let \(T=\lceil\log(2n)\rceil\), and let the shift-smooth-prime packing of OpenAI §7.2 choose distinct primes \(p_i\le B=C_4 T\) whose product exceeds \(n^2\), with

\[
\log\operatorname{lcm}_i (p_i-1)=O(B^{4/5}\log B).
\]

All \(p_i\) and \(p_i-1\) are invertible in our characteristic range. We deliberately use the source's **characteristic-zero binomial coordinate method also in large positive characteristic**, because we do not want a root of unity of every prime order \(p_i\) in the initial coefficient algebra.

To make the general DFT reduction available, apply Alman's Lemma 7.1 to tensor products of sides \(p_i-1\le B\), choosing the constant number of rounds sufficient for the weighted small-cycle theorem of §3. The needed intermediate orders divide a common auxiliary modulus whose logarithm is \(O(\log B)\), apart from the original orders \(p_i-1\). In fact §7.2 of Alman takes auxiliary binomial coefficients whose maximal prime powers are at most \(2\log r\) for an original side \(r\le B\); all such binomial lengths divide \(\operatorname{lcm}(1,\ldots,\lceil 2\log B\rceil)\). Further intermediate factors have even smaller orders. Include a factor two in the modulus to accommodate the chirp formula using doubled orders (or use integer-binomial chirp identity avoiding that factor). These extra orders still satisfy

\[
L_0=\operatorname{lcm}\big(2(p_i-1)\hbox{ for all }i,\;2\operatorname{lcm}(1,\ldots,\lceil 4\log B\rceil),\;2\big),
\qquad
\log L_0=O(T^{4/5}\log T).
\]

All prime factors of \(L_0\) are \(\le O(B)\), so the characteristic does not divide it. Its roots and primitive-power differences are units in the finite etale algebra \(E_0=K[Z]/(\Phi_{L_0}(Z))\).

Do not use this large scalar algebra for every ordinary internal gate of the tiny cyclic transforms. Choose a separate power-of-two order \(M\), sufficiently small (a fixed iterated-log function of \(T\)), containing the roots of all final power-of-two cycles in every transform group. This is possible by taking the constant in Lemma 7.1 large. In particular for every group of width \(w\ge T^{1/3}\) its cycles have orders at most \(\log^{\circ j} w\) for the \(j\) of §3, just as in the proof of Theorem 1.1 in Alman. We can choose all roots in this final replacement as powers of a primitive \(M\)-th root; earlier changes of bases only determine the scalar coefficients in outer layers, and do not restrict the auxiliary primitive-root choice.

Use the product coordinate algebra

\[
E=E_0[Y]/(\Phi_M(Y)),\qquad e_0=\phi(L_0),\quad e_1=\phi(M),\quad e=e_0 e_1.
\]

It is finite free on the two-generator power basis and finite etale over \(K\). This is valid even when either polynomial splits or the small factor overlaps with the large one: we do not identify the roots or assume a field extension of exactly a certain Galois degree. This deliberate tensor-product construction lets us isolate small scalar operations in the \(Y\)-coordinate without doing a potentially expensive large-field basis change. We have \(\log e=O(T^{4/5}\log T)\).

Consider an array of \(V\) fat scalars in \(J_h=E[z]/z^h\), and a tensor Fourier transform with axis sides \(p_i-1\) for some selection of the primes. Write \(\mu_K(s)=1+\max_{j\le s} M_K(j)/j\).

* Apply Lemma 7.1 of Alman in its constant number of rounds on \(O(V)\) registers. Each ordinary permutation/diagonal-scaling layer outside the final tiny cyclic transforms costs \(O(ehV(1+\mu_K(C_5eh)))\) base operations. This uses the usual separated monic coordinates for multiplication by a prescribed scalar, not unit-cost large-extension multiplication. There are only a constant number of these layers. Diagonal normalizations and circulant constants use the earlier roots in \(E_0\) or the chosen new roots in the small factor; the algebraic proof of the reduction is valid since all relevant orders and differences are units. The extra registers are padded with zero data when applying the restored-workspace map; extra entries are kept separate.
* In each final transform group of width \(w\ge T^{1/3}\), apply the weighted bound of §3. Walsh circuits use only \(K\)-coefficients and thus act on all \(e h\) coordinates independently. Every ordinary gate of the final core now has coefficient in \(K[Y]/\Phi_M\) (plus the \(K\)-scalars of the uniform-characteristic transfer). It acts independently on all \(Z,z\) coordinates. Even elementary power-basis multiplication by such a fixed scalar costs \(O(e_1^2)\) base operations per \(Y\)-vector, i.e. \(O(M)\) per base coordinate. Charge this penalty in §3. Hence the true base-field cost of the core is \(O(eh V\sqrt T)\), **not** \(O(eh V\sqrt T\,\mu_K(eh))\). For the smaller groups \(w<T^{1/3}\), direct application axis by axis costs at most \(O(eh V T^{1/3}M^{O(1)})=o(ehV\sqrt T)\).
* Summing over the constant number of rounds and disjoint groups gives the following actual base-operation/circuit-size bound for a fat-scalar tensor transform and its inverse:

\[
O\bigl(ehV\,(\sqrt T+\mu_K(C_5 eh))\bigr).              \tag{4.1}
\]

The same bound applies to fixed-coordinate partial transforms in disjoint binomial blocks. Equation (4.1) is the new accounting step that eliminates the \((1+\log B)\) multiplier of the old bound (7.4). If one kept that factor on the direct half-log term, the present induction would fail.

The operations legitimately referred to here as \(K\)-circuits with \(R\)-valued arrays are expanded in an actual free-power-coordinate algebra. The identities of §§2–3 extend to this etale algebra: scalar inversions for the generic sparse interpolation/triangular batch are performed in \(K\), and all other inversions are of prescribed root normalizations and geometric differences which are units. No operation requires \(E_0\), \(K[Y]/\Phi_M\), or \(E\) to be a field.

## 5. Transfer into the ordinary polynomial multiplication recurrence

The remaining operations of OpenAI §§7.1–7.5 can be kept unchanged, except for the tensor-transform bound and the two-generator packing.

Choose the address length \(N\) as the product of the longest prefix of the selected primes with \(eN\le n/B\). Then \(n/B^2<eN\le n/B\). Choose the jet length \(r\) with \(16n\le erN\le17n\). Thus \(r=\Theta(B)\) to \(O(B^2)\), and \(\log(er)=O(T^{4/5}\log T)\). The factor sixteen rather than eight accommodates four axes: the two cyclotomic power-coordinate lengths \(e_0,e_1\), the jet length \(r\), and address length \(N\). Use the four lower-half radices \(\lceil e_0/2\rceil,\lceil e_1/2\rceil,\lceil r/2\rceil,\lceil N/2\rceil\). Their product is at least \(n\). Products of occupied monomials do not wrap or reduce on any axis, and collecting coefficients by the ordinary integer radix weights returns ordinary convolution. This is the previous packing proof with one extra central variable.

Multiplication in an arbitrary fat scalar uses Kronecker packing of length \(O(eh)\) with independent strides for the two product power-degrees and the jet degree, then monic reduction row by row in the \(Z\) and \(Y\) variables, keeping the required jets. The total operand lengths of row reductions are \(O(eh)\). The reciprocal reduction identity of Lemma 7.2 uses monicity; it remains valid over these coefficient algebras. Hence the fat-scalar cost and Taylor shifts by \(\pm1\) have the same \(O(eh\mu_K(C_5 eh))\) bound. Taylor factorial denominators are invertible because \(h\le 3r=O(B^2)\) and the characteristic exceeds a sufficiently large fixed power of \(T\).

For each prime \(p_i\), apply the scalar/binomial cyclic decomposition of OpenAI Lemma 7.3. It holds in the etale ring \(E\) (apply componentwise to fields, all gamma and kappa constants are units): \(\Phi_{p_i}\) has simple roots since \(p_i\) is invertible, and all \(m_i=p_i-1\) geometric roots are supplied. The binomial coordinate changes consist of \(m_i\)-length Fourier transforms, permutations/unit scalings, and one fixed two-coordinate invertible map with entries \(1,1,1,-1/m_i\). Unlike the original logarithmic-depth implementation, take the tensor of these Fourier factors on their actual active coordinates (distribute over scalar/active choices); their total volume is \(N\) and (4.1) applies. The two-coordinate map admits a bounded unit shear/diagonal word since its determinant \(-p_i/m_i\) is a unit; its nontrivial shear coefficients can be fixed units \(1,-1\).

For explicitness a tensor of unit binary shears can be implemented using the exact Walsh theorem directly, without introducing a new extension. Let \(H=\begin{pmatrix}1&1\\1&-1\end{pmatrix}\), \(A=H\operatorname{diag}(3,1)H^{-1}\), \(B'=H\operatorname{diag}(4,2)H^{-1}\). Then

\[
 A\operatorname{diag}(2,-3)B'=
 \begin{pmatrix}9&-5\\0&-16\end{pmatrix}.
\]

Two invertible diagonal scalings and a diagonal conjugation turn this into the unit upper shear. All constants are units in the characteristic range (characteristic greater than five). The transpose gives the lower shear, and sign conjugation gives negative unit shear. Tensoring the constant words over active pairs yields constant many Walsh layers and diagonal/permutation layers; inactive singletons are treated as direct sums. The small diagonal mixture for the scalar/binomial coordinate transformation thus fits the same bound (4.1), in both directions. This use is independent of the cost of a general arbitrary-coefficient two-variable basis change.

After the coordinate conversions, multiply each binomial block via the one-parameter deformation of Lemma 7.4. The lengths of the lifted jets satisfy \(H=2r+d\le3r\). The normalization roots of constant term one exist by coefficient recursion since \(m_i\) is a unit; the lifted product degree bound is \(2r-2+d<H\). There are a constant number of jet scalings and shifts per coefficient, three forward/inverse tensor transforms using (4.1), and pointwise jet products. Summed across binomial blocks, the total address volume is \(N\). Gathering actual ordinary-product coefficients is linear.

It follows that, with no characteristic-dependent premise at smaller sizes other than the weaker inherited one,

\[
\frac{M_K(n)}{n}
   \le C_6\sqrt{1+T}
       +C_6\mu_K(C_7er),
\qquad
\log(C_7er)=O(T^{4/5}\log T).                            \tag{5.1}
\]

For a sufficiently large fixed constant \(C'\), induct on \(n\) with \(M_K(n)/n\le C'\sqrt{1+T}\) for all fields satisfying the characteristic bound. The recursive term, under this hypothesis, is \(O((1+C')T^{2/5}\sqrt{\log T})=o((1+C')\sqrt T)\) uniformly in the field. It is absorbed with room; bounded sizes use the direct convolution circuit. This proves §1. The construction uses only prescribed scalar divisions, so is division-free in its input variables. The same central-coordinate products, if needed, also apply to associative \(K\)-algebras with a supplied central coefficient field, preserving input coefficient order.

## 6. Precise small-characteristic and word-model implications

### 6.1. What genuinely breaks in fixed characteristic

In characteristic \(p\), take \(p\) commuting square-zero rises \(A_i\) on \(p\) different Boolean bits. Their sum \(U\) satisfies \(U^p=\sum A_i^p=0\) by Frobenius. From all-zero input to all-one output every power \(U^j\), \(j<p\), has zero coefficient, yet \(\prod_i(I+A_i)\) has coefficient one. So no polynomial in the ordinary sum \(U\), over any field extension of this characteristic, can replace the exponential product of Section 5.1. A genuinely new method for divided powers or the product-from-sum architecture is needed. This is not an unconditional lower bound on small-characteristic Fourier or convolution.

A tempting \(t\)-commuting deformation weights an insertion on bit \(i\) by \(t^{\#\{\text{earlier set bits}\}}\), and normalized powers of the sum give an ordered \(t\)-zeta transform. But the three-pass complement identity does not simply survive this change. On two or more bits, let \(L(S,T)=t^{\#\{(i,j):i\in S\setminus T,\ j\in T,\ j<i\}}\) if \(T\subseteq S\), zero otherwise, and \(F\) be the complement permutation. For two bits the forbidden entry of \(L^{-1}FL\) at binary row 2, column 1 is \(1-t\), nonzero generically. The original right side in that proof is subset-deletion-triangular. Generic \(t\) alone therefore does not fix the finite-characteristic denominator obstruction; extra repair would be required.

### 6.2. Nonuniform word-RAM for explicit coefficient residues

There is a real but model-sensitive consequence for small characteristic, without transplanting that step. Suppose coefficients are integers modulo a supplied modulus \(c\le n^D\), where \(D\) is fixed. On \(\Theta_D(\log n)\)-bit words the true integer convolutions of representatives in \([0,c)\) are nonnegative and \(<n c^2\). Select a constant \(k_D\) of distinct auxiliary primes of order \(n^{3/4}\) whose product exceeds \(n^{1+2D}\); take primes from disjoint Bertrand intervals via a sieve, for fixed \(k_D\). All those prime fields satisfy §1 for large \(n\). Compute each reduced convolution with the strict circuit, reconstruct each integer coefficient by a fixed-size CRT in \(O(1)\) words and reduce modulo \(c\). Thus **with the arithmetic circuits supplied as nonuniform straight-line word programs**, one obtains size/time \(O_D(n\sqrt{\log n})\), including the sieve and CRT, for any such explicit integer modulus, in particular every prime field or prime-power residue ring of word-size modulus. This is not a uniform preprocessing theorem merely from a circuit-size bound; [the uniform-execution addendum](UNIFORM-EXECUTION.md#5-consequence-for-explicit-word-size-residue-rings-not-arbitrary-small-characteristic-algebras) supplies that additional step.

Similarly, for an explicitly represented finite field of *fixed extension degree*, pack the fixed number of coefficient coordinates by Kronecker and use bounded-length monic row reduction. The same nonuniform word bound follows. For extension degree \(k\) growing with \(n\), the plain lift costs \(O(nk\sqrt{\log(nk)})\) and cannot be advertised as a one-word-per-field-element strict half-log algorithm.

The result does not specialize to an arbitrary small-positive-characteristic algebra with unencoded input elements, because an integer lift/CRT is then unavailable.

## 7. Uniformity boundary of the circuit argument (superseded by the addendum)

**Update.** The [uniform-execution addendum](UNIFORM-EXECUTION.md) addresses the construction and scheduling requirements listed here. The qualifications about unencoded small-characteristic rings and arbitrary-field composition remain.

The theorem in §1 is an arithmetic-circuit theorem with a uniform asymptotic size constant. The fixed interval-width induction of §2.2 and the bottom exhaustive interpolation choices remove the dependence on an unknown optimum in the source proof. Nonetheless a uniform word-RAM algorithm must additionally generate the actual data-dependent address schedules and prepared scalar weights in time \(O(n\sqrt{\log n})\), not just exhibit a gate list.

At the bottom iterated-log width, the source's elementary constructive combinatorial searches, including marker families and interpolation systems, may be brute-forced within \(2^{o(w)}\) preprocessing at root Walsh bit-width \(w\), by taking more constant shrinkage levels. On upper polynomial-shrinkage levels many choices operate on \(o(w)\) control bits. The explicit sparse maps there are sums of weighted translations in the data and partial permutations in the control coordinates (Appendix E.3), suggesting small control-label tables and prefix enumeration without a per-gate \(O(w)\) address factor. However a complete accounting for every restored-scratch register, exact sparse batch and recursively composed weighted permutation in Sections 5–7 is still to be supplied before asserting a uniform finite-word algorithm or linear live-memory bound. Do not confuse the existing verified exact complex **program-existence** endpoint with a compiler bound for these characteristic-transferred circuits. The arithmetic-circuit theorem above needs no such additional uniformity.

Previously proved dense-finite-field root-product/interpolation and fixed-characteristic FPS theorems use actual uniform arithmetic kernels, not merely advice circuits. Their current uniform statements remain unchanged; the above result does suggest precise routes to strict exponents for sufficiently large prime fields and for fixed-size residue rings once the uniformity gap is closed. General modular composition and arbitrary small-characteristic division-free convolution circuits are not solved here. No automatic claim is made that the entire \(7/6+\varepsilon\) FPS exponent becomes strict merely by changing a subroutine.
