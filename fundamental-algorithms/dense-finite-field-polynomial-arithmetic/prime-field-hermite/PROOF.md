# Strict half-logarithmic root products and full-field Hermite interpolation over prime fields

Research note, 31 December 2026. This is separate from the strict convolution transfer and from low-affine-rank weights. The new part is the full-field equal-multiplicity jet transform and its use for reconstructing root products whose degree exceeds the field size, without a remaining loglog factor from separate bit layers. The model is explicit finite **prime-field** elements, not arbitrary field extensions.

## 1. Theorems and dependencies

Let \(q\) be any prime and let \(\mathbb F_q\) elements be packed as integers \(0,\ldots,q-1\). In a word RAM with sufficiently large constant times \(\log(n+q+2)\)-bit words, for an arbitrary multiset of \(n\) roots in this field one can compute the \(n+1\) monomial coefficients of their product deterministically in

\[
O\!\left((n+q)\sqrt{1+\log(n+q)}\right)
\]

time, including preparation. In particular if \(q\le n\) or \(q=O(n)\) this is \(O(n\sqrt{\log(n+2)})\); if \(q\gg n\) the explicit \(q\) cost may be worse than the classical tree. Arbitrary \(n\le q\) distinct-point interpolation has time \(O(q\sqrt{\log(q+2)})\), and ordinary multipoint evaluation of \(n\) coefficients at \(m\) listed points takes \(O(n+m+q\sqrt{\log(q+2)})\). Here and below the constant absorbs bounded sizes.

There is also an independent **complete prime-field Hermite transform**: for \(1\le h\le q\), put \(D=qh\). Given a polynomial of degree \(<D\), compute the jet of length \(h\)

\[
J_a(z)=f(a+z)\pmod{z^h}
\qquad(a\in\mathbb F_q).
\]

The inverse, from all \(q\) specified length-\(h\) jets, recovers the unique polynomial of degree \(<D\). Both take deterministic \(O(D\sqrt{\log(D+2)})\) word operations. For \(h\le q\) and a polynomial specified by arbitrary multiplicities \(0\le m_a\le h\) of total \(n\), the variable-length Hermite interpolation problem (jet prescribed at \(a\) only to order \(m_a-1\)) takes the same \(O(qh\sqrt{\log(qh+2)})\) time. This latter bound is useful for reasonably balanced multiplicities; it does not promise output-length complexity if one \(m_a\) dominates.

Space is conservatively \(O((n+q)\sqrt{\log(n+q+2)})\) words for root products and \(O(D\sqrt{\log(D+2)})\) for Hermite interpolation, using the previously established strict convolution compiler with conservative space. The additional arrays/jet tables themselves have linear size.

Dependencies: [Alman 2026](https://hexagonmath.org/pdf/2612.12732v1) and the [strict-half-log **uniform large-characteristic / word-size-residue convolution** proof](../../fast-polynomial-and-set-series/strict-half-log/README.md), which gives \(O(s\sqrt{\log(s+2)})\) for length \(s\) ordinary polynomial convolution over every explicit modulus \(c\le s^C\) for fixed \(C\). Its underlying large-characteristic field algorithm also applies when the prime \(q>s\) and \(s\) is beyond a fixed threshold, since \(s>(1+\log s)^{C_0}\); smaller \(s\) use direct multiplication with an absolute constant. For \(s\ge q\) use the strict word-modulus algorithm directly. Thus **every** convolution in \(\mathbb F_q\) of length \(s\), including short \(s\ll q\), has this cost after the field tables used below are available. A length-s convolution modulo \(q-1\) will only be needed at s comparable to q, so also satisfies the supplied-modulus condition. All inverse constants in the auxiliary-prime strict compiler are prepared constants, not data-dependent inverse gates; ordinary extended Euclid cost during preparation is covered by the small base/auxiliary scalar setups.

The usual full-field multiplicative chirp algorithm, generator/exp/log construction, root-product exponent convolution, and complement interpolation are from the [accompanying dense finite-field proof](../README.md). We reuse them in the prime-field case, where the additive group is cyclic, rather than paying a group-rank transform. Generic Moenck–Borodin interpolation still costs \(O(M(n)\log n)\) for arbitrary point sets in arbitrary fields. Literature on fast Hermite algorithms includes [Coxon, Fast Hermite interpolation and evaluation over finite fields of characteristic two (2018)](https://arxiv.org/abs/1807.00645); its setting primarily concerns small-characteristic additive Fourier bases. Here the diagonal factorial transforms exploit a **prime field and \(h\le q\)**. The new long-root bound is not simply a new exponent substituted in the old bit-level proof.

## 2. Full-field operations and cyclic convolution in the prime field

From the previous dense-field proof construct all Exp/Log tables in \(O(q)\) deterministic word time. In the prime-field case field addition/multiplication are already modular word arithmetic; subgroup-coset enumeration and trial factorization of \(q-1\) construct an actual primitive generator, and table inverses take constant word operations. The same Exp table represents negative exponents modulo \(q-1\). For \(q=2\) its unique nonzero element is 1, and the modulus-one logarithm array is the zero array.

All length-\(q\) cyclic convolutions over the additive group \((\mathbb F_q,+)=C_q\) are ordinary polynomial convolution followed by wrapping degrees modulo \(q\). We can compute them both over \(\mathbb F_q\) and over the explicit residue ring \(\mathbb Z/(q-1)\) in \(O(q\sqrt{\log(q+2)})\) time. The latter is needed only modulo \(q-1\), not as an exact integer convolution or as a Fourier transform relying on unknown roots of unity in the composite ring.

Let \(g\) be the chosen generator. Nonzero-point DFT and its inverse use chirp convolution over \(\mathbb F_q\) and the integer identity \(ij=\binom{i+j}{2}-\binom i2-\binom j2\). Thus they take \(O(q\sqrt{\log q})\) time (with \(1+\log q\) understood for bounded q). For a polynomial \(f\) of degree \(<q\), merge the coefficients at degrees 0 and \(q-1\) for evaluation on nonzero points, and retain \(f(0)=f_0\). The inverse DFT restores their sum and the value at zero restores the two separately. This is the exact full-field value/coefficients transform, including \(q=2\). Ordinary evaluation of longer f first reduces exponents modulo \(X^q-X\), taking \(O(n+q)\) operations. Evaluation at an arbitrary list of m points is then just lookup.

## 3. Complete Hermite transform of length \(h\le q\)

Put \(L(X)=X^q-X\). For every degree-\(<D=qh\) polynomial there is a unique expansion

\[
f(X)=\sum_{t=0}^{h-1}F_t(X)L(X)^t,\qquad \deg F_t<q.       \tag{3.1}
\]

This is a standard monic radix basis: the basis polynomials \(X^jL^t\), \(0\le j<q,\ 0\le t<h\), are monic of distinct degrees \(qt+j=0,\ldots,D-1\). We show how to convert between it and monomial coordinates in \(O(D\sqrt{\log(h+2)})\) time; no subproduct tree is needed.

### 3a. Monomials to L-power coordinates

Write the coefficient at degree \(qu+j\) as \(a_{u,j}\), \(0\le u<h,\ 0\le j<q\). Expand

\[
X^{qu+j}=(L+X)^uX^j=\sum_{t=0}^u\binom ut L^tX^{j+u-t}.
\]

Group input indices by integer \(s=u+j\). For fixed \(s\), use the length-\(h\) sequence \(a_{u,s-u}\) with zero entries outside the valid index range. Apply the reversed triangular Pascal transform

\[
b_{s,t}=\sum_{u\ge t}a_{u,s-u}\binom ut,
\]

yielding the coefficient of \(L^tX^{s-t}\) before the low-degree carry. This transform is one length-\(O(h)\) convolution with \(1/i!\) after reversing and multiplying input entries by \(u!\), and dividing the outputs by \(t!\). Every factorial index is \(<h\le q\), hence invertible. There are \(q+h-1\le 2q\) diagonals, so time \(O(qh\sqrt{\log(h+2)})\). Building all padded diagonal rows requires only \(O(qh)\) memory/ordinary operations; no scan of q*h for each diagonal. More precisely for each s a row of h entries is initialized by h direct indexed reads (or zeros), of total at most 2qh.

If \(b_{s,t}\ne0\), exponent \(d=s-t\ge0\) because a contributing term has \(u\ge t\) and \(j\ge0\). We have \(d\le q+h-2\le2q-2\). If \(d\ge q\), use exactly one carry

\[
L^tX^d=L^{t+1}X^{d-q}+L^tX^{d-q+1}.
\]

Both new X-exponents are \(<q\). No illegal \(t+1=h\) term occurs: if \(t=h-1\), a contributing \(u\) must equal \(t\), so \(d=j<q\). Thus scattering the two terms into the L-power coordinates is correct in the actual polynomial ring, not only modulo \(L^h\), and costs O(D) ordinary operations.

### 3b. L-power coordinates to monomials

Conversely write the coefficient of \(L^tX^j\) as \(b_{t,j}\), and expand

\[
L^t X^j=(X^q-X)^t X^j=\sum_{u=0}^t\binom tu(-1)^{t-u}X^{qu+j+t-u}.
\]

Group by \(s=t+j\), and apply the reversed triangular Pascal transform with signs

\[
a_{s,u}=\sum_{t\ge u} b_{t,s-t}\binom tu(-1)^{t-u}
\]

to the length-h zero-padded sequence. Use the same factorial convolution with kernel \((-1)^i/i!\). Scatter each nonzero \(a_{s,u}\) to the **actual integer degree** \(qu+s-u\), adding when several pairs yield the same degree. There is no assumption that the low exponent fits below q in this expansion. Whenever a contributing t exists, the resulting degree is bounded by \(qt+j\le qh-1\), nonnegative, so scattering is safe. The cost is the same as in §3a. This is the direct inverse radix transform; it is not obtained by dense matrix inversion.

### 3c. From L-power coordinates to jet values

In the truncated ring \(\mathbb F_q[z]/z^h\), since \(h\le q\),

\[
L(a+z)=(a+z)^q-(a+z)=-z
\qquad(a\in\mathbb F_q).
\]

For (3.1), form the bivariate polynomial \(G(X,z)=\sum_{t<h}(-1)^t F_t(X)z^t\), of X-degree \(<q\) and z-degree \(<h\), and compute

\[
H(X,z)=G(X+z,z)\pmod{z^h}.
\]

Then \(H(a,z)\) is exactly the requested jet. The bivariate shift is efficient by grouping terms by **total degree** \(s=u+t\). For either sign \(\sigma=1,-1\), the substitution \(H(X+\sigma z,z)\), with source coefficients \(c_{u,t}\), has target coefficient at \(X^{s-r}z^r\)

\[
d_{s-r,r}=\sum_{t\le r}c_{s-t,t}\binom{s-t}{r-t}\sigma^{r-t}
=\frac{1}{(s-r)!}
   \sum_{t\le r} \bigl(c_{s-t,t}(s-t)!\bigr)\frac{\sigma^{r-t}}{(r-t)!}.       \tag{3.2}
\]

For a fixed s the valid source and target t,r form exactly the integer interval from \(\max(0,s-q+1)\) to \(\min(h-1,s)\). In particular source X-exponents \(s-t\), target X-exponents \(s-r\), and gaps \(r-t\) are within \(0,\ldots,q-1\). All factorial inverses in (3.2) exist even when h=q. Each interval is a short ordinary convolution after scaling; no division by q occurs. The total interval lengths are D. Thus both signs of this bivariate shift take \(O(D\sqrt{\log(h+2)})\) time. Finally use §2's ordinary full-field evaluation transform on each of the h z-coefficient polynomials of degree <q. The cost \(O(qh\sqrt{\log(q+2)})\) dominates the desired bound. Higher z-powers are simply omitted throughout; substitution preserves the X-degree bound.

### 3d. Inverse complete Hermite transform

Given the q jets, for each \(r=0,\ldots,h-1\) interpolate its z-coefficient across the complete field using §2. This returns the degree-\(<q\) polynomials forming \(H(X,z)\). Compute \(G(X,z)=H(X-z,z)\pmod{z^h}\) by the other sign in (3.2); recover \(F_t=(-1)^t G_t\), then convert back to monomial coefficients by §3b.

Existence and uniqueness also follow directly from ordinary CRT: \(\prod_{a\in\mathbb F_q}(X-a)^h=L(X)^h\) has degree D, the local relations are pairwise coprime, and the target local coordinates are \(f(a+z)\bmod z^h\). But the explicit algorithm above avoids constructing a CRT/subproduct tree. All array sizes are O(D), and each ordinary convolution has the strict prime-field time stated in §1. This proves the complete Hermite-transform bound for all \(1\le h\le q\), including \(h=q\).

### 3e. Arbitrary prescribed multiplicities bounded by h

For each field element let \(0\le m_a\le h\) be the number of specified jet coefficients there, \(n=\sum m_a\). The unique interpolant of degree <n is obtained as follows. Compute the monic complement product \(Q(X)=\prod_a(X-a)^{h-m_a}\), of degree \(D-n\), using the root-product theorem in §4 (which is independent of this variable-Hermite consequence). Obtain its q complete jets by the actual forward transform (if n=0 simply return the zero interpolant). For each a, multiply the supplied local polynomial of length m_a (padded with zeros) by the full jet of Q, reducing modulo \(z^h\). Since \(Q(a+z)\) is divisible by \(z^{h-m_a}\), omitted terms of the unknown interpolant of order \(\ge m_a\) vanish from the product's length-h jet. Therefore these data are exactly the complete jets of \(fQ\), of degree \(<D\). Invert the complete Hermite transform and divide by the monic Q via reversal/reciprocal doubling in \(O(M(D))\) operations. This is a correct variable-multiplicity interpolation algorithm; no assumed values at unprescribed derivatives affect it. Its cost O(D sqrt(log D)) is stated in terms of qh, not falsely in terms of n alone.

## 4. Root products from length-h jets, including high multiplicities

Suppose first \(1\le n\le q^2\), and choose \(h=\lceil n/q\rceil\), so \(1\le h\le q\) and \(qh\le n+q\). Let \(m_a\) be the actual input multiplicity of a, not reduced modulo anything for zero handling.

**Constant unit factor.** Let \(A(a)=m_a\bmod(q-1)\) and \(B(v)=\log_g v\) for \(v\ne0\), \(B(0)=0\). Compute their additive cyclic convolution mod \(q-1\). The exponent table gives

\[
W_a=\prod_{b\ne a}(a-b)^{m_b}\ne0.
\]

Zero difference is excluded from this constant factor. The construction uses one cyclic convolution over the explicit residue ring, §2, and O(n+q) counts/lookup operations.

**Higher unit coefficients.** In \(J_h=\mathbb F_q[z]/z^h\), logarithm/exp of principal units use the usual finite series because \(1,\ldots,h-1\) are units in \(\mathbb F_q\). Their identities follow, for example, from the formal identities over the ring of rationals with denominators dividing powers of \((h-1)!\), truncated at order h, then specialized into \(\mathbb F_q\). Thus they remain valid for arbitrary multiplicities (integers are reduced modulo q in the logarithm). In particular there is no hidden requirement \(n<q\) or \(m_a<q\). In the extreme case \(h=q\), we still never divide by q.

For j=1,...,h-1 put \(K_j(v)=v^{-j}\) for \(v\ne0\) and zero for v=0. Run the cyclic convolution \(C_j=(m\bmod q)*K_j\) in \(\mathbb F_q\). All kernels are generated incrementally by multiplying the nonzero coordinates by \(v^{-1}\); this costs O(qh) operations. The desired logarithmic unit series at a is

\[
E_a(z)=\sum_{j=1}^{h-1}\frac{(-1)^{j+1}}j C_j(a) z^j
      =\log\!\left(\prod_{b\ne a}(1+z/(a-b))^{m_b}\right)\pmod{z^h}.
\]

This identity excludes exactly the zero-difference factors and applies even when the multiplicity of some other root exceeds q, since \((1+z/v)^q=1\) in \(J_h\). The h−1 convolutions cost \(O(qh\sqrt{\log(q+2)})\). For each a compute \(\exp E_a(z)\) to order h using standard formal power-series Newton doubling (log via derivative, series inverse and integration); the final integration indices are ≤h−1. This is \(O(M(h))\) per point, with strict prime-field multiplications even for small h. Then the exact jet of the product is

\[
P(a+z)=
\begin{cases}
0,&m_a\ge h,\\
z^{m_a}W_a\exp E_a(z)\pmod{z^h},&m_a<h.
\end{cases}                                                    \tag{4.1}
\]

The first case handles high-multiplicity zeros directly using the original integer count; no reduction modulo q of this branch condition is permissible. The second case gives all required coefficients including a zero at a root, its leading nonzero local coefficient if within range, and ordinary nonroot values.

Invert the complete Hermite transform from §3. When n<qh the degree-<qh polynomial obtained is exactly P. When n=qh, the polynomial \(P-L^h\) has degree <qh because both are monic of degree qh, and all its jets agree with those of P since \(L^h\equiv0\bmod(X-a)^h\) for every a. Recover P by adding back \(L^h=(X^q-X)^h\). Compute this sparse polynomial by the binomial expansion with O(h) coefficients. For \(h<q\) all necessary factorials including h! are units; for the last boundary h=q use the exact Frobenius identity \(L^q=X^{q^2}-X^q\) separately. If all jets vanish (e.g. each of the q field elements appears h times) this still recovers P=L^h, not an erroneous zero answer. If \(n=0\), simply return the unit polynomial.

Thus the desired root polynomial for \(1\le n\le q^2\) takes \(O((n+q)\sqrt{\log(n+q+2)})\) time. The case h=1 specializes to the full-field value construction; no log/exp work is needed then. In particular this covers the slightly superdense regime \(n/q\) between a constant and loglog q without the previous bit-layer loglog overhead.

## 5. Large degree \(n>q^2\): rigorous strict charge for binary layers

Here the earlier binary multiplicity approach already has a strict half-logarithm bound, with no absorbed arbitrary epsilon needed. For each a write \(m_a=\sum_j2^j b_{a,j}\). Build the distinct-root sets \(S_j=\{a:b_{a,j}=1\}\) and products \(F_j=\prod_{a\in S_j}(X-a)\), degree \(n_j=|S_j|\le \min(q,n/2^j)\). Frequency counting and bit scans take O(n+q) work, since a positive multiplicity c has at most c bits. As usual multiply/square high-to-low, \(P\leftarrow P^2F_j\); the intermediate degree at level j is \(\sum_a\lfloor m_a/2^j\rfloor\le n/2^j\). Total strict convolution cost is \(O(n\sqrt{\log(n+2)})\), by the geometric degree sum.

Use the dense root-product solver of §4 with h=1 (cost \(O(q\sqrt L)\), \(L=1+\log q\)) when \(n_j\ge q/L\). Otherwise use the ordinary balanced product tree for that layer, costing \(O(n_j(1+\log n_j)^{3/2})\) under the strict multiplication theorem. Its total live coefficient scratch can be bounded by recursively discarding children; in any event our conservative memory bound suffices.

Put \(J=\lceil\log_2(nL/q)\rceil\). At any j≤J the chosen cost is at most \(O(q\sqrt L)\), including small sparse layers. For j>J, \(\sum n_j\le \sum_{j>J} n/2^j\le q/L\); all are sparse, so their total tree cost is \(O((q/L)L^{3/2})=O(q\sqrt L)\). Thus all layer formation costs sum to

\[
O\big(q\sqrt L(1+\log(n/q)+\log L)\big).
\]

For \(n>q^2\) this is \(O(n\sqrt{\log n})\) with an absolute constant, **without using any epsilon slack**: \(q\log(n/q)=O(n)\) and \(q(1+\log L)=O(q^2)\le O(n)\), while \(\sqrt L\le O(\sqrt{\log n})\). The same estimate works already when \(n/q\) dominates \(1+\log L\). This gives the missing long-multiset extension of the strict prime-field theorem. In combination with the Hermite solver it covers all n and q, including \(n\approx q\) and \(q\gg n\) with the latter's explicit q term.

Memory stores multiplicity lists, O(n) coefficient/output arrays and at most one current convolution/jet/precompute workspace, within O((n+q) sqrt(log(n+q))) word space. No hidden list of all pairwise root differences is ever materialized.

## 6. Scope

The Hermite log/exp calculation relies on the prime-field additive group being **cyclic** and on h≤q, so it is not automatically a theorem over extensions of fixed small characteristic. In a small-characteristic extension field, additive convolution of logarithmic-value coefficients lives in the characteristic of that same additive p-group, where ordinary Fourier splitting is invalid; and for h>p the principal-unit logarithm has noninvertible denominators. The dense general finite-field result remains at its previous stated epsilon-slack exponent unless these new ingredients are themselves extended. This note uses only explicitly encoded prime-field elements and auxiliary strict word-residue convolutions. Complete Hermite interpolation with h≤q, including h=q, and all high-multiplicity zero cases have been checked by the accompanying small exact implementation. That script uses naive cyclic/DFT and factorial-convolution kernels for algebraic identity verification; the strict asymptotic cost uses the prior strict convolution and compiler theorem, not an experimental runtime assertion.
