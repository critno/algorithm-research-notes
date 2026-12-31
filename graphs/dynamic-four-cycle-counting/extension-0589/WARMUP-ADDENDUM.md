# Further warmup improvement, and explicit-product limitation
2026-12-31. This note **does not** change the frozen-product rebuilding part of the dynamic C4 algorithm in [the earlier proof](../PROOF.md). That separate change is supplied by [COMBINED-0589.md](COMBINED-0589.md).

## Stronger fixed-outer algorithm using the October 2026 rectangular bound

For fixed outer matrices A,C with O(M) edges, the Section 8 signed B-update oracle works independently of the small-phase rebuild's lower threshold \(\alpha>3/5\). It needs \(T=M^\alpha\), \(H=M^{1-\alpha}\), \(\alpha>1/2\), a sealed B event chunk of size \(T\), and these arithmetic inequalities:

1. \(T H^{\omega-1+\epsilon}\le T^2\) (high/high product).
2. \(MM(M/\sqrt T,H,H)\le T^2\) (larger-low DD wedge).
3. Sparse groups use actual A/C input mass times \(t=T^2/M\), hence \(M t=T^2\), and high/medium updates use their at most \(O(T)\) endpoint IDs.

The new primary source is Przemysław Uznański, [*Rectangular matrix multiplication from polynomial products*, arXiv:2610.10494v2](https://arxiv.org/html/2610.10494v2), October 2026, Theorem 1.1 and Corollary 1.2. The introduction explicitly states the bounds transfer from \(\mathbb C\) to all characteristic-zero fields via field-extension invariance. The paper is a publicly available AI-generated/author-assumed-responsibility preprint; we use it as a stronger **named premise**, not as a theorem we have newly proved here. The simultaneous October 2026 square bound is \(9/4\). The later Alman–Nogler–Vassilevska Williams [arXiv:2612.46974](https://arxiv.org/abs/2612.46974), submitted December 29, also explicitly uses the same dual exponent \(\alpha_{\rm dual}\ge1/2\) from Uznański and Amanov–van den Berg–Zuiddam.

Corollary 1.2 gives \(\omega(1,k,1)\le 1+k+1/(4k)\) for \(k\ge1/2\).
Put \(a=1-\alpha/2,\ h=1-\alpha\), so \(M/\sqrt T=M^a\), \(H=M^h\). By cyclic permutation, the needed matrix product has shape exponent \(\omega(h,a,h)=h\omega(1,a/h,1)\). Since \(a/h>1\),
\[
\omega(h,a,h)\le a+h+\frac{h^2}{4a}.
\]
Consequently its cost is strictly below \(T^2\) by a polynomial factor (for sufficiently small fixed exponent slack) if
\[
2-\tfrac32\alpha +\frac{(1-\alpha)^2}{4-2\alpha}<2\alpha
\iff 8\alpha^2-20\alpha+9<0
\iff \alpha > (5-\sqrt7)/4=0.58856217223385\ldots
\]
for the relevant parameter range. For example at the conservative rational \(\alpha=589/1000\), the DD exponent is \(1.1763586109142452<1.178=2\alpha\). The HH exponent is \(\alpha+(9/4-1)h=1.10275<1.178\). All other Section 8 inequalities remain valid. Thus **the fixed-outer A0,C0 warmup alone has \(\widetilde O(M^{0.589})\) deterministic worst-case edit/query bounds**, with the same exact signed event and delayed-chunk implementation. One can approach 0.588562172... from above.

For integer counting, the characteristic-zero exponent applies over \(\mathbb Q\). For any fixed exponent slack choose a finite tensor-rank decomposition over \(\mathbb Q\), with fixed rational coefficients; choose a constant prime not dividing any denominators and reduce the identities modulo a sufficiently large power of that prime (polynomial in M). Recursion preserves exact polynomial identities in this ring. All chunk products/accumulated counts fit O(log M) bits, and the correct signed integer is uniquely recovered. This gives the needed deterministic word-RAM reduction; no expensive prime selection per chunk.

The 2025-only \(.603\) dynamic theorem remains valid independently of these recent claims. A complete dynamic theorem below \(3/5\) also needs faster frozen-product reconstruction or different mixed high/high update scheduling; [the combined proof](COMBINED-0589.md) supplies the former. This warmup note alone does not establish it.

## Restricted limitation of simple asymmetric input-sparse middle-degree splitting

The DD wedge problem has \(M^a\times M^h\) by \(M^h\times M^h\) inputs, with \(\operatorname{nnz}(A)\le M,\ \operatorname{nnz}(B)\le T=M^\alpha\). The asymmetric form of the standard heavy-inner-index sparse multiplication split gives
\[
\min_{0\le z\le h}\max\{\omega(a,z,h),\,1+\alpha-z\}.
\]
Indeed sort the inner indices by the product of their two input degrees. Keeping the first \(M^z\) for dense rectangular multiplication and enumerating the rest, their total work is \(O(M T/M^z)\) by Cauchy on square roots of the degree products. To guarantee this bound is \(O(T^2)\) one needs \(z\ge1-\alpha=h\), the full middle dimension. Thus this *particular general bound* cannot mechanically improve the rectangular DD inequality. This is not a lower bound on sparse matrix multiplication itself. More sophisticated degree-specific schemes may depart from this estimate.

## Explicit DD output limitation at exponent \(4/7\)

For \(\alpha\in(1/2,\,4/7)\), there are valid fixed low-outer matrices and a signed-event chunk for which **both** large-low DD wedge matrices have \(\Omega(M^{2-3\alpha/2})\) nonzero entries. Consequently any implementation that writes these wedges explicitly at each chunk cannot meet the \(T^2=M^{2\alpha}\) chunk-work target when \(\alpha<4/7\). This is a restricted output-size observation, not a lower bound on fixed-outer dynamic queries.

Construction for large M (round constants down as needed):
* Let \(R=\lfloor M/(16\lceil2\sqrt T\rceil)\rfloor\), \(d=\lceil2\sqrt T\rceil\), and \(X=Y=\lfloor H/16\rfloor\). Choose \(R\) A rows, degree \(d\), all containing distinguished \(x_0\in[X]\), and distribute their other neighbors cyclically over \([X]\) so the union uses all X columns. Choose \(R\) C columns symmetrically sharing \(y_0\), each degree d, covering all Y rows. Because \(\alpha<2/3\), \(d=o(H)\), so these are all low and larger than \(\sqrt T\). Each side uses at most \(M/16\) edges. The union conditions remove trivial unused columns from the construction.
* A B chunk contains the cyclic-shift bipartite graph on X,Y for \(t+2\) shifts, where \(t=\lfloor T/H\rfloor\), plus all edges \(x_0\to y\) and \(x\to y_0\). Sets use \(X=Y\), \(t=o(H)\) for \(\alpha<2/3\); deduplicate repetitions. Every connector has degree at least \(t+2\), so all chunk edges lie in the DD group. Total edges at most \(X(t+2)+X+Y \le T\) with slack for sufficiently large M. These are all actual positive insertions into initially empty B, legal signed events (if exactly T records needed, add irrelevant valid events in disjoint components).
* For every large-low A row and every dense y, the DD wedge entry is >=1 via \(x_0\); for every dense x and every large-low C column the analogous wedge is >=1 via \(y_0\). Thus there are \(R Y=\Omega(M^{1-\alpha/2}M^{1-\alpha})\) entries in each rectangular output.
* Comparing with \(T^2\) requires \(2-3\alpha/2\le2\alpha\), i.e. \(\alpha\ge4/7\).

A factorization may exploit the shared distinguished connector rather than materialize all entries (this example has gross rank-one structure for that contribution). It therefore gives no unconditional lower bound below \(4/7\) for the underlying problem, and does not rule out a different dynamic query design. It honestly identifies the first absolute obstacle within the existing explicit-output warmup architecture.

## Next real directions

(i) Improve the sparse rectangular product above beyond degree truncation by a genuinely different arithmetic algorithm, or (ii) maintain factorized wedge contributions and query them without scanning all older chunks. The newly published matrix multiplication data structure beyond dual exponent provides interesting tools but its query gains at inner dimension \(D\lesssim N^{0.5012}\) alone do not directly match the needed large-low shape \(H/(M/\sqrt T)\), pending chunk history, and per-update budget. No further claim follows from it here.
