# Planar exact dynamic Hausdorff distance: an OMv lower bound

## Result and scope

Under the ordinary Boolean online matrix-vector multiplication (OMv) conjecture, an exact data structure for directed or symmetric Hausdorff distance in the plane, with a fixed red point set and a dynamic blue point set under insertions and deletions, cannot have both amortized update and query time \(O(N^{1/2-\epsilon})\), for any constant \(\epsilon>0\), with near-linear preprocessing. Here \(N\) bounds the total number of sites. The same reduction applies to queries of the form “is the directed/symmetric Hausdorff distance at most the supplied radius?”, where this radius may vary per query. The coordinates and squared query thresholds are polynomially bounded integers. This does not establish the analogous lower bound for an all-covered bit with one globally fixed radius.

The numeric result also rules out a simultaneous worst-case \(O(N^{1/2-\epsilon})\) update/query bound in the incremental model by ordinary word-RAM write-logging rollback. It applies to semi-online updates (the lifetimes in each vector block are predetermined at insertion). The standard randomized OMv conjecture yields the analogous lower bound against bounded-error structures on fixed oblivious operation sequences, with logarithmic probability amplification. No amortized-incremental claim is made.

## 1. Matrix point geometry

Let \(A\in\{0,1\}^{m\times m}\) be the Boolean OMv matrix, with \(m\ge1\). Write \(R=100m^3\), \(d=1/(100Rm)\) and \(h=(m+1)d\). These choices are rational and independent of \(A\). For every entry \(A_{rj}=1\), place a fixed red point
\[
 P_{rj}=(j,R-j^2/(2R)+rd).
\]
Omit zero entries. If there are no one-entries at all, the OMv instance is trivial.

The basic column center and a permanently present, slightly raised column anchor are
\[
 C_t=(2t,2R-t^2/R),\qquad C'_t=C_t+(0,h).
\]
Every \(C'_t\) belongs to the blue set throughout.

For any shift \(a\), where either \(a=0\) or \(a=h\), exact square expansion gives
\[
 \|P_{rj}-(C_t+(0,a))\|^2
 =R^2+2(j-t)^2+2R(a-rd)
  +\bigl(j^2/(2R)-t^2/R+rd-a\bigr)^2.
\]
At \(t=j\), the squared remainder is
\[
 E=\bigl(-j^2/(2R)+rd-a\bigr)^2.
\]
For \(a\in\{0,h\}\), \(|rd-a|\le md\), so \(E\le(m^2/(2R)+md)^2 < (m^2/R)^2=1/(10^4m^2)<Rd=1/(100m)\). It follows that:

* \(\|P_{rj}-C_j\|^2<R^2\), since \(r\ge1\);
* for \(t\ne j\), either center \(C_t,C'_t\) has squared distance at least \(R^2+2-2Rmd=R^2+1.98\);
* \(\|P_{rj}-C'_j\|^2\) lies in the row band
\[
 [R^2+2R(h-rd),\,R^2+2R(h-rd)+Rd).
\]

The anchor bands decrease strictly with the row index; consecutive bands are separated by more than \(Rd\). Notice that these anchors deliberately remain beyond the base radius \(R\), yet give every column the same row-dependent upper distance.

## 2. Isolate one row by changing only one point and the query threshold

Upon receiving an online Boolean vector \(v\), insert \(C_j\) iff \(v_j=0\), retaining every anchor \(C'_j\). For each row \(i=1,\ldots,m\), temporarily insert the single blue prefix-mask point
\[
 B_i=(0,\,2id-h)
\]
and set the squared query threshold
\[
 Q_i=R^2+2R(h-(i+1/2)d).
\]
All \(Q_i\) lie strictly between \(R^2\) and \(R^2+0.02\).

For the prefix-mask center and an arbitrary row \(r\), exact square expansion gives
\[
 \|P_{rj}-B_i\|^2
 =R^2+2R(h+(r-2i)d)
  +\bigl(-j^2/(2R)+h+(r-2i)d\bigr)^2 .
\]
The absolute magnitude of \(h+(r-2i)d\) is at most \((2m-1)d\le2md\). Thus the squared remainder is less than \((m^2/R)^2<Rd\) by our choice of \(R,d\).

Consequently every earlier row \(r<i\) has
\[
 \|P_{rj}-B_i\|^2 < R^2+2R(h-(i+1)d)+Rd=Q_i.
\]
On row \(r=i\), instead,
\[
 \|P_{ij}-B_i\|^2 \ge R^2+2R(h-id)=Q_i+Rd>Q_i.
\]
All later rows \(r>i\) have
\[
 \|P_{rj}-C'_j\|^2<R^2+2R(h-(i+1)d)+Rd=Q_i.
\]
If \(v_j=0\), the basic point \(C_j\) is present and covers \(P_{ij}\) strictly below \(Q_i\); if \(v_j=1\), it is absent. In the latter case \(C'_j\) and \(B_i\) are both farther than the threshold, and all other column centers/anchors are farther by the cross-column bound above.

Therefore the exact directed Hausdorff value \(H_i=\max_{p\in P}\min_{b\in B}\|p-b\|\) obeys
\[
 H_i^2>Q_i
 \quad\Longleftrightarrow\quad
 \exists j\ \ (A_{ij}=1\ \land\ v_j=1).
\]
There are no threshold equalities in any of the decisive comparisons. One Hausdorff query determines one row of the Boolean product, and no query uses data from future vectors.

We emphasize the distinction from the fixed-radius coverage count proof: the raised anchors constrain later rows only **relative to the row-dependent query threshold**. This does not reduce the problem to all-covered at one fixed radius.

## 3. Symmetric Hausdorff

Introduce two additional permanent locations \(a_-=(0,-R/2)\) and \(a_+=(0,5R/2)\), each present in both colors. All dynamic prefix-mask points have distance \(<R\) to red \(a_-\); all basic and raised column centers have distance \(<R\) to red \(a_+\). For the latter, the squared distance is at most \(4m^2+(R/2+m^2/R)^2<R^2\). Permanent added blue points have an identical red anchor. Thus the directed blue-to-red Hausdorff term never reaches \(R\). Conversely each new red anchor has zero distance to its identical blue point, whereas every matrix point has distance \(>1.4R\) to each new blue anchor. They do not change any threshold comparison in Section 2. Since \(Q_i>R^2\), the same equivalence holds for the symmetric Hausdorff distance.

## 4. Complexity and exact integer model

Preprocess at most \(m^2+2\) red points and \(m+2\) permanent blue anchors. For each of the \(m\) online vectors, replace the active column centers by the zero entries of the vector, using \(O(m)\) updates, then for every row insert the one prefix center, query the exact Hausdorff value or its threshold bit, and delete that center. There are \(O(m)\) updates and queries per vector, so \(O(m^2)\) of each over all online vectors. \(N=O(m^2)\) and near-linear preprocessing gives \(m^{2+o(1)}\) time. If both costs were \(O(N^{1/2-\epsilon})\), the resulting total online time would be \(O(m^{3-2\epsilon})\), contradicting OMv.

Multiply all site coordinates by
\[
 D=200Rm=2/d.
\]
Since \(Dd=2\), \(D/(2R)=100m\), and \(D\) is even, every coordinate becomes integral, including the two symmetric anchors. Magnitudes are \(O(RD)=O(m^7)\). Moreover
\[
 D^2 Q_i=D^2 R^2 + R D^2d(2m+1-2i)
\]
is an integer because \(Dd=2\). It is \(O(m^{14})\) and representable in a fixed constant number of \(\Theta(\log N)\)-bit RAM words. All squared comparisons are exact integer comparisons. One may translate all sites by a common integer vector to make coordinates nonnegative. The squared distance returned by an exact solver is itself an integer in this scaled instance. For an exact distance oracle one need only compare it with the supplied algebraic threshold \(\sqrt{D^2Q_i}\).

For semi-online operations, each vector block can instead start by inserting all required basic centers with lifetimes ending after the last row, and each prefix center has lifetime exactly until its immediate query. Delete all basic centers at the end of that block. Lifetimes are known on insertion. For an incremental worst-case structure, retain prior prefix points: the mask ordinates strictly increase with row \(i\), all masks below every matrix point; therefore newer masks are never farther than older masks on those points. Additional symmetric anchors remain covered. Insert each block's basic centers and the prefix centers cumulatively; the query equivalence remains true. After producing the vector answer restore preprocessing by logging and reversing every word write, including allocator state; this is the ordinary worst-case rollback trick. Randomized structures can be amplified independently across copies, and a union bound over all answers on a fixed input applies even when restoration correlates different block executions. No amortized-incremental bound follows.

## 5. Literature comparison and limits

* Chan, *Semi-Online Maintenance of Geometric Optima and Measures*, SIAM J. Comput., DOI 10.1137/S0097539702404389, treats exact Hausdorff with sublinear semi-online bounds, not this lower reduction.
* Chan, *Dynamic Geometric Data Structures via Shallow Cuttings*, SoCG 2019, arXiv:1903.08387, https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.SoCG.2019.24, gives a fully dynamic exact \(O^*(N^{8/9})\) amortized update bound in the planar case.
* Chan and Skrepetos, *Dynamic Data Structures for Approximate Hausdorff Distance in the Word RAM*, Computational Geometry 60 (2017), gives polylogarithmic fixed-relative-factor approximation. Our reduction uses a vanishing relative separation, not a constant-factor approximation gap, and does not conflict with that result.
* Dallant and Iacono, *Conditional Lower Bounds for Dynamic Geometric Measure Problems*, ESA 2022, DOI 10.4230/LIPIcs.ESA.2022.39, are the precedent for OMv-based geometric marking and rollback. Their planar variable-radius/variable-size coverage reductions do not themselves furnish this equal-site exact Hausdorff construction.
* The fixed-radius planar count lower bound and square-root count upper bound are separate statements. The upper structure does not maintain the exact variable-radius Hausdorff value. Neither proof resolves planar fixed-radius all-covered decision.

A focused literature search found the exact upper and approximate variants above; it did not identify this explicit planar exact dynamic Hausdorff OMv reduction. This is not an absolute priority claim.
