# Rank-increasing search for additive dictionaries

## 1. Definitions and results

Given a finite set \(Y\) of positive integers and positive integers \(k,h\), a \([h]\)-sumset cover is a set \(X\) of at most \(k\) positive integers such that every \(y\in Y\) is a sum of between one and \(h\) members of \(X\), with repetition allowed. The input numbers are binary integers. In the modular variant, \(Y,X\subseteq\mathbb Z/M\mathbb Z\) and each representation is required only modulo the positive integer \(M\). Let \(I\) be the input.

**Theorem 1.** For \(h=2\), both problems can be solved deterministically, including finding a cover and all recipes, in
\[
2^{k\log_2 k+O(k)}\operatorname{poly}(|I|).
\]

For arbitrary fixed \(h\), the search tree has at most
\[
2^{(h-1)k\log_2 k+O_h(k)}
\]
nodes. Fixed-dimension integer feasibility gives total time \(2^{O_h(k\log k)}\operatorname{poly}(|I|)\). The same search construction generalizes to signed and bounded coefficients, as well as a finite set of additive errors.

The previous bound located for the positive-integer case \(h=2\) is \(2^{(3\log_2 k-1.4)k}\operatorname{poly}(k)\) of Bulteau, Fertin, Rizzi and Vialette [2], which explicitly treats the same definition (a target may itself be one of the seeds or be the sum of two, with repetition). An ESA 2025 paper [3] cites that bound in its introduction. This is a comparison to the located literature, not a claim to have exhaustively screened every later manuscript.

## 2. Ordinary linear systems

Write the unknown seeds as a vector of \(k\) integer variables \(x\). Duplicates are harmless, so a smaller true cover can be padded. For nonempty \(Y\), every used positive seed can be bounded by \(U=\max Y\) since all summands are positive; unused seeds can be set to 1. If \(Y\) is empty, return the empty cover.

Let
\[
\mathcal C=\{c\in\mathbb Z_{\ge0}^k:1\le\|c\|_1\le h\}.
\]
A representation of \(y\) is an equation \(c^T x=y\), with \(c\in\mathcal C\).

A search state contains a consistent rational system \(Ax=b\). A row \(c^T\in\operatorname{rowspan}_{\mathbb Q}(A)\) has a fixed value on the solution space of the equations: writing \(c^T=\lambda^T A\), this value is \(\lambda^T b\). It is independent of the chosen expression for \(c^T\), because the system is consistent. Gaussian elimination computes it in polynomial bit time.

Call a target *forced* if some \(c\in\mathcal C\) belongs to this row span and its fixed value equals the target. A forced target will be covered by every integer solution of every extension of the current equations. In particular it needs no additional guess.

At each state scan the targets and choose the first one that is not forced. If there is none, test integer feasibility of the equations together with \(1\le x_i\le U\). Return a feasible vector if one exists. Otherwise, if \(y\) is unresolved, branch on every \(c\in\mathcal C\) outside the current row span, adding \(c^T x=y\). Prune inconsistent systems.

**Claim 1 (completeness and depth).** The search finds a solution if and only if one exists. Every branch increases rank; hence there are at most \(k\) branching steps along any path.

Proof. Soundness follows from the final integer test and the forced representations. For completeness, fix any true cover vector \(x^*\). Inductively consider a state whose equations it satisfies. If \(y\) is unresolved, some row \(c^*\) represents \(y\) under \(x^*\). If that row belonged to the current row span, its fixed value would be \(c^{*T}x^*=y\), so \(y\) would be forced, a contradiction. Thus the branch on \(c^*\) exists and preserves the true solution. Every branch row chosen outside the span increases rank by one. The path must eventually reach the integer test, which accepts because \(x^*\) is a witness. ∎

The important point is that the algorithm does *not* separately guess which targets will be basis equations. The next target is chosen adaptively as the first unresolved one.

## 3. Quotienting out variable permutations

Variables that have occurred in some chosen equation are *active*. Keep the first \(d\) variables active, numbered by first appearance. The remaining variables are interchangeable, since every old equation is zero on them. When a branch row uses \(t\) new distinct variables, take those variables to be exactly \(d+1,\dots,d+t\).

**Claim 2.** The restricted canonical branching remains complete.

Proof. In the inductive completeness proof of Claim 1, freely permute the inactive variables of the true cover so that exactly the new variables appearing in its needed branch get the next \(t\) labels. This permutation does not change existing equations. Enumerating all multiplicities on these fixed new labels and the chosen old labels therefore includes a true branch. The argument repeats after new labels become active. A forced row lies in the span of old equations, so it has zero coefficients outside the active set. ∎

For fixed \(h\), if a branch introduces exactly \(t\) new variables, the number of candidate coefficient rows is at most \(C_h k^{h-t}\), for a constant \(C_h\) depending on \(h\): choose at most \(h-t\) old distinct variables, then their positive multiplicities and those of the \(t\) canonical new variables, with total at most \(h\).

Consider any path consisting of \(r\) rank-increasing steps, ending with \(d\) active variables. The sum of the new-variable counts along it is \(d\). All equations are supported on these \(d\) variables, so \(r\le d\le k\). For any fixed sequence of new-variable counts, the number of corresponding paths is at most
\[
C_h^r k^{hr-d}\le C_h^k k^{(h-1)k}.
\]
There are at most \((k+1)(h+1)^k\) such count sequences of length at most \(k\). This bounds the total number of states by \(2^{(h-1)k\log_2 k+O_h(k)}\).

For \(h=2\), the three branch counts are especially simple. An introduction of zero variables chooses a singleton or unordered pair (with repetition) among old variables, giving at most \(2k^2\) choices. An introduction of one variable chooses the new singleton, its double, or its sum with an old variable, giving at most \(k+2\le3k\) choices. An introduction of two variables has exactly one choice. The total state bound becomes \(2^{k\log_2 k+O(k)}\).

Each state's candidate scan and Gaussian elimination take polynomial bit time for fixed \(h\). Coefficients of intermediate exact rational eliminations have polynomial bit length by determinant bounds. Since a successful instance has at most \(|\mathcal C|\) distinct targets, oversized instances can also be rejected directly.

## 4. Positive integer feasibility for two summands

For \(h=2\), the final integer test takes polynomial time, without a general integer-programming oracle. Equations are of one of the forms \(x_i=y\), \(2x_i=y\), or \(x_i+x_j=y\), \(i\ne j\). Make a graph of ordinary two-variable equations, with target values as edge labels.

In each connected component choose a root whose value is a parameter \(t\). Traversing a spanning tree expresses each vertex as \(x_v=\sigma_v t+\beta_v\), where \(\sigma_v\in\{-1,+1\}\) and \(\beta_v\) is an integer. Each singleton, doubled singleton, or nontree edge yields an equation \(\gamma t=z\) for integers \(\gamma,z\), where \(|\gamma|\le2\). If \(\gamma=0\), check \(z=0\). Otherwise it fixes \(t=z/\gamma\); all these values must agree and be integers. The bounds \(1\le x_v\le U\) give a collection of closed integer intervals for \(t\). Intersect them. A fixed \(t\) must belong to the intersection; otherwise choose any integer in the nonempty intersection. Isolated variables are included as one-vertex components.

The construction and all integer arithmetic are polynomial in the input bit length. This proves Theorem 1 for positive integers. For fixed \(h>2\), the leaf feasibility test is an integer linear program in \(k\) variables with bounds \(1\le x_i\le U\). The classical Kannan fixed-dimension bound \(k^{O(k)}\operatorname{poly}(|I|)\) (with polynomial bit complexity via Frank–Tardos) suffices [4], giving the stated total time.

## 5. Arbitrary moduli and bounded errors

For modulus \(M\), choose all unknown representatives in \([0,M-1]\). A sum of at most \(h\) seeds representing the target \(y\in[0,M-1]\) satisfies an ordinary integer equation
\[
c^T x=y+qM,\qquad q\in\{0,\dots,h-1\}.
\]
Maintain ordinary rational row span as before. A target is forced if some row in the span has a fixed integer value congruent to the target modulo \(M\). For the next unresolved target, branch on rows outside the span and the possible carry \(q\). The completeness proof is unchanged, since a genuine solution with a representing row in the span would already have been forced. Rank still grows by exactly one per step. The extra \(h^k\) factor is absorbed by \(2^{O_h(k)}\). For \(h=2\) the graph feasibility proof uses bounds \(0\le x_i\le M-1\). This proves the modular part without assuming prime modulus, modular rank, or field inverses.

If \(y=c^T x+e\) with \(e\) chosen separately from a given finite integer set \(E\), deem a target forced when its fixed value differs from \(y\) by an allowed error. Branch on the error along with the row. At most \(|E|^k\) extra branches accumulate. In the modular case carry choices must also accommodate the allowed error range; if \(|e|\le B\), there are \(O(h+B/M+1)\) possible carries per row. The positive-integer model can bound every used seed by \(\max Y+B\) for nonnegative \(c\). Signed coefficients require supplied finite seed bounds (or ordinary fixed-dimension feasibility with a suitable bound), and the count of row patterns generalizes to any permutation-invariant candidate alphabet with at most \(h\) nonzero entries.

## 6. Application to multi-target addition sequences

Let \(L=\lceil\log_2 \max Y\rceil\), \(p=|Y\setminus\{1\}|\), and \(s\) the optimum ordinary multi-target addition count. Then \(s\ge\max(p,L)\). Suppose a completely unknown cover exists with \(k=O(L/\log(2+L))\) and fixed \(h\). The exact search above takes \(2^{O(L)}\operatorname{poly}(|I|)\), polynomial in the explicit unary input length. It recovers seeds without knowing a single assignment. Prebuild the seeds from 1 using a common doubling table and grouped digits [5], at cost \(O(L+kL/\log(2+L))\), then use at most \(h-1\) additions for each target. The resulting positive chain has length
\[
O(L+kL/\log(2+L)+hp).
\]
If \(k=o(p)\) (with fixed \(h\)) this is \(o(L/\log L)\) times optimum as \(L\to\infty\).

For residue targets modulo \(2^L\), a positive construction must avoid subtracting a wrap. Put \(b=\lceil\sqrt L\rceil\). Prebuild the least residue of each recovered seed modulo \(2^a\) for all \(a\) that are multiples of \(b\) up to \(L\). Going to the next precision appends a shifted block of at most \(b\) bits; grouped digits cost \(O(1+b/\log(2+b))\) per block, hence \(O(L/\log(2+L))\) in total per seed.

For a target \(y>0\) of bit length \(\ell\), choose the largest nonnegative multiple \(a\) of \(b\) at most \(\ell-1-\lceil\log_2(h+1)\rceil\), or \(a=0\) if the latter is negative. Sum the prebuilt residues of the at most \(h\) participating seeds with their multiplicities, calling the result \(Z\). If \(a=0\), this is zero (omit it); otherwise \(0\le Z<h2^a\le2^{\ell-1}\le y\). Also \(Z\equiv y\pmod{2^a}\). Append the nonnegative correction \(y-Z\) using at most \(b+O(\log(h+1))\) highest bits and the same grouped-digit procedure. All additions in this compiler are positive; modular arithmetic only selects the recipes. For an arbitrary modulus, use the same idea with known carry equation, prebuild residues of \(-M\) too, and include the bounded number of copies corresponding to the carry. Use the total number of residue summands (at most \(2h+O(1)\), for small errors) in the guard rather than \(h\). For finite small errors similarly construct the least residue of the error using its low bits and one interval of high ones if negative, counting this cost as well as the extra summand.

This is a structural approximation result, not a solution to unrestricted multi-target addition sequences. In particular it does not handle a hidden dictionary of size \(L^c\) for large fixed \(c\) and a comparably large collection of sparse sums; the search is exponential in \(k\log k\). No whole-problem approximation lower bound or upper bound beyond the stated regime is claimed.

## 7. References

[1] I. Fagnot, G. Fertin, S. Vialette. *On Finding Small 2-Generating Sets*. COCOON 2009, 378–387. https://doi.org/10.1007/978-3-642-02882-3_38.

[2] L. Bulteau, G. Fertin, R. Rizzi, S. Vialette. *Some Algorithmic Results for [2]-Sumset Covers*. Information Processing Letters 115(1), 1–5, 2015. https://doi.org/10.1016/j.ipl.2014.07.008. The publisher's abstract provides the previous exact time bound and the precise positive-integer model; author archive HAL record hal-01044891 was located but its full manuscript could not be retrieved in the focused check.

[3] X. Chen, S. Nadimpalli, T. Randolph, R. A. Servedio, O. Zamir. *Testing Sumsets Is Hard*. ESA 2025. https://doi.org/10.4230/LIPIcs.ESA.2025.14. Section 1 cites the earlier exact bound.

[4] Original fixed-dimensional IP algorithms of Lenstra (1983), Kannan (1987), and coefficient-size improvements of Frank–Tardos. A discussion of the \(k^{O(k)}\) bound appears in *From Approximate to Exact Integer Programming*, Mathematical Programming, 2024, https://doi.org/10.1007/s10107-024-02084-1.

[5] A. C.-C. Yao. *On the Evaluation of Powers*. SIAM Journal on Computing, 1976. https://doi.org/10.1137/0205008.
