# Fully dynamic shortest unique substring containing a query interval

## Main result

For a text T of length n<=N over a polynomial-size integer alphabet, support arbitrary single-character insertion, deletion and substitution. Given a nonempty interval [L,R) of the current text, return an interval [s,e) containing it whose substring occurs exactly once in T and has minimum length. Over the deterministic fully dynamic PILLAR and global suffix-rank/occurrence primitives of the existing string toolkit, updates cost N^{o(1)} (in fact polylogarithmic in the established implementation), near-linear space, and every query costs Õ(sqrt(n)+1) deterministically. More precisely a fixed candidate length ell can be tested in Õ(min(ell,n/ell)+1) time. An actual unique start is returned. One may report all optimal starts with additional output-sensitive polylogarithmic time. Here and below Õ hides the polylogarithmic dynamic primitives. The query result is globally unique in the current text, not merely inside a query range.

This is a dynamic data-structure result, not the optimal static SUS problem: static point and interval SUS already have O(n) preprocessing and O(1) plus output query (e.g. https://www.cs.sfu.ca/~jpei/publications/ShortestUniqueQueries_SPIRE14.pdf and https://arxiv.org/abs/1905.12854). I found no fully dynamic counterpart with a polylogarithmic update and this query bound in targeted searches. This is a novelty check, not a proof of absence from all literature.

Prerequisites: a fully dynamic text (and reverse or LCS primitive), interval substring handles, LCE, LCS, and internal pattern matching (IPM) returning occurrences of P in a fragment of length strictly less than 2|P| as an arithmetic progression. For short candidate lengths also use the exact occurrence count of an internal substring by its suffix-array rank interval, using current suffix rank/select and LCE in polylogarithmic time. These are available from the project's existing deterministic dynamic string structure; we do not claim a new implementation of this backend. The standalone large-length decision only requires PILLAR. All auxiliary work below uses O(n) words or less, reused after each query.

## 1. Decision length and common core

Use 0-based half-open positions. A candidate ell in [R-L,n] has valid starts in
 S=[max(0,R-ell), min(L,n-ell)]
(interpreted as an integer interval). The total number of starts is <=ell. Uniqueness of a substring is checked via exact global occurrence count. Thus direct scanning solves the test in Õ(ell).

For the long-length algorithm split S into at most two consecutive groups, each of at most ceil(ell/2) starts. A group's smallest and largest starts are b,a; all candidate windows of length ell share the core
 P=T[a:b+ell], m=|P|=ell-(a-b)>=ceil(ell/2).
Let D=a-b=ell-m. A candidate window starts at a-x, with x in [0,D]; it extends the core x letters to the left and D-x letters to the right. All these windows fit T.

For every occurrence q of the core, other than q=a, compute
 L(q)=LCS(T[0:a],T[0:q]), R(q)=LCE(T[a+m:n],T[q+m:n]).
Exactly the candidates x in [D-R(q),L(q)] intersect [0,D] have another occurrence with core at q. These extensions include boundary truncation automatically. The candidate is unique if and only if x is not covered by the union of these intervals. Every non-self occurrence of a candidate substring determines one such core q, and conversely, so this criterion is exact.

## 2. Enumerating core occurrences in compressed clusters

Partition possible core starts [0,n-m] into consecutive disjoint intervals of at most floor(m/2)+1 starts (clamped for m=1). For a start interval [u,v], invoke IPM on T[u:v+m], length m+(v-u)<2m except m=1 where the length is 1<2. It returns all core occurrences in this interval as one AP; hence there are O(n/m+1)=O(n/ell+1) APs.

Any returned AP with at least two occurrences has common difference exactly the shortest period d of P. Indeed the gap e between adjacent occurrences is <=floor(m/2) and a period of P. The shortest period d<=e divides e by Fine–Wilf, since d+e-gcd(d,e)<=m. The two overlapping copies at distance e together form one d-periodic fragment because their phases agree; therefore every intervening shift by d is an occurrence, and adjacency forces e=d. This also proves that the full union of all copies in that AP is in one common maximal d-periodic fragment. The same d applies to every nonsingleton AP on this core. Standard IPM arithmetic progression property is Fact 2.3 of https://epubs.siam.org/doi/full/10.1137/23M1567618. If no nonsingleton AP appears, set d=1 solely as a numerical coordinate convention.

Singleton AP: compute the actual L,R and add one interval; omit q=a.

## 3. Constant-size representation for a nonsingleton AP

Let q=q0+i*d, i=0,...,h. Its maximal d-periodic fragment in the text is [lambda,rho) containing all the copies of P. The query core's maximal d-periodic fragment is [lambda0,rho0). These boundaries need not be in the little IPM window; find them from the whole text in constant PILLAR queries, e.g. for copy start c,
 left=c-LCS(T[0:c],T[0:c+d]),
 right=c+m+LCE(T[c+m-d:n],T[c+m:n]).
The shortest period d<=m/2 ensures the two compared shifted portions have the needed initial phase.

Write A=a-lambda0 and B=rho0-(a+m). Then generically
 L(q)=min(A,q-lambda), R(q)=min(B,rho-q-m).
Proof for L: both copies agree for the smaller of the two maximal periodic extension capacities because they have the same P and phase. If capacities differ, the next symbol on the smaller side is either beyond the text (then no extension), or violates d-periodicity, whereas the other side still has the expected symbol; hence equality cannot continue. In the equal-capacity case both may exit periodicity simultaneously and agree further. There is at most one q in the AP with q-lambda=A. The symmetric right argument has at most one q with rho-q-m=B. No special assumption that the maximal periodic fragments are distinct is needed.

Remove these at most two special occurrences and q=a; the remaining generic indices split into at most four contiguous sub-APs. For the special occurrences other than a, compute actual L,R and add singleton intervals. For a generic sub-AP use its first occurrence q1 and reindex i=0,...,H. The interval of repeated candidates from this occurrence is
 [u+i*d,v+i*d] intersect [c,e],
 where u=D-rho+q1+m, v=q1-lambda, c=max(0,D-B), e=min(D,A).
If u>v or c>e this contribution is empty. This is a direct substitution of the generic formulas, not an approximation.

## 4. Exact union of all repeated candidate starts

Write x=t*d+r, t integer and 0<=r<d. Every integer x has a unique such pair, including negative x (intermediate un-clipped endpoints may be negative). An integer interval [l,h] translates to at most three quotient-by-residue rectangles: its initial partial row, all full intervening rows and final partial row; same-row case is one rectangle.

If v-u>=d-1, the consecutive moving intervals [u+i*d,v+i*d] cover without integer gaps; their union is [u,v+H*d]. Clip and translate this to rectangles.

Otherwise their width is <d-1, and the initial interval [u,v] spans at most two quotient rows. For every such partial rectangle [t0,t0]×[r1,r2], translating by i*d over i=0,...,H produces one rectangle [t0,t0+H]×[r1,r2]. Intersect each rectangle with the at most three rectangles for [c,e]. The result is O(1) exact rectangles for the entire sub-AP. Singleton contributions are also O(1) rectangles. All rectangles across all clusters have the same d by Section 2, and all are clipped to the valid candidate domain [0,D]. There are O(n/ell+1) rectangles.

Find an uncovered integer point in the domain by standard rectangle union sweep in quotient t. Represent inclusive coordinate intervals as half-open integer endpoint intervals. Coordinate-compress all residue endpoints (also 0,d and domain endpoints), and maintain a range-add/min-count segment tree for the active rectangles. Because domain [0,D] is not always a rectangle, either intersect against its at most two quotient sections, or add coverage to the complement residue tail on its last quotient row. Insert/remove rectangle events at t boundaries; on each nonempty integer slab between events the active coverage is fixed. If minimum coverage in the valid domain is zero, descend to an uncovered residue interval and take its integral left endpoint, together with any integer t in the slab. This gives x and hence actual start a-x. If there is no such point, no candidate is unique. Sweep cost O(K log K), K=O(n/ell+1), including sorting. Domain complement handling must not admit x>D. For reporting all unique starts, enumerate uncovered residues and integer quotient values in uncovered slabs, output-sensitive with polylog overhead.

Thus each group and fixed-length decision costs Õ(n/ell+1). Both groups have the same order of complexity (their periods may differ, so sweep them separately).

## 5. Completing the optimization and complexity

Existence of an ell-long unique candidate is monotone in ell: extend any such interval by one character on either side inside T until length n, preserving containment and global uniqueness. The whole text is unique, so binary search ell in [R-L,n] is valid. At each step choose direct scanning if ell<=sqrt(n), otherwise compressed periodic sweep. Total Õ(sqrt(n)+1) query time, including all log n decisions. At the found optimum run the decision once more, returning any witness (or all witnesses with output-sensitive overhead). All structures except the current dynamic backend are temporary. Dynamic updates are exactly those of the preexisting PILLAR/SA structure: no SUS table and no suffix repeat lengths are explicitly maintained. In particular, assumptions about a bounded number of changed MUSs are unnecessary.

## 6. Differential verification

The companion Python test uses naive LCE/LCS and naive IPM enumeration to check the mathematical AP and rectangle transformations independently. It also checks the exact set of all unique starts against enumeration for every tested query length and interval. Exhaustive: 2,114 binary/ternary texts, 306,822 interval-length queries. Dynamic stress: 4,800 arbitrary edits, 48,000 interval-length queries. Both PASS. The script is an oracle-level correctness test, not a benchmark implementation of the polylog primitive backend or rectangle sweep. The completeness and computational complexity of the sweep follow above.
