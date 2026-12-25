# Exact finite scalar alphabet DTW recovery with sigma−1 fixed adjacent-midpoint auxiliaries
2026-12-26 Beijing. Final stronger general theorem, clean common proof. Supersedes earlier separate ternary upper and sigma-base step-probe upper for ordinary p=1.

## Theorem
Let S={a_1<...<a_sigma} subset R be a known finite scalar alphabet, sigma>=2. For every n>=1, deterministic nonadaptive exact recovery of any unknown nonempty word s in S^m, 1<=m<=n, from ordinary DTW uses at most
    sigma + (sigma−1)(5n−2)
queries, all length<=n, using only sigma−1 auxiliary real values
    mu_j=(a_j+a_{j+1})/2, j=1,...,sigma−1.
The decoder runs in O(sigma n) exact arithmetic and comparison operations. Query design fixed before any responses. For ternary, exactly 2 auxiliary midpoints and <=10n−1 queries; combined with separate lower, minimal auxiliary count for n>=6. For binary this is a less sharp constant than Hu et al. (one midpoint, <=3n), but extends to arbitrary finite S. No minimal sigma−1 claim for sigma>3 (only lower ≥2 known).

Attribution: Hu et al., *Near-Optimal Non-Adaptive Recovery for Edit Distance and Dynamic Time Warping*, arXiv:2612.19393v1, Definition2.1/2.5, Lemmas4.4–4.6, Proposition4.7 and Appendix G. Their binary one-midpoint alternating probe–guard charging/skeleton is crucial. We extend through adjacent projections, use only one-sided estimates except at the adjacent cut incident to the actual next symbol, and derive nearest-candidate decoder. The older Hu et al. ITCS23 binary step-probe and CRT are separate methods; neither is used in this particular theorem.

## 1. Adjacent binary projections and baseline
For each adjacent pair (u,v)=(a_j,a_{j+1}), gap g=v-u>0, mu=(u+v)/2, define pi_j(x)=u when x<=u, v when x>=v. Every alphabet symbol is in one of these two classes, since no S symbol strictly between the adjacent pair.
For x in S, define excess E_j(x)=distance(x,[u,v])>=0.
For every query symbol q in {u,mu,v},
    |q-x|=|q-pi_j(x)|+E_j(x).
For any warping path, its cost equals projected binary path cost plus sum of E_j(x) over all input-column visits. Each input column visited at least once. Thus with baseline B_j=sum_{r=1}^m E_j(s_r),
    R_j(q) = 2*(DTW(q,s)-B_j)/g
is at least the scaled projected binary DTW (equal bit cost0, mismatch2, midpoint1). Equality is achieved if a projected optimal path visits each extraneous input symbol (x not u or v) exactly once. Safe input columns x=u or v have E=0 and may repeat freely.

All baselines and m determined by singleton queries F(x)=DTW((x),s) at each x in S:
    m=(F(a_1)+F(a_sigma))/(a_sigma-a_1),
    B_j=(F(u)+F(v)-m*g)/2.
The latter identity follows termwise |u-x|+|v-x|=g+2E_j(x). No need to know actual individual symbol counts.

## 2. Query family, fixed independent of m
Include:
(1) sigma singleton queries above.
(2) For each adjacent pair, both marker endpoints A=u,v, first-symbol marker T_A=A mu^{n−1} of length n (2 per cut).
(3) For each adjacent pair, each position r=1..n, exact-length marker V_r=mu^{r−1} u mu^{n−r} (n per cut).
(4) For each adjacent pair and both marker endpoints A, both total lengths N in {n,n−1} (omit zero if n=1), all i=1,...,floor(N/2), C=N−2i, two alternating probe–guard families:
    P^A_{i,N}=(A mu)^i mu^C,
    P^mu_{i,N}=(mu A)^i mu^C.
Total count per cut <=2+n+4(floor(n/2)+floor((n−1)/2))=5n−2. Every length<=n. A single midpoint per adjacent pair, fixed solely by alphabet, independent of n.

Decoder first determines m and baselines. If m=n use (3) only. Otherwise use (2) for first symbol, (4) for subsequent positions. Degenerate n=1 works in m=n branch.

## 3. Known-length branch m=n, no alternating probes
For fixed j,r, projected V_r has n−1 midpoint rows, one marker row u at position r. Every midpoint row costs at least1, so projected oracle >=n−1. If pi_j(s_r)=u, diagonal path achieves n−1, each extraneous column visited exactly once, hence R_j(V_r)=n−1.
Conversely equality R_j=n−1 requires projected path equality: every midpoint row visits exactly one column, marker row visits only projected u columns. Let marker interval [l,r'] in input cols. Before it, r−1 rows each have one cell, first query row begins col1; transition to marker row advances <=1, so l<=r. After it, n−r rows each one cell and last ends col n; transitions advance <=1 each, so r'>=r. Thus marker interval contains true position r, forcing pi_j(s_r)=u. This includes endpoint marker rows.

Therefore for each position test R_j(V_r)=n−1 iff s_r<=a_j. The sigma−1 binary threshold outcomes identify rank. Actual input need not equal u for first direction: diagonal still pays projected exact match and extraneous baseline once.

## 4. First symbol when m<n
For each adjacent pair and marker endpoint A, T_A has n−1 midpoint rows. Projected answer at least n−1. If pi_j(s_1) differs from A, forced first mismatch cost2 in addition, so R_j(T_A)>n−1. Thus equality indicates first symbol lies in A's projected halfspace (<=u if A=u, >=v if A=v).

Moreover if s_1 equals ACTUAL endpoint A, this equality always holds. Explicit path: marker row visits only input col1 (safe, exact). There are k=n−1>=m guard rows; use k-(m−1)>=1 initial guard rows repeating that same safe input col A via vertical steps, then traverse remaining m−1 input columns one per row diagonally. Scaled cost k, no extraneous repeated. Original normalized equality.

Intersect halfspaces indicated by all equalities; true first symbol x=a_p satisfies all. If p>1, marker A=x as upper endpoint of preceding cut gives equality, hence lower bound rank>=p. If p<sigma, marker A=x as lower endpoint of following cut gives equality, upper bound rank<=p. Alphabet extremes supply missing bounds. Thus intersection exactly true x. No run calibration needed.

## 5. Binary charging bounds for all prefix cuts
Fix adjacent cut and projected marker endpoint A; let D denote opposite binary endpoint (not numeric distance). For nonempty projected prefix w define N_DD(w)=#adjacent DD pairs. Define eta_A(w)=0 if first symbol A; 2 if starts D with first run length1; 1 if starts D with initial run length>=2. Lambda=N_DD+eta. For prefix extensions, N_DD and Lambda both nondecreasing and increase by at most1 per appended char (eta can drop only from2 to1 when initial singleton D-run grows to length2, simultaneous N_DD increment1). Eta fixed once first two projected symbols known.

For U_A=(A mu)^i, Hu's binary charging bound
    scaledDTW(U_A,w)>=i+Lambda_A(w)
holds for ANY nonempty prefix w, including absence of A: their proof reserves one base unit per midpoint row, charges each DD advance to one extra midpoint cell unit or one of two mismatch units on an incident A-vs-D cell, and forced first mismatch yields eta. Each charged midpoint arrival distinct; each mismatch cell at most two incident edges. No occurrence of A is needed for lower bound.
For U_mu=(mu A)^i, SAME charging proof without initial correction gives
    scaledDTW(U_mu,w)>=i+N_DD(w).
Indeed every DD edge input-advancing step is horizontal in midpoint/marker row or diagonal across these alternating row types; charges identical, midpoint base i, mismatches2, no forced-start extra claimed. Any terminal mismatch only strengthens lower bound.

For either U of length2i and guard mu^C with total N>=m, consider cut h=m−C positive. Hu neutral-tail lemma gives full projected cost
    C+ min_{1<=r<=m} (scaledDTW(U,pi(s[1..r]))+(h−r)_+)
when C>=1; for C=0, h=m direct. Proof: split actual path at first guard entry (diagonal or vertical, vertical cannot decrease suffix length requirement) and use midpoint constant cost1 per cell; diagonal or shared last-cell construction upper. As chosen statistic Lambda or N_DD nondecreasing and increment<=1, every candidate r>=h has statistic>=statistic(h), and r<h has statistic+(h-r)>=statistic(h). Hence, with w_h=pi(s[1..h]),
    R_j(P^A)-C-i >= Lambda_A(w_h),
    R_j(P^mu)-C-i >= N_DD(w_h).
These upper estimates need no equality in general, nor knowledge of projection counts. They hold for all prefixes regardless of whether marker A present.

## 6. Equality at special incident cut
### A-start family
If actual last symbol s_h=A (equals the actual probe endpoint, hence safe), h<=2i because N>=m. Projected prefix contains A and ends A. Use Hu Lemmas4.4–4.5 attaining run skeleton:
If starts A, successive A and D runs assigned odd A and even midpoint rows, each distinct input col visited once. If starts D singleton, merge it with following A-run in row1; if starts D length>=2, put first D in row1, remainder row2, then alternating runs. Skeleton length kappa<=h, ends odd because prefix ends A. Cost accounts for DD edges and start correction exactly, plus base units for used midpoint rows. Extend vertically at terminal actual A through all unused rows to total2i; every remaining midpoint row costs base1, every remaining A row zero, all repeated input columns equal safe A. Thus binary cost i+Lambda attained without repeated extraneous columns. Suffix guard length C=m−h matches remaining input one-to-one via diagonal entry; if C=0 no guard. Therefore normalized original answer satisfies EXACT
    R_j(P^A)-C-i = Lambda_A(w_h)
whenever actual s_h=A.
No need actual endpoint elsewhere, no need projection calibration, no restriction on extraneous values earlier.

### mu-start family for h=2 special
Suppose h=2 and projected first symbol D, actual second symbol s_2=A. Then w_h=D A; assign first input col to first midpoint row and second col to next A row diagonally; fill all remaining (mu,A) pairs vertically at safe terminal actual A. Projected prefix score i, no repeated extraneous. Match suffix guard one-to-one. Thus
    R_j(P^mu)-C-i=0=N_DD(w_2)
in this special case. This avoids first-run correction ambiguity at h=2. No other equality for mu-start needed.

## 7. Sequential decoding by nearest feasible symbol
For m<n and desired prefix length h=2,...,m, choose N from n,n−1 making t=h+N-m even, so 2<=t<=N, i=t/2, C=m-h. Both N>=m. Thus every h accessible with these fixed families. At h=2 use mu-start probes; at h>=3 A-start probes.

Suppose actual prefix through h−1 recovered; z=s_{h−1} known. For each candidate symbol y in S, project hypothetical prefix+ y at every adjacent cut and both marker endpoints. Call candidate FEASIBLE if for every such probe its predicted statistic (N_DD at h=2, Lambda_A at h>=3) <= observed upper estimate R_j(P)−C−i. True next x always feasible by §5.

Claim choose feasible y with rank nearest z (unique nearest), gives true x.
- If x=z, true feasible at rank distance0, unique.
- If x<z, select adjacent cut IMMEDIATELY ABOVE x: u=x,v=next alphabet symbol; marker A=x lower side, D upper side. Previous z projects D. For h>=3, actual prefix ends actual A=x, so incident-cut exact equality by §6. Any y>x projects D, adding one DD edge (z,y) versus zero for actual x. Initial correction eta same because first two projected symbols already known (h>=3). Thus hypothetical Lambda exceeds observed exact bound by1, infeasible. At h=2 actual projected pair D A, mu-start equality exact0, every y>x gives D D statistic1, infeasible. Hence all feasible symbols y<=x. Since x feasible and x<z, nearest feasible rank to z is x, uniquely.
- If x>z, analogous adjacent cut immediately BELOW x, marker A=x upper side, D lower side. Every y<x eliminated, so feasible y>=x, nearest z is true x.
This proves sequential reconstruction of all symbols.

Complexity O(sigma n), not naive O(sigma^2 n). Maintain N_DD cumulative for both opposing sides at each cut, eta determined by recovered first two projected symbols once h>=3. At a step, a cut imposes no constraint except if previous z projects D and the candidate D-side would increment N_DD by1 beyond observed estimate. True feasibility implies current baseline count <= observed; if that increment would exceed, forbid the whole D halfspace. At h=2 use baseline N_DD length1=0, no eta. Thus intersect O(sigma) rank halfspace restrictions, yielding interval [L,U] containing true x. Choose clamp(rank(z),[L,U]). Update pair counts for new symbol at all cuts. O(sigma) per step. First-symbol intersection similarly O(sigma); known-length branch O(sigma n). Exact comparison permitted by oracle model. No numerical tolerance needed; rational S can use exact rational arithmetic.

## 8. Scope and checks
This theorem extends all fixed finite scalar S, obtains sigma−1 fixed midpoint auxiliaries, improves previous 2sigma step-probe palette, and for ternary matches lower ≥2 rigorously proved in TERNARY-DTW-ONE-AUXILIARY-IMPOSSIBILITY-20261226.md. That lower gives ≥2 for all sigma>=3, not sigma−1 for sigma>3. Binary prior has one midpoint and <=3n queries, so do not claim improved constant there. For general p>1, projection excess identity does not hold after powers; use separate two-outside-point n+2 theorem for finite alphabet.

Exact ordinary DTW DP exhaustive validation of this FINAL general nearest-feasible decoder: nonuniform alphabets S={0,2,5}, all words length<=n for n=2..9; S={0,1,4,7} n=2..7; S={0,2,3,9,11} n=2..6. Totals 97,780 word/n cases, 2,210,224 actual probe computations (excluding singleton calibration). Zero failures. Check covered first-symbol intersections, known-length markers, projected upper-estimate feasibility, and final recovered words. Proof independent of experiment.

