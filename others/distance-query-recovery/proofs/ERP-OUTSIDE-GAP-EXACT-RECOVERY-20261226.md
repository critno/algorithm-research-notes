
# Nonadaptive binary-input ERP recovery for every gap outside [0,1]

Research result, 2026-12-26. This directly resolves the ERP question in Appendix G of Hu, Li, Woodruff, Zhang, Zhang, *Near-Optimal Non-Adaptive Recovery for Edit Distance and Dynamic Time Warping*, arXiv:2612.19393v1 (11 Dec 2026), under the same exact real-oracle model.

Primary source https://arxiv.org/html/2612.19393v1 :
- Definition 2.1, 2.2 (lines 318–326): unknown length m<=n, query alphabet may extend input alphabet, all oracle outputs exact.
- Appendix D introduction and Lemma D.1 (lines 1081–1098) explicitly use arbitrary finite real query sequences, ERP gap g known and costs |x-y| or |x-g|, matching-saving identity. Appendix D3 uses at most one auxiliary real value for g in (0,1).
- Appendix G (lines 1353–1356) explicitly asks whether O(n) queries suffice for ERP when g notin[0,1]. No imposed binary-only restriction for ERP (the separate short Levenshtein question explicitly says binary queries).

Our main scheme uses only two query symbols in [0,1], one binary and at most one auxiliary value fixed solely by g, not by n. Thus stronger than just arbitrary exact real queries, without any exponentially encoded query values. All n+1 queries length exactly n, compared with length2n for the paper's g inside construction. The binary-only variant is covered below for gaps far away.

## Key matching reformulation

For finite real sequences q,s, put tau_g(x)=sum_i |x_i-g|. For any monotone one-to-one partial matching M, matching q_j to s_i saves
  sigma_g(q_j,s_i)=|q_j-g|+|s_i-g|-|q_j-s_i|
against paying both gap penalties. ERP is tau_g(q)+tau_g(s) minus MAXIMUM total savings (paper's Lemma D.1). This follows simply by summing paired substitution costs and unpaired gap costs.

Assume first g<0, set a=-g>0. For all query values v∈[0,1] and input x∈{0,1},
  sigma_g(v,0)=2a, sigma_g(v,1)=2a+2v.
Indeed both input and query lie to the right of g, so saving is twice the minimum of their distances to g. Thus EVERY matched input contributes common base saving 2a; a matched 1 additionally saves 2v.

## Theorem 1: n+1 queries, length n, one fixed auxiliary symbol, O(n) recovery

Let n>=1, unknown s binary of length m<=n, k=#1(s). Fix epsilon=min(a/2,1/2)>0 (any 0<epsilon<=min(a,1) works for correctness of maximum value). Queries
  q_t = epsilon^t 0^(n-t), t=0,1,...,n,
fixed nonadaptively. Let B_t count ones among first min(t,m) source positions (zeros padded after m).

Claim:
  maximum savings(q_t,s)/2 = a*m + epsilon*B_t.

Lower bound: align all m input symbols to first m query positions, possible because n>=m. Exactly B_t matched ones align within special prefix; all m receive common a reward.

Upper bound: any partial monotone matching omitting d source symbols has m-d matched pairs. A source symbol matched to special prefix query position j<=t has source index i<=j+d<=t+d: among its preceding i-1 source indices, at most d unmatched, so j-1≥i-1-d. Thus at most B_{t+d}<=B_t+d matched ones can get bonus epsilon (extend B_j constant past m). Saving/2 <= a(m-d)+epsilon(B_t+d) <= a m+epsilon B_t. This proves exact equality; with epsilon<a every optimum matches all input symbols (ties at epsilon=a harmless).

Since tau_g(q_t)=a*n+epsilon*t and tau_g(s)=a*m+k, exact answer
  Z_t = a(n-m)+k+epsilon*t-2epsilon B_t.
Hence for every t>=1 adjacent differences
  Z_t-Z_(t-1) = epsilon*(1-2 bit_t),
where bit_t=s_t for t<=m, and 0 after m. The whole n-bit zero-padded word recovered by equality/sign. Its one-count is k, so from Z_0=a(n-m)+k obtain m=n-(Z_0-k)/a, an exact integer. Return first m bits. Includes empty input and all-zero input. O(n) real arithmetic/comparisons after n+1 oracle calls. No empty query needed.

For g>1 apply reflection x→1-x to both input and queries: ERP_{g}(q,s)=ERP_{1-g}(1-q,1-s), with transformed gap negative. Queries become (1-epsilon)^t 1^(n-t), and recover bitwise complement of output decoded for 1-g.

Scope:
- Query alphabet for g<0 is {0,epsilon}; for g>1 {1-epsilon,1}; if formal query alphabet must contain both original input bits, simply include unused other bit (as Definition2.1). At most one auxiliary character, fixed depending only on public gap g, real query values all in [0,1].
- For a>=1, choose epsilon=1 and the exact same argument works even with **binary-only queries**, because a-epsilon>=0; thus binary probes suffice for g<=-1 or g>=2. For closer gaps g∈(-1,0)∪(1,2) our robust theorem uses one nonbinary symbol; no binary-only claim.
- Distinct answers differ by epsilon (constant in n for any fixed gap), so no exponentially fine numerical encoding. For rational fixed gap query symbols constant bit-length and answer bit-length O(log n) under exact rational arithmetic. Matches model of Hu et al's mirror queries inside gap.
- Consequently combining paper's g∈(0,1) theorem, endpoints impossibility, and this theorem yields full classification of binary-input ERP: O(n) deterministic nonadaptive queries with at most one auxiliary fixed real character for every g except g=0,1; exact recovery impossible at 0 or1 for any query family. This closes their Appendix G outside-gap query-count question.

## Theorem 2: O(n/B) probes if query precision can encode B bits per coordinate

Still g=-a<0. Choose small scale e=min(a/2,1/2)/(n+1). For a block of B source indices [l,l+B-1] clipped to n, query length n with:
- v_i=e for i<l,
- v_i=e*2^{-(i-l+1)} within block,
- v_i=0 after block.
These values nonincreasing and total sum<a. Also include empty query to learn tau_g(s)=a m+k. Any matching omitting d>=1 input loses at least a base savings/2, total possible bonus <a, hence full matching strictly optimal. For any full matching to query positions j_i>=i, every bonus for input 1 <=v_i by nonincreasing order. Matching first m slots attains all maxima. Thus
  V=(tau(q)+tau(s)-ERP(q,s))/2 = a*m+sum_{i:s_i=1}v_i.
Since total bonus<a, derive m by floor(V/a) or exact integer comparison binary search [0,n], subtract a*m. Divide residual by e: integer part is #ones before block and fractional part equals finite geometric encoding of block bits (sum of weights 2^{-j}, j=1..B, <1). Recover by repeated doubling and comparing to1, no ambiguity for known finite B. All probes nonadaptive. Total 1+ceil(n/B) queries, each length n (empty calibration exception). For rational a, per query element precision O(B+log n+bit length a), response similar O(B+log n+bit length a). Choosing B=Theta(log n) gives O(n/log n) queries with polynomial numeric precision, using alphabet size O(log n) and only O(log n) bit denominator per symbol for fixed rational a. This matches ordinary information lower bound in polynomial-answer-space model. Choosing B=n gives TWO queries with exponential-in-n denominator (O(n) bit precision), decode O(n) real arithmetic. All query values [0,1].

## Theorem 3: one exact real query (unrestricted precision), count optimal

Again g=-a<0. Let Δ be minimum positive value among 1 and |a*d-e| for integers 1<=d<=n, 0<=e<=n (ignore zero differences). Positive since finite. Any two distinct base values k-a*m from 0<=k<=m<=n differ by >=Δ: difference is a*d-e with |d|,|e|<=n, sign symmetry; same m use integer difference≥1, and negative e yields distance >= a*d, already covered e=0 and positive d.

Choose epsilon=min(a/2,1/2,Δ/8)>0. Single length-n probe v_i=epsilon*2^{-i} decreasing. As in Theorem2, total bonus<a ensures maximum saving/2=a*m+S, S=epsilon*sum_{i:s_i=1}2^{-i}. Known tau(q). Exact answer minus tau(q) is
  D=ERP(q,s)-tau(q) = k-a*m-2S.
Thus base c=k-a*m lies in [D,D+2epsilon], an interval of width2epsilon<Δ. Unique distinct base value c among all admissible m,k; several pairs could yield same c but value unique. Recover c by enumerating m=0..n and locating an integer k∈[0,m] in [D+a*m,D+2epsilon+a*m] (binary search in integers). At least one exists. Then S=(c-D)/2, decode all n zero-padded bits via doubling S/epsilon, determine k; solve m=(k-c)/a. Output first m.

Compute Δ in O(n log n) real comparisons: for each d=1..n find nearest integer e to a*d in [0,n] by binary search; if exact equality consider nearest distinct neighbors (or 1 already included); inspect candidates on both sides. Total decoding O(n log n) plus O(n) for word. For fixed rational a=P/Q, Δ>=1/Q, so can even choose epsilon=1/(8Q) without search, given Q available. Query symbols can require O(n) bits precision (or proximity of a to bounded rationals for irrational a), allowed by exact-real oracle model, not a claim for constant alphabet or fixed word-size. One query is trivially optimal in this unrestricted model for n>=1 since zero cannot distinguish any two strings. Reflection handles g>1.

## Brief prior-art check
Direct primary source arXiv:2612.19393v1 explicitly calls this outside-gap problem open; standard mirror substitution fails because input bits same side from g. Our scheme instead exploits savings being minimum of distances on same side and monotone nonincreasing query bonuses, using a simple deletion-budget argument. No claim of novelty for matching reformulation (their Lemma D.1), only query construction/recovery and precision tradeoffs. Intended to conduct further dedicated search for prior ERP oracle recovery beyond their paper.


## General finite scalar alphabet ERP theorem (extension)
Let S be any known fixed finite real alphabet of size sigma, and g fixed known gap. If g in S, exact recovery of all length<=n words impossible because s consisting of g (or any inserted/deleted g) has identical oracle answers as s with those symbols removed: saving against g zero for any query character and input gap cost zero. This is the same obstruction as Hu et al. Remark D.5 at binary boundary.

If g not in S, deterministic nonadaptive ERP recovery uses O(sigma n) exact queries, maximum length 2n in general and n when S lies entirely to one side of g. Auxiliary alphabet size O(sigma), fixed independent of n. Proof follows.

Translate g to 0; all input values nonzero. For matching one input character x with query v, saving against deleting both equals |x|+|v|−|x−v|=2 min(|x|,|v|) when signs agree, 0 otherwise. ERP oracle value D(q,s)=sum |q_i|+sum |s_i|−maximum monotone matching saving. Query empty gives tau=sum |s_i| (allowed by standard ERP definition); hence recover maximal saving from each answer.

Sign order: choose 0<a<min_{x in S}|x|. Query alphabet ±a obtains savings exactly 2a times LCS between its sign sequence and input sign sequence: opposite sign matches saving 0 can be discarded, same sign matches each save 2a. Apply Hu et al. arXiv:2612.19393v1 Theorem C.10 binary LCS scheme, using 2n+2 sign probes of length 2n, to recover entire sign sequence. If S lies on one side, no sign probes needed; counts obtained below.

Magnitudes: fix one sign and form unknown subsequence t of input characters with that sign, in original order (opposite sign matches always zero, can be dropped). Write magnitudes a_i=|t_i|. The same-sign alphabet magnitudes are sorted r_1<...<r_k, r_1>=a. For each j=1,...,k−1 select z in (r_j,r_{j+1}) and small e>0 with z+e<r_{j+1} and e<min(z,r_1). Query same-sign magnitude z+e in first h positions and z in remaining n−h, for h=0,...,n. Its half-saving function for a matched item a_i equals min(a_i,z)+e*[a_i>z] if compared in first h rows, min(a_i,z) otherwise. Any matching skipping d same-sign input positions loses at least d min(z,r_1) in base savings relative to matching all. Among retained positions, best prefix-bonus placement is to assign them to earliest available query positions, because extra bonuses nonnegative, and then at most h earliest retained positions can receive bonuses. Their number of magnitudes >z differs from full sequence's first min(h,|t|) high count by at most d (delete d items and shift at most d others into prefix). Thus potential bonus gain <=d e, strictly smaller than base loss if d>0. Full order assignment to first |t| query positions attains optimum. Result:
    max-saving(h)/2 = sum_{i=1}^{|t|} min(a_i,z) + e*# {i<=min(h,|t|): a_i>z}.
Successive differences give exact threshold bit [a_h>z], padded with zeros after |t|. Use same-sign constant magnitude a query of length n, saving =2a |t|, if count not already learned from signs. All thresholds reconstruct same-sign magnitude ranks via 1+sum_{cuts} indicator(high). Merge two recovered subsequences according to recovered sign sequence. Number of probes <=1+2n+2+2+(sigma−2)_+(n+1), constant palette O(sigma), all fixed.

Two small improvements: If sign sequence constant (S one side), no sign LCS and length bound n directly; the earlier binary exterior-gap theorem used sharper n+1 probes with no empty calibration and simultaneously decoded m. For two-sided S the sign recovery step remains length 2n, not a short-binary-LCS breakthrough.

Precision tradeoff for rational S,g: For threshold probe replace step bonus by e/P_i descending using distinct primes P_i. Any matching dropping d items can shift bonuses into earlier query positions, potentially gain not simply d*e_1 if varied bonuses, but use coarse bound sum_i e/P_i<min(z,r_1); then any dropped item loses more base than total bonus. Full assignment to earliest rows still optimal. Exact rational oracle CRT recovers all threshold bits from one probe per threshold after subtracting known constants, using O(log n)-bit query entries and potentially large oracle answers (credit ITCS23 Hu Appendix D). Sign ordering still requires O(n) binary LCS probes unless one side absent.

