# Optimal output-sensitive exact weighted independent-set sampling on forests

## Headline

Let \(F\) be a rooted forest on \(n\) vertices and each vertex have arbitrary nonnegative rational fugacity \(\lambda_v\), fitting \(O(1)\) integer RAM words in numerator and denominator. No upper bound on activity, maximum degree, or depth is imposed. The target distribution is
\[
P(I)=\frac{\prod_{v\in I}\lambda_v}{\sum_{J\text{ independent}}\prod_{v\in J}\lambda_v}.
\]

There is a data structure built in deterministic \(O(n)\) time and \(O(n)\) words (using standard integer-weight exact DPSS of Gan et al. PODS 2025 and fixed-word arithmetic), with **exact expected \(O(1+\mathbb E|I|)\) time per independent sample**, deterministic \(O(n)\) temporary space. The input weights are fixed during repeated queries. This is optimal output sensitivity up to constants, even when degrees or fugacities make the independent set very sparse. It does not require scanning all tree vertices, and works with arbitrary rational magnitudes that fit the stated word model, including weighted inputs far outside a mixing regime.

Classical tree DP computes partition-function messages and samples every vertex top-down in O(n) arithmetic operations. That factorization is prior, related to tree belief propagation, not the innovation here. We also use standard static/DPSS independent subset samplers and rational arithmetic. The central new observation is grouping children by parent and selecting their **nonemptiness flags** first: each enabled nonempty group contributes an occupied vertex, and each disabled nonempty group has an occupied parent. Thus the total number of flagged groups itself is bounded by twice the final sample size. Memoized processing avoids sorting groups. Certified approximation and exact residual subroutines preserve word-model exactness without quadratic message storage. Literature comparison should distinguish this forest specialization from general hard-core perfect samplers and should not assert exhaustive priority.

## 1. Exact factorization and sibling groups

For each vertex v let \(A_v,B_v\) be partition sums of its subtree with v absent/present. For \(\lambda_v=a_v/b_v\) with nonnegative integer \(a_v\), positive integer \(b_v\), use scaled integer messages:
\[
 A_v=b_v\prod_{u\in\operatorname{child}(v)}(A_u+B_u),\qquad
 B_v=a_v\prod_{u\in\operatorname{child}(v)} A_u .
\]
These scale both conditional sums by the same product of denominators of subtree weights. Thus the conditional occupation probability of v when its parent is absent is \(p_v=B_v/(A_v+B_v)\). When parent is present, v is forced absent. Given parent spin, child subtrees are independent.

Define a **group** \(g_v\) for each nonleaf vertex v consisting of all its children, and one root group \(g_0\) consisting of all forest roots, with a dummy absent parent. Every vertex belongs to exactly one group; total group sizes n, number nonempty groups at most n. If parent v is absent, its group has independent Bernoulli \(p_u\) selections. If parent v is present, its group is empty, independently of candidate selections. Let \(q_g=1-\prod_{u\in g}(1-p_u)\) and \(a_g=\sum_{u\in g}p_u\).

Consider this exact conceptual construction:
1. Independently pre-sample for every group \(g\) a Bernoulli flag \(F_g\) of probability \(q_g\).
2. If its parent is absent and flag is one, sample an **independent product-Bernoulli subset of that group conditioned on nonemptiness**, output those occupied children. Otherwise its children all absent.
3. Process groups in any order consistent with parents' spins already computed.

These instructions are precisely the classical top-down sample after decomposing each group's independent product law into empty vs conditional nonempty. The flags and conditional draws of each group are independent of ancestor choices. Therefore the returned independent set has exactly the hard-core distribution.

**Key count.** For every realized execution, let F be set of groups with flag one. Enabled flagged groups (parent absent) each output at least one distinct occupied child. Disabled flagged groups have an occupied parent, and no parent v has more than one child-group. The root group has no occupied parent. Consequently
\[
|F|\le 2|I|\quad\text{pointwise},\qquad \sum_g q_g=\mathbb E|F|\le2\mathbb E|I|.
\]
This bound holds for heterogeneous arbitrary fugacity, even extremely skewed trees. It is stronger than bounding \(\sum_v p_v\), which can be as large as n while the actual sample has expected size near 1 (a root with enormous fugacity suppressing many heavily weighted leaves).

**Processing without sorting.** First mark the actual flagged groups in a direct-address array. For each flagged group g, process by memoized recursion: if its parent vertex v is a genuine tree vertex, let h be the unique group containing v; if h is flagged and not processed, process h first. If h not flagged, v necessarily absent (no need to inspect any ancestor of h). Then inspect v's selected flag, and either disable g or sample its nonempty subset. Every group recursed into is itself flagged, and parent-group pointers have no cycle. Each flagged group is processed once with O(1) overhead. Direct-address status arrays initialized once during preprocessing, reset only touched flags and selected vertices after query, not all n records. Recursion stack at most number flagged (≤n). This recovers topological order only on the actually needed groups, with no sorting or logarithmic overhead.

It remains to support exact group flags and efficient conditional nonempty subsets in the RAM without holding gigantic exact messages.

## 2. Certified approximate messages in linear space and time

Choose a large fixed constant precision exponent \(C\) later; use mantissa precision \(b=\Theta(C\log(n+2))\). Compute all DP messages from Section 1 with outward relative intervals using normalized floating mantissa/exponent arithmetic. Exponent fits O(1) words even when the exact partition sum is enormous: product of n rational input numerators or denominators has O(nw) bits, or log magnitude O(nw). Positive multiplication/addition rounded outward to b mantissa bits incurs relative error O(2^-b) per operation. Addition with very disparate exponents drops the smaller operand in the lower endpoint and adds one mantissa rounding unit in the upper endpoint when appropriate; no large integer expansion. Exact zero remains zero. Input rationals fit O(1) words, so conversion to an outward binary interval is constant word arithmetic. There are O(n) total additions/multiplications. A tree product/sum expression incurs at most O(n) multiplicative relative rounding factors, as all operations are nonnegative. Thus by increasing C, every conditional probability \(p_v\) is enclosed in a certified interval of width at most an arbitrarily small polynomial \(\eta=n^{-C'}\). The ratio \(B_v/(A_v+B_v)\) is well-defined, since A_v>0; relative arithmetic gives absolute-error enclosure independent of how tiny p_v or 1-p_v is. No use of exact real logarithm/exp instructions.

Similarly compute certified interval for every \(q_g\) via product of \(1-p_u\) intervals (clipped to [0,1]) and subtraction from 1. O(n) children in total, so using a few more precision bits makes width at most \(\eta\) uniformly for each q. For small-flag groups where q upper <1/2, all p_i<1/2, so their odds \(r_u=p_u/(1-p_u)\) also have certified intervals of width O(η) (bounded derivative), rounded slightly more accurately to keep target width η. Store only interval endpoints, tree metadata, and sampler tables described below. All values at this precision fit O(1) words, all preprocessing O(n). We may use two distinct scales: classification threshold \(\tau=n^{-C_0}\) and probability grid error \(\eta=n^{-C_1}\) with \(C_1\) much larger than \(C_0\). Choose dyadic grid denominators \(B=n^{O(C_1)}\), so rounding error ≤η. For n below an absolute constant, direct exact enumeration.

### Exact residual Bernoulli helper

For any requested probability \(t\in[0,1]\) expressible as ratio of tree message/product sums, compute cheap certified interval \([l,u]\) of width \(\varepsilon'\). Let grid B have polynomial denominator. Main success lower mass count \(\lfloor Bl\rfloor\); failure lower mass count \(B-\lceil Bu\rceil\); remaining grid mass at most \((u-l)+2/B\). Generate uniform grid integer; on either main interval return its outcome. On dummy, compute the exact rational t and sample correct residual success probability \([Bt-\lfloor Bl\rfloor]/[\lceil Bu\rceil-\lfloor Bl\rfloor]\) by standard exact uniform-integer rejection on its numerator/denominator. This is exact, with only cheap O(1) operations except probability \(O(\varepsilon'+1/B)\). (If thin probability is a quotient \(p/\bar p\) with exact rational upper \(\bar p\), interval width at most \(\eta/\bar p\); charge probability of needing the thinning coin accordingly.) This lemma is valid even if t is tiny or near one.

### Polynomial-time linear-space exact fallback

Compute any needed exact subtree messages \(A_v,B_v\) by recursive integer tree DP on demand rather than storing exact values for every node. Each has O(nw) bits, since integer sums are weighted by products of at most n one-word numerators/denominators. Use ordinary schoolbook multiword arithmetic in polynomial n word operations. On a DFS stack, accumulate products of sums and products of A among already processed children; these accumulated coefficients belong to pairwise-disjoint processed subtrees across all stack levels. Thus their total bit length is O(nw); active child computation and temporary multiplication buffers add only a constant factor. Frames and input metadata O(n) words. A root-to-leaf path does not retain large accumulated products unless disjoint sibling subtrees have been processed. Hence deterministic O(n) extra words suffices. Similarly, exact q_g and any group product over p_u or odds can be computed by multiplying numerator/denominator ratios from pairwise-disjoint child subtrees in polynomial time and linear space. Expected random uniform-integer rejection on O(nw)-bit denominators costs O(n) generated words; time polynomial in n regardless of exact weight magnitudes. These are costly but bounded fallback routines and are invoked with tiny probability.

## 3. Sample all nonempty flags in expected output-size time

For each group compute a dyadic rational upper \(\bar q_g\ge q_g\) on a common grid B, \(\bar q_g-q_g=O(\eta)\); clip to 1. Regard its numerator as a nonnegative integer weight, and preprocess the **existing exact independent subset sampler** for common denominator B (Gan et al., Optimal Dynamic Parameterized Subset Sampling, PODS 2025). It provides linear preprocessing/space for these integer weights, and O(1+expected output) exact query. Query it once for independent flags with probabilities \(\bar q_g\). For every proposed flag thin by exact Bernoulli \(q_g/\bar q_g\), using Section 2's helper. All kept flags are independent and have probabilities precisely q_g.

Expected number of proposed flags \(\sum\bar q_g\le 2\mathbb E|I|+O(n\eta)\). Conditional residual probability per proposed g at most \(O(\eta/\bar q_g+1/B)\), so probability of any exact fallback expected at most \(O(n\eta+n/B)\), regardless small q_g. Multiply by a fixed polynomial n bound on its work and choose grid accuracy high enough that total expected extra work o(1). This also bounds total temporary residual space by reusing a single O(n)-word buffer. After flag sampling, process exact flags by memoized parent dependencies as above. No unflagged group is visited.

## 4. Conditional nonempty sampler in O(1+number selected) expected time

We give three classes of group routines, chosen using certified q interval. Use \(\tau=n^{-C_0}\) small dyadic, and \(\eta\ll\tau/n^D\) for sufficiently large fixed D.

### 4.1 Extremely small q: exact conditional fallback, never reject until nonempty

If q upper ≤2τ, run direct exact conditional sampler only when the flag is enabled (positive). Its probability \(\le q_g\le2\tau\); summing over n groups and choosing C0 large makes expected work negligible as long as exact procedure is polynomial. It must not use repeated unconditional draws until nonempty, whose cost 1/q cancels the gain.

For a group, exact message pairs \((A_i,B_i)\) of each child's subtree make its probability denominator \(D=\prod_i(A_i+B_i)\). Exact integer nonempty denominator
\[
D_+=D-\prod_i A_i>0.
\]
Conditioned on nonempty, first success at j has integer weight
\[
 B_j\prod_{i<j}A_i\prod_{i>j}(A_i+B_i).
\]
These nonnegative weights telescope to \(D_+\). Sample the index with an exact uniform integer below \(D_+\) and cumulative scan, then sample ordinary independent Bernoulli \(p_i\) for every later i. This yields exact conditional nonempty subset. Recompute messages on demand if desired (subtrees disjoint); integer products have O(nw) bits and use O(n) words, cost polynomial n. It does not depend inversely on tiny q.

### 4.2 Large q: conditioned by constant-probability rejection

If q upper ≥1/2 (classification outside the tiny class), then true \(q_g\ge 1/2-O(\eta)\ge 0.49\). Round each group's \(p_u\) upward to \(\bar p_u\) on dyadic grid B and preprocess a standard integer DPSS for just that group with common denominator B. Across all such groups total sizes ≤n, so by Gan et al.'s O(group size) preprocessing/space word-RAM theorem this costs O(n) total, even if group sizes differ enormously; its arbitrary-word integer model is important for tiny groups in a large instance.

Sample unconditioned proposals of probability \(\bar p_u\), thin each via exact Bernoulli \(p_u/\bar p_u\). This gives exact product Bernoulli subgroup. If empty, repeat. Each actual trial nonempty with probability \(q_g\ge0.49\), so expected constant trials. Ordinary work per trial O(1+a_g+c_g\eta), and expected rare exact thinning work O(c_g(\eta+1/B) poly(n)). Expected conditional routine cost \(O(1+a_g/q_g)\) plus negligible per-group fallback. In the final global query it is only invoked with event "parent absent and flag=1"; since flag independent of parent,
\[
\Pr(parent=0)\,q_g\,O(1+a_g/q_g)
=O(\Pr(parent=0)(q_g+a_g)).
\]
Here \(\Pr(parent=0)a_g\) is precisely expected number of occupied children in this group. Similarly q_g≤a_g. Summing over enabled large-q groups gives O(E|I|) work (and total rare fallback negligible using accuracy).

### 4.3 Small but not tiny q: exact constant-expected-time nonempty odds sampler

Remaining groups have q upper<1/2 and >2τ, so true \(\tau\le q_g<1/2\). Every \(p_i\le q_g<1/2\). Odds \(r_i=p_i/(1-p_i)\ge0\) satisfy
\[
W=\sum_i r_i\le2\sum_i p_i\le -2\log(1-q_g)<2\log2 .
\]
The second inequality follows from \(\prod_i(1-p_i)\le e^{-\sum p_i}\). Round odds upward to nonnegative \(\bar r_i\) on common dyadic grid B, with additive error O(η) per item. Store integer weights \(B\bar r_i\) in the static exact alias sampler for this group; preprocessing O(c_g) arithmetic/words. Let \(\bar W=\sum_i\bar r_i=O(1)\), exact rational of O(1) words, \(\bar W\ge W>0\). The product-weight law of nonempty subsets with odds \(\bar r_i\) is exactly product Bernoulli with \(\bar r_i/(1+\bar r_i)\) conditioned nonempty.

Sample as follows, using a purely rational envelope:
- Want count K and distinct items with weights proportional to \(\prod \bar r_i\). Choose fixed integer \(J\ge2\sup\bar W+1\). For counts \(1\le k\le J\), set envelope \(e_k=\bar W^k/k!\). For \(k=J+r,r\ge1\), set \(e_k=e_J2^{-r}\). The mass sum E is a fixed rational sum of O(1) terms plus geometric tail E_tail=e_J. Since \(\bar W\) bounded, \(E=O(\bar W)\) uniformly even as \(\bar W\to0\). Draw a category k≤J or tail using exact O(1)-word rational probabilities. Tail choose r by successive fair bits, truncate/reject immediately once k exceeds group size. Accept tail with product coins \(2\bar W/(J+1),\ldots,2\bar W/(J+r)\), all≤1, so accepted count mass correct \(\bar W^k/k!\). Reject any k>group size. (All count and tail moments bounded by constant.)
- Draw k independent items from alias weights \(\bar r_i/\bar W\). Reject the full trial if any duplicate. On success the mass of each nonempty set is proportional to \(\prod_{i\in S}\bar r_i\): the k! possible orderings cancel the count factorial. Acceptance probability per envelope trial is \(Z^+(\bar r)/E\), where \(Z^+(r)=\prod_i(1+r_i)-1\). As \(Z^+(\bar r)\ge\bar W\) and \(E=O(\bar W)\), this is bounded below by a positive constant, independent of q or group size. Checking duplicates by linear search costs O(k²) expected constant (tail moments).
- Correct actual odds by accepting an obtained nonempty subset with probability \(\prod_{i\in S} r_i/\bar r_i\), via independent exact rational-helper coins; reject on any failure. This converts rounded weight distribution to exact **actual odds** conditioned on nonempty. Acceptance probability is \(Z^+(r)/Z^+(\bar r)\). The numerator \(q_g/(1-q_g)\ge\tau\), while upward rounding increases product \(\prod(1+r_i)\) by at most \(O(c_g\eta)\) because Wbar bounded (telescoping or derivative product bound). With \(n\eta\ll\tau\), acceptance ≥1/2. Therefore conditional sampling costs expected constant trial work.

Probability ratio \(r_i/\bar r_i\) computed by certified lower/upper bounds on r_i and exact rational \(\bar r_i\). Rare fallback probability per such proposed i at most \(O(\eta/\bar r_i+1/B)\); under rounded conditional law inclusion of i is
\[
\frac{\bar r_i/(1+\bar r_i)}{\bar q}
\le \frac{\bar r_i}{q_g}\le\bar r_i/\tau .
\]
Summed over i, expected fallback count O(c_g η/τ+1/B) per accepted rounded trial. Exact message recomputation polynomial time; choose C1 sufficiently larger than C0 so this is negligible even summed over n groups. Note rejection loops only require constant expected trials regardless of the rare branch cost: each proposal acceptance probability bounded below, expected full work per trial bounded, renewal gives same constant factor. This is exact. No Poisson irrational arithmetic was used, only rational count envelope. Each sampled subset and duplicate scratch has size ≤c_g, and truncated tail counters finite; no unbounded temporary lists.

Since a real enabled flagged group costs O(1) usual work in this case, total ≤O(E|I|). Combined with §4.2, aggregate all exact group sampling work is output-sensitive as claimed.

## 5. Final bounds and optional extensions

Preprocessing:
- forest rooting and child groups O(n); sibling-group pointers, flags, selected-array zeros O(n);
- all certified conditional/message/flag intervals and classification O(n) with O(1)-word mantissa precision, each multiplication/addition O(1), O(n) edges;
- one global integer DPSS for flag proposals and one per large-q group for p proposals, total item counts O(n), so O(n) preprocessing/space under its existing integer-word theorem;
- integer alias for each small-q group, total sizes O(n).

Query:
- independent exact flags cost O(1+E|I|) plus negligible rare fallback (§3);
- parent dependencies memoized cost O(number exact flags) ≤2|I|;
- tiny-group branch weighted expected negligible polynomial exact cost (§4.1);
- enabled large/small group usual work O(E|I|) as §4 proves, residual fallback expectation negligible for chosen fixed accuracy;
- reset only touched flags/selected status by lists, O(number touched) expected output-sensitive. Samples use independent fresh bits and immutable tables (black-box temporary scratch restored).

All exact fallback events individually cost a fixed polynomial in n, using O(n) reusable buffers. Constants in precision threshold chosen once so expected total exceptional work o(1); no input probabilities treated approximately by the final law. Working space O(n), no exponentially large persistent tree messages. The worst-case time can be huge for rare paths, as in Las Vegas sampling, but termination almost surely and expected bound are rigorous.

This result is for a static/preprocessed forest and fixed rational vertex weights; dynamic weight updates would generally affect message probabilities along a path and need further maintenance. Extending the same group-count principle to bounded-treewidth Gibbs graphical models may be possible via separator conditional distributions; arbitrary separator interactions prevent a direct identical argument. This proof does not claim a general-graph nearcritical hard-core sampler.

The low-activity graph sampler in 03-LOW-ACTIVITY-GENERAL-GRAPH.md (implicit geometric zero-prefix and degeneracy orientation) still applies beyond forests. The present result is independent of its regime and eliminates the logarithmic group-splitting cost by dedicated conditional nonempty routines. Preliminary novelty check: classical hard-core tree Gibbs factorization and O(n) forward sampling are standard, as are exact independent subset sampling and rational alias/rejection. The intended contribution is output-sensitive grouping, no-order flagged dependency resolution, and exact word-model implementation at arbitrary fugacity; related conditional Poisson/marginal sampling references nevertheless deserve a targeted comparison before claiming absolute priority.
