# A conditional square-root barrier for range-add / maximum-subarray sums

Research note, 2026-12-31.

**Theorem (conditional).** Assume the Online Boolean Matrix-Vector Multiplication (OMv) conjecture. For every fixed epsilon>0 there is no exact online data structure on an integer array of length N with polynomial preprocessing and both update and query time O(N^(1/2-epsilon)) (worst case, or amortized on arbitrary sequences). Update adds an integer to any contiguous range; query returns the maximum subarray sum (empty allowed or not). The result holds even if queries always ask for the whole array and updates are only whole-array additions or point additions. All values and updates have O(log N) bits. The standard randomized bounded-error version follows if the data structure gives the corresponding error guarantee, by standard independent amplification over the polynomial number of answers.

The known contest "Mildly Inconvenient Array Problem" is precisely this natural range problem; its sqrt-decomposition solution is explained at https://hackmd.io/OsfacIjhSMOgJasrk68l1g . This is attribution for the prior upper algorithm, not a claim that that editorial proves the lower bound. I found no matching OMv lower-bound paper in an initial targeted search; priority/novelty merits further search.

## Reduction

Let a Boolean t-by-t matrix M be preprocessed. Append one dummy identically-zero column (index t+1). Define K=2, H=10(t+1)^2, D=100(t+1)^3. Form t+1 blocks of t entries, separated by one sentinel initially -D: N=t(t+1)+t=t^2+2t. For column j set P_{0j}=0 and P_{kj}=-2k^2+M_{kj} for 1<=k<=t. Base entry k of its block is P_{kj}-P_{k-1,j}. Add an anchor offset h_j at its first entry. For the dummy set h_{t+1}=H permanently; for ordinary columns take h_j=-H initially and update it to H if online vector v_j=1, -H otherwise, using one point addition of 2H or -2H as needed. The other entries are fixed except for the global additive offset x.

To compute row i of Mv choose x=4i by whole-array addition of x-x_old. An anchored prefix of length k in block j has sum
  h_j - 2k^2 + M_{kj}+4ik
= h_j + 2i^2 - 2(k-i)^2 + M_{kj}.
The unique maximizing length is k=i, since the difference to any other length is at least 2-1=1. A subarray within a block but not anchored at its first position has endpoints a..b, a>=2. Its sum is 2[(i-(a-1))^2-(i-b)^2]+M_{bj}-M_{a-1,j} <= 2t^2+1 < H. In an inactive block every anchored prefix <= -H +2t^2+1 <0. An active block's best anchored prefix is >=H and dominates any unanchored subarray. A sentinel-crossing subarray has negative sum: each of at most t(t+1) non-sentinel entries is at most 4t+1 except the at most t+1 anchor entries which are at most H+4t+1; hence total positive contribution is <=t(t+1)(4t+1)+(t+1)H < D-4t. Each sentinel after shift is <= -D+4t and nonpositive. This bound holds at all query times. (Sentinels outside a query never matter because query is the whole array.)

The global maximizer therefore lies in an active block, where dummy guarantees existence. Thus the exact answer is H+2i^2+ OR_{j:v_j=1} M_{ij}, and subtracting the known baseline yields row i. Read vector v, perform at most t point-anchor additions, then t global-offset additions and t whole-array queries. Each vector is processed online before seeing the next one. For t vectors, O(t^2) operations and O(t^2) explicit bookkeeping. With N=Theta(t^2), both times O(N^(1/2-epsilon)) imply O(t^(3-2epsilon)) postprocessing. Polynomial array preprocessing is polynomial matrix preprocessing. Values including sentinels and point-anchor additions are O(t^3), offset x <=4t, so O(log N)-bit words suffice. The same argument covers arbitrary amortized total operation cost bound; reset global offset between vectors using the allowed signed global addition (or the first x_i-x_old).

## Preprocessing quantification

Henzinger, Krinninger, Nanongkai, Saranurak, "Unifying and Strengthening Hardness for Dynamic Problems via the Online Matrix-Vector Multiplication Conjecture," STOC 2015 / arXiv 1511.06773, Theorem 2.2, https://people.csail.mit.edu/virgi/6.s078/papers/omv.pdf and https://arxiv.org/abs/1511.06773 , derives the preprocessing-robust gamma-OMv hardness from standard OMv. Specialize gamma=1 and n1=n2=n3=t: polynomial-time matrix preprocessing and truly subcubic online computation is prohibited. For per-answer failure at most 1/3, independent O(log t) copies and majority/median answer make all O(t^2) queries correct with probability >=2/3, polynomial preprocessing and only polylog overhead. If random updates themselves can corrupt state, require the data structure correctness guarantee for its arbitrary operation sequence (the constructed operation sequence is fixed by input vectors, not the outputs). For a single update with nonnegative-only restriction, this proof does NOT apply; signed range adds are the natural stated problem.

## Open scope

No unconditional lower bound, no claim about the offline case under OMv. For combinatorial offline sub-n^(3/2) with q=Theta(N), the same reduction from Boolean matrix multiplication would give a truly subcubic combinatorial BMM algorithm; this is a separate conjecture.
