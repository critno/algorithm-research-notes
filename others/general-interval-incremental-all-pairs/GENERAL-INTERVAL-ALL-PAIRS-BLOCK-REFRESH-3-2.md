# Improved incremental general interval graph local edge connectivity: block refresh

## Theorem

For N supplied arbitrary interval insertions (including containment, repeats and equal endpoints) and Q exact s-t edge-connectivity queries on already inserted vertices of their unit-capacity intersection graph, there is a deterministic

    O((N^{3/2}+Q) polylog(N+2))

total algorithm with O(N log(N+2)) data-structure words, after advance registration/rank compression of the insertion endpoints. Queries are answered in chronological order, and their pairs need not be preannounced. This improves the preceding O~(N^{5/3}+Q N^{1/3}) result in GENERAL-INTERVAL-INCREMENTAL-ALL-PAIRS-SCORE-LAZY.md. It is not a strict per-insertion bound, not a fully-online unknown-endpoint result, and not polylogarithmic general interval all-pairs. The proper-interval O(log² N) theorem remains separate.

This proof uses the earlier note's static score theorem, the two nonnegative score-hinge increment ramps under insertion, the exact-small/omitted-large lazy lower-bound update, and its ranked endpoint grid for score threshold counts/sums and extreme-score extraction. The new ingredients are a density bound near low score-hinge values and a block-level refreshing charge using **the minimum lower bound of a whole block**, not the number of still-relevant cells. No individual h-cell correction bound is used.

## 1. Inherited exact identities and update

For n active intervals let x_v=p_v+R_v be the score, with p_v=#finish<start(v), R_v=#start<=finish(v), d_v=R_v-p_v-1. Define h(z)=z²+sum_v min(0,x_v-2z) for integer z. The prior all-pairs formula is

    lambda(s,t)=min(D, min_{0<=z<=n} [h(z)+dist(2z,[a,b])]),
    a=min(x_s,x_t), b=max(x_s,x_t), D=min(d_s,d_t).

Moreover h(z)>=0 for 0<=z<=n by the surrogate cut counting identity. In fact h(z)>=0 on the entire integer line: for z<=0 all hinge terms vanish, giving z²; for z>=n all terms equal x_v-2z and sum_v x_v=n², giving (z-n)². This extension will be used at the boundary.

Insert J with score X in new graph. Let k=floor(X/2). New ranks z<=k map to old z, new ranks z>=k+1 to old z-1 (one duplicate of old k); exact increments A_L and A_R are nonnegative integer functions, nondecreasing on the left and nonincreasing on the right. The preceding proof gives

    A_L(z) = # {old v: end(v)>=start(J), x_v+1<=2z}
             + # {old v: start(v)>end(J), x_v+2<=2z},

    A_R(z) = # {old v: start(v)<=end(J), x_v+1>=2z}
             + # {old v: end(v)<start(J), x_v>=2z}.

Both are unit-step cumulative distributions. In fact their second terms need never be evaluated in their designated halves: if old v is entirely right of J then x_v>=X (its own start adds one beyond R_J^old and p_v>=p_J); if entirely left then x_v<=X-2 (p_J counts v in addition to everything counted by p_v, and R_v<=R_J^old). Thus second term is zero for z<=k on left and z>=k+1 on right. This is an optional constant-factor simplification, not needed for exponent.

Fix grid endpoint block B, omission threshold T, and h-sequence block target W, all ceil(sqrt(N+1)); K=ceil(2N/B)=O(sqrt N). The previous grid computes first T relevant score unit thresholds on either side in O((B+K+T)polylog N) time. Add A exactly on its region A<T, and omit entire increment where A>=T. Maintain lower-bound value L(z) with L<=h, by duplicate+range adds exactly as prior. Each omitted region is one contiguous interval on each side (possibly empty). This follows from monotonicity of A_L/A_R. The old argument shows whenever L is exact or has nonnegative error, updates and duplicates preserve the lower bound. We no longer need to enumerate single-cell corrections.

An implicit rank AVL storing minima and argmin of L-2z,L,L+2z supports duplicate/range add/restricted min/point raise in O(log N) (use local ranks as in the earlier note). All L are nonnegative and never decrease along a cell identity's lifetime, including after refresh. We may mark a cell with L>=N as permanently irrelevant: all future h of that identity and copies are also >=N, while D<=N-1 in any pair query.

## 2. A density bound at a low h position

For any integer d>=1, the symmetric second difference of a single hinge is

    min(0,x-2(z+d)) + min(0,x-2(z-d)) - 2 min(0,x-2z)
      = -(2d-|x-2z|)_+.

The quadratic contributes 2d². Nonnegativity of h(z-d) and h(z+d) on the entire integer line therefore implies

    sum_v (2d-|x_v-2z|)_+ <= 2d²+2h(z).

If h(z)<=N, each vertex with |x_v-2z|<=d contributes at least d. Hence

    #{v : |x_v-2z|<=d} <= 2d + 2N/d.          (*)

In a block of consecutive integer h ranks [l,r] of length <=2W choose d=4W. For every z in that block and x in the entire score band [2l,2r], we have |x-2z|<=2(r-l)<=d. Consequently if this band contains more than C=2d+floor(2N/d)=O(W+N/W)=O(sqrt N) active score occurrences, no z in [l,r] can have h(z)<=N. This is an exact certificate of irrelevance of the *entire block*. It remains valid for endpoint blocks near 0 and n because nonnegativity was extended outside the finite domain. Multiplicities are counted, including many repeated scores.

## 3. Refreshing one whole h block in O~(sqrt N) time

The endpoint grid from the preceding proof partitions all 2N endpoint occurrences into blocks of size B, starts before finishes at the same coordinate. P_i and S_j count active finishes/starts in earlier blocks. A point in cell (i,j) has x=P_i+S_j+b_v, with fixed local base b_v in [0,2B], and an integer histogram for the base. Each row tree maintains current count and score sum (without row offset), min/max, column-suffix additive tags.

Extend its exact h evaluator to return count and sum of scores **strictly below** any threshold U. A cell is wholly low if P_{i+1}+S_{j+1}<U, wholly high if P_i+S_j>=U, otherwise partial. Whole-low cells form row prefixes; one row prefix aggregate (plus row offset times count) handles them. The O(K) ambiguous-cell lemma still holds with these half-open equalities: ambiguous iff P_i+S_j<U<=P_{i+1}+S_{j+1}. Positive-length intervals of the two nonoverlapping-interior partition families have O(K) intersections including touching endpoints (usual sweep, at most two positive intervals per endpoint in the other family). A zero-length interval from one family must lie in a half-open positive interval of the other family (unique except possibly an endpoint shared by at most two); two zero-length intervals never ambiguous because strict lower inequality can't hold when lower=upper. Thus O(K) partial cells even with equalities and flat rank blocks. Query their base histograms for count and sum below U-P_i-S_j. Time O(K polylog N).

For block [l,r], get count of the inclusive score band [2l,2r] by subtracting counts below 2l and 2r+1. If count>C from (*), replace every L in block by max(L,N). No future pair query chooses these cells, and their copies likewise; call this a "capped-clean" state (not necessarily exact h). This is O(W log N), valid since h>N throughout.

Otherwise count<=C=O(W) and enumerate actual score occurrences in the band in O((K+W)polylog N):
- For each grid row, the wholly contained cells form a contiguous column interval: first cell whose lower score bound is >=2l through last cell whose upper bound is <=2r. Enumerate nonempty leaves in this interval via the row tree, skipping empty subtree nodes; O((K+number of nonempty wholly-contained cells)log N) traversal. Every such leaf has at least one score in the band, so O(W) nonempty leaves total.
- Cells potentially containing band points but not wholly contained must be ambiguous at one of thresholds 2l or 2r+1, as above. Enumerate their O(K) indices using row bounds, deduplicate a cell belonging to both threshold lists. For each, obtain histogram multiplicity within band and report those occurrences by order-statistic selection O((1+output count)log N). Empty cells harmless. Integer thresholds ensure exactly inclusive reporting.
- Fully contained cells and ambiguous lists are disjoint except duplicates removed; total output O(W). Thus sorting reported scores O(W log N) and computing counts costs stated.

Use count/sum below 2l to compute h(l)=l²+sumBelow-2l*countBelow. With reported sorted scores, sweep z from l to r by the exact difference

    h(z+1)-h(z)=2z+1 - 2 #{x<=2z} - #{x=2z+1}.

The initial count below 2l plus band multiplicities suffices; all scores outside band never affect the changes. Compute all h(l..r) in O(W+output). Raise every L(z) to exact h(z), point correction in implicit rank AVL O(log N) each. This always increases/preserves each stored lower bound. Block now "exact-clean". Together both refresh cases cost O((K+W)polylog N)=O~(sqrt N). This bound holds EVEN if the originally selected candidate's true h>N: the density certification either safely caps an entirely high block, or the sparse band permits exact computation including any neighboring low cell.

## 4. Dynamic rank blocks and dirty flags

Partition the **entire h identity sequence** in order into consecutive blocks (all cells including capped ones). Start with a singleton. On insertion duplicate old rank k into its **source block** (if source was at a block's last position, extend that block, not its neighbor). A block exceeding length 2W splits into two near-equal blocks, each of length >=W; the first singleton may be shorter before its first split. There are no deletions or merges. A simple potential is that at any time all but possibly the initial block have length >=W; each split increases number of blocks by one, hence total splits O(N/W), total block identities created (two per split) O(1+N/W).

Maintain a deterministic balanced sequence tree of blocks with subtree sum of lengths, supporting order-statistic selection by cell rank and locating a block's current [l,r] rank interval, insertion length increase, splitting, and range assignment "full dirty" over contiguous wholly covered blocks. This is an ordinary implicit AVL over block leaves, with subtree lazy full-dirty flag (push before edits or reading flags). All O(log N). Store each block one of clean, partial dirty, full dirty. Refresh resets it to clean. A full flag dominates a partial flag. Capped-clean or exact-clean have the same flag: every cell in a clean block is either exact or L>=N, and a query testing L+dist<D necessarily selects an exact cell.

For every omitted-large increment interval during insertion, mark every wholly covered block full dirty (one range set); at each of at most two partially covered boundary blocks mark partial dirty unless already full. Thus at most O(1) partial boundary events per insertion. Small exact range additions to L do not create dirty flags: clean exact cells remain exact; capped ones remain irrelevant by monotonicity. Copying a cell inherits its residual before new increments and stays in its block, preserving clean flags. A split inherits its parent's flag to both children. Charge each child with a partial inherited flag to one extra virtual partial event at the split; at most two per split. Full flags inherit the stronger per-cell invariant described next. On every refresh of any block, process its current rank interval and reset its flag. Full and partial marks require only the omitted interval bounds (from Tth threshold), not individual exact values.

**Full dirty invariant:** every cell of such a block satisfies h-L>=T unless we just reset it clean. Indeed at some time a whole omitted-large increment of >=T affected every cell in block while its L did not account for it. Subsequent updates add exact small terms or omit more; cannot decrease residual. Copies come from the same block, carrying residual >=T plus any new omission. A split just restricts to subsets, and no outsider cell ever joins an existing block. This includes cells whose lower bound was already >=N: a previous cap set L<=h, and a whole omission adds >=T to h but not L. Refresh clears the invariant by setting clean. We never point-correct an individual cell outside whole refresh.

## 5. Charging number of refreshes (main new point)

Calls are made only when a block contains a candidate with L+dist<D<=N-1, so its current minimum L<N.

Partial dirty refreshes: at least one partial boundary event since the block was last cleaned/created. Charge to one such event, and clear flag; events cannot be charged twice in the same block. A split propagating a stale partial flag is charged as its own at most two virtual events, so no need to duplicate prior events. Thus O(N+number of splits)=O(N) partial refreshes. If block has meanwhile received full mark, its next refresh is counted as full instead; partial events in that interval can be discarded.

Full dirty refreshes: consider the **minimum stored L of one block identity** (including all cells, capped or not). It is nondecreasing during the identity's lifetime: adding nonnegative increments and refreshing never lower any L; copying a value from within the same block cannot lower its minimum; splitting terminates the old identity, children start new ones with no smaller minima. If a full dirty refresh computes exact h vector, every cell rises by >=T from invariant, hence block minimum rises by >=T. If the refresh instead certifies all h>N and caps L to at least N, then this is the last possible costly refresh of that identity until it splits (its minimum never falls below N, so no query tests it again). A full refresh is triggered only while minimum L<N, thus each stable block identity has at most floor(N/T)+1 such refreshes; a final refresh may advance less than T if it caps, or advance far beyond N at once. This argument does not depend on the number of cells still relevant in that block! No density-of-live-candidates issue arises and no holes/mergers are needed. Number of identities O(1+N/W), so full refreshes O((1+N/W)(1+N/T))=O(N) for T,W≈sqrt N.

Consequently at most O(N) whole-block refreshes over the entire sequence, independently of Q, adversarial query ranges, or how often an omitted increment touches capped cells.

## 6. Pair query and total time

As in previous note, query three disjoint rank ranges of lower-bound objectives L-2z,L,L+2z, with constants a or -b outside the score interval. Find smallest lower-bound objective ell and its attaining rank z in O(log N). If ell>=D return D. Otherwise identify z's block from the block sequence tree. If clean, L(z)=h(z) since this tested L<N, so return ell. If dirty, refresh the whole block by Section 3, clear flag, and retry. Correctness: all objectives lower bounds, exact winning clean cell certifies attainable min; if ell>=D the degree cap is feasible. Termination: each retry after selecting a dirty block cleans it, so within one query there can be at most as many refreshes as existing blocks (no insertions intervene). Global cost charged by Section 5. Each query incurs O(polylog N) bookkeeping plus O(polylog N) per refresh, no exact-h call merely to validate a clean winning cell.

Each insertion: endpoint count/rank updates, threshold extraction and grid changes O((B+K+T)polylog N) from old note; duplicate lower-bound cell, maintain block sequence/split, O(T) exact-small range adds, mark at most two omission ranges, all within O((T+1)polylog N). N insertions total O(N^{3/2}polylog N). O(N) refreshes times O((K+W+N/W)polylog N)=O~(sqrt N) each give O~(N^{3/2}). Q queries additional O(Q polylog N). Storage O(N log N+K^2)=O(N log N) for B≈sqrt N plus two rank sequences O(N), block metadata O(N/W), temporary O(K+W) reporting/heap workspace (threshold extraction already O((K+T+B)polylog) space). Input/output not counted (add O(N+Q) if retained); all counts, indices and h/cut values polynomial in N, exact integer arithmetic.

No dynamic all-pair value tree maintenance or explicit visibility edge updates are required. The improvement comes from h's low-score density, contiguous omission intervals, and the monotone **block minimum** charge. The complete earlier subquadratic prototype can be upgraded with a small block-sequence index and a band-reporting variant of its grid evaluator. At the time of writing this is a closed mathematical algorithm; implementation of this faster block-refresh variant is a separate task.
