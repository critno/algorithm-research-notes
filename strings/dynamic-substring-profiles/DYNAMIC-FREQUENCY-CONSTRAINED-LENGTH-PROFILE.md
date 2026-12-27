# Dynamic length profiles with an occurrence threshold

Supplement to DYNAMIC-SUBSTRING-LENGTH-PROFILE.md, December 27, 2026. Research note.

For a word T of ordinary length n, let d_{k,≥q}(T) be the number of distinct length-k substrings of T occurring at least q times, with overlapping occurrences counted. Fix q≥1. We extend the dynamic length-profile method to this frequency threshold:

**Theorem.** There is a deterministic soft-linear-space index for any fixed q, with soft O(q sqrt(n+1)) worst-case update time under arbitrary single-character insertions/deletions/substitutions, rotations, and arbitrary-length cut-paste operations, and polylogarithmic queries for d_{k,≥q}(T) at any specified length k. The same time bound maintains the exact maximum of d_{k,≥q}(T)/k and, if requested, the total number of different substrings occurring at least q times. The index can additionally maintain exact-frequency-q counts by including the next threshold. For all thresholds q in [1,Q] simultaneously, the update bound is soft O(Q² sqrt(n+1)) with soft O(Q(n+1)) space. For q fixed each statistic uses soft O(n+1) space independent of its numerical q; if q exceeds all possible text lengths the answers are trivial.

The added value is arbitrary query lengths and occurrence thresholds; we do not claim an improvement to the earlier polylog scalar algorithm for total distinct substrings (q=1). The q=1 case here is the previous fully dynamic length profile. We use the same exact dynamic suffix array and persistent string primitives, periodic endpoint cover and virtual-row update infrastructure. This supplement **does not** extend the occurrence-threshold result to long copy-paste duplication: the retained run multiplicities then need not agree, whereas the transfer in §4 below requires a one-to-one correspondence of retained rows. In particular one should not assume that duplication changes the sets of high-frequency substrings by only a few items.

## 1. Generalized PLCP for the t-th lexicographic predecessor

As in the main note append a unique smallest sentinel, writing S=T\$ of length N=n+1. Suffixes of S are distinct. For an integer t≥1 and suffix at text position i, define P_t[i] to be the LCP of this suffix with the suffix t positions earlier in the lexicographic order if such a predecessor exists, and 0 otherwise. As before P_t[N]=0 because the singleton sentinel suffix is first. Use the cyclic indexing convention P_t[0]=P_t[N] only for a telescoping algebraic identity. It does not change the suffix comparisons.

For every BWT run R of length m and every slot j in [1,min(t,m)], let i be the text position of its jth suffix. Define two run-slot numbers:

    u_{R,j,t} = LCP(this row, its global t-th preceding row), or 0 if there are fewer than t rows before it;
    v_{R,j,t} = LCP(this row, its t-th preceding row of the SAME color), or -1 if there are fewer than t preceding rows of that color.

These definitions also apply to an arbitrary active subfamily of the suffix rows: "preceding" means in that active family's global or color-filtered sorted order. They make sense even though that intermediate family need not be a suffix array of a real text.

For a full family, rows at depth j>t inside a run have at least t immediately preceding rows with the same color. Applying LF (prepending this ordinary color character) sends the entire interval of t+1 rows to an adjacent interval among suffixes starting with that character. Thus

    P_t[i] = P_t[i-1]-1

for every row at run depth >t. Such a reducible row never has position i=1 since the sentinel color is unique. Conversely, for the first min(t,m) slots that we explicitly record,

    u_{R,j,t}=P_t[i],     v_{R,j,t}=P_t[i-1]-1.

The second equality follows by LF on all earlier rows of its color in the filtered order. If at least t such rows exist, their corresponding t-th predecessor after LF is the suffix obtained by prepending the same color to the selected t-th color predecessor. The LCP increases by one. If fewer than t color predecessors exist, the t-th predecessor of suffix i-1 in the global order either does not exist or starts with a *different* character; in both cases its P_t value is 0, so v=-1. If i=1, its color is the unique sentinel, so there is no earlier same-color row and v=-1=P_t[N]-1. If i=N, its suffix is lexicographically first and u=0; its color likewise has no prior row, so v=-1, consistent with this suffix's preceding text coordinate. There is no use of cyclic suffix matching across the sentinel.

Let h_t(k)=#{i:P_t[i]=k}. The same telescope as for t=1 gives, for all k≥0,

    h_t(k)
      = sum_i ([P_t[i]≥k]-[P_t[i-1]-1≥k])
      = sum_{R,j≤min(t,|R|)} ([u_{R,j,t}≥k] - [v_{R,j,t}≥k]).

The first equality uses the cyclic reindexing, the second the cancellation of every row at run depth >t. Consequently for all k≥1,

    W_t(k) := #{i:P_t[i]≥k}
      = sum_{R,j} (u_{R,j,t}-k+1)_+ - (v_{R,j,t}-k+1)_+ .     (1)

Define W_0(k)=n-k+1 for 1≤k≤n, the number of length-k substring occurrences; set W_0(k)=0 for k>n. For t≥1 the right side is automatically zero when k>n.

## 2. Exact occurrence-threshold profiles

For any ordinary length-k string P occurring in T, its suffix-array prefix interval has f=occ_T(P) consecutive rows, all with ordinary length at least k. Within this interval the number of rows whose t-th lex predecessor remains in the interval is exactly max(f-t,0). This gives

    W_t(k) = sum_{P : |P|=k and P occurs in T} max(occ_T(P)-t,0).

For each positive integer q, subtracting two consecutive t-values therefore yields

    d_{k,≥q}(T)=W_{q-1}(k)-W_q(k).                              (2)

In particular for q=1 the first term is W_0(k)=n-k+1, recovering the ordinary length profile formula. For q≥2 both terms use (1), a difference of signed hinges. The exact-frequency-q profile is d_{k,≥q}-d_{k,≥q+1}. Summing over k≥1 gives total distinct substrings at the threshold: each hinge (u+1-k)_+ contributes tri(u)=u(u+1)/2 for u≥0, and zero for u=-1. A single t therefore requires only a sum of triangular values and the same ordered value multisets as in the main note, for scalar counts and a point query at any specified length.

To maintain the maximum d_{k,≥q}/k, use exactly the prior prefix-affine upper-hull structure on integer k∈[1,U] for the hinge differences in (2), for a declared maximum U≥all text lengths. For q≥2 the extended function vanishes beyond n and is nonnegative on the actual interval, so including k>n cannot increase this maximum. For q=1 use the previous affine baseline n-k+1, which is nonpositive beyond n, and handle the empty text directly. A change to one u/v slot gives O(1) prefix affine updates to that hull, all polylogarithmic time. Thus the only new issue is maintaining the generalized run slots dynamically.

## 3. Why no generalized recorded predecessor can lie within its own run

For a recorded slot j≤t of run R, its t-th global predecessor, if present, is strictly before R because only j-1<t rows precede it in R. It may be a different color; if it is the same color, it belongs to a separate run with at least one different-color row between them.

The same statement holds for its t-th predecessor in the color-filtered order: fewer than t earlier rows of R are available, so a predecessor if present must come from an earlier run of that same color, and there is a different-color separator run.

Thus every nontrivial u/v compares two rank slots in different runs, with a different-color witness between the two if their colors happen to agree. This is the exact reason that within-run same-color LCPs (which can change substantially after editing) are irrelevant.

## 4. Transfer between two retained families: preserve slot-indexed cross-color LCP

The periodic endpoint cover from the main length-profile/cut-paste note removes O(sqrt(n+1)) rows before and after an actual edit such that every retained row has a corresponding old/new row with the same color, and every retained cross-color comparison has the same LCP and the same order. For this supplement we use it only for single-character edits, rotations, and cut-paste, so the retained rows really are in bijection. Every monochromatic run then corresponds between the retained old/new families with identical membership labels and identical **length**. Run order and order of consecutive runs of the same color are preserved. The remaining possible change is the internal order of a run.

**Lemma (slot invariance).** Under this situation every pair of rank slots in different runs has the same LCP before and after the edit.

Proof. Fix one run R of color a. Consider any two of its row labels x,x' that invert their order between the two retained families. For every outside row z of a different color, either z is before both or after both, since no differently colored row lies inside R. If z is before both, in increasing lex order the LCP with z is nonincreasing, by the standard lex-prefix interval property. If z is after both, the LCP is nondecreasing. In either case, the original order of x,x' gives one weak inequality between their LCPs with z, and the reversed order after editing gives the opposite inequality. The two cross-color LCP values are unchanged on the corresponding labels by hypothesis. Hence they must be equal:

    LCP(x,z)=LCP(x',z)  for every retained z of a different color.

The internal reordering in R is a permutation of its labeled rows. Sort one order into the other by adjacent swaps of inverted pairs (e.g. insertion sort on the target order). Each inverted pair has an identical cross-color LCP profile by the above argument. Exchanging these rows therefore leaves every cross-color LCP *by slot* unchanged, rather than just preserving its multiset. Perform this thought experiment for each run; since each pair of swapped labels agrees with every outside different-color label, swaps already performed in another run cannot invalidate the property. Thus between two differently colored runs the LCP matrix indexed by positions within the two runs is identical before and after the edit.

For two separate runs of the same color and slots x,y in them, choose any intervening different-color slot z. In the sorted order x≤z≤y, LCP(x,y)=min(LCP(x,z),LCP(z,y)). Both terms on the right are now determined by distinct-color slot pairs and are preserved. This proves the lemma. It does not assert preservation of same-run same-color LCP, and it does not require row labels to retain their internal order. End.

The ordered run lengths and run colors determine, for every recorded head slot j≤t, which run and which internal slot contains its t-th global predecessor and its t-th same-color predecessor, or that no such predecessor exists. By §3 these refer to different runs whenever they exist. The lemma therefore gives preservation of **every individual recorded term indexed by (run,slot j,t)**. We can transfer the entire collection of generalized run contributions without comparing reordered same-color suffixes or updating their labels. The representation stores per-run slot ordinals, not permanent identities of the rows occupying those slots.

This proof explicitly needs a bijection on retained rows (so that run multiplicities agree). Long block copying does not satisfy that condition, even though it preserves the ordinary u/v run-pair statistic, and is excluded from this supplement.

## 5. O(t) affected recorded slots per virtual row insertion/deletion

As in the main length-profile proof, maintain a run list, same-color lists, representative search trees (keys compared by actual suffix rank), and snapshot active rank/select/color-count queries with the virtual exclusion structure. These support polylogarithmic selection by active rank, and by rank filtered to one chosen color, via counting and binary search. A run's actual first/last active ranks need not be permanent. Its j-th active row can be retrieved by selecting within its active-rank interval. Its length is the count of active rows therein. Finding the run containing an active row and its slot j also takes polylogarithmic time via the representative tree and active counts. This can be done both before and after a virtual row change.

Insertion or deletion of a single row modifies, splits, or merges only O(1) local run handles exactly as in the t=1 structure. Recompute **all recorded slots** for these affected old and new local runs, at most t slots per run. Remove their old contributions and add new ones using the exact active predecessor-query definitions of §1. The local run identification is independent of t. This also covers all changes in which slots are recorded because the first min(t,|R|) boundary moves or the run disappears.

For every other surviving run, neither its membership nor its internal ordering changes during this one virtual operation, so its recorded row identities and slot numbers are unchanged. Among these rows, the identity of a global t-th predecessor can change only for the next t rows after the inserted/deleted row's position. Similarly, its t-th same-color predecessor can change only for the next t rows of the altered row's color in the filtered sequence. Identify these O(t) rows using active selection and color-filtered selection in the old and new snapshots, and retain only their recorded slots in unaffected runs. Recompute those slot contributions. All other slots have exactly the same two predecessor identities and hence the same values. If a predecessor becomes absent or becomes available at the beginning of a list, this is necessarily among those same next-t rows; the constants 0/-1 are therefore also correctly updated.

An implementation may first gather the before/after affected sets, storing stable row IDs for untouched run handles and slot numbers for local rebuilt handles; suppress duplicate slots. The rank/count oracle is evaluated in the correct active family on each side. Removed slots need only their cached old contribution; a surviving affected slot subtracts that cached value once and then adds its exact new value. Slot arrays in local changed runs are reallocated/truncated in O(t) time. For unaffected runs, use their current ordinal to access the cached slot record. There is no need to recompute entire additional runs merely because one of their slots is among the t following rows.

Consequently a virtual insertion/deletion costs O(t) times polylogarithmic overhead for active rank/color-select, run searches, LCE, and numeric multiset/hull modifications. The total number of stored recorded slots for one t is

    sum_R min(t,|R|) ≤ number of active rows ≤ n+1,

which yields soft O(n+1) storage per t (not O(tn) as a looser bound would give). The affine breakpoint/hull structure for (1) or a constant number of such t statistics has soft-linear live and epoch storage, by the main length-profile proof.

## 6. Putting the statistics together

Build the initial run structure and generalized recorded slot values with a static suffix-array sweep and the t-th predecessor/color predecessor queries; the number of recorded slots is O(n). For a real permitted edit first construct the O(sqrt(n+1)) periodic cover, virtually remove the selected old rows, execute the text edit, transfer the run-slot data unchanged using Lemma §4, and restore the selected new rows. Use the deterministic dynamic suffix array of Kempa--Kociumaka (2022) for substring movement and single-character changes, and the persistent text/string primitives from the main note. The active exclusion counts, order rope for representative mapping, affine hull maintenance and garbage/epoch bounds remain unchanged.

For a requested q, maintain t=q-1 and t=q, interpreting t=0 directly by the length baseline. There are O(sqrt(n+1)) virtual operations, each soft O(q), yielding soft O(q sqrt(n+1)) worst-case update time. Numeric queries are polylogarithmic. To maintain all thresholds through Q, each t≤Q is updated independently and one may store a separate difference-profile hull for each threshold; one slot change updates at most the two consecutive differences using that t, not Q different hulls. Summing the per-t O(t) costs gives soft O(Q² sqrt(n+1)) update and soft O(Q(n+1)) space. For fixed threshold exact-frequency counts one additionally includes t=q+1; the same asymptotic bound holds. Outputting every length or every string is of course not a constant-time query and incurs its output size.

## 7. Checks, references and limitations

Independent small checks:
- All nonempty binary words through length 9, every t=1,...,min(5,N): 5,088 word-threshold pairs and 46,012 histogram identities matched direct generalized PLCP enumeration exactly.
- 4,500 random common-block rearrangement instances with no duplication, thresholds t=1,...,5: 22,500 comparisons of the full ordered (color,slot,u,v) retained statistic, comprising 216,025 recorded slots, all identical under the periodic cover.
- 4,000 random colored sorted families with one virtual inserted row; direct statistic recomputation found no affected recorded row outside the old/new local head slots and next-t global/color-filtered successors. Deletion is the reverse operation for this check.

These tests are sanity checks, not substitutes for the proofs. In particular they do not assert the unsupported copy-paste extension.

Relevant prior art: Pissis, Shekelyan, Liu and Loukides, *Frequency-Constrained Substring Complexity*, SPIRE 2023, https://doi.org/10.1007/978-3-031-43980-3_28, introduces the length-by-frequency-class function (including the single-string occurrence-frequency setting) and studies static/document-indexed computation. Our object is a threshold special case of their definition; we do not claim to introduce it. The new contribution is dynamic maintenance under arbitrary internal edits and cut-paste. Differences of two threshold profiles also give frequency classes [a,b], with cost depending on the larger maintained threshold. We did not find this exact dynamic theorem in a targeted prior-art search.

Main technical sources: the ordinary irreducible PLCP recurrence, the static substring-complexity analysis of Fischer et al. (arXiv:2610.39482, https://arxiv.org/abs/2610.39482), the dynamic suffix array and its cut-paste interface (Kempa--Kociumaka, STOC 2022, https://arxiv.org/abs/2201.01285), and the periodic endpoint cover of our December 27 block-movement proof inspired by Inenaga's December 2026 BWT result. No claim is made that ordinary t=1 substring-count formulas or known aggregate scalar maintainers are new. The generalized predecessor/slot invariance and dynamic occurrence-threshold profiles are the proposed extension; a full independent novelty search for this exact threshold problem should accompany any public manuscript.

