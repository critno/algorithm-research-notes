# Dynamic internal prefix-chain Boolean endpoint counting: deterministic square-root block reduction

This is a fully dynamic text extension of the static capped representative counting oracle in static-bordered-prefix-online-range-count.md. It does not maintain dynamic suffix tree heavy paths. All per-block suffix trees are immutable snapshots rebuilt on local edits; crossing matches are handled only through exact dynamic LCE/IPM.

## 1. Problem/model/theorem

Maintain current string T of length n≤N over polynomial integer alphabet under point substitution, insertion, deletion. Query an arbitrary nonempty internal pattern P=T[p:p+t) (or immutable exact handle, explicit input read separately), current endpoint interval [a,b), and start constraint k>q. Return

  Q(P,a,b;q)= #{j∈[a,b): some k>q, k≤j, and T[k:j+1) is a nonempty prefix of P}.

If want occurrences wholly contained in [a,b), take q=a−1; otherwise q is independent and starts may precede a. In particular fixed-left bordered-prefix count for interval [l,r) is Q(T[l:r),l,r;l): a proper border starts strictly later than l. Multiple matching prefixes ending at one position count once, not multiplicity. Empty P or interval gives zero. Clip q to the possible text positions, q≥n−1 gives zero.

Assume deterministic exact dynamic-string PILLAR backend of common-string framework supporting LCE, comparison, exact content handles and IPM (pattern vs fragment length<2|pattern|), each polylog N time and near-linear total space. Its own point edits cost polylog N, inherited amortization explicitly if backend uses epochs. The static per-block prefix endpoint oracle proved previously has O(s log⁴(s+2)) construction, O(s log³(s+2)) words, O(log³(s+2)) query for arbitrary cap t and start threshold. Only its static version used here.

For parameter 1≤B≤N, deterministic
 - text point update O(B log^{O(1)} N) time (local static rebuild worst-case, backend/space epochs may be amortized);
 - arbitrary query O((n/B+1) log^{O(1)} N);
 - N log^{O(1)} N active/total space and preprocessing under the same backend model.
Taking B=ceil(sqrt N) gives balanced Õ(sqrt N) edit and query. No conditional optimality claim; the goal polylog both remains open. No shared block copies. Forward noncopying cut-paste of constant fragments can also be supported with O(B polylog) local boundary block rebuild, because order tree move of intact block snapshots preserves contents and query uses current ranks; this is optional.

## 2. Maintain immutable block indexes

Partition current real positions into consecutive blocks of length B/2..2B (round appropriately for small B and allow sole short block). Global balanced sequence tree of blocks stores lengths; find containing block and rank translations in O(log N). Each block holds its own static text snapshot, suffix array, LCE and static prefix endpoint-count oracle. Their input is exactly the characters in that block, no unknown exterior text. Also maintain the global exact dynamic-string backend for current text T; synchronize point edits. Stable real leaf handles optional, positional blocks can be found by prefix sizes. On point edit rebuild affected block index from its actual O(B) chars. If overflow or underflow, split/merge/rebalance with one neighbor by standard size hysteresis; at most two blocks' total O(B) chars rebuilt. All unfinished query temporary data discarded; old local static arrays can be freed wholesale. A new block index takes O(B log⁴ N), so local cost worst-case even without charging a split/merge amortization. Balanced block tree updates O(polylog).

Total static index space sum over blocks O(n log³ N), initialization O(n log⁴ N); plus exact backend and dynamic ordered blocks. If N varies adapt by capacity doubling/shrinking with rebuild, standard amortization; if fixed N, no global static rebuild. Underlying exact backend's own epoch space bound may require counting handle operations; charge query-created transient handles or release them as in common exact string theorem. No historical block indexes retained after replacement.

## 3. External prefix chains inside a single static block

Given immutable block X and arbitrary current internal pattern handle P (may be edited elsewhere or longer than X), find suffix X[r:] with maximum LCP length L with P. Binary search P in block suffix array with exact cross-handle comparison/LCE; a longest match is one of lexicographic predecessor and successor. Proof: all suffixes sharing any prefix form one contiguous lexicographic interval, so if a suffix shares prefix of length L with P, at least one immediate neighbor shares it (unless P itself found). This uses O(log N) exact comparisons/LCE, each polylog. Treat empty block/text no match; cap L≤t, suffix end.

**Local equivalence:** for every occurrence entirely inside X of some nonempty prefix of P, its length≤L by maximality. And P[:L] equals X[r:r+L), so its occurrence is exactly an occurrence of a nonempty prefix of representative X[r:r+L). Conversely all such representative-prefix matches are genuine P-prefix matches. Therefore the static oracle of X answers Boolean endpoint counts in any local endpoint subinterval with local start k>q, using representative r and cap L. No need to list prefixes or match positions. If L=0, return zero. This works even when P is not a substring of X or when P changes at many positions relative to an earlier time. Physical endpoints/start threshold translate by subtracting global block start; additionally starts must belong to X, inherent in static oracle.

## 4. One crossing cut = one covered endpoint interval

Fix an internal text cut d between characters d−1 and d, and start threshold q. A crossing occurrence starts at k<d, k>q, and has matched prefix length L_k=LCE(P,T[k:]) (capped by t). It can end at any physical character j∈[d,k+L_k). Thus the union of all qualifying crossing endpoints is precisely

   [d,E_d),  E_d=max(d, max_{q<k<d} (k+L_k)).

Counterintuitive but key: every match extending across d supplies every intermediate nonempty prefix ending from d up to its end; all intervals share the same left boundary d. No canonical occurrence assignment needed; eventual query takes a union. Endpoints before cut not included. We need E_d without enumerating starts.

If t≤1, no prefix occurrence can cross any cut. Otherwise group start distances x=d−k into dyadic intervals ℓ≤x<2ℓ, ℓ powers of 2, additionally 1≤x≤t−1 (strict because match must extend beyond d). Restrict candidate starts to integer interval
   L=max(0,q+1,d−2ℓ+1,d−t+1),
   U=d−ℓ.
If L>U skip. Since U+ℓ=d and U−L<ℓ, fragment T[L:U+ℓ) ends at d, length<2ℓ. Use exact IPM on prefix P[:ℓ] and this fragment. It returns all matches k∈[L,U] as a single AP (possibly empty or constant-size explicit set, depending standard implementation; handle each AP if O(1)). Every actual crossing match must be such a candidate, since its first ℓ letters lie strictly before cut or end at cut d. Evaluate those candidates as follows.

### Lemma (maximum extension over one IPM AP)

Let the candidates k_0<...<k_m be an AP of step p and m≥1. Then p≤U−L<ℓ. Prefix P[:ℓ] has period p (two copies overlap). The union of all these matching copies is p-periodic, because consecutive copies start exactly p apart and agree on overlap; their phases align. Compute

   A=min(t, p+LCE(P, P[p:])),
   R=k_0+p+LCE(T[k_0:], T[k_0+p:]).

Here LCE(P,P[p:]) is bounded by finite P lengths, so A is maximal right p-periodic prefix length of P. Similarly R is one-past-end of maximal p-periodic extension at k_0 in global T. Because all matching copies lie in that periodic stretch, R≥k_m+ℓ. For every k_i, the maximal p-periodic right prefix length at k_i is R−k_i: at least ℓ>p letters remain and if R<n, the first p-period violation compares T[R] with T[R−p], both relevant to every shifted occurrence. The p-letter phase is common, equal to P[:p], since all k_i match P[:ℓ].

If A≠R−k_i then
   LCE(P,T[k_i:])=min(A,R−k_i).
Indeed, both sides agree with the same finite periodically repeated p-block up to the smaller boundary, and at the smaller boundary the corresponding string terminates or violates the p-template while the other side still follows it. If A=R−k_i, they may continue nonperiodically together beyond the shared boundary; evaluate their actual exact LCE. There is at most one such candidate k_i=R−A, test membership in AP by arithmetic. Thus a maximum endpoint over ALL candidates is obtained by
   max( min(k_m+A,R),  (R−A)+LCE(P,T[R−A:]) if equality candidate exists ).
The first term is the maximum over k_i of k_i+min(A,R−k_i), monotone in k_i, and remains a valid lower bound for the equality candidate even if it extends farther. If AP has single member, simply exact LCE at that start; no period needed. For empty skip. Endpoint cap t inherent via bounded LCE; R≤n. Candidates whose extension ends at or before d contribute no crossing and can still be included under max with d.

Thus E_d is computed with O(log N) IPM queries and O(log N) additional exact LCE/arithmetic, deterministic polylog. This avoids having to enumerate all exact prefix-suffix matches. If block boundary d is near query endpoints or q, same formula; if q≥d−1 skip. For finite-end patterns near their own suffix boundary, bounded A handles termination exactly. Overlapping pattern/text is allowed by exact LCE. t=1 case no dyadic group.

## 5. Whole query: subtract crossing union, ask local blocks

Let global start lower bound q+1; if q can precede endpoint range a by very far, crossing matches whose starts precede a may cross cuts before a. To preserve correctness, enumerate every block boundary d in [max(1,q+2),b) (or simply all O(n/B+1) cuts) and compute crossing interval [d,E_d), intersect with endpoint target [a,b). Ignore empty; form ordinary union C by sorting interval endpoints/merge, count |C|. Enumerating cuts before a is important for arbitrary independent q: an occurrence starting earlier may cross a prior cut and end inside [a,b). For ordinary internal occurrence count q=a−1, cuts ≤a never cross with allowed starts, so only cuts inside query span need consideration.

For any endpoint j in C, at least one prefix occurrence with k>q crossing a block boundary exists; count it once regardless of multiple cuts. Conversely every prefix occurrence covering endpoint j that is not wholly in one block crosses some block cut d≤j; its endpoint belongs to that cut's interval C. Hence for endpoints outside C, all possible matches (if any) are wholly in the one block containing j. Split [a,b) minus C into local subintervals at block boundaries. There are O(n/B+1) such subintervals total, because C is union of at most #cuts intervals, and #block boundaries also O(n/B+1). Calculate local representative once per block if many residual segments. Use §3 static query in each residual subinterval, translated q and cap L. Add all local Boolean endpoint counts plus |C|. Disjoint endpoints by construction, no double counting from multiple prefixes/overlapping occurrences. If all q-valid starts outside/after local block, static start threshold naturally returns zero.

Query work O((n/B+1)·[log N dynamic IPM/LCE + log N cross-handle binary search comparisons + log³ N static range query + sorting overhead log N]); if dynamic primitive cost τ=log^{O(1)} N, bound O((n/B+1)(τ log N+log³ N)) deterministically, aside from backend's stated amortization. This is a complete parameterized tradeoff; no hidden dependence on number of matching prefix endpoints or long match lengths. For simple polynomial-log backend τ=O(log N polyloglog N), the displayed overhead is O(log³ N) up to polyloglog factors.

## 6. Connections and limitations

- The fixed-left bordered-prefix benchmark is a direct special case. The generic Boolean aggregate is "at each endpoint, any of the nested prefix-dictionary words matches", not the earlier globally weighted arbitrary dictionary incidence total. It is not subject to the same ISAAC19 dynamic arbitrary dictionary OMv lower without a new reduction.
- A simple OMv reduction using one active character per column and row patterns would require realizing arbitrary bipartite matrix as suffix-prefix overlap incidence. This is a distinct combinatorial obstacle: known general upper bound on overlap-label readability is exponential in maximum degree, not guaranteed polynomial (Chikhi et al., 2016; HUB graphs literature; see https://arxiv.org/abs/1504.04616 and https://arxiv.org/abs/1805.04765). Do not infer an OMv lower from this reduction unless polynomial-size gadget proven. Nested path labels are much more restricted than arbitrary pattern dictionaries.
- The cut lemma also explains a path to future dynamic improvements: concatenate adjacent fragments, the contribution crossing their common cut is a single initial interval of right endpoints. One can evaluate parent count as left count + right count with that initial covered interval removed + its length. Pure binary rope recursion would still visit Θ(n) leaves; building the static oracle per square-root block avoids this and is the current complete guarantee. Maintaining all large-block prefix-chain query summaries cheaply is unresolved.
- Optional noncopying rearrangement: cut-paste along arbitrary constant many boundaries, split affected boundary blocks (and merge if underfull) and rebuild each O(B). Move intact blocks using sequence split/join, reuse all their static indexes (they depend only on internal content), update exact backend. All crossing cut queries use new global positions and current string, so no stale occurrence map. This supports forward noncopying rearrangements with O(B polylog) update. Arbitrary persistent block copy causing many actual occurrences, or arbitrary reverse block, not claimed in theorem; reversed blocks might require dual index plus careful global dynamic backend.
