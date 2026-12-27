# One context-order index for AC, suffix automata, suffix trees, Lyndon arrays, periods and runs

Research scope: a genuinely shared data structure and several exact aggregate lemmas, not a claim that one classical string algorithm subsumes all others or that the new implementation beats their best dedicated asymptotic bounds.

## 1. 人话：先把所有状态还原成同一个问题

处理字符串时，真正反复出现的问题是：

> 这个串的某段前缀，和哪些已保存的上下文具有相同的开头？

若关心某位置 j **之前**发生了什么，就把整个前缀倒过来，记 R_j=reverse(T[1..j])。原来的“某个模式结束于 j”，完全等价于“反过来的模式是 R_j 的前缀”。把所有 R_j 进行字典序排序，任何给定前缀命中的上下文必然是一个连续区间；区间之间的公共前缀用相邻 LCP 的 RMQ 就能查询。

同一棵上下文前缀树（或其字典序区间视图）产生两个投影：

* AC：标记“是某个字典词前缀”的节点。失配时找最长标记祖先（failure），输出是词尾标记祖先。
* SAM：标记真正的文本结束位置。节点对应所有含此前缀的结束位置集合；沿没有分支/终止的边集合不变，于是压成 SAM 状态，取最深代表。后缀链接就是这个压缩树的父亲；clone 正是插入一个新反向前缀时分裂一条旧边。

两者都在做“追加一个字符后重新定位”：原串加字符 c，反向上下文就前面加 c。但 AC 的投影找最近合法标记祖先，SAM 的投影压缩等价结束位置集合，常可取更长代表。这是本质区别。

若关心某位置 **之后**发生了什么，就保存正向后缀（用相同结构反向建）。按文本位置排列它们的字典序，Lyndon 数组就是 next smaller suffix，用单调栈/区间最小值结构；若关心周期，就比较错开 p 位的两个上下文最长相同部分（LCE/反向 LCE）。Runs 定理只负责以两种字母序的 Lyndon 根挑出少量候选 p，底层仍是同一 LCE。无需把 Lyndon 强行解释为 AC/SAM 的状态。

## 2. Precise common state universe

Let H be a finite prefix-closed set of original strings, viewed as the distinct nodes of a labelled rooted forward trie (epsilon always included). Put R(H)={reverse(W): W in H}. Thus the reversed contexts form a set closed under deleting the first symbol. Every construction operation is of the form insert a new context cX with existing tail X, or delete a context cX which is a leaf of the forward trie (no other remaining context needs it as a tail). Multiple source collections can share context strings, with independent positive multiplicities and marker colors.

The **context order** is the lexicographic order of R(H), with shorter proper prefixes preceding extensions. The complete prefix universe is every prefix of some reversed context. A locus is represented by an existing context ID and a length <= its length; two loci represent equal words iff their lengths agree and LCP of their representative contexts is at least that length.

For a word U, define I(U)={C in R(H): U is a prefix of C}. It is a contiguous interval in context order. For any endpoint marker color, the marked contexts in I(U) form an interval in their color-specific subsequence. Two intersecting nonempty support sets lie on one ancestor chain; disjoint branches give disjoint supports. These are elementary prefix properties independent of the particular alphabet.

All implementations below are deterministic exact, comparison-based with word-sized counters. M denotes number of current distinct forward-trie prefix nodes; multiplicities or text-position lists have additional natural size if kept.

## 3. One actual algorithm: dynamic context order with adjacent LCP

Store the lexicographic sequence of distinct contexts in an augmented balanced sequence tree (implicit treap with expected time if randomized, or deterministic balanced tree). Each element holds its LCP with its predecessor. Augment nodes with min LCP and subtree size, and parent pointers to access coordinate ranks. Between any two existing contexts, LCP is the minimum adjacent LCP along the sequence interval. This is exactly the standard suffix-array RMQ identity but applied to an arbitrary set of strings.

For each first character c maintain an ordered set L_c of tails X for which context cX exists, with a pointer to cX. Comparisons of X are just comparisons of their ranks in the global context sequence. Existing relative order never changes when other contexts inserted/deleted; a balanced-tree comparator consulting current rank is therefore valid. With ordinary rank queries O(log M), the per-character set search is O(log² M). Using a standard order-maintenance list for constant-time rank-order comparisons can improve the comparison term, but not required.

**Insert cX**, with tail X already present:
1. If (c,X) exists, just update multiplicity/markers.
2. Locate predecessor/successor of X in L_c, yielding lexicographic predecessor/successor of cX within the c-group. If missing on one side, use extreme endpoint of adjoining first-character group; the empty context precedes all nonempty contexts.
3. The LCP of cX with a neighbor cY is exactly 1+LCP(X,Y), computed from the existing sequence RMQ. For a different first character it is zero; no scan of X, no general dynamic string oracle.
4. Insert the context into the global ordered sequence, replace its old adjacency by the two new known LCPs, and add it to L_c.

**Delete context cX** (only when no remaining context depends on it as tail and all its marker/endpoint counts vanish): delete it from L_c and the global sequence. If it had neighbors P,Q, their new adjacent LCP equals min(LCP(P,cX),LCP(cX,Q)). Other LCP values remain unchanged. Delete marker events and auxiliary state references before freeing the endpoint.

This supports deterministic O(log² M) amortized time per leaf-context insertion/deletion, O(M) words, exact pairwise LCP in O(log M). A locus's context interval is found by seeking the nearest adjacent LCP below its length on each side of its representative (tree min descent or simple binary search with RMQ). Lexicographic comparison of two loci uses LCP and their lengths, or the context rank when the first mismatch occurs before both lengths. No letter-string scanning.

This genuinely shares construction, not merely vocabulary. It is a simple alternate implementation of implicit right-to-left suffix-tree extension and colored predecessor machinery; do not claim the known Weiner/DAWG relation or fastest dedicated construction as novel. The dynamic dictionary matching literature already has better specialized bounds: e.g. Hendrian et al., “Efficient dynamic dictionary matching with DAWGs and AC-automata,” TCS 792 (2019), 161–172, DOI 10.1016/j.tcs.2018.04.016, arXiv:1710.03395. MFCS 2026 “Smallest Suffixient Set Maintenance in Near-Real-Time,” https://drops.dagstuhl.de/storage/00lipics/lipics-vol386-mfcs2026/html/LIPIcs.MFCS.2026.86/LIPIcs.MFCS.2026.86.html, §3, already describes implicit Weiner-link queries and near-real-time right-to-left suffix tree construction.

Optional explicit compact-trie layer: construct the compressed prefix trie of the contexts, retaining every terminal word even if unary. Inserting one new distinct context creates at most one terminal node and one edge-split/branch node. Use its maximum LCP with lex neighbors, locate that prefix length along a chosen neighbor path by weighted ancestor, and split the edge if implicit. Deletion removes a terminal marker and at most one redundant branch/unary node. A context's character at arbitrary offset can be found from its forward-trie tail chain using a standard dynamic level-ancestor tree (or a simple binary-lifting table at extra O(M log M) space). The compact trie can be maintained in O(log² M) amortized time and O(M) words with dynamic trees/Euler order. It is not necessary for the basic automaton navigation below, but facilitates path aggregates in Section7.

## 4. AC as projection to dictionary markers: no explicit failure graph needed

For a dictionary D, mark precisely the contexts reverse(P) with P a prefix of some dictionary word. This color is tail-closed, so stores all original forward-trie prefix states; optionally a union of text and dictionary contexts is maintained. Mark complete dictionary words separately (weights can be multiplicities).

For AC state P, reverse R:
* failure(P) is the longest proper suffix of P which is a prefix of some dictionary word. In reversed coordinates, exactly the deepest dictionary-prefix marked proper ancestor of R.
* outputs(P) are dictionary-terminal marked ancestors of R, including R if marked.
* To append character c while the dictionary is unchanged, locate longest available prefix of cR in the context trie and then select its deepest dictionary-prefix marked ancestor. This is exactly the AC go transition: any nonempty legal next suffix is Qc, where Q is already a dictionary prefix suffix of the prior processed text; Q cannot be longer than the old longest prefix-state P. Thus it suffices to match suffixes of Pc. This fact relies on prefix closure of the legal states, not an arbitrary set of marks.

The query for cR, if not stored as a context, does not need actual construction. Find its nearest lexicographic neighbors by the c-group tail order around R. LCP with cY is 1+LCP(R,Y). Their maximum gives the longest available prefix locus. If use the full current stream context C instead of only old AC state, direct marked-ancestor projection gives the current matching state after interleaved dictionary edits; retaining only the old AC state is NOT sufficient after a dictionary change that introduces a longer potential match in old history. The shared index can store all current-stream prefix contexts if that extra space is acceptable. Without storing history, a reset/rescan or a dedicated online-dictionary algorithm is needed.

### Marked ancestor with sequences rather than LCT

Every marked word U in reverse coordinates defines a laminar lexicographic interval [U,U infinity), where infinity is a conceptual symbol larger than all ordinary letters. Maintain two ordered bracket events at those keys: +1 on open, -1 on close. These intervals are nested precisely when one word is a prefix of the other; otherwise disjoint. Endpoint comparisons need only context LCP and ordinary rank: if neither word prefixes the other, their first differing letter decides; if nested, the shorter's open precedes both longer events and its close follows both. Root interval covers all.

For a query locus W, prefix bracket sum before/at W equals the number of marked prefixes of W. The deepest marked prefix is the last unmatched opening of that event prefix. A balanced bracket-sequence tree stores subtree total and min/max prefix balance; using a split at W and searching the last position where balance is current balance−1 finds the corresponding opening in O(log M) structural work (every intermediate integer balance occurs because ±1 events). Lex comparisons cost O(log M), so time polylog. To obtain failure of an exactly marked R, stop before its opening; to output terminal matches, query terminal-color bracket tree, report all unmatched openings (output-sensitive, O(k log M) elementary implementation). Multiplicity count can be a weighted bracket sum; nearest marked uses a separate indicator tree or mark only once per word.

This is one ordinary dynamic ordered-sequence primitive. No explicit failure/output update is required even if one inserted pattern would change many explicit failure links. Dictionary word insertion/deletion of length m processes O(m) forward-prefix contexts and mark updates, thus O(m log² M) amortized (suppressing duplicate trie states). This is not the best known dedicated dynamic dictionary matching bound; it gives the shared interface.

## 5. SAM as quotient by support, same order and same tree

Use a tail-closed color of active text contexts. For one string T, include all R_j=reverse(T[1..j]), j=0..n, and color each with its end position j; the empty context is included as position 0. For a forward trie of dictionary strings, use each distinct prefix node as an endpoint (or give it positive multiplicity when counting document occurrences). For a nonempty original word W, the support of reverse(W) is exactly its set of endpoint nodes where W occurs as suffix. Extending W by c moves those matching endpoints along the forward c-edges, so equality of support sets is a transition congruence. The endpoint color must be tail-closed for this argument; arbitrary selected end positions do not necessarily yield a SAM congruence.

In the prefix universe of reversed contexts, all loci on a compact-tree edge have the same support set; a branch or terminal creates a new set. Therefore the states of the endpos automaton are precisely the nodes of the text-color compact prefix trie, and a state represents all word lengths in (parent length, its length]. The canonical representative is longest in the class, i.e. deepest reversed prefix with that support. It is the LCP of the first and last matching text endpoints in lex order, with the same support; if one endpoint, take that endpoint. This is the conventional SAM/Weiner-link correspondence of the reverse suffix tree (see “Linear-time computation of DAWGs, symmetric indexing structures, and MAWs for integer alphabets,” TCS 2023, https://www.sciencedirect.com/science/article/pii/S0304397523004061). On a general trie this is the generalized endpos congruence; do not assert it is always the minimization of every possible acceptance-language DFA with different chosen final-state semantics.

**Transition on c.** Let R be canonical reversed representative. In the c-group restricted to active text endpoints cX, find the set of tails X whose context strings begin with R. This is a range search in L_c over R's lex support interval. If empty, the SAM transition is absent. Otherwise first/last matching endpoints cX determine by LCP the canonical longest representative of the cR support class. This works even if cR itself is not a stored endpoint.

**Suffix link without explicit tree.** Suppose R's support occupies first...last text endpoints in color order. The longest shorter prefix with strictly larger support is reached by taking the larger of LCP(first, preceding outside text endpoint), LCP(last, following outside text endpoint), with absent outside endpoints interpreted as zero/root. Any new support endpoint is outside the interval, and the nearest outside neighbor on its side maximizes common prefix. The resulting locus is the canonical parent branch in the text-color compact trie. Reverse back to get suffix-link word. Root has no proper suffix-link; inclusion of empty text endpoint ensures any nonempty state has an outside endpoint.

**Clone.** For one text append, add its new longest reverse endpoint. In the text-color compact trie this creates a new terminal leaf and, iff insertion is inside an old compressed edge, one branching split node. The split node is exactly the SAM clone, since prior equal-support lengths below and above the split now have different supports. Standard explicit SAM edge redirection is replaced by an implicit recalculation of the c-group interval on demand. In arbitrary forward trie leaf insertion, the new endpoint can also be a prefix of an existing endpoint (creates a terminal split rather than a new leaf), but still O(1) state-topology changes; no automatic claim that the textbook single-string extension pseudocode applies unchanged.

**Occurrence queries.** Endpos/support set is a color-order interval. Count, min/max endpoint position, or aggregate marked endpoint weights are ordinary augmented sequence range queries. General position-restricted occurrence counting requires extra two-dimensional range structure (lexical context interval versus positions) and is distinct. In a generalized dictionary trie, endpoint multiplicity can count one per distinct node or count separate dictionary-document occurrences as positive weights on each context; specify the chosen semantics.

## 6. Lyndon, suffix arrays, periods, repeated-root selection

For a fixed string T, build the same context-order structure in both directions: prepend characters left-to-right into reversed prefix contexts; prepend characters right-to-left into actual suffix contexts. The latter lex order is the usual suffix array of T; the former is the suffix array of reverse(T). LCE(i,j) is RMQ on adjacent LCP of the corresponding contexts. LCS uses the reverse order or reverse-prefix endpoints. No other string primitive is needed.

Arrange actual suffix handles S_i=T[i..] in text-position order. Let next(i) be the first j>i such that S_j<S_i, or n+1. Then the longest Lyndon prefix beginning at i has length next(i)-i. The equivalence is classical (e.g. “Space Efficient Construction of Lyndon Arrays in Linear Time,” ICALP 2020, DOI 10.4230/LIPIcs.ICALP.2020.14), and computing next(i) is literally next-smaller in the rank sequence via a monotone stack. For suffix insertion by prepending a character, all old suffix strings remain unchanged and their next-smaller positions remain unchanged; the new one's next-smaller is a first-position-below-threshold query using a position-order balanced tree with minimum context rank. This gives exact polylog query/updates for longest Lyndon at positions in append-left/delete-left text. A parent tree i->next(i) counts/chooses the Lyndon factors of any suffix (greedy longest Lyndon prefix), with ordinary depth/level-ancestor. This is an easy semidynamic consequence, not an arbitrary middle-edit theorem. For append-right the reverse-text Lyndon counterpart is available; forward suffix ranks can change due to prefix ties, so cannot interchange them casually.

For period p of interval [l,r], test whether LCE(l,l+p)>=length-p. For two equal blocks offset p, the maximal periodic extension is obtained by LCE and LCS across that offset. Palindromic radius similarly compares a forward suffix with a reversed prefix context around its center. For runs, use the classical Lyndon-root lemma (Bannai et al., The Runs Theorem, SIAM J. Comput. 46(4), 2017): select next-smaller-suffix candidates under the two opposite alphabet orders, then extend by LCE/LCS, keeping maximal repetitions and deduplicating. Opposite alphabet order uses the same prefix-tree topology and LCP; only the lexicographic traversal of children is reversed, with terminal-before-children in both orders. Thus both suffix rank lists needed for the runs theorem can be maintained/constructed by the same context-order algorithm; LCE equality itself is independent of order.

The shared primitive is not that the Lyndon tree equals the SAM suffix-link tree. It does not. The former uses text-position order and rank next-smaller; the latter uses lexicographic prefix intervals and support equivalence. Both fit the same endpoint handles, lexicographic order and LCE RMQ. Another useful view: suffix tree is the Cartesian-tree structure of adjacent LCP in lexical order, while Lyndon next-smaller is the Cartesian-tree structure of suffix rank in positional order. The axes differ.

For arbitrary central character edits of a long text, many context strings change simultaneously, and maintaining this full endpoint order explicitly may be expensive. One must use a genuinely dynamic suffix-array/LCE backend (such as KK22) or the separate compressed signature/RLSLP and dynamic Lyndon factorization structures. Do not infer polylog arbitrary-text edits of explicit AC/SAM merely from one-context insertion. In contrast, the forward trie leaf-edit model below really changes one context and admits the claimed efficient updates.

## 7. New aggregate theorem: count edges, MAWs, and repeated factors for a dynamic forward trie

Model: maintain a finite rooted labelled trie under arbitrary leaf insertion/deletion, with distinct outgoing labels at each forward node, integer alphabet. All prefix endpoints are the active endpos nodes. Query its generalized endpos-SAM implicitly (states, suffix links, transitions) and maintain number of SAM transitions and minimal absent words of the factorial language of all trie-path substrings. Polynomial/word-sized alphabet, count absent singleton symbols relative to a specified fixed alphabet universe if required. This is different from explicit DAWG edge updating. TCS 2019 shows explicit dynamic DAWG update can cost Omega(sigma m) over suitable pattern edits; the simple aggregate below never enumerates those changed edges.

Use the compact reversed-context trie layer of Section3; its states are exactly the SAM suffix-link tree. In this section one color comprises all active forward-trie nodes (a combined dictionary/text index can also maintain the corresponding single-color compact state tree), so there are only O(M) states and topology changes are local.

For every nonroot forward node with reversed context cX, put one alphabet-color c point at tail X in the reverse tree. Color c belongs to out(v) of a SAM state v iff at least one such point of color c lies in the subtree of v (equivalently, cX is an active context and X has v as prefix). Maintain per-color sorted lists of these tail contexts in the global lex order. This turns the outdegree d(v) into a colored subtree-distinct-count.

### 7.1 Update only an ancestor path

Insert a point color c at tail X. Among existing same-color points, the deepest common ancestor with X is
 H = max LCP(X, predecessor_c(X)), LCP(X, successor_c(X)),
using whichever neighbors exist. This is an explicit node of the compact prefix trie (possibly root); if no old point exists, use a conceptual ancestor above root. Exactly the states from X upward **strictly below H** did not previously have color c in their subtree. After insertion each gains precisely one outgoing character. Ancestors at or above H already have color c; other states are unchanged. Thus add one to outdegree on that path, and add its number of vertices to the global edge count. Delete a colored point by removing it from the list, computing H from the remaining neighbors, and subtracting one along the same path. A shared-tail same-color duplicate, if weights are used, changes nothing until first insertion/last removal; for distinct forward nodes cX duplicates cannot occur.

Implement root-path add and actual-vertex depth/count queries by standard link-cut/top tree on the compact suffix-link tree. For example, root-path add(X,+1), then root-path add(H,-1) when H exists. Get the total number of changed vertices from depth difference, and query any state outdegree. O(polylog M) time, O(M) words. The LCA/nearest same-color search uses context order and LCP from Section3.

When adding a new endpoint cX, first update compact topology, **before** inserting color c at existing tail X:
* new context leaf has no old colored point in its subtree, degree zero;
* a new split node above old child v has exactly the old colored-point set of v (the new endpoint is not a tail of any old context), so initialize degree d(v);
* inserting a terminal marker at an existing branch changes no tree state topology.
Add degrees of any newly explicit nodes to global edge count, then perform the path color update.
For deleting a forward leaf, remove its c-point first, then remove terminal marker and any redundant unary/leaf nodes from the reverse compact tree. Subtract their maintained degrees. A previously terminal node that stays a branch is retained. Each operation changes only constantly many compact nodes plus one color path. All child references and color lists remain valid because the removed forward leaf is not a tail of any other context.

The path-add identity is familiar in Weiner-link maintenance: MFCS 2026 suffixient-set paper §3–4 already notes path insertion of the new soft W-links and copying the child links into a split node for one-string prepend. Here we use the same mathematical relation in both directions under arbitrary forward-trie leaf edits, and maintain exact aggregate edge count and downstream statistics rather than writing adjacency lists. Do not claim the underlying identity is new.

### 7.2 Minimal absent words count

Let W_v be the shortest original-string representative of a nonroot SAM state v; its length is len(link(v))+1, and its suffix deleting first letter is the longest representative of link(v).

A minimal absent word of length>=2 has form a U b, its prefix aU and suffix Ub present, while aUb absent. Let v be the state of aU. The state of U is different from v (otherwise equal endpos support would give identical b extension feasibility). Therefore the length of aU must be the smallest length in state v, since removing one letter on the left leaves its contiguous length class. Hence aU=W_v and b is an outgoing letter of link(v) absent from out(v). Conversely any b in out(link(v)) minus out(v) yields W_v b absent with both longest proper prefix/suffix present, hence every proper substring is present. This correspondence is bijective. It applies to the endpos congruence of the forward-trie factorial language, not only a single string.

Consequently,
  MAW_{>=2} = sum_{v != root} (d(link(v)) - d(v))
            = sum_v d(v) (children(v) - [v != root]).
Add absent single-letter count sigma-d(root) if the alphabet universe is fixed.

Maintain the second weighted sum in the same dynamic tree. Node coefficient g(v)=children(v)-[v != root] changes at only constantly many nodes per compact-tree split/merge/leaf edit. When updating a coefficient, adjust global F by (new-old)*current degree, found by point query. When adding δ to degrees along a path, adjust F by δ times the sum of coefficients on that path, a cached dynamic-tree path aggregate. New/removed states add/subtract their F term. Thus global exact MAW count has O(1) query and the same polylog update time, linear word space.

### 7.3 Distinct substrings and fixed multiplicity thresholds

The distinct word count is the sum over nonroot states of edge-length differences len(v)-len(link(v)); distinct total word lengths use corresponding arithmetic-series sums. A topology split/merge adjusts constantly many edge terms. For each state let occ(v) be the weighted number of actual endpoint nodes in its support (one per distinct context or positive document multiplicities). It is nonincreasing along root-to-leaf paths, and all strings represented by the state have the same multiplicity.

Adding/removing one endpoint weight changes occ by ±1 on a root path. Initialize occurrence counts on new split nodes by the old child's count before adding the new endpoint; new leaf initially zero. Edge splitting does not change total word-length weights of the old support. For a fixed threshold k, maintain sum_{v != root, occ(v)>=k} (len(v)-len(link(v))). An increment affects exactly the states on its root path with old occ=k-1; these form a single contiguous segment by monotonicity. Locate its endpoints with path aggregate min/max and binary selection, sum edge-length weights there, then perform path increment. Decrement similarly uses old occ=k. Topology modifications adjust constantly many terms. This gives exact count of distinct words occurring at least fixed k times after each forward leaf edit, polylog time and O(1) count. For k=1 it coincides with distinct count; for k=2 it counts repeated distinct words. If multiple k are fixed in advance, update each; arbitrary new k queried later is not claimed. On a single string the multiplicity is ordinary occurrence count. On a shared forward trie use unique prefix-node counts by default; to count document occurrences, each document insertion/deletion updates weights of its m prefix contexts by ±1, for total O(m polylog).

### 7.4 A possible difficult OI problem

Maintain a dynamically growing/pruned rooted trie with alphabet up to 10^9. Operations add/delete a labelled leaf, optionally mark a prefix as a dictionary word. Queries ask for number of minimal absent words of the set of substring factors of all root-to-node labels (or number of implicit SAM transitions), optionally output count of patterns matching a context. M up to 2e5. Explicit generalized suffix automata may have a huge number of changed transitions per operation; the solution is the shared reverse context order, implicit compact trie, per-character colored neighbor, and additive suffix-link-tree path aggregate. The key claim is the MAW bijection with outgoing-letter differences on adjacent suffix-link classes. This is an educational new combination of known ingredients; no web novelty claim for an OI problem until a separate problem-specific search.

## 8. Small concrete example

T="abb". Reversed prefix endpoint strings are epsilon, a, ba, bba. Before the last b is appended, the reverse trie has epsilon,a,ba. Adding bba shares prefix b of length1 with ba and splits the old epsilon->ba edge. This new branch b is the ordinary SAM clone: it represents original word b with endpos {2,3}; original "ab" corresponds reverse ba and endpos {2}; "abb"/"bb" share endpos {3}. From root the b transition now lands at clone b; no explicit redirection is needed to recompute it by the c-group LCP.

Now dictionary words "abb","bb" give reverse dictionary prefix set epsilon,a,ba,bba,b,bb. Reverse("abb")="bba"; its nearest proper dictionary-prefix marked ancestor is "bb", hence fail("abb")="bb". Complete-word terminal markers along its prefix path are "bba" and "bb", so outputs are abb and bb. The same type of prefix interval gives SAM's support, but the projection differs: support-equivalence deepest node versus nearest dictionary marker.

For T="ababa", actual suffixes lex-ordered are a, aba, ababa, ba, baba. Their inverse order ranks in position order have next-smaller values that give each maximal Lyndon prefix. The same context LCP compares positions separated by p=2, demonstrating its periodic run. AC and SAM queried prefix loci in lex order; Lyndon queries first-smaller in position order.

## Main references and honest novelty boundaries

- Aho and Corasick (1975), “Efficient String Matching: An Aid to Bibliographic Search,” DOI 10.1145/360825.360855.
- Blumer et al. (1985), “The smallest automaton recognizing the subwords of a text,” DOI 10.1016/0304-3975(85)90157-4.
- TCS 2019 dynamic dictionary matching with DAWGs and AC-automata, DOI 10.1016/j.tcs.2018.04.016 and arXiv:1710.03395.
- TCS 2023 linear-time DAWG/symmetric indexing/MAW, primary paper above.
- KK22 dynamic suffix array, arXiv:2201.01285, for harder general dynamic text/PILLAR rather than the one-context edit primitive.
- ICALP 2020 Lyndon array, DOI 10.4230/LIPIcs.ICALP.2020.14.
- Bannai et al., The Runs Theorem, SIAM J. Comput. 2017.
- MFCS 2026 suffixient set paper, implicit Weiner-link path updates, primary link above.

The main unified state-space equivalences are known or elementary. The added concrete value is a common ordered sequence/LCP backend with two different projections, plus implicit color-path aggregation and dynamic MAW/edge/repeated-factor statistics for arbitrary forward-trie leaf edits. No claim of new fastest standalone AC/SAM/SA/period algorithms, no claim that Lyndon alone derives automata, no automatic polylog arbitrary middle text edits, and no unqualified minimal-DFA claim for arbitrary acceptance semantics.

## 9. Prior XBW/Wheeler framework and precise LF formula

The context order in Section3 is exactly the colexicographic order of forward-trie nodes used by the extended BWT (XBW) and Wheeler graph framework. Gagie, Manzini, Sirén, “Wheeler graphs: A framework for BWT-based data structures,” TCS 698 (2017), 67–78, https://pmc.ncbi.nlm.nih.gov/articles/PMC5727778/, Section 4.2 explicitly orders trie nodes by their root-path strings reversed, and obtains the XBW representation and substring/prefix/suffix search. This is a central prior unification; acknowledge it before claiming novelty.

Let all endpoint contexts be colex-ordered (i.e., reversed context strings lex-ordered). For each letter c, L_c is precisely the list of tail contexts in order, attached to all forward c-edges. Given a contiguous interval [l,r] of source contexts that match a word, the c-extension reaches exactly the c-group entries whose tail coordinates lie in [l,r]. If the number of c-tails preceding l is a and the number at most r is b, these destinations occupy positions [C(c)+a,C(c)+b) in the endpoint sequence; C(c) is the beginning of the leading-c group. Indexing constants depend only on whether the root is slot zero. This is generalized LF/backward search, equivalent to the BWT formula for a text path and XBW for a trie. It is why the same ordered groups support exact SAM transitions, AC suffix then prefix-mark projection, and substring occurrence intervals. It is not a newly invented ordering.

There is also a useful structural corollary: the endpos-SAM itself is a Wheeler graph. All its states group factor labels into contiguous blocks in the colex order of all factors: in the reverse factor trie, an endpos class is the labels along an edge of the compact tree, including the deeper endpoint and excluding the upper endpoint. These labels are consecutive in prefix-preorder since there is no side branch or endpoint along the suppressed unary path. Different blocks are disjoint and totally ordered. Prepending the same c to representatives preserves their lexical order; matching destination blocks are therefore nondecreasing. Different appended letters yield different leading-letter blocks, strictly ordered by letter. The root has no incoming edge and comes first. These are exactly the Wheeler order axioms. This applies to the endpos automaton of a tail-closed forward trie, not automatically to all minimal DFA quotients of arbitrary languages. A completed AC go/failure automaton generally violates Wheeler conditions (a state may have incoming transitions of different labels, including fallback/root loops); its underlying dictionary trie is the Wheeler structure. This corollary is included for explanation, not as a claim of priority.

A second independent positional axis is useful: points (text position, colex endpoint rank) turn occurrence restriction/minimum-position/LPF into standard orthogonal queries; in forward suffix order, next-smaller suffix is the first position to the right with rank below the current rank. Thus the two Cartesian-tree views and the automaton support views are interoperable as a two-coordinate interface. Maintaining all such points explicitly under an arbitrary central string edit remains a different and difficult problem; dynamic colex order under a forward-trie leaf update is easy because only one context is inserted or removed.
## 10. The shared projection law (why it is legitimate to remember only one automaton state)

Let U be a reversed context and let E_c(U)=cU. For AC define pi_A(U) as its longest prefix belonging to the reversed dictionary-prefix marker set. For SAM define pi_S(U) as the longest representative with exactly the same nonempty endpoint support (empty support gives dead state). Both satisfy the same state-sufficiency identity

  pi(E_c(U)) = pi(E_c(pi(U))).

For AC, if cV is a marked prefix of cU, then V itself is a valid marker because the original dictionary-prefix set is prefix-closed (reversed set is closed under deleting its first character). Thus V is a prefix of pi_A(U); conversely every legal marked prefix of c pi_A(U) is also a prefix of cU. The two maxima agree. For SAM, support(cU) is obtained by applying the forward c-edges to support(U); equal supports are interchangeable under this map, so their extended supports and canonical representatives agree. The first projection goes UP to a marked ancestor, the second goes DOWN to the deepest equivalent locus. The algebraic identity is the real reason both automata can forget the previous full text and keep one state, even though their quotient criteria differ.

Lyndon does not need to be forced into this one-state finite automaton projection. Its canonical representation is a nonincreasing list of Lyndon factors; if two adjacent Lyndon factors u<v, their concatenation uv is Lyndon, allowing stack-style boundary merges when adjoining factor lists. Its next-smaller-suffix formulation instead uses the same lex context order with positional search. Both are genuine shared primitives, not an assertion that Lyndon arrays determine AC/DFA transitions by themselves.