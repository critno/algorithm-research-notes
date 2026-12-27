# Deterministic polylog internal bordered-prefix counting under deque edits

## Main theorem

A text S of current length at most N supports insertion or deletion of one character at EITHER END, and arbitrary internal bordered-prefix counting queries B(l,r), deterministically in amortized polylogarithmic time with N polylog N words and preprocessing, assuming the already established exact dynamic string/PILLAR and static Boolean prefix-chain counting oracles. More generally supports the prior full internal prefix-chain Boolean endpoint query (arbitrary internal pattern, endpoint range, independent start threshold). This is not arbitrary point substitution, arbitrary internal insertion, or block cut-paste.

The static index used here has O(s log^4(s+2)) construction, O(s log^3(s+2)) words, O(log^3(s+2)) query. Each deque operation is O(log^5(N+2)) amortized beyond the separately polylog exact string backend. Query is O(log N [log N * dynamic IPM/LCE/comparison cost + log^3 N]) deterministic, i.e. polylog.

## 1. Reuse unequal immutable blocks

The earlier dynamic block reduction in strings/dynamic-classical-strings/internal-prefix-dictionary-queries/dynamic-internal-prefix-dictionary-blocks.md works unchanged with ANY partition into K immutable blocks, not necessarily comparable lengths. It uses one crossing interval per block cut d. For pattern P, start constraint k>q, endpoint target [a,b), all matches crossing d cover precisely [d,E_d), where E_d=max(d,max_{q<k<d}(k+LCE(P,S[k:]))), with finite pattern cap. Compute by dyadic IPM and AP extension. Merge these intervals and count union within [a,b). Outside union only wholly contained block matches can contribute, evaluated by each block's static index using a lex-neighbor representative of P. There are O(K) total residual subintervals/cuts. Hence query cost O(K (log N * primitive + log^3 N)), independent of block sizes.

It thus suffices to maintain O(log N) immutable blocks. The exact dynamic-string backend is synchronized with each actual character insertion/deletion. Reorganizing immutable block metadata does not modify text.

## 2. One stack: a redundant binary block counter, not an ordinary binary counter

For edits at the right end, represent stack text by blocks of lengths powers of two in nonincreasing order from oldest to newest. At each level h (length 2^h) keep at most THREE top-level blocks. Each block is an immutable full binary tree of its constituent equal-length halves, leaves are characters, and *every node* retains its static block index. Active top-level blocks are disjoint and cover the stack.

Push: create a one-character block at newest end. If level h now has four consecutive blocks, merge its two OLDEST blocks into one block of level h+1, retaining their child pointers and child indexes. Construct only the new parent static index from concatenation of the two strings. Two level-h blocks remain. Continue carry until all counts <=3. Order is preserved.

Pop: if a newest level-zero block exists, discard it. Otherwise split the newest (smallest-level) block into its two stored children, following the right spine, retaining every left sibling as a new top-level block, until discarding newest leaf. No static index is rebuilt during splitting, because both child indexes were retained. Any split-created block at a strictly lower level goes into a previously EMPTY level; because lower levels were empty, each obtains exactly one remaining block. Therefore pop never creates >3 blocks at any level.

Every operation preserves the immutable partition and at most 3 floor(log2 N)+3 top-level blocks. Stack initialized from empty by pushes; direct construction from any initial explicit text costs O(N log^5 N) and can be charged as N virtual pushes.

## 3. Amortization of builds, including adversarial toggling at power-of-two boundaries

A level-h merge leaves c_h=2. Until next merge, c_h increases only through lower-level merges (or actual push if h=0); a pop either decreases c_h or, if empty, changes it from 0 to 1. Thus between consecutive level-h merges, at least TWO lower-level insertions occurred. More formally, after previous merge (or initial c_h=0), c_h cannot exceed 2+A, where A is subsequent number of upward insertions, regardless of pops; at next merge trigger c_h=4 so A>=2. Let M_h be number of level-h merges in any run from empty and M_{-1}=number of pushes. Charging distinct intervals between merges gives

    2 M_h <= M_{h-1},

since exactly one level-h insertion is generated per merge at level h-1, and for h=0 one per push. Consequently M_h <= (#push)/2^(h+1).

Each level-h merge builds a static index for 2^(h+1) characters. Sum of rebuilt lengths at each level <=#push, total O(#push log N). Multiplying by O(log^4 N) construction overhead gives O(log^5 N) amortized per operation. This remains true for arbitrarily interleaved push/pop and repeated toggles at power-of-two lengths; the old simple binary counter would not.

Each pop splits O(log N) levels, with O(1) metadata operations each, no build. Recovering characters for an index build can traverse its leaves in linear time. Discarded parent index storage can be reclaimed wholesale or charged to its original construction, because each parent index is discarded at most once. Do not retain inactive historical parents.

## 4. Space

Every active top-level block contains its entire child index tree, all disjoint across active top blocks. At each node length level h, total characters represented by *all live nodes of that level* <=N, because nodes of the same level correspond to disjoint text fragments. Thus total static index space over all levels O(N log^4(N+2)) words, plus O(N) tree nodes and exact dynamic-string storage. Temporary build space at most one new index per merge, bounded likewise.

## 5. Double-ended queue

Maintain two stacks representing left and right parts; the left stack's newest end is the physical text front, the right stack's newest end is physical back. Maintain static block indexes in physical text order. On merging two blocks in the left stack use the reverse order of its two child blocks *but do not reverse their physical contents*. On popping split accordingly; metadata remembers physical left/right child. This produces at most O(log N) top blocks from the two stacks, readily traversed in physical order.

Push/pop at one physical end uses its corresponding stack. If a pop requests a stack that is empty while the other is nonempty, rebuild both from the current text by splitting into nearly equal halves. If only one character remains handle explicitly. This standard deque rebalancing costs O(n log^5 N), paid amortized: between rebalances, one stack previously of size floor(n_old/2) has become empty, requiring Omega(n_old) net deletions from that stack (up to constant small cases). If current n is much larger than n_old, its additional characters require pushes; in either case n <= O(number of intervening updates + 1). So rebuilding costs O(log^5 N) amortized. Rebuilding discards old trees, keeping linear-logarithmic memory.

Actual text backend sees just the requested single end edit, not physical text rearrangement during rebalancing; sequence order is unchanged in a rebuild. Queries use Section 1 over top-level blocks, O(log N) cuts and residual block pieces. This gives the theorem.

## 6. Scope and relationship

- Append-only is the special case of the ordinary binary counter; it already yields O(log^5 N) amortized append.
- The redundant counter is important to support pops and arbitrary alternation with different characters.
- This does not support arbitrary-position point substitutions in polylogarithmic time: a large immutable block edit may require rebuilding its full static index.
- Pure block moves have a conditional square-root barrier (see companion BLOCK-MOVE-OMV-LOWER-BOUND.md), so the restriction to end edits is essential. No claim about block copy.
- The theorem is an extension of the earlier static/crossing block results, not a replacement for their proofs. Any improvement of the per-block static construction propagates directly.

## 7. Implementation details for ownership and query coordinates

After a split, transfer ownership of the two children's already constructed index trees to the top-level forest. Destroy only the former parent's static index and metadata, not any retained child. On merge create one parent and transfer the two top-level trees as children. Consequently the active forest has exactly one representation per dyadic subtree, without retaining discarded historical parents, and the level-wise space argument applies. Freeing a parent's arrays can be charged to that index's one construction (or use a dedicated arena). Rebuilding the whole deque temporarily needs at most two such forests.

A stack's top-level c0 may be THREE; that is legal. Pop in this state just removes its newest singleton. The split rule only applies when c0=0, and splitting the smallest nonempty level h implies every level j<h was empty beforehand. This is the precise reason no pop introduces a count exceeding three, or increases a previously positive lower-level count.

For the front stack store children in stack order (oldest/newest) but construct the parent's indexed string as physical newest-child followed by oldest-child. Do not reverse either child's characters. The physical query block order is front stack's top blocks from newest to oldest, then back stack's top blocks from oldest to newest. Block start positions are accumulated in this sequence, so all static internal index offsets translate to the actual current text coordinates. Because active blocks never change contents, external pattern-to-block suffix comparisons can use exact LCE directly on the corresponding current text positions rather than keeping stale coordinate handles. Child indexes not active at top are not queried. Each queried top block is immutable; no assumptions on comparable block sizes are used by the crossing/local block proof.
