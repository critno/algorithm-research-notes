# Exact substring LZ77 phrase counts: near-linear offline sweep

Model: LZ77/LZSS copying with self-overlap, as in H. Bannai, P. Charalampopoulos, J. Radoszewski, “Maintaining the Size of LZ77 on Semi-Dynamic Strings,” CPM 2024, DOI 10.4230/LIPIcs.CPM.2024.3. In particular a factor starting at i can copy from any earlier start p < i, even if p+length>i. Greedy phrase consumes exactly its longest previous factor, or one literal if it has no previous nonempty factor. This is not the variant which adds one unmatched character to every copied phrase. The source tie can be resolved rightmost, but our count needs no chosen source.

## Theorem

Given a static text T[0..N-1] over an ordered alphabet, and Q intervals [l,r), all exact LZ77 phrase counts of T[l:r] can be computed in O(N log²(N+2)+Q log(N+2)) time and O(N) working words (plus query and answer storage). All fixed-length windows and all rotations of a length-N word therefore take O(N log²(N+2)) time and O(N) words. This improves the O(N sqrt(N) log²N) static offline sliding-window/rotation corollary of CPM 2024 in exactly its self-overlap convention. It does not assert a corresponding improvement for online appends/deletions or arbitrary fully dynamic edits.

## 1. Parent tree encoding of finite windows

For every l≤i<N, define L_l(i)=max_{l≤p<i} LCE_T(p,i), using zero if the set is empty. Let P_l(i) be the largest p attaining L_l(i) if this maximum is positive; otherwise P_l(i)=-1. In the parent tree on {l,...,N}, parent of i<N is F_l(i)=i+max(1,L_l(i)), and N is root. Every parent increases the index, so this indeed defines one tree. The root is always N, not the current query's r.

For a query [l,r), l<r, the longest copied phrase at i<r is exactly min(L_l(i), r-i). Indeed, a source realizing the full-text LCE also realizes its truncation: p≥l, p<i, and p+min(L_l(i),r-i)≤p+r-i<r. Conversely each legal previous occurrence in the substring is one among those used by full-text LCE. The one-character literal case agrees too. Thus all phrase starts are precisely the vertices on the F_l path from l strictly below r. The final phrase is truncated at r as needed; it is counted once even if F_l(i)>r. Empty intervals have count zero. A unary substring of length at least two has exactly two phrases (first literal and one potentially overlapping copy) under this model; our path has l→l+1→N and counts two. Length one is one phrase.

Equivalently the answer equals the number of edges from l to its first ancestor x≥r in the fixed root tree.

## 2. Exact deletion events as strict LCE records

Advance l to l+1. For i>l with L_l(i)>0, its LPF length strictly decreases if and only if P_l(i)=l. If the rightmost attaining source is later than l, that source remains valid; if the rightmost source is l, no other attaining source exists. Zero LPF cannot decrease. Thus any event is characterized by LCE(l,i)>0 and LCE(l,i)>max_{l<p<i} LCE(p,i). For any positive integer t and l<p<i, both LCE(l,i)≥t and LCE(p,i)≥t hold exactly when both LCE(l,i)≥t and LCE(l,p)≥t, since the common prefix is a literal equality. Consequently, at t=LCE(l,i), the last strict inequality is equivalent to
LCE(l,i)>max({0} ∪ {LCE(l,p): l<p<i}).
This says that i is a strict positive record high in the array of LCE(l,j), j=l+1,...,N-1. No source-position changes with ties need to be processed: only LPF lengths matter. An event from length one to zero may leave the parent unchanged and can be skipped.

## 3. Only O(N log N) records in the entire sweep (known right-closed repeats)

These records are exactly the *right-closed repeats* of Dmitry Kosolobov, [Closed Repeats, arXiv:2410.00209v2](https://arxiv.org/abs/2410.00209v2) (revised November 21, 2026). Kosolobov defines the nearest later occurrence and its failure to extend right, and proves the O(N log N) combinatorial bound. We include a self-contained heavy-child proof specialized to LPF deletion events. This is not a new counting theorem.

Build the conceptual suffix tree of T with distinct endmarker. For a positive record (l,i), let v=LCA of suffix leaves l,i. Its depth is LCE(l,i)>0; endmarker cannot be shared by distinct suffix starts. By the record condition no suffix start p strictly between l and i has the v-prefix. Thus l and i are consecutive, in *text-position order*, in the leaf set of v, and they belong to different immediate children of v. Conversely any pair in such an order with distinct child subtrees has LCE equal to depth(v), and if depth(v)>0 it is a record. (The empty suffix, if included, appears only in the depth-zero class.)

At each internal vertex select a child of maximum leaf count as heavy. Every adjacent pair crossing child subtrees has at least one endpoint in a nonheavy child; charge it to such an endpoint. At a fixed vertex each leaf is endpoint of at most two consecutive pairs, hence receives at most two charges. At every nonheavy ancestor the parent leaf count is at least twice that child's count. Each leaf has at most floor(log2(N+1)) such ancestors. Total records O(N log(N+2)). This is an aggregate count over the sequential deletion of the ENTIRE original text, not a per-deletion bound. In particular the events are finite even if the total number of distinct LPF sources over all conceivable edits would be much larger.

## 4. Enumerating records online within the offline sweep, without storing them

Construct suffix array SA, inverse ISA, and LCP with constant-time RMQ in O(N log(N+2)) time/O(N) words (alphabet rank compression and standard radix-doubling suffice). Construct two packed-bit wavelet trees: SA values in suffix-rank order, and ISA values in text-position order. Both support range predecessor/successor in O(log(N+2)) time and use O(N log(N+2)) bits, hence O(N) machine words. Rank bitvectors are packed with standard constant-time rank support, including their linear total directory overhead. Construction takes O(N log(N+2)) time.

For each l, initialize i=l, L=0. Repeat:
* If L+1>N-l, stop.
* Binary-search the suffix array around rank ISA[l], using constant-time LCE, for the maximal interval whose suffixes share T[l:l+L+1). (A suffix shorter than this prefix fails.)
* Within that interval use range-successor on SA to find the smallest start strictly greater than i. If absent, stop.
* Set i to that start, update L=LCE(l,i), and emit (l,i,L).
This finds exactly the next record because it is the first start after the last record with LCE>L; the events for each l are generated in increasing i, with a single failed attempt at the end. The cost is O(log(N+2)) per event and per l, O(N log²(N+2)) overall, with no list of records stored.

When a record is emitted, recompute the new L_{l+1}(i) in O(log(N+2)) time. Among starts in text-position subarray [l+1,i), range predecessor/successor of ISA[i] in the ISA wavelet tree finds the nearest lexicographic suffix of smaller and larger rank. The maximum LCE with these at most two suffixes is the desired maximum over all candidates: going farther in either direction cannot increase LCP with the query suffix, by the RMQ identity. An empty interval yields zero. This computation is entirely static and does not depend on the sequence of parent updates within the stage.

## 5. Offline dynamic tree sweep

Group the Q query intervals by their left endpoint (linear-time indexing/counting by l suffices). Build the initial F_0 tree using the preceding lexicographic-neighbor routine for [0,i), at O(N log(N+2)) cost, or a standard LPF computation. Maintain this directed rooted tree via a root-fixed splay link-cut tree; allocate N+1 vertices for the whole sweep. Removed vertices are isolated.

In stage l:
1. Answer every [l,r) query with the current tree, reporting zero if l=r.
2. Cut l from its parent, since no still-active vertex has parent l (all parent indices increase).
3. Enumerate the records (l,i,L) by section 4. Compute the new parent i+max(1,L_{l+1}(i)). If it differs, cut i from its old parent and link it to the new one.
4. Proceed to l+1.

Cut/link are legal even with arbitrary event order: every parent index strictly increases; the new parent has index greater than i and hence cannot be a descendant of i. The tree therefore remains rooted at N on all active vertices after each complete cut/link pair. By section 2 all non-event vertices retain the same correct LPF length, so the resulting tree is precisely F_{l+1}.

Query implementation: access(l) exposes the preferred path N→l in one auxiliary splay tree, with vertices in decreasing numeric order in its in-order traversal. Find x of minimum index ≥r via binary search in this ordered path, then splay x. The size of x's right auxiliary subtree is the number of vertices after x along the path, i.e. the number of edges from l to x and the desired count. Auxiliary subtree sizes are maintained in standard splay rotations; virtual children must not be counted. The search followed by splay is amortized O(log(N+2)) (ordinary splay access lemma); standard rooted cut/link/access have the same amortized cost. No evert is needed and no path parent ties occur. All queries and mutations are one chronological sequence, so the amortization applies directly.

There are O(N log(N+2)) record attempts/successes, two O(log(N+2)) operations per event (wavelet LPF computation and tree mutation), N deletions and Q path queries. Together with static initialization and query grouping this proves the theorem. All arrays, trees, wavelets, splay nodes, and streaming enumeration use O(N) words, plus the given/output queries. Full event history is not stored.

For a fixed window length d, issue intervals [l,l+d) in sweep order. For all rotations of a word S of length n, form T=S S of length N=2n and issue [l,l+n) for l=0,...,n-1. This computes also the least-count rotation and all ties. For all suffix counts take r=N. None of these requires dynamic appending.

## 6. Online range query corollary for one immutable text

A separate version builds O(N log²(N+2)) words and preprocesses in O(N log²(N+2)) time to answer arbitrary exact substring phrase-count queries in O(log²(N+2)) worst-case time. This is a static index, not a mutable-text structure.

Replace the splay LCT by a worst-case logarithmic top tree (S. Alstrup, J. Holm, K. de Lichtenberg, M. Thorup, “Maintaining Information in Fully-Dynamic Trees with Top Trees,” arXiv:cs/0310065). We use its logarithmic-height cluster hierarchy with O(log N) worst-case updates/expose and constant-time local annotations. Annotate each cluster's boundary-to-boundary spine by edge count and minimum/maximum numeric source label (the source of each undirected represented edge is its smaller endpoint). Expose(l,N) makes the root spine the entire query path. Each path edge contributes iff its source<r. Since source labels increase along l→N, recursively examine the spine children in the l-to-N orientation, summing whole qualifying subspines using their edge counts and skipping wholly nonqualifying subspines. Rake off-spine children contribute zero. Only one partially qualifying child is followed per height level, so O(log N) operations find the count. This counts the crossing edge as well. (An equivalent ordered-spine selection returns the kth phrase start.)

Make the root-tree version history by the following elementary partial-persistence simulation of the worst-case RAM implementation, rather than attempting persistence of splay amortization. During the chronological sweep, log each mutable memory word write to an append-only version history for that address, with a strictly increasing timestamp. The original latest-version execution uses direct current memory, and each log append is amortized O(1). Store a timestamp for each full stage before deletion. With O(N log N) mutations, each at O(log N) worst-case RAM word operations, there are O(N log² N) writes plus initialization. The implementation can use static addresses bounded by a polynomial in N, or bounded monotone allocation with logged allocator state. All addresses used, including freed/reused ones, retain their history. This takes O(N log² N) words and preprocessing time.

To answer a query, simulate one top-tree expose and path-count on the selected old snapshot; do not modify or append the history. Maintain an ephemeral balanced-search-tree overlay of addresses written in this query. Read overlay first; for other addresses, binary-search their version history for latest write at or before the snapshot timestamp, default to initial/unallocated state as appropriate. Writes are to the overlay only. Every simulated word operation takes O(log N) time, each query uses only O(log N) underlying operations and temporary changed addresses, and no persistent memory growth occurs. A read-only static indexing table can use direct access. Hence worst-case O(log² N) query time, including path search, and O(log N) temporary changed words. Queries may come in arbitrary order. Empty ranges return zero without exposing.

## 7. Verification and attribution boundaries

A direct exhaustive enumeration of all 2046 nonempty binary texts of lengths at most ten checked 94,206 substring counts, the record-high deletion characterization, and the corresponding exact brute LPF event updates (17,860 record events). This is a sanity check, not the proof.

The prior CPM 2024 theorem maintains size under an online sequence of append/delete-first, amortized O(sqrt n log²n) per update and O(n) space, and gives offline fixed-length sliding-window LZ sizes and best rotation in O(n sqrt n log² n) time. Our static offline formulation is strictly narrower than the online semidynamic problem, but the application to a pre-given text and all windows/rotations is exactly the same. The parent tree and LPF conventions are inspired by that work; The relevant record bound and their connection to candidate rightmost LZ phrase sources are established in Kosolobov's Closed Repeats, arXiv:2410.00209v2. Its Section 5 constructs an O(N log N)-space index to output the rightmost LZ parse in O(z log log ℓ) time for length-ℓ substrings with z phrases; this is different from exact count-only queries independent of z. Our contribution is the dynamic parent-tree sweep using these deletion events, a linear-working-space streaming enumeration, and the static versioned count index. The focused literature screen found no same near-linear offline rotation/window count or polylogarithmic count-only query theorem. No claim that the closed-repeat bound, record representation or generic parsing index is novel. No assertion is made for the nonoverlapping LZ77 convention, LZ parsing with an extra unmatched literal, or arbitrary edited texts.

