# Revision: compressed temporal-overlay lookup and sharpened complexity

December 27, 2026. This is an independent supplement to the full proof in the earlier research folder. It changes no geometric/greedy claim.

## Sharpened theorem

For arbitrary real closed intervals under fully online insertion/deletion, exact unweighted shortest-path distance between arbitrary live intervals (including disconnected) is supported deterministically with
\[
 O((\log N)^7\log\log N)\quad\text{amortized update},
 \qquad
 O((\log N)^3\log\log N)\quad\text{worst-case query},
\]
and \(N\operatorname{polylog}N\) words of space and initialization time. As usual logs below a fixed constant are replaced by a constant. Here \(N\) bounds maximum live size; no prior bound is needed. Without the optimization in §1, the original proof already gives \(O(\log^8 N)\) amortized and \(O(\log^4 N)\) worst case by retaining the explicit item count, not the earlier deliberately rounded exponent nine.

The proof of the original restricted-domain local maps, exact covering transducers, and sparse temporal-support recurrence is unchanged. The following observation makes the temporal query itself cheaper and is a direct algebraic simplification.

## 1. One augmented threshold aggregation instead of reading a temporal row

Write one active row of temporal maps as \(f_0,f_1,\dots,f_s\), with \(f_0\) the empty lift, all maps monotone of degree one, and \(f_{j-1}\le f_j\). Suppose a growing residue set \(K_j\) covers the output labels of all strict improvements of \(f_j\) over \(f_{j-1}\). Let
\[
 g_j(y)=\min\{x:f_j(x)\ge y\}.
\]
The stored sample of \(g_j\) on periodic \(K_j\) contains one pair per distinct sampled image residue: \((u,v)\), where \(u=g_j(v)\), and \(v\) is the greatest eligible threshold for this first-preimage value. Normalize the pair by simultaneous translation so \(0\le u<P\). The original overlay rule is
\[
 f_j(x)=\max\bigl(f_{j-1}(x),\max\{v+kP:(u,v)\in S_j,\ u+kP\le x\}\bigr).
\]
For \(0\le x<P\), the contribution of a pair is \(v\) if \(u\le x\), and \(v-P\) otherwise. Therefore, by expanding the recurrence,
\[
\boxed{\displaystyle
 f_j(x)=\max\left(f_0(x),
 \max_{\substack{i\le j\\(u,v)\in S_i\\u\le x}}v,
 \left(\max_{\substack{i\le j\\(u,v)\in S_i}}v\right)-P\right).
}
\]
A maximum over an empty set is ignored. The final shifted maximum may include pairs with \(u\le x\), because their unshifted value already dominates it. For general \(x\), reduce modulo \(P\) and translate the result.

This is a **two-dimensional prefix maximum query**, with one dimension (the temporal rank) of size only \(O(\log N)\). There is no dependence on a preceding overlay answer in evaluating the threshold contribution of a slot. In particular, expanding the recurrence is exact even for slots that are implicit equal copies.

Use a fixed segment tree on the \(O(\log N)\) binary-counter bit ranks and the baseline. In reverse bit-rank order the active slots are temporally increasing; the baseline precedes all. At each segment-tree node, maintain an augmented persistent balanced search tree over normalized thresholds \(u\), storing all sample pairs of slots in this temporal-rank node's range. Use a composite key to distinguish coincident thresholds; each subtree stores the maximum of \(v\). A pair insertion/removal updates \(O(\log\log N)\) such search trees, each in \(O(\log N)\) time. A temporal prefix has \(O(\log\log N)\) canonical rank ranges. For each range, query the maximum over \(u\le x\) and its whole-tree maximum. This evaluates the boxed expression in \(O(\log N\log\log N)\) time instead of \(O(\log^2 N)\).

A binary carry discards the samples of the swallowed rank slots, and inserts the new rank's samples. Deleting the discarded entries individually is harmless: their total number is at most the lifetime's sample-item budget, except for implicit zero-copy slots which have no entries. Every maintained ordered-set structure is allowed persistence/path copies; hold the old aggregate root during an edit to serve old-version queries. Reusing a rank after a carry is harmless because the new root contains only the new active slot's entries; old roots preserve the old meanings. No spatial tree recursion is introduced.

This aggregation is an extra index of the same samples, not a new certificate. The sparse-map repair still maintains the growing \(K_j\) and its sampled first-preimage lift with the same invariants. Every removed or replaced pair can be deleted from the aggregate, then its replacement inserted. This work is charged to the same sample-item count.

## 2. Tighter bounds

Let \(H=\Theta(\log N)\). Count ordered-map/trie operations with \(O(H)\) costs and integer arithmetic on \(O(H)\)-bit words. The temporal machinery uses at most \(H\) slots and the fixed spatial tree has height \(H\). In the full proof:
- an update's birth or erasure mass is charged to \(O(H)\) slots over its relevant lifetimes;
- it touches at most \(O(H)\) spatial nodes (path and relevant siblings);
- the unit-coefficient exit-support recurrence introduces one further factor \(H\), from summing erasure losses over the subtree depth.

Thus for \(m\) initial intervals and \(t\) **integer assignments in one epoch**, all sample items, separate source-image gains before unions, plateau scans and extremal-preimage repairs total \(O((m+t)H^3)\). Initialization is counted in the initial population. The persistent visible-set bookkeeping takes at most \(O((m+t)H^4)\) total. This bound remains valid after adding the threshold aggregate: a pair inserted, overwritten or deleted in a repair costs \(O(H\log H)\), and discarding all pairs of a swallowed slot can charge them once to their earlier admissions.

By §1 a stored map query costs \(O(H\log H)\). The arbitrary spatial transfer lemma performs two explicit range-max greedy steps and at most \(H\) descendant map queries, so its cost is \(O(H^2\log H)\); visible-set searches take at most \(O(H^2)\) and are dominated. A new local-map point query during repair is one domain-predecessor lookup plus the arbitrary transfer. A new inverse/first-preimage query takes \(O(H)\) such probes (binary search in one period), hence \(O(H^3\log H)\). Applying this worst cost to every sample item yields \(O((m+t)H^6\log H)\) total time on the integer assignment instance. This dominates visible-set bookkeeping and threshold-aggregate updates. A read-only graph-distance query decomposes its left-address range into \(O(H)\) blocks, each transferred in \(O(H^2\log H)\), giving worst-case \(O(H^3\log H)\).

The real-endpoint ticket relabeling from the full proof produces \(O(mH)\) integer assignments in a completed epoch of \(m+1\) user updates. Initialization of the next epoch is charged to this completed epoch; a final incomplete epoch's initial population is charged to the preceding completed epoch or to original initialization. Thus real updates take \(O(H^7\log H)\) amortized. All allocations in the at-most-two live arenas are bounded by the time spent on their epoch work, hence peak \(N\operatorname{polylog}N\) word space. Read-only queries allocate no permanent records. This is deterministic; no hashing or numeric real arithmetic enters the argument.

If one keeps the original temporal row pass rather than the aggregate, replace respectively \(H\log H,H^2\log H,H^3\log H\) above by \(H^2,H^3,H^4\). The same \(H^3\) item count then gives integer \(O((m+t)H^7)\) and real \(O(H^8)\), with worst query \(O(H^4)\).

## 3. Tightened audit of the sample-gain lemma

The sample repair lemma is easiest to state without potentially ambiguous big-O notation involving a signed cardinality change. Let \(f,f'\) be two monotone degree-one lifts, \(A,A'\) periodic input residue sets, and \(E\) a cover of the old outputs of all changed inputs. Put
\[
 I=f[A],\quad I'=f'[A'],\quad
 G=|I'\setminus I|,\quad L=|I\setminus I'|,\quad
 a=|A'\setminus A|,\quad d=|A\setminus A'|.
\]
All cardinalities are distinct residues. The exact image gains and repaired extremal-preimage sample take at most
\[
 C(1+|E|+a+d+G)
\]
ordered searches and evaluations for an absolute constant \(C\). Furthermore \(L\le |E|+d\), and thus
\[
 1+|E|+a+d+G\ \le\ 1+2|E|+a+2d+\bigl(|I'|-|I|\bigr).
\]
The right side is nonnegative; **these coefficients must not simply be moved outside an asymptotic expression with a signed term**. Summing the explicit inequality telescopes the image cardinalities. The original proof's informal signed formula can be read precisely as this inequality.

Here is the proof with both domain erasures and additions. For each old label in \(E\), normalize a representative and use the old inverse to find its nonempty integer fiber \([l,r]\). Scan distinct new full values of \(f'\) on the periodic \(A'\) inside \([l,r]\), jumping with the new inverse over each entire new fiber. The two endpoint values and one stop test are charged to this old label. For any interior scanned output \(y\), its entire new fiber lies within \([l,r]\). If \(y\bmod P\) was in the old image, choose an old sampled preimage translated so its lifted old value is exactly \(y\). That preimage was either deleted (charge its old input residue), changed (charge \(y\bmod P\in E\)), or unchanged (then \(y\) equals the old fiber label, hence is already covered). Otherwise charge this residue to a genuine image gain. Interior charges cannot repeat: a complete new fiber cannot be contained in two disjoint old fibers modulo period, and values in the interior of a window of width at most \(P\) have distinct residues except for a possible endpoint pair. A given deleted input label has only one old output, so it too is charged once in this accounting.

List all scanned residues, \(E\), old images of deleted input points, and new images of added points. The sampled domain preimages of other labels are exactly unchanged. Recompute the least or greatest preimage within \(A'\) by inverse threshold and ordered successor/predecessor. For a lost old label, choose any old sampled preimage; since that label has no new preimage, its witness either disappeared or changed. Thus \(L\le |E|+d\). Keeping a receiver's union of every image over time requires only its actual gains, so this budget applies to the growing supports \(C_X,K_X\). This is the only plateau accounting needed, and it works with shrunk domains as well as grown ones.

## 4. Adjoint motion cover and full-period wrap

Let an erasure give \(f'\le f\), and \(g(y)=\min\{x:f(x)\ge y\}\). Then \(g'\ge g\). If \(g'(y)>g(y)=x\), we have \(f'(x)<y\le f(x)\), so \(f(x)\) belongs to the old-output motion cover. Also \(f(x-1)<y\), so monotonicity makes \(x\) the first integer of the entire old fiber with value \(f(x)\). It follows that an erasure cover for \(g\) is the set of first-preimage residues of the attained labels in the old cover for \(f\). Its size is no larger than that old cover, including the empty/failure conventions. Because the inverse of \(g\) in the threshold sense is exactly \(x\mapsto f(x)\), each inverse probe used in the plateau scan is available. To compute \(g(y)\) from \(f\), reduce \(y\) by a multiple of \(P\) so
\[
 f(0)< y'\le f(0)+P=f(P).
\]
Binary search the first qualifying point in \(\{1,\ldots,P\}\), then undo the full-period translation. The strict inequality at the left border is deliberate: if the threshold equals \(f(0)\), the first preimage may lie in the preceding turn, so normalize into the open/closed interval above.

For a nonempty domain \(D\), every meaningful map output is either \(z-Pc\) (endpoint \(1\le z<P\), at most \(M+1\) commitments in an epoch with at most \(M\) live intervals), or the failure code \(-P(M+2)\). All meaningful runs fail simultaneously or all succeed, because any input \(p\le q\) can spend at most one commitment to reach the externally available \(q\), and \(q\) dominates all others. In the successful case counts differ by at most one; if the smaller input needs an extra commitment its furthest exit is at least that of the larger input at \(q\), as it can reproduce the latter after spending that one step. Hence the monotone range has width at most one period. In the failure case it has width zero. Extending by periodic predecessor yields a nondecreasing degree-one lift: the last value of one turn is at most the first value of the next.

For \(x\in[0,P)\), this nonempty extension can move down one turn if \(x<\min D\), but is always at least \(-P(M+3)\). The empty convention \(f_\emptyset(x)=x-P(M+5)\) is strictly below this range. Therefore enlarging a visible instance, including admissible domains, raises the full extended map pointwise; erasures decrease it. If a last domain endpoint is removed, all values of the old periodic extension have **one residue**, so switching to the empty lift has constant old-output erasure cover despite arbitrarily many new residues. This is precisely the case in which it would be wrong to enumerate the new full image; the sample lemma enumerates only the requested sampled domain, and pays by actual image gains. Failure has reserved residue zero and is never interpreted as a live endpoint in a continuation projection. An output code is used to report failure only at a meaningful local input \(p\in D\); arbitrary extended values (including the artificial empty map) are purely comparison/overlay infrastructure.

## 5. Boundary and request review

For the basic right-child map, \(D\) is the set of actual live right-endpoint labels in its immediate left sibling; \(q=\max D\). It is deliberately **not** the set of all integers below \(q\). Therefore a temporal growth of \(q\) exposes only new endpoint tickets in that domain, covered directly by the new-domain-source projection. Shrinking \(q\) changes a surviving trajectory only when it uses the former pending maximum, and all such old trajectories have the same continuation exit residue. Erasing a single domain point also changes the periodic predecessor extension only on that point's former predecessor cell, adding one cover label. A removed interval in the block itself matters only if the earlier optimal greedy chain committed its endpoint, so its old continuation label is the same for all affected inputs. These are the constant erasure covers used in every projected-image and inverse sample repair.

The arbitrary-input transfer performs at most two explicit greedy commitments before reaching a locally originated endpoint (or finishing/failing). Rewind to that origin's leaf and apply the right siblings up its root path. Each such sibling's left block contains the origin and previously selected internal endpoints, so the current \(p\) is in its stored domain and the pending maximum is exactly the left sibling's maximum. This is also why evaluating a not-yet-repaired map from the updated descendants is acyclic. A forced flush at an artificial spatial boundary cannot spend a step prematurely: if \(p\) has not reached the boundary, no future-starting interval is eligible from \(p\), and if \(p\) already covers the boundary then there is no commit. Empty spatial blocks are covered by their artificial pending endpoint if possible; otherwise fail. The final target \(y=l_v\) is excluded from the interval scan, and a last forced commitment to \(y\) if necessary fixes the empty-range case. Closed real endpoint ties are encoded with all left tickets preceding all right tickets at the same coordinate, preserving intersection exactly.

No change to the underlying theorem, temporal support size, prefix-cover semantics or prior-art attribution is required.

## 6. Optional current-size bounds

The theorem is stated in terms of the maximum live size \(N\). It can also use the current size \(n\) (logs at least one) with the ordinary amortized interpretation across a changing-size sequence. Restart an epoch starting at size \(m\) early if live size falls below \(m/2\), as well as after the usual \(m+1\) updates. An early shrink requires at least \(m/2\) deletions, which pay for the exhausted arena and the next initialization. Within an epoch the live size is within a constant factor of \(m\); at a shrink transition the old arena is still at most a constant factor larger in its size parameter than the new live set. Thus queries and peak space use the current-size logarithm and near-linear current size. Epoch update totals charge to updates at sizes within a constant factor of that epoch's \(m\). Empty or constant-size epochs are initialized directly.

The label maintenance analysis is exactly the capacity-ticket scheme in the main proof: subtree capacities \(c_0=4,c_1=6,c_{d+2}=2c_d\) yield at most \(3/4\) occupation of proper descendants after a balanced rebuild; a full child releases potential proportional to the rebuilding size. Endpoint relabeling changes only polylogarithmically many actual intervals per outer edit in amortized total. All affected old encodings are cleared before writing new encodings, preserving distinct endpoints at each intermediate assignment. Reports occur only after the outer update completes.
