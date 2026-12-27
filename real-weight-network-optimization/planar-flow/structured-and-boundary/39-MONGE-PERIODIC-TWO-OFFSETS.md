# Periodic implicit Monge with two dynamic offset arrays and arbitrary relative-block rectangles

## Theorem

Let \(r,c,H\ge1\). An implicit matrix on integer row and column coordinates satisfies simultaneous translation invariance
\[
 M_{i+r,j+\sigma c}=M_{ij},\qquad \sigma\in\{+1,-1\},
\]
and the Monge inequality in the coordinate orders. It suffices that the translated entries in the following finite strip are defined (and Monge on all rectangles used): rows in base block \(0,\ldots,r-1\), columns in blocks \(-H,\ldots,H\), or equivalently columns in base block and rows in translated blocks \(-H,\ldots,H\). There is an immutable entry oracle costing \(\tau\ge1\) time. Infinite unusable entries require the usual finite ordered-group validity padding, not undefined Monge comparisons.

Each base row \(i\in[0,r-1]\) has dynamic offset \(a_i\) and activity, and each base column \(j\in[0,c-1]\) has offset \(b_j\) and activity; these fields repeat periodically on all coordinate copies. Support one base-coordinate assignment/addition/activation/deactivation, and queries minimizing
\[
 M_{i,j+hc}+a_i+b_j
\]
over arbitrary intervals of base rows i and base columns j and arbitrary relative column block \(h\in[-H,H]\), excluding inactive rows/columns. Return value and witness (or empty). The source block can also be shifted arbitrarily, since translation reduces it to base block.

There is a deterministic real-arithmetic data structure with
- \(O(r+c)\) extra space, independent of H, plus the immutable entry oracle;
- \(\widetilde O((r+c)(1+\tau)\log(H+2))\) preprocessing conservatively;
- \(\widetilde O((1+\tau)\log(H+2))\) worst-case base point update and \(\widetilde O(1+\tau)\) worst-case relative-block arbitrary rectangle query, where the soft logs are in \(r+c\) and a query assumes constant-time integer block arithmetic. More explicitly use \(R=1+\lceil\log_2 r\rceil\), \(C=1+\lceil\log_2 c\rceil\), \(L=1+\lceil\log_2(2H+1)\rceil\). Updates \(O(RC(R+C+\tau+L)+(R+C)L(R+C+\tau))\) is a safe bound, queries \(O(RC(R+C+\tau))\). Preprocessing \(O((r+c)(R+C+L)^2(1+\tau))\) is conservative.

This is a periodic extension of the two-sided online Monge crossing-cache theorem (online-monge.md). It does not materialize O(H) copies of the dynamic matrix. Static planar strip metrics might provide applications, but no specific planar distance oracle or unconstrained winding minimization follows from this generic theorem alone.

## Proof

Use fixed balanced binary trees \(T_R,T_C\) on the base coordinate sets. Their translated copies are conceptual. A node u of \(T_R\) spans base interval \(X_u\); a node v of \(T_C\) spans base interval \(Y_v\). Translation by block t maps row u to \(X_u+tr\) and column v to \(Y_v+\sigma tc\), preserving the coordinate order within each translated interval. A pair (row node u in block t, column node v in block k) is normalized to (u,v,h=k−σt). Only h∈[-H,H] need be supported. All state and caches are attached to these normalized types. Simultaneous translation preserves entries, periodic offsets, activity and minimizing witness modulo the translation.

For a nonempty row node u in base block define its row-only envelope \(F_u(z)=\min_{i\in X_u \text{ active}}(M_{i,z}+a_i)\) over global column coordinate z in blocks [-H,H]. If both children have active rows, comparing their envelopes, Monge implies the left child wins a prefix of the global coordinate interval (ties resolve left). Indeed for z<z' use a left-child witness at z' and a right-child witness at z and the Monge inequality to prove the two-envelopes difference nondecreasing. Define the crossing boundary \(p_u\) as the last left-winning column coordinate. Use sentinels just outside the full interval when all one side wins. Empty nodes have a conventional sentinel. A translated row node at t has boundary \(p_u+\sigma tc\) on the translated supported range. Similarly base column node v has column-only envelope over global rows in blocks [-H,H] (with the appropriate sign mapping), and unique last left-winning boundary \(q_v\), shifted by \(tr\) when its column block is shifted by \(\sigma tc\). Thus column node in block h has boundary \(q_v+\sigma hr\) in the original row coordinate system. Its supported relative row range includes base block for every |h|≤H.

Even though these global domains have large length, a row-envelope query at one z follows at most R child choices using p boundaries and needs one static entry lookup; the symmetric column-envelope query costs O(C+τ). Use binary search on the finite global coordinate range to obtain each p boundary in O((C+L)(R+τ)) time from the two child structures; q in O((R+L)(C+τ)). Boundary computation only depends on offsets of its own side. This is exactly the ordinary Monge crossing argument over all translated column coordinates, rather than separately for each block.

For normalized node pair (u,v,h), the current rectangle minimum \(B(u,v,h)\) is cached iff both crossing conditions hold:
\[
 \min Y_v+hc\le p_u<\max Y_v+hc,\qquad
 \min X_u\le q_v+\sigma hr<\max X_u.
 \tag{1}
\]
Both must be internal, nonempty nodes; false conditions allow descending into the winning child, exactly as in the nonperiodic theorem. Empty nodes immediately return no candidate, and a pair of leaves evaluates one entry \(M_{i,j+hc}\) and its periodic offsets. A cache lookup is thus reached after at most R+C descents, each within one block; h is unchanged. All comparisons and witnesses are exact. Translation of a cache witness does not change its relative block index.

**Cache enumeration.** For fixed base row node u, its finite boundary coordinate p_u can be straddled only by dyadic column nodes in the single translated block containing both p_u and p_u+1. If these coordinates are on opposite block sides, no within-block column node straddles both. Otherwise the candidate instances are the ancestors of the two coordinates' LCA in the column tree of that block: at most C nodes; their normalized h is the same, and at most one node of each height. Test the second condition of (1). If u has an outside sentinel, no candidates. For fixed base column node v, apply the symmetric rule to q_v and q_v+1 in the global row blocks. If these straddle one row-tree node in translated block t, normalize the pair (u^t,v^0) to (u,v,h=−σ t), and test its other crossing condition. This lists all current caches incident to the selected physical node across **all** supported relative offsets; no \(O(H)\) enumeration occurs.

**Cache storage.** Assign a valid pair to the representative row u if its height ≥ height of v, otherwise to the representative column v. At that node store one slot indexed by the other tree height. By the enumeration above, there is at most one valid cache at the same owner's other-height slot, counting all distinct h. Store the finite rectangle minimum and witness, together with its pair key (including h) or derive its validity on demand. So the total reserved slots is at most \(\sum_u h(u)+\sum_v h(v)=O(r+c)\) by balanced-tree level counting. Stale invalid caches do not conflict: a lookup checks the two current crossing conditions, and new valid pairs overwrite their slots in updates.

**Initialization.** Compute all p/q boundaries bottom-up. Initialize caches in increasing row-node height, enumerating all valid pairs incident to each row. For each pair, calculate
\[
 B(u,v,h)=\min\{B(u_L,v,h),B(u_R,v,h)\}
\]
using the descent-or-cache evaluator. Every cache read has lower row-node height and has already been initialized. Leaf row/column cases need no caches. Candidate listing costs O(C) per base row node; each candidate write O(R+C+τ). Boundary construction plus listing gives the claimed conservative preprocessing. Cache count and boundary fields alone occupy O(r+c), with no memory per translated block.

**Row update.** A change of row offset/activity is repeated through all conceptual row copies, so among normalized representative states it changes only the ancestor chain of the single base row leaf. Update their nonempty flags and p boundaries bottom-up; all q unchanged. Every valid cache whose value or requisite conditions may change is incident to a representative row node on this chain, because others' row sets, offsets, p boundaries and both q conditions are unchanged for all h. Recompute all *currently* valid caches on this chain in increasing row height, enumerating them across all block shifts as above. Their child-pair descents only read unaffected caches or already recomputed lower row nodes. If an old valid pair becomes invalid, no legal evaluator now reads it; if a new valid pair occupies its slot overwrite. Even a valid pair with unchanged boundaries must be recomputed when its row offset set changes. There are O(RC) candidate recomputations and O(R) boundary computations over global columns by O(C+L) binary-search steps. Column update is symmetric with increasing column height. This proves the update time and all invariants, including repeated offsets, without physically updating any translated row/column occurrences.

**Rectangle query.** Decompose its ordinary intervals in base trees into O(R) and O(C) canonical nodes. Evaluate each of O(RC) pairs with the requested normalized h via at most R+C descents then a cache/entry evaluation. Witness translation reports actual queried block coordinates. No listing of intermediate blocks or boundaries is needed. This completes the proof.

## A convexity observation for block minima

In the \(\sigma=+1\) case, let \(f(h)\) be the minimum over all enabled base rows and columns in relative block h. If f is finite, its extended-real sequence is discrete convex on the supported block range. To see this, form the block-level matrix \(A_{t,k}=\min W_{i,j}\) for rows in block t, columns in block k. Blocks in each coordinate have disjoint ordered intervals. Pick witnesses of the two antidiagonal block minima in an ordered four-block submatrix, apply Monge to the four actual row/column coordinates, and note each swapped pair belongs to the corresponding diagonal block. Thus block-level A is Monge wherever the four block offsets are in the supported range. Translation implies \(A_{t,k}=f(k-t)\). Consecutive block rows/columns yield \(2 f(h)\le f(h-1)+f(h+1)\). This observation still works for a validity-coordinate ordered group, but the resulting first-coordinate sequence may have changes and must not be silently treated as real finite distances. With \(\sigma=-1\), same argument for \(A_{t,k}=f(k+t)\) yields the reversed second-difference inequality \(f(h-1)+f(h+1)\le2f(h)\).

The same convexity holds for any fixed within-period row/column subintervals by restricting each repeated block to those coordinates. Thus if one can supply a global periodic Monge entry oracle in an exact cyclic planar strip, one obtains dynamically weighted block transfer functions with inexpensive point evaluation and convexity structure. However distances between arbitrary repeated token groups in a planar strip are not automatically Monge for all signed displacements (same-hole intervals may require reversed orders/restricted triangles, and interior holes need cut copies). Obtaining an \(\widetilde O(1)\) implicit entry oracle for an O(N)-width cover and computing a signed +1 cyclic transfer across multiple groups are separate open reduction issues. The periodic Monge theorem itself assumes the entry oracle and does not claim these planar facts.

