
# Practical reference and range-operation extension

## Files and status

- DYNAMIC-LYNDON-POLYLOG.md: deterministic exact theorem for fully dynamic character edits using established exact dynamic LCE.
- LYNDON-DYNAMIC-ROTATION-COROLLARIES.md: canonical rotation/root, minimal/maximal suffix, and persistent strings backend extensions.
- LYNDON-DYNAMIC-SUFFIX-RMQ-AND-PERIOD.md: full suffix range argmin, implicit Cartesian/Lyndon tree navigation, 2-Period.
- dynamic_lyndon_demo.cpp: separate self-contained practical C++20 Monte Carlo implementation/test harness of persistent AVL text and grouped factor-length lists. It uses 61-bit polynomial hashes, NOT the exact dynamic LCE backend of the deterministic theorem.

## Running the implementation

Compile with GCC/Clang supporting __uint128_t:

    g++ -std=c++20 -O2 dynamic_lyndon_demo.cpp -o dynamic_lyndon_demo
    ./dynamic_lyndon_demo 2000

The optional argument is the number of randomized differential-test edits. The harness uses a fixed reproducible seed. For adversarial production use, choose an unpredictable random base in the 61-bit prime field and account for collision probability; this demo is not deterministic despite deterministic AVL balancing.

Verified on GCC 16.1 / Windows: 2,000 randomized mixed updates (insert/delete/substitution; range reversal, alphabet inversion, uniform assignment; cut-paste and copy-paste) plus three internal substring factorization queries per nonempty post-update string. All four forward/reverse and normal/inverted LF variants were compared to Duval. Result PASS, 13,972 factorization comparisons, zero mismatches. This validates the full practical rope/list implementation, not the external deterministic LCE data structure.

The source is a research demo, not hardened public API. Uses integer lengths, exponents and offsets; keep logical length within int range. Persistent roots use shared_ptr reference counting. Build/slice/replace/modify functions are library-style examples; no interactive input protocol.

## Additional range-operation theorem (Monte Carlo practical variant)

Maintain a balanced binary rope of characters from fixed integer alphabet [1..A] with four grouped LF roots per node, indexed by orientation (forward / reversed text) and alphabet order (usual / fixed reversed bijection c->A+1-c). Also keep polynomial hashes of these four variants. At an ordinary concatenation node, each of the four strings is the concatenation of the children in the appropriate order, so recompute its LF with the same persistent length-list merge lemma. Hash substring comparisons are evaluated relative to the current rope node itself; this allows intermediate split/join operations without needing a separate globally synchronized text.

A single fragment hash query is O(log N) on balanced rope. Binary search length for LCE is O(log^2 N); one lex compare therefore O(log^2 N). Grouped merge uses O(log N) comparisons and O(log N) final newly allocated LF list records. Each created/rebalanced rope node thus costs O(log^3 N), with constant factor four variants. Split/join or single edit touches O(log N) rope nodes, yielding O(log^4 N) worst-case structural/comparison work. Standard persistent AVL split/join bounds are assumed. Precompute powers and geometric sums up to a known maximum logical length N to ensure strict update bound (demo ensure() extends vectors on demand, so if length jumps far beyond capacity that extension costs linear in extra length). Alternatively compute powers by O(log N) exponentiation at slight extra logarithmic cost.

Lazy range operations:
* Reverse a whole node: swap its forward/reverse variants, mark lazy reverse; children physically reversed/swapped only on descent.
* Apply fixed order-reversing alphabet bijection: swap normal/inverted variants, mark lazy inversion. It commutes with reversal. This is not a general alphabet remapping operation (arbitrary mapping may change equalities or reorder bases).
* Assign all characters to a constant c: set hashes from geometric sums and all LF variants to single group (base length 1, exponent=node length); mark lazy assignment. Children retained and updated one level when descent needed. No scanning of the range.

Each arbitrary interval operation uses two rope splits, a constant-time whole-middle-root lazy wrapper, then two joins. Cut-paste moves a retained middle root using split/join; copy-paste duplicates a persistent root handle without copying character leaves. Logical maximum length cap N includes copied occurrences. The grouped LF representation works on DAG sharing because it stores only relative lengths.

For substring LF query, persistent split out middle root (original rope unchanged), answer from aggregates, release query roots. Longest/count/select straightforward. All range operations use the same asymptotic O(log^4 N) comparison/structural work given precomputed hashes. The main deterministic theorem covers character insert/delete/substitution, not these extra lazy range operations unless equipped with a corresponding exact backend.

## Space and reclamation cautions

Actual rope is a balanced logical leaf tree, with optional sharing of physical nodes across copies/versions. Live LF node allocations are bounded by contributions from current logical rope nodes (sum logarithms of node sizes), with constant factor four variants; sharing can only reduce. A lazy reverse/inversion shallow-copies node and swaps handles; lazy assignment replaces current LF roots by singleton while retaining unsynchronized children. All descendant LF variants remain live, so releasing old private lists is bounded by local contributions. Structural updates that retain the affected text (single edit except one leaf deletion, reverse/map/assign, cut-paste, copy-paste with no bulk deletion) allocate/free polylog records as in main proof.

Dropping an arbitrary massive substring permanently can free many previously live character nodes, and shared_ptr will recursively release them. A strict worst-case polylog bulk-deletion implementation needs incremental reclamation or amortized allocator accounting. This demo does not implement such a garbage collector. Keeping arbitrary historical roots also adds space; stated live bounds concern current root (and transient query/update handles). Power table space is O(N), so for highly compressed copied text use an on-demand exponentiation/cache strategy instead if seeking space in compressed size.

## Why useful

The exact combinatorial LF merge and pointer-free list are the same as the deterministic theorem. The practical implementation demonstrates that the algorithm's structural core works even under large movement and reversal without rebuilding the string, with elementary balanced trees and hashing. The randomized extra operations are secondary to the deterministic polylog character-edit theorem and should be labeled accordingly in any write-up.

