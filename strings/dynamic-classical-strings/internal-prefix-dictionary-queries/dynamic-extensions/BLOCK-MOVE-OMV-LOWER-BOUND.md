# Bordered-prefix counting under block moves: conditional square-root barrier

## Theorem

A text S of fixed length N supports a query B(l,r): count nonempty prefixes of S[l..r] having a nonempty proper border. A block move cuts a contiguous substring and reinserts it elsewhere, without copying, deleting, changing characters, or changing length.

Assuming the Online Boolean Matrix-Vector Multiplication (OMv) conjecture, no exact data structure with polynomial preprocessing supports both queries and block moves in amortized O(N^(1/2-epsilon)) time for any fixed epsilon>0, even over the binary alphabet. Source: Henzinger, Krinninger, Nanongkai, Saranurak, STOC 2015, https://arxiv.org/abs/1511.06773. The reduction is unconditional; the time lower bound is conditional. This is not a lower bound for point substitutions.

## Large alphabet construction

For an m-by-m Boolean matrix M, form a fixed marker block a_1 b_1 a_2 b_2 ... a_m b_m with all symbols distinct, and a filler z. Column j is a length-m block, character i being a_i if M_ij=1, otherwise z. Text length is m^2+2m.

On vector v, gather all columns with v_j=1 into a contiguous active pool immediately following the marker, leaving all other columns outside the pool. Process active columns in increasing order, moving each to immediately after the already arranged active prefix; at most m block moves suffice. An order-statistics balanced tree of the column permutation tracks locations in O(log m) ancillary time per move. All columns have equal length.

For each row i, query from marker a_i to the active pool end. No proper border of length >=2 can occur: a match starting later would require the unique b_i. A prefix of length >=2 has a border iff its last character is a_i. Consequently B equals sum_j M_ij v_j, whose positivity gives Boolean product.

Across m online vectors, O(m^2) operations, text size Theta(m^2). Times O(N^(1/2-epsilon)) imply online O(m^(3-2epsilon)+m^2 log m). The polynomial-preprocessing version of OMv is equivalent to the usual total-time conjecture via its standard blocking theorem. Near-linear preprocessing immediately gives the contradiction without that theorem.

## Binary construction (pure moves, NO point substitutions)

Set d=ceil(log2(m+1)). For i=0,...,m encode its length-d binary digits by replacing 0 with 10 and 1 with 11; call the result E_i. Define

    W_i^b = 0001 E_i 1 b 1, b=0,1.

Every token has length L=2d+7. The only consecutive-zero run is the initial exactly-three zeros. Every token ends in 1.

The marker block contains W_i^0 and W_i^1 for every i=1,...,m, each followed by an extra 1. Each column has m tokens: token i is W_i^1 if M_ij=1, otherwise W_0^1. Data tokens have NO extra 1 separators. Total fixed length Theta(m^2 log(m+2)). Keep markers first and gather active columns as above.

For each marker start p_i^b, precompute C_i^b=B(p_i^b, end-of-marker-block), e.g. ordinary prefix-function scan O(m^2 L) in total. For current active-pool end r (or marker end when empty) compute D_i^b=B(p_i^b,r)-C_i^b. Then

    D_i^1 - D_i^0 = 2 sum_j M_ij v_j.

Proof. A proper-bordered-prefix endpoint belongs precisely to the union, over later starts k>p, of intervals [k,k+LCE(p,k)-1] clipped at r. Only aligned token starts begin with 000: the initial run has length exactly three, all other zeros isolated, boundaries preceded by 1. All nonaligned starts have LCE at most two with either marker, depending only on their initial zeros, and cover only zero endpoints. At a token with another identifier (including filler), matches diverge before the discriminator, so are identical for both markers and confined to that token.

At an active data token W_i^1, LCE with marker W_i^0 is L-2, and LCE with W_i^1 is exactly L (the following extra marker 1 mismatches the first character 0 of the next data token; clip at r if it is the last token). The two additional endpoints are the final two 1s of this token. They cannot be covered by nonaligned starts (zero endpoints only), nor by aligned matches starting in another data token (matches do not cross token boundaries).

Matches starting after the queried marker but in another marker token cannot reach the data region: every other identifier diverges earlier; the only other same-ID marker is of opposite discriminator, which diverges at position L-1. Unaligned marker starts cover zeros only. Therefore all marker endpoints have already been counted in C_i^b, independent of active data. The difference in data contributions is exactly two per W_i^1, proving the identity.

Two queries per row, at most m moves per vector. Therefore O(m^2) total operations on length Theta(m^2 log m), contradicting OMv with truly sub-square-root times. Binary alphabet, pure cut-paste, immutable characters, no character changes required.

## Copy-only variant

Keep original templates; for each vector append one copied marker block and the selected column templates, and query only within the latest suffix. Same binary proof. Maximum length Theta(m^3 log m) implies a conditional truly sub-cube-root barrier if only insert-copy and no deletion are allowed. If block-copy replacement/deletion is also supported, maintain one active suffix and retain the square-root barrier.

## Separate point-edit lower bound

For binary S=001 X_1 ... X_m, encode bit 1 by X_i=01, 0 by X_i=11. A bit update changes one character. Only the original prefix starts with 00. Every nonempty proper border must have length one, and prefixes ending in 0 after position 1 are exactly the bordered ones. Querying from position 1 through token j gives 1+sum_{i<=j} x_i. This reduces ordinary dynamic prefix rank, and the usual logarithmic-word cell-probe partial-sums lower bound applies. It does not contradict polylogarithmic update/query, and does not establish an OMv lower bound under point substitution.

## Context

The project's existing exact static aggregate index in strings/dynamic-classical-strings/internal-prefix-dictionary-queries/static-internal-prefix-dictionary-count.md gives O(N log^4 N) deterministic preprocessing, O(N log^3 N) words and O(log^3 N) query. It is not the classical static query listing all border lengths of one substring. The prior dynamic block method has soft-O(B) updates and soft-O(N/B+1) query, including noncopying rearrangements. Its balanced square-root exponent is thus conditionally optimal for block moves, but this conclusion is not established for point edits. The fixed immutable pattern grammar cache is a different interface.
