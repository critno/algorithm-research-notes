
# Unconditional lower bound for dynamic Lyndon factor COUNT, even global and binary

This lower bound covers global or internal Lyndon factor count (grouped or decomposed). It does not claim a lower bound for the longest Lyndon substring length alone.

## 1. Fixed-length binary code for bit blocks

Reduce dynamic subset rank (or dynamic n-bit partial sums modulo 2) to a fixed-length BINARY text. Let d=ceil(log_2(n+1)). For each position i=1..n, define

    P_i = 0001 · encode(n-i in d bits) · 1,

where encode maps each binary digit 0 to 10 and 1 to 11. Prefixes P_i all have equal length O(log n), strictly lex DECREASING as i increases, because the encoding preserves order of fixed-length binary numbers. Define equal-length words

    C_i = P_i 1011,
    A_i = P_i 1101,
    B_i = P_i 1111.

Each is Lyndon: its initial 000 is the unique run of at least three zeros (the rest has no adjacent zeros); ends in 1. Any proper suffix starts with 1 or at most two zeros followed by 1, hence strictly exceeds the initial string lexicographically. The three words satisfy C_i<A_i<B_i. B_i and C_i differ in exactly one character (second character of final four-bit suffix).

Without query markers, encode b_i=0 as A_i B_i (one Lyndon factor since A_i<B_i) and b_i=1 as A_i C_i (two descending Lyndon factors). Every factor of either block starts with P_i; for i<j, the first differing character of P_i>P_j is within their fixed lengths. Thus their local factorizations concatenate in descending order and are the true global factors by uniqueness. Prefix of i whole blocks has count i+sum_{j<=i} b_j, one substitution changes b_i. This already reduces prefix rank to internal LF count.

## 2. Query marker: global count suffices

Strengthen by placing a neutral marker D_i=B_i at the START of every block. The two fixed-length block variants now are

    bit0: D_i A_i B_i,
    bit1: D_i A_i C_i.

Their true factorizations are respectively (D_i),(A_i B_i) and (D_i),(A_i),(C_i). Indeed A_iB_i is Lyndon, and D_i=B_i>A_iB_i (first difference inside A_i because A_i<B_i same length). The other bases strictly descend. Across blocks all factor bases start P_i, so no merge. Every block ends with 1; every original word begins with exactly three zeros and contains no other run of at least three zeros. One bit update still performs exactly one substitution in block's last word B_i<->C_i. Marker D_i untouched.

To answer prefix rank(i) for 0<=i<n using only **global LF count after updates**, temporarily flip the fourth character of marker D_{i+1} from 1 to 0. This creates a UNIQUE maximal run of four zeros, beginning exactly at the start of that marker. The next encoded digit begins with1, the preceding block (if any) ends with1. All other zero runs have length at most3, and entire text ends with1.

The entire suffix starting at this modified marker is now Lyndon: it begins with four zeros followed by1, whereas every nonempty proper suffix starts with1 or fewer zeros followed by1. Hence it is one factor. Every preceding prefix-block factor starts with 0001 and is strictly larger than that suffix starting 0000. Therefore the global LF after the temporary substitution consists of precisely the first i original block factorizations, followed by this single Lyndon suffix. Its total count is

    2i + sum_{j<=i} b_j + 1.

Subtract 2i+1, then undo marker substitution to restore exact original text. For i=n simply use ordinary global count minus 2n. This reduces every rank query to at most two marker substitutions and one global count query (if count is returned with each update, query overhead zero). A rank update uses one original bit substitution. Grouped and decomposed counts coincide: all local bases distinct and strictly descending across blocks, and the modified suffix strictly smaller than any earlier factor.

All operations refer to fixed arithmetic text coordinates; no need for an auxiliary position/select data structure. The text length is N=3n(|P_i|+4)=O(n log n), unchanged forever. Bit assignment direct; additive bit flip stores current bits in a side array of size n with O(1) probes to determine substitution.

## 3. Lower bound and model

Fredman and Saks, *The Cell Probe Complexity of Dynamic Data Structures*, STOC 1989, Theorem 1 (subset rank) or Theorem 3 (partial sums modulo 2), DOI https://doi.org/10.1145/73007.73040, gives Omega(log n / loglog n) amortized probes per operation for cell width log^{O(1)} n, in particular standard Theta(log n)-bit words. Their Theorem3 states the general denominator loglog n+log b for b-bit cells.

Since log N=Theta(log n), our constant-overhead reduction gives Omega(log N/loglog N) amortized cell-probe complexity for deterministic exact dynamic **global** Lyndon factor count (grouped or decomposed), even binary alphabet and substitutions only, where the maximum of update and query cost is considered. If count returned after each update this is directly a lower bound on update+answer. Internal LF count is at least as hard (can ask whole text); the simpler no-marker construction also proves lower bound for internal queries restricted to prefixes. No stronger randomized trade-off claimed here. No lower bound for longest Lyndon substring length alone is proved: our marker makes a long suffix Lyndon but its length does not encode sum bits.

Local check of global marker construction: exhaustive all bit assignments n<=10 and every prefix i<n, 18,434 code/query cases against Duval, zero mismatches.

