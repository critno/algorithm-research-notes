# Dynamic counting of distinct substrings

[Formal paper (PDF)](paper/main.pdf) · [LaTeX source](paper/main.tex)

Maintain the number of distinct nonempty substring words of a text under edits. In contrast to enumerating occurrences or storing a suffix tree, count each different word just once.

For a known fixed capacity N and polynomial-size integer alphabet:

- Exact deterministic amortized O(log⁵ N polyloglog N) per character edit.
- Exact deterministic amortized O(log⁶ N polyloglog N) per block copy, cut, deletion or uniform assignment in the rope variant.
- O(1) count queries, near-linear polylogarithmic storage; compressed variants use O((g+1) polylog N) in live grammar size g or O((z+1) polylog N) in current LZ size z (assignment can require one additional logarithm).
- Static SLP input supports the full distinct-substring length profile and normalized substring complexity; exact fixed-length counters give a fully dynamic (1+epsilon) approximation of normalized complexity.
- A deterministic worst-case point-edit lower bound and conditional OMv lower bound for block reversal are included.

The central idea is an intrinsic, content-defined split of each substring into a pair of contexts. The exact union of corresponding anchored rectangles, with length masks, counts words without double-counting. Local synchronizing sets, periodic classes and selective heavy-chain remapping make the changes polylogarithmic.

The proof builds on Kempa–Kociumaka's deterministic dynamic strings, Charalampopoulos–Gawrychowski–Pokorski's dynamic heavy-chain pairing, and Nishimoto et al.'s compressed dynamic LCE. The full sources and proof notes are in the proofs folder.

AI-assisted mathematical research and drafting: ChatGPT GPT-6.2 Astra and Claude Opus 5.5.

