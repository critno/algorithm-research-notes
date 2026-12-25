# Dynamic Counting of Distinct Square Substrings and Runs

[Paper (PDF)](paper/main.pdf) · [LaTeX source](paper/main.tex) · [Proof notes](proofs/)

A square is a word of the form ww. Given a string of length at most a fixed known capacity N, support character insertion, deletion and substitution and maintain the exact number of different square words. The main deterministic bound is amortized O(log² N polyloglog N) per edit and O(1) count queries, with near-linear polylogarithmic space and initialization.

The principal tool is a compact local representation of all runs by arithmetic progressions of periods and affine endpoints. A canonical anchor permits duplicate-free enumeration. Distinct words require additional counting: canonical cyclic roots for higher powers, and intrinsic types and quotient coverage for primitively rooted squares. The paper also establishes dynamic positional-run and power counts and an implicit range/block representation for runs. Positional occurrences and distinct words are different quantities.

The work builds on Amir et al. (ESA 2019), Kempa–Kociumaka (STOC 2022), Duyster–Kociumaka (ToCS 2026), and the static square-counting techniques of Charalampopoulos et al. (MFCS 2025). The PDF gives detailed proofs and explicit scope.
