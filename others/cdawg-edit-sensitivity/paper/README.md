# CDAWG sensitivity: manuscript source

The manuscript proves the sharp multiplicative constant four for a single ordinary-character insertion, deletion, or substitution when a unique terminal is preserved (upper bound 4e+7, binary substitution lower family tending to four). It also proves the sharp quadratic dependence on the edit budget, with a harmonic Fibonacci lower-bound family attaining Omega(k^2 log k) edited edges from O(log k) old edges. The raw-string multi-edit result follows directly; the raw single-edit upper bound improves to 4e+2s_1+O(1) <= 6e+O(1), narrowing its asymptotic gap to [4,6].

The complete source includes the introduction, definitions, single-edit upper and lower proofs, multi-edit upper and lower proofs, two explanatory figures in native LaTeX, and bibliography. The prior CPM 2026 crossing lemma and the unchanged N2/Q charge are explicitly identified as reused results. No experimental evidence is needed by the main theorems.

To compile: run `tectonic main.tex` in this directory (or run standard `pdflatex main.tex` twice with the packages in `preamble.tex`).