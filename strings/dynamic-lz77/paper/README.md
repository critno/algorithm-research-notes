# Fully Dynamic LZ77 in Compressed Space

Complete English manuscript of the deterministic compressed-space dynamic LZ77 result. The paper proves worst-case Õ((n+1)^(2/3)) update and Õ(1) phrase access/count queries with Õ(z+1) words including work space, on a fixed-capacity word RAM for overlapping greedy LZ77. This addresses the compressed-space question in Boneh–Golan–Kraus, SODA 2026, §1.3.

- main.tex: build entry point
- front.tex: abstract, introduction, model, theorem and overview
- core.tex: irreducible LPF counting, changed-parent interval enumeration, sparse tree and queries
- oracle.tex: exact compressed first-occurrence index with local grammar, physical occurrence locality, leftmost-position and boundary updates, dynamic rectangular minima and synchronization
- preamble.tex, references.tex: self-contained standard article setup and bibliography

Compile with "tectonic main.tex" or run "pdflatex main.tex" twice. The bibliography is direct, so BibTeX is not required.

The paper is a full mathematical research proof; the complete dynamic structure has not been implemented. The optional check_boundaries.py test independently verifies the common-description and boundary-query subclaims on small inputs with explicit parse reconstruction. It does not benchmark the full index. All correctness and complexity claims derive from the proof.