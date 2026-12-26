# Score Formulas for Edge Connectivity and Total Variation on Incomparability Graphs

[Paper PDF](paper/main.pdf) · [LaTeX](paper/main.tex) · [Complete proof notes](proofs/)

## Abstract

Unit incomparability graphs admit exact global and all-pairs edge-mincut formulas using only each vertex's predecessor and successor counts. Once those counts are known, linear preprocessing gives constant-time pair-cut values and compact cut descriptors. With fixed transitive orientation, individual comparability edits and pair queries take logarithmic time. The weighted monotone-unary problem reduces to score prefixes and total variation denoising reduces to a single isotonic regression.

## Introduction

Dense permutation or cocomparability graphs are often supplied by orders instead of explicit edges. Exact edge connectivity normally requires graph structure; here an integer score and a terminal-dependent distance transform recover the full pairwise connectivity. The proof notes also include subsequent genuine Gomory–Hu tree construction, sensitivity, fixed-rank transpositions, and permutation-graph vertex-separator extensions. The weighted edge theorem has explicit hypotheses; it does not assert the unit pair-cut identity for arbitrary weighted graphs.
