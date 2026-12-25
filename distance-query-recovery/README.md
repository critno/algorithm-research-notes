# Nonadaptive recovery for scalar ERP and dynamic time warping

[Formal paper (PDF)](paper/main.pdf) · [LaTeX source](paper/main.tex)

Distance-oracle recovery asks how much information a string reveals when a query reports only its distance to a chosen probe. We study exact recovery of an unknown word of length at most n over a finite scalar alphabet or a known bounded real interval.

- **DTW for every p ≥ 1:** exactly n nonadaptive queries of length at most n, using just two fixed outside values. Works even for arbitrary bounded real input. The n-query count is optimal for continuous real signals; for ordinary DTW and any finite scalar alphabet of size at least three, two auxiliary values are necessary (n≥6), even with adaptive queries.
- **ERP:** all gap values outside the alphabet admit exact recovery. Binary external gaps use n+1 fixed probes; a gap in the alphabet makes exact recovery impossible.
- A second ordinary-DTW scheme uses adjacent alphabet midpoints instead of outside values. The paper also records other step-probe and exact numerical-precision tradeoffs.

The strongest DTW proof uses an asymmetric high-cost prefix followed by a cheaper last row, which forces the canonical alignment until the unknown length is detected. The paper builds on Hu et al., ITCS 2023 and [December 2026](https://arxiv.org/abs/2612.19393), and resolves natural extensions in Appendix G under the stated exact real query model.

Proof notes in `proofs/` include the newest asymmetric-step proof and exact DP regression tests. AI-assisted research and drafting: ChatGPT GPT-6.2 Astra and Opus 5.5.

