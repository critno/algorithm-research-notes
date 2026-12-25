# Nonadaptive recovery for scalar ERP and dynamic time warping

[Formal paper (PDF)](paper/main.pdf) · [LaTeX source](paper/main.tex)

Distance-oracle recovery asks how much information a string reveals when a query reports only its distance to a chosen probe. We study exact recovery of an unknown word of length at most n over a finite scalar alphabet.

- **ERP:** all gap values outside the alphabet admit exact recovery. Binary external gaps use n+1 fixed probes; a gap in the alphabet makes exact recovery impossible.
- **Ordinary DTW:** for an alphabet of size sigma, sigma+(sigma−1)(5n−2) nonadaptive probes of length at most n use only sigma−1 fixed adjacent midpoints. Two auxiliary values are necessary and sufficient for arbitrary ternary alphabets (n≥6; necessity even with adaptive queries).
- **Powered DTW, p>1:** n+2 nonadaptive probes with two fixed auxiliary values.
- The paper also records step-probe and exact numerical-precision tradeoffs.

The paper builds on Hu et al., ITCS 2023 and [December 2026](https://arxiv.org/abs/2612.19393), in particular their binary alternating midpoint probe–guard method. The adjacent-projection decoder and exterior-gap ERP construction address natural extensions in Appendix G.

The proof notes are retained in `proofs/`; they include independently tested finite-alphabet examples. AI-assisted research and drafting: ChatGPT GPT-6.2 Astra and Opus 5.5, with mathematical editing by the project team.

